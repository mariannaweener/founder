#!/usr/bin/env python3
"""Reproduce the descriptive ocular atlas audit. No remote data or genotype inference."""
import argparse
import hashlib
import json
import platform
import re
import shutil
import tempfile
import unicodedata
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd


# Geographic text matches, NOT locations of mutational origin.
# Jewish labels alone, "Caucasian", Mediterranean, and unspecified American
# labels are deliberately not converted to geographic coordinates.
REGION_RULES = {
    "Europe": r"europ|finn|finland|swed|norw|denmark|danish|scandin|nordic|faroe|faroese|"
              r"iceland|dutch|netherlands|belgi|flemish|flanders|german|"
              r"\bfrench\b(?![- ]?canadian)|france|brit|irish|united kingdom|\buk\b|"
              r"scott|english|ital|sicil|sardin|\bspani|spain|basque|portug|greek|greece|"
              r"swiss|switzer|czech|slovak|polish|poland|hungar|alban|bulgar|balkan|"
              r"kosov|estoni|serbi|bosni|ukrain|lombardy|ticino",
    "North/Central America and Caribbean": r"canad|qu[eé]bec|newfoundland|nova scotia|"
              r"acadian|ontario|alberta|new brunswick|north americ|"
              r"united states|\busa\b|\bus\b|mexic|costa ric|dominican|"
              r"louisiana|pennsylvania|ohio|lancaster|\bpa\b|\boh\b|"
              r"amish \((?:oh & )?in\)|"
              r"california|texas|virginia|navajo",
    "South America": r"brazil|chile|chili|argentin|colombi|surinam|ecuador|bolivi",
    "Middle East and North Africa": r"arab|saudi|bedouin|druze|palestin|israel|"
              r"middle east|levant|iran|iraq|yemeni|yemenite|kurd|leban|"
              r"kuwait|emirat|\boman|turk|morocc|tunisi|egypt|libya|alger|maghreb|"
              r"north afric|\bn african",
    "Sub-Saharan Africa / African diaspora": r"south afric|west afric|"
              r"african american|zambi|namibi|ethiop|congo|congoles|"
              r"khomani|\bnama\b|r[eé]union",
    "South Asia": r"india|pakistan|south asia|pashtun|gujarat|baloch",
    "East and Southeast Asia": r"chin|japan|korea|taiwan|east asia|vietnam|thai|"
              r"singapor|malay",
    "Oceania / Pacific": r"austral|new zealand|m[aā]ori|micrones|pingelap|"
              r"mokil|chuuk|tonoas|cook islands|melanes|solomon",
    "Russia / Caucasus / Central Asia": r"russia|siber|yakut|caucasus|"
              r"chechen|karachay|bukhar",
}


def clean(x):
    return " ".join(unicodedata.normalize("NFKC", str(x)).split())


def consequence_label(s):
    """Mutually exclusive display summary; uses ONLY the supplied consequence."""
    s = s.lower()
    if not s:
        return "Unspecified"
    if re.search(r"hotspot|cluster|enrichment|region enriched", s):
        return "Regional / hotspot annotation"
    if re.search(r"structural|copy.number|multiexon|multi.exon|whole.gene|"
                 r"large deletion|exon deletion|exonic deletion|"
                 r"\bkb\b|mobile element|alu insertion", s):
        return "Structural / mobile-element annotation"
    if "mitochondrial" in s:
        return "Mitochondrial consequence"
    if re.search(r"splice|splicing|pseudo.?exon|intron", s):
        return "Splice / intronic annotation"
    if "frameshift" in s:
        return "Frameshift"
    if re.search(r"nonsense|stop gained|early termination", s):
        return "Nonsense / early termination"
    if "missense" in s:
        return "Missense-containing"
    if re.search(r"in.frame|in frame", s):
        return "In-frame"
    if re.search(r"start.loss|start loss|stop.loss", s):
        return "Start / stop loss"
    if "synonymous" in s:
        return "Synonymous"
    if "repeat" in s:
        return "Repeat expansion"
    if re.search(r"regulatory|untranslated|noncoding", s):
        return "Other noncoding / regulatory"
    return "Other specified"


def geo_flags(s):
    # Do not turn an explicit negative ancestry statement into a Europe mention.
    s = s.lower().replace("no european admixture detected", "")
    return {name: bool(re.search(pattern, s)) for name, pattern in REGION_RULES.items()}


def main(input_file, output_dir):
    out = Path(output_dir)
    tables = out / "tables"
    figures = out / "figures"
    tables.mkdir(parents=True, exist_ok=True)
    figures.mkdir(exist_ok=True)
    raw = pd.read_excel(input_file, sheet_name="Founder variants", dtype=str).fillna("")
    assert raw.shape[1] == 10 and raw.columns.is_unique
    d = raw.apply(lambda s: s.map(clean))
    n = len(d)
    # Source fields remain unchanged in S1; cleaned values drive string comparisons.
    a = raw.copy()
    a.insert(0, "source_excel_row", np.arange(2, n + 2))
    a.insert(0, "record_id", [f"OCF{i:04d}" for i in range(1, n + 1)])
    a["gene_clean"] = d["Gene"]
    a["description_clean"] = d["cDNA / structural change"]
    key = ["Gene", "cDNA / structural change"]
    raw_repeat = raw.duplicated(key, keep=False)
    clean_repeat = d.duplicated(key, keep=False)
    a["repeated_exact_gene_description"] = raw_repeat
    a["repeated_clean_gene_description"] = clean_repeat
    a["protein_conflict_in_repeated_description"] = False
    for _, group in d.loc[clean_repeat].groupby(key, sort=False):
        if group["Protein change"].nunique() > 1:
            a.loc[group.index, "protein_conflict_in_repeated_description"] = True
    a["coordinate_field_present"] = d["GRCh38 position"].ne("")
    a["integer_coordinate_string"] = d["GRCh38 position"].str.fullmatch(r"\d+")
    a["noninteger_coordinate_description"] = (
        a["coordinate_field_present"] & ~a["integer_coordinate_string"]
    )
    a["geographic_field_present"] = d["Region / ethnicity"].ne("")
    a["source_field_present"] = d["PMID / DOI"].ne("")
    a["history_field_present"] = d["Founder identity / history"].ne("")
    a["consequence_field_present"] = d["Consequence"].ne("")
    a["display_consequence"] = d["Consequence"].map(consequence_label)
    a["splice_text_flag"] = d["Consequence"].str.contains(
        r"splice|splicing|pseudo.?exon|intron", case=False, regex=True)
    a["hotspot_cluster_text_flag"] = (
        d["cDNA / structural change"] + " " + d["Consequence"] + " " +
        d["Founder identity / history"]).str.contains(
            r"hotspot|cluster|enrichment|region enriched", case=False, regex=True)
    a["risk_trait_text_flag"] = (
        d["Consequence"] + " " + d["Diagnosis"]).str.contains(
            r"susceptibility|common trait|risk allele|pigmentation allele",
            case=False, regex=True)
    # Strictly syntactic screen: exactly one c. or m. substitution and nothing else.
    snv = d["cDNA / structural change"].str.extract(
        r"^(?:c|m)\.[*+\-\d]+([ACGT])>([ACGT])$")
    a["strict_single_substitution"] = snv[0].notna()
    a["substitution"] = (snv[0].fillna("") + ">" + snv[1].fillna("")).where(
        a["strict_single_substitution"], "")
    a["substitution_class"] = "Outside strict substitution screen"
    a.loc[a["strict_single_substitution"], "substitution_class"] = "Transversion"
    a.loc[a["substitution"].isin(["C>T", "G>A"]), "substitution_class"] = (
        "C>T / G>A transition")
    a.loc[a["substitution"].isin(["A>G", "T>C"]), "substitution_class"] = (
        "A>G / T>C transition")
    a["coordinate_and_strict_substitution"] = (
        a["integer_coordinate_string"] & a["strict_single_substitution"])
    a["time_cue_in_history"] = d["Founder identity / history"].str.contains(
        r"(?:\d[\d,–—\-\s~/]*\s*(?:years?|generations?)|"
        r"\b\d{1,2}(?:st|nd|rd|th)\s*(?:c\.|century)|\b[12]\d{3}s?\b)",
        regex=True, case=False)
    # Time cues are NOT verified age estimates.
    gflags = pd.DataFrame(d["Region / ethnicity"].map(geo_flags).tolist())
    for col in gflags:
        a[f"geo__{col}"] = gflags[col]
    a["recognized_geographic_groups"] = gflags.sum(axis=1)
    a["jewish_population_text_flag"] = d["Region / ethnicity"].str.replace(
        r"(?i)non.jewish", "", regex=True).str.contains(
        r"jewish|jews|ashkenazi", case=False, regex=True)
    a["global_population_text_flag"] = d["Region / ethnicity"].str.contains(
        r"global|international|worldwide|population independent|not population.specific",
        case=False, regex=True)
    a["unmapped_geographic_text"] = (
        a["geographic_field_present"] & a["recognized_geographic_groups"].eq(0))
    a["chromosome_group"] = np.select(
        [d["Chromosome"].eq("chrX"), d["Chromosome"].eq("chrM")],
        ["X-linked locus", "Mitochondrial locus"], default="Autosomal locus")
    genes = d["Gene"].value_counts().rename_axis("gene").reset_index(name="records")
    genes = genes.sort_values(["records", "gene"], ascending=[False, True],
                              kind="stable").reset_index(drop=True)
    genes["percent_records"] = genes["records"] / n * 100
    genes["cumulative_records"] = genes["records"].cumsum()
    genes["cumulative_percent_records"] = genes["cumulative_records"] / n * 100
    genes["rank"] = np.arange(1, len(genes) + 1)
    completeness_cols = {
        "Genomic-position field": "coordinate_field_present",
        "Integer position string": "integer_coordinate_string",
        "Geographic / ethnicity field": "geographic_field_present",
        "Source-reference field": "source_field_present",
        "Founder identity / history field": "history_field_present",
    }
    completeness = pd.DataFrame([
        {"annotation": label, "records": int(a[col].sum()),
         "denominator": n, "percent_records": float(a[col].mean()*100)}
        for label, col in completeness_cols.items()])
    cons = a["display_consequence"].value_counts().rename_axis(
        "display_consequence").reset_index(name="records")
    cons["percent_records"] = cons["records"]/n*100
    subs = a["substitution_class"].value_counts().rename_axis(
        "substitution_class").reset_index(name="records")
    subs["percent_records"] = subs["records"]/n*100
    geo = pd.DataFrame([
        {"geographic_text_group": col, "records": int(gflags[col].sum()),
         "denominator_nonblank_geography": int(a["geographic_field_present"].sum()),
         "percent_annotated_records": float(
             gflags[col].sum()/a["geographic_field_present"].sum()*100),
         "matching_regex": pattern}
        for col, pattern in REGION_RULES.items()
    ]).sort_values("records", ascending=False)
    # Unique supplied strings and their derived labels expose the entire crosswalk.
    crosswalk = a[["Region / ethnicity"] + [
        x for x in a if x.startswith("geo__")] + [
        "recognized_geographic_groups", "jewish_population_text_flag",
        "global_population_text_flag", "unmapped_geographic_text"]].drop_duplicates()
    counts_raw = raw[key].drop_duplicates().shape[0]
    counts_clean = d[key].drop_duplicates().shape[0]
    all_references = "\n".join(d["PMID / DOI"])
    pmids = set(re.findall(r"(?i)PMID\s*:?\s*(\d+)", all_references))
    dois = {x.rstrip(".,;)") for x in re.findall(
        r"10\.\d{4,9}/[^\s;]+", all_references, flags=re.I)}
    pmcids = set(re.findall(r"PMC\d+", all_references, flags=re.I))
    stats = {
        "records": n, "genes": int(d["Gene"].nunique()),
        "exact_gene_description_pairs": int(counts_raw),
        "clean_gene_description_pairs": int(counts_clean),
        "repeated_description_rows": int(raw_repeat.sum()),
        "full_exact_duplicate_rows": int(raw.duplicated().sum()),
        "protein_conflict_rows": int(a["protein_conflict_in_repeated_description"].sum()),
        "chromosome_group_records": a["chromosome_group"].value_counts().to_dict(),
        "chromosome_group_genes": a.groupby("chromosome_group")["gene_clean"].nunique().to_dict(),
        "completeness": completeness.set_index("annotation")["records"].to_dict(),
        "source_identifier_tokens": {"PMID": len(pmids), "DOI": len(dois), "PMCID": len(pmcids)},
        "top5_records": int(genes.head(5)["records"].sum()),
        "top10_records": int(genes.head(10)["records"].sum()),
        "top20_records": int(genes.head(20)["records"].sum()),
        "genes_at_least5_records": int(genes["records"].ge(5).sum()),
        "records_in_genes_at_least5": int(genes.loc[genes["records"].ge(5), "records"].sum()),
        "singleton_genes": int(genes["records"].eq(1).sum()),
        "strict_single_substitution": int(a["strict_single_substitution"].sum()),
        "substitution_class": a["substitution_class"].value_counts().to_dict(),
        "integer_coordinate_and_strict_substitution": int(a["coordinate_and_strict_substitution"].sum()),
        "splice_text_records": int(a["splice_text_flag"].sum()),
        "hotspot_cluster_text_records": int(a["hotspot_cluster_text_flag"].sum()),
        "risk_trait_text_records": int(a["risk_trait_text_flag"].sum()),
        "time_cues_in_history_not_validated_ages": int(a["time_cue_in_history"].sum()),
        "unmapped_geographic_text_records": int(a["unmapped_geographic_text"].sum()),
        "at_least_one_geographic_group_records": int(a["recognized_geographic_groups"].ge(1).sum()),
        "multiple_geographic_groups_records": int(a["recognized_geographic_groups"].ge(2).sum()),
        "jewish_population_label_records": int(a["jewish_population_text_flag"].sum()),
        "global_label_records": int(a["global_population_text_flag"].sum()),
        "display_consequence": a["display_consequence"].value_counts().to_dict(),
        "input_sha256": hashlib.sha256(Path(input_file).read_bytes()).hexdigest(),
        "software": {"python": platform.python_version(), "pandas": pd.__version__,
                     "numpy": np.__version__, "openpyxl": openpyxl.__version__,
                     "matplotlib": matplotlib.__version__},
        "randomization": "None; deterministic text parsing; no statistical models."
    }
    reconciliation = pd.DataFrame([
        ["Registry records", 769, n, "Record denominator; all rows retained"],
        ["Genes", 261, d["Gene"].nunique(), "Exact supplied symbols; no nomenclature revalidation"],
        ["Unique gene-variant entries", 762, counts_raw,
         "Replace with exact gene-description pairs; not validated biological alleles"],
        ["Genomic coordinates resolved", 701, int(a["coordinate_field_present"].sum()),
         "Nonblank position field only, not reference-validated coordinates"],
        ["Geographic provenance present", 717, int(a["geographic_field_present"].sum()),
         "Field completeness, not origin certainty"],
        ["Source identifiers linked", 713, int(a["source_field_present"].sum()),
         "Nonblank reference field; includes book records, not only primary literature"],
        ["Founder identity/history present", 144, int(a["history_field_present"].sum()),
         "Includes recurrence/hotspot statements; not founder proof"],
        ["Top 5 gene records", 86, stats["top5_records"], "Tie at fifth place; ranked display is not unique"],
        ["Top 10 gene records", 139, stats["top10_records"], "Record-based concentration"],
        ["Top 20 gene records", 223, stats["top20_records"], "Record-based concentration"],
        ["Genes with at least 5 records", 45, stats["genes_at_least5_records"], "Record-based concentration"],
        ["Records in genes with at least 5", 365, stats["records_in_genes_at_least5"], "Record-based concentration"],
        ["Singleton genes", 105, stats["singleton_genes"], "One record, not necessarily one founder allele"],
        ["Discrete SNVs / strict substitutions", 532, stats["strict_single_substitution"],
         "Different operational definition: strict full-string syntax; not biological reannotation"],
        ["Transition / chemical class records", 368, int(a["substitution"].isin(
            ["C>T", "G>A", "A>G", "T>C"]).sum()),
         "Syntactic substitution chemistry only; not editor eligibility"],
    ], columns=["claim", "results_v2_value", "audit_value", "interpretation"])
    flags = a.loc[
        a["repeated_clean_gene_description"] | a["hotspot_cluster_text_flag"] |
        a["risk_trait_text_flag"] | a["noninteger_coordinate_description"] |
        ~a["coordinate_field_present"] | ~a["source_field_present"] |
        a["unmapped_geographic_text"]]
    mapping = pd.DataFrame([
        ["S1_registry", "Original registry plus row-level derived annotations and flags"],
        ["S2_gene_counts", "Record-level gene distribution and cumulative concentration"],
        ["S3_completeness", "Nonblank and syntactically integer annotation coverage"],
        ["S4_molecular", "Mutually exclusive display categories of supplied consequence text"],
        ["S5_substitutions", "Strict single-substitution syntax screen"],
        ["S6_geography", "Nonexclusive geographic text groups and explicit match rules"],
        ["S7_geo_crosswalk", "Every unique source provenance string and assigned groups"],
        ["S8_review_flags", "Records requiring metadata or source-level review; none removed"],
        ["S9_reconciliation", "Results v2.0 versus reproducible audit"],
    ], columns=["table", "description"])
    sheets = {
        "Contents": mapping, "S1_registry": a, "S2_gene_counts": genes,
        "S3_completeness": completeness, "S4_molecular": cons,
        "S5_substitutions": subs, "S6_geography": geo,
        "S7_geo_crosswalk": crosswalk, "S8_review_flags": flags,
        "S9_reconciliation": reconciliation,
    }
    for name, frame in sheets.items():
        frame.to_csv(tables / f"{name}.csv", index=False)
    with tempfile.TemporaryDirectory(prefix="ocular-atlas-") as temp:
        local = Path(temp) / "supplementary_atlas.xlsx"
        with pd.ExcelWriter(local, engine="openpyxl") as writer:
            for name, frame in sheets.items():
                frame.to_excel(writer, sheet_name=name, index=False)
                ws = writer.sheets[name]
                ws.freeze_panes = "C2" if name == "S1_registry" else "A2"
                ws.auto_filter.ref = ws.dimensions
        check = openpyxl.load_workbook(local, read_only=True)
        assert check["S1_registry"].max_row == n + 1
        check.close()
        shutil.copyfile(local, out / "supplementary_atlas.xlsx")
    (tables / "audit_summary.json").write_text(json.dumps(stats, indent=2))
    make_figures(a, genes, completeness, cons, subs, geo, figures, n)
    assert len(a) == len(raw) and a["record_id"].is_unique
    assert cons["records"].sum() == n and subs["records"].sum() == n
    assert raw[key].drop_duplicates().shape[0] == counts_raw
    print(json.dumps(stats, indent=2))
    print("\nRECONCILIATION\n" + reconciliation.to_string(index=False))
    print("\nGEOGRAPHIC GROUPS\n" + geo.iloc[:, :4].to_string(index=False))
    print("\nAll source rows retained. Figures, CSV tables and workbook saved.")


def make_figures(a, genes, completeness, cons, subs, geo, out, n):
    plt.rcParams.update({
        "font.family": ["Liberation Sans", "Arimo", "DejaVu Sans"],
        "svg.fonttype": "none", "font.size": 9, "axes.titlesize": 11,
        "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 9,
        "axes.spines.top": False, "axes.spines.right": False,
        "figure.facecolor": "white", "axes.facecolor": "white",
        "savefig.facecolor": "white",
    })
    blue, orange, teal, gray = "#0072B2", "#D55E00", "#009E73", "#777777"
    def save(fig, stem):
        fig.savefig(out/f"{stem}.png", dpi=400, bbox_inches="tight")
        fig.savefig(out/f"{stem}.svg", bbox_inches="tight")
        plt.close(fig)
    def bars(ax, labels, values, color=blue):
        y = np.arange(len(labels))
        ax.barh(y, values, color=color, height=0.68)
        ax.set_yticks(y, labels)
        ax.invert_yaxis()
        ax.grid(axis="x", alpha=0.18)
        ax.set_axisbelow(True)
        maxv = max(values) if len(values) else 1
        ax.set_xlim(0, maxv*1.22)
        for yy, val in zip(y, values):
            ax.text(val+maxv*0.015, yy, f"{val:,}", va="center", fontsize=8)
    fig, ax = plt.subplots(figsize=(7.1, 3.4), layout="constrained")
    bars(ax, completeness["annotation"], completeness["records"], color=blue)
    ax.set_xlim(0, n*1.15)
    ax.set_xlabel("Registry records")
    ax.set_title("Annotation availability")
    save(fig, "Figure_1_annotation_availability")
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 6.4),
                             gridspec_kw={"width_ratios": [1.15, 1]},
                             layout="constrained")
    top = genes.head(20)
    bars(axes[0], top["gene"], top["records"], color=blue)
    axes[0].set_xlabel("Registry records")
    axes[0].set_title("A  Most-represented genes", loc="left")
    axes[1].plot(genes["rank"], genes["cumulative_percent_records"], color=teal, lw=2)
    axes[1].set(xlabel="Genes ranked by record count",
                ylabel="Cumulative records (%)", ylim=(0, 102), xlim=(0, len(genes)))
    axes[1].set_title("B  Cumulative representation", loc="left")
    axes[1].grid(alpha=0.18)
    save(fig, "Figure_2_gene_representation")
    fig, axes = plt.subplots(2, 1, figsize=(7.1, 7.0),
                             gridspec_kw={"height_ratios": [2, 1]},
                             layout="constrained")
    bars(axes[0], cons["display_consequence"], cons["records"], color=blue)
    axes[0].set_title("A  Consequence-text summary", loc="left")
    axes[0].set_xlabel("Registry records")
    display_order = ["C>T / G>A transition", "A>G / T>C transition",
                     "Transversion", "Outside strict substitution screen"]
    subcounts = subs.set_index("substitution_class")["records"]
    bars(axes[1], display_order, [int(subcounts.get(x, 0)) for x in display_order],
         color=[teal, blue, orange, gray])
    axes[1].set_xlabel("Registry records")
    axes[1].set_title("B  Strict single-substitution syntax", loc="left")
    save(fig, "Figure_3_molecular_annotations")
    fig, ax = plt.subplots(figsize=(7.1, 4.9), layout="constrained")
    labels = [x.replace("North/Central America and Caribbean",
                         "North/Central America\nand Caribbean").replace(
                             "Sub-Saharan Africa / African diaspora",
                             "Sub-Saharan Africa /\nAfrican diaspora")
              for x in geo["geographic_text_group"]]
    bars(ax, labels, geo["records"], color=blue)
    ax.set_xlabel("Records with a matching provenance mention")
    ax.set_title("Reported geographic representation")
    save(fig, "Figure_4_geographic_mentions")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    main(args.input, args.output)

import os
import pandas as pd
import numpy as np
from scipy import stats
import re

print("Files in cwd:", os.listdir('.'))

# Load master atlas
df = pd.read_excel('Founder_IRD_atlas_curated_final.xlsx', sheet_name='Founder variants')
df['Gene_clean'] = df['Gene'].astype(str).str.strip()
df['Region_clean'] = df['Region / ethnicity'].fillna('').astype(str).str.strip()
df['cDNA_clean'] = df['cDNA / structural change'].fillna('').astype(str).str.strip()
df['Cons_clean'] = df['Consequence'].fillna('').astype(str).str.strip()
df['PMID_clean'] = df['PMID / DOI'].fillna('').astype(str).str.strip()

print(f"Total rows: {len(df)}, unique genes: {df['Gene_clean'].nunique()}")

# ==============================================================================
# PART 1A: SENSITIVITY ANALYSIS FOR THERAPEUTIC PRIORITIZATION MODEL
# ==============================================================================
# Let's compute sensitivity across BOTH:
# (a) Top 15 founder-dense genes (from Table S7.3) AND
# (b) ALL 261 genes AND ALL 769 alleles in the v2.0 atlas!
# Let's construct transparent, reproducible, purely data-driven Spread and Tractability indices directly from Table S1 (Founder_IRD_atlas_curated_final.xlsx):
# - Allele-level Spread Index S_i in [0, 1]:
#   Count of distinct regions/populations listed in 'Region / ethnicity' (split by ';' or '/'), log-normalized: log(1 + n_regions) / max(log(1 + n_regions))
#   Plus gene-level recurrence context (or pure allele-level spread). Let's check both allele-level and gene-level!

oversized_14 = {'ABCA4', 'EYS', 'USH2A', 'ALMS1', 'CDH23', 'MYO7A', 'VPS13B',
                'RP1', 'CEP290', 'PCDH15', 'LAMA1', 'ADGRV1', 'COL2A1', 'VCAN'}
dominant_gof_genes = {'TGFBI', 'MYOC', 'RHO', 'C1QTNF5', 'PRPH2', 'IMPDH1', 'PRPF31',
                      'PRPF8', 'PRPF3', 'OPA1', 'PAX6', 'BEST1', 'TIMP3', 'EFEMP1', 'CRX', 'GJA8'}
approved_or_late_trial_genes = {'RPE65', 'RPGR', 'CEP290', 'USH2A', 'ABCA4', 'LCA5', 'CNGA3', 'CNGB3', 'RS1', 'CHM', 'MERTK', 'BEST1', 'IDUA', 'GBA1', 'CTNS', 'GLA', 'IDS', 'GAA'}

snv_pat = re.compile(r'(?:c\.|m\.)-?\*?\d+(?:[+-]\d+)?([ACGT])>([ACGT])', re.IGNORECASE)

def get_n_pops(reg_str):
    if not reg_str or reg_str.lower() in ['nan', 'unspecified', 'unknown']:
        return 1
    parts = [p.strip() for p in re.split(r'[;/,]', reg_str) if p.strip()]
    return max(1, len(set(parts)))

def get_tractability_score(row):
    g = row['Gene_clean']
    cdna = row['cDNA_clean']
    cons = row['Cons_clean']
    chrom = str(row['Chromosome']).strip()
    
    # Base modality score (mechanistic tractability)
    # Compact recessive LoF / single-AAV compatible: 0.90; approved/late trial bonus +0.10 -> 1.00
    # Deep-intronic ASO candidate: 0.85
    # Base-editable transition in compact or dominant/oversized: 0.75-0.80
    # Oversized non-transition / SV: 0.55
    # Mitochondrial: 0.45
    matches = snv_pat.findall(cdna)
    is_trans = False
    if len(matches) == 1 and not any(tok in cdna.lower() for tok in ['del', 'ins', 'dup', 'inv', ';', ' + ', '[', 'complex']):
        sub = f"{matches[0][0].upper()}>{matches[0][1].upper()}"
        if sub in ('C>T', 'G>A', 'A>G', 'T>C'):
            is_trans = True
    is_deep_intronic = bool(re.search(r'deep[- ]?intron|cryptic|pseudo-?exon|branchpoint|intron retention', cons, re.IGNORECASE))
    is_splice = bool(re.search(r'splice|intron|pseudo-?exon|branchpoint|skipping', cons, re.IGNORECASE))
    is_sv = bool(re.search(r'structural|multi-?exon|whole-gene|copy-number|mobile element|alu|rearrangement|large deletion|tandem', cons, re.IGNORECASE))
    is_oversized = g in oversized_14
    is_dom = (g in dominant_gof_genes) or bool(re.search(r'dominant|gain of function|gof', cons, re.IGNORECASE))
    
    if chrom == 'chrM':
        base = 0.45
    elif is_deep_intronic:
        base = 0.85
    elif not is_oversized and not is_dom:
        base = 0.88 if not is_sv else 0.78
    elif is_oversized and (is_trans or is_splice):
        base = 0.72
    elif is_oversized:
        base = 0.55
    elif is_dom and is_trans:
        base = 0.72
    else:
        base = 0.58
    
    if g in approved_or_late_trial_genes:
        base = min(1.0, base + 0.10)
    return base

# Compute gene-level and allele-level metrics directly from df
df['n_pops'] = df['Region_clean'].apply(get_n_pops)
df['tract'] = df.apply(get_tractability_score, axis=1)
gene_counts = df['Gene_clean'].value_counts()
df['gene_n'] = df['Gene_clean'].map(gene_counts)

# Allele-level Spread Index (combining normalized log(n_pops) and normalized log(gene_n))
log_pops = np.log1p(df['n_pops'])
log_gn = np.log1p(df['gene_n'])
df['spread_allele'] = 0.65 * (log_pops / log_pops.max()) + 0.35 * (log_gn / log_gn.max())

# Evaluate therapeutic prioritization sensitivity across weights w_spread in {0.3, 0.4, 0.5, 0.6, 0.7, 0.8}
weights = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8]
print("\n--- THERAPEUTIC PRIORITIZATION SENSITIVITY (ALL N = 769 ALLELES) ---")
scores_769 = {}
for w in weights:
    scores_769[w] = w * df['spread_allele'] + (1 - w) * df['tract']

ref_w = 0.6
for w in weights:
    rho, p_rho = stats.spearmanr(scores_769[ref_w], scores_769[w])
    tau, p_tau = stats.kendalltau(scores_769[ref_w], scores_769[w])
    top50_ref = set(scores_769[ref_w].nlargest(50).index)
    top50_w = set(scores_769[w].nlargest(50).index)
    top100_ref = set(scores_769[ref_w].nlargest(100).index)
    top100_w = set(scores_769[w].nlargest(100).index)
    print(f"w_spread={w:.1f} vs 0.6: Spearman rho={rho:.4f}, Kendall tau={tau:.4f}, Top-50 overlap={len(top50_ref & top50_w)}/50 ({len(top50_ref & top50_w)*2}%), Top-100 overlap={len(top100_ref & top100_w)}/100")

# Also check Gene-Level Top 15 from Table S7.3!
wb7_s3 = pd.read_excel('Table_S7_Therapeutic_Modality_Audit.xlsx', sheet_name='Weight_Sensitivity_Analysis', header=3)
print("\n--- TABLE S7.3 TOP-15 GENE WEIGHT SENSITIVITY (50/50, 60/40, 70/30) ---")
# Compute directly in python since openpyxl doesn't evaluate formulas
s_idx = wb7_s3['Normalized Spread Index'].astype(float)
t_idx = wb7_s3['Mechanistic Tractability Index'].astype(float)
s50 = 0.5 * s_idx + 0.5 * t_idx
s60 = 0.6 * s_idx + 0.4 * t_idx
s70 = 0.7 * s_idx + 0.3 * t_idx
s40 = 0.4 * s_idx + 0.6 * t_idx
s80 = 0.8 * s_idx + 0.2 * t_idx

for label, vec in [('40/60', s40), ('50/50', s50), ('60/40', s60), ('70/30', s70), ('80/20', s80)]:
    rho, _ = stats.spearmanr(s60, vec)
    tau, _ = stats.kendalltau(s60, vec)
    r60 = s60.rank(ascending=False)
    rv = vec.rank(ascending=False)
    max_shift = (r60 - rv).abs().max()
    med_shift = (r60 - rv).abs().median()
    top5_ov = len(set(wb7_s3.loc[s60.nlargest(5).index, 'Gene']) & set(wb7_s3.loc[vec.nlargest(5).index, 'Gene']))
    print(f"Weight {label} vs 60/40: Spearman rho={rho:.4f}, Kendall tau={tau:.4f}, Median rank shift={med_shift:.1f}, Max rank shift={max_shift:.1f}, Top-5 overlap={top5_ov}/5")

wb7_s3['Score_50_50'] = s50
wb7_s3['Score_60_40'] = s60
wb7_s3['Score_70_30'] = s70
wb7_s3['Rank_50_50'] = s50.rank(ascending=False, method='min').astype(int)
wb7_s3['Rank_60_40'] = s60.rank(ascending=False, method='min').astype(int)
wb7_s3['Rank_70_30'] = s70.rank(ascending=False, method='min').astype(int)
wb7_s3['Max_Rank_Delta'] = wb7_s3[['Rank_50_50', 'Rank_60_40', 'Rank_70_30']].max(axis=1) - wb7_s3[['Rank_50_50', 'Rank_60_40', 'Rank_70_30']].min(axis=1)
print(wb7_s3[['Gene', 'v2.0 Entries (n)', 'Score_50_50', 'Score_60_40', 'Score_70_30', 'Rank_50_50', 'Rank_60_40', 'Rank_70_30', 'Max_Rank_Delta']].sort_values('Rank_60_40').to_string(index=False))
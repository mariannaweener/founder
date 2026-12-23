# founder
Experimentally validated pathogenic or likely pathogenic genetic variants causing eye diseases enriched in specific populations or geographic regions, with associated gene, variant, protein consequence, inheritance, and population-origin information. A curated resource supporting research, variant interpretation and genetic diagnosis.

Example:
Gene	EYS
HGVS c.	c.8648_8655del
HGVS p.	p.Glu2883Argfs*
Genome build	GRCh38
Variant type	deletion
Inheritance	AR
Disease	RP
Population/region	Eastern Europe
Country/ethnic origin	...
Evidence for founder effect	...
Number of reported families	...
Number of chromosomes	...
PMID / source	...
ClinVar ID	...
gnomAD frequency	...
Founder evidence	haplotype / recurrent / historical / uncertain
Confidence	high / moderate / low
Notes	...

**Founder Variant Atlas**
A curated, open resource of founder and population-enriched genetic variants associated with inherited retinal diseases (IRDs) and other inherited ocular disorders. The Atlas brings together recurrent variants, their molecular consequences, geographic or population associations, and supporting evidence in a standardized, machine-readable format.

**1. What the Founder Variant Atlas is**

The Founder Variant Atlas is a curated catalogue of genetic variants that have been reported repeatedly in particular geographic, ethnic, historical, or population groups and may represent founder alleles or population-specific recurrent variants.

The resource is designed to connect:
- gene and HGVS variant nomenclature;
- predicted or established protein consequences;
- disease and inheritance;
- geographic/population origin;
- recurrence across unrelated families or cohorts;
- evidence supporting a founder effect;
- primary literature and other supporting sources.
The initial focus is inherited retinal disease and ophthalmic genetics, with the framework designed to accommodate additional inherited ocular disorders.

**2. Why it was created?**

Founder variants can have disproportionate importance for diagnosis, genetic counselling, epidemiology, and clinical trial recruitment. A variant that is rare globally may be relatively frequent within a particular population because it was introduced by a common ancestor and subsequently transmitted through generations.

Existing variant resources are highly valuable for variant-level interpretation, but population-specific founder information is often distributed across individual publications, cohort reports, regional studies, and clinical experience.

The Founder Variant Atlas aims to make this information easier to discover, compare, and reuse while preserving the provenance of each observation.

**3. What qualifies a variant for inclusion**
   
Variants are considered for inclusion when there is evidence of one or more of the following:
1. Recurrence in multiple apparently unrelated families from the same population or geographic region.
2. Strong enrichment in a defined population compared with the broader population.
3. Published evidence supporting a common ancestral origin or founder effect.
4. Repeated observation as a characteristic allele in a geographically or historically defined population.
5. Strong clinical or population-genetic evidence suggesting that the variant represents a population-specific recurrent allele.
The Atlas distinguishes founder variants from variants that are merely recurrent. Where the available evidence is insufficient to establish a founder effect, the variant may be retained as a candidate or population-enriched variant rather than being presented as a confirmed founder allele.

Inclusion does not imply that every carrier has the associated disease, nor does it replace clinical variant interpretation.

**4. How variants were identified**
   
Variants are identified through systematic review and curation of available genetic and ophthalmic literature, cohort studies, regional studies, case series, variant databases, and population-genetic observations.

The curation process may include:
- identification of recurrent variants within published IRD cohorts;
- review of geographically restricted or population-specific studies;
- comparison of reported variant frequencies between populations;
- examination of family and cohort recurrence;
- review of variant annotations and molecular consequences;
- tracing observations to their original publications whenever possible.
Each record should retain sufficient provenance to allow users to locate and evaluate the underlying evidence.

**5. How founder status was assessed**
   
Founder status is assessed using the strength and consistency of available evidence rather than recurrence alone.

Relevant evidence includes:
- occurrence in multiple unrelated families;
- concentration within a specific population or geographic region;
- shared ancestral or extended haplotype evidence, when available;
- genealogical or historical evidence;
- population frequency patterns;
- consistency across independent publications;
- number of families, individuals, or chromosomes carrying the allele;
- functional and clinical evidence supporting the pathogenic role of the variant.
Where haplotype or direct ancestry evidence is unavailable, a recurrent population-specific variant should not automatically be classified as a confirmed founder variant.

The Atlas therefore allows different levels of confidence, for example:
- Confirmed founder — strong evidence for common ancestry/founder origin.
- Probable founder — substantial population and recurrence evidence, but incomplete direct founder evidence.
- Candidate/population-enriched — recurrent or enriched in a population, but founder origin remains uncertain.

**6. How population/geographic origin was assigned**

Population and geographic information is recorded according to the source publication and, where possible, the specific population in which the variant was observed.

Geographic descriptions may include:
- country;
- region or historical region;
- island or isolated population;
- ethnic or ancestral population when explicitly reported by the source;
- historical population or migration context.
The Atlas does not infer ethnicity or ancestry solely from a person's modern nationality. Population labels are retained as reported in the underlying evidence and should be interpreted in their historical and scientific context.

A geographic association indicates where a variant has been observed or enriched; it does not necessarily establish that the variant originated there.

**7. Genome/reference version**

Variant coordinates and HGVS descriptions should be interpreted in the context of the reference sequence and genome assembly specified in the dataset.

The Atlas prioritizes transcript-based HGVS nomenclature and records the relevant transcript/reference accession whenever available. Genomic coordinates should be accompanied by the corresponding genome assembly (for example, GRCh38).

Future releases may update coordinates or annotations when reference assemblies, transcript versions, or authoritative nomenclature change. Such changes will be documented in the release changelog.

**8. HGVS normalization rules**

Variant descriptions follow HGVS nomenclature principles whenever the underlying evidence permits.

The Atlas aims to:
- use standardized c. descriptions for coding/transcript-level variants;
- provide p. consequences when determinable;
- retain intronic, splice-region, regulatory, structural, and other variant descriptions according to their appropriate HGVS level;
- specify the transcript/reference sequence used;
- avoid silently replacing historically reported descriptions when doing so would obscure the original publication.
Historical or legacy descriptions may therefore be retained in notes or source fields while a normalized representation is provided for computational use.

Protein consequences are reported as documented or derived from the normalized transcript when appropriate. p.? is retained when the molecular consequence cannot be reliably determined from the available information.

**9. Evidence and citation policy**
Priority is given to:
1. Original peer-reviewed reports describing the variant and population.
2. Independent replication in unrelated families or cohorts.
3. Population-genetic or haplotype studies supporting founder status.
4. Established clinical variant databases and reference resources as secondary evidence.
5. Additional reliable sources that provide useful population or molecular context.
Citations should identify the relevant publication, preferably using a PMID, DOI, or other persistent identifier.

The Atlas is a curated research resource and should not be interpreted as an independent assertion that every included variant is pathogenic or that every geographic association proves a founder effect.

**10. Limitations**

The Founder Variant Atlas has several important limitations:
- Published populations are unevenly represented across countries and regions.
- Absence of a variant from the Atlas does not mean that it is absent from a population.
- A reported geographic association may reflect ascertainment, founder effects, migration, referral patterns, or historical sampling rather than the true origin of a variant.
- Founder status can be difficult to establish without haplotype, genealogical, or population-genetic data.
- Different studies may use different diagnostic criteria, sequencing technologies, reference transcripts, and population definitions.
- Variant nomenclature and genome references can change over time.
- Published evidence may contain incomplete demographic information or inconsistent terminology.
- The Atlas is not a substitute for clinical variant interpretation, genetic counselling, or contemporary diagnostic databases.
The resource should therefore be considered a continuously evolving scientific atlas rather than a definitive catalogue of all founder variants.

**11. How researchers can contribute**

Researchers are encouraged to contribute corrections, additional variants, supporting publications, population observations, and improved founder evidence.

Useful contributions include:
- newly identified founder or population-enriched variants;
- independent observations in unrelated families;
- additional affected families or chromosomes;
- haplotype or ancestry evidence;
- corrected or updated HGVS descriptions;
- new population-frequency data;
- additional geographic or historical context;
- corrections to existing records;
- links to primary publications or persistent identifiers.
Please open a GitHub Issue or submit a Pull Request with the proposed change and supporting evidence.

For new variants, please provide, whenever available:
- gene;
- transcript/reference sequence;
- HGVS c. and p. descriptions;
- genome assembly and coordinates;
- disease phenotype;
- inheritance;
- population/geographic origin;
- number of families/individuals/chromosomes;
- founder-status evidence;
- primary publication(s);
- PMID/DOI or other persistent identifier.

All substantive changes should be traceable through the repository history and documented in the release changelog.
Version
Founder Variant Atlas v2.0.0

This is the initial public release. Future releases will expand the catalogue, improve annotations, incorporate new evidence, and correct or refine existing records.
Disclaimer
The Founder Variant Atlas is provided for research and educational purposes. It is not a diagnostic database and should not be used as the sole basis for clinical diagnosis, treatment decisions, or genetic counselling.
Citation
If you use the Founder Variant Atlas in research, please cite this repository and the primary publications supporting individual variants. A machine-readable citation file (CITATION.cff) is provided with the repository.

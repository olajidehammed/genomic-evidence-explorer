# Genomic Evidence Explorer | CPM v0.1.0

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25172746.svg)](https://doi.org/10.5281/zenodo.25172746)

**Published curated research release:** [Zenodo, 14 December 2026](https://doi.org/10.5281/zenodo.25172746). The DOI identifies the separately curated archive, not the complete GitHub working tree.

An offline, frozen-data research and educational explorer and reproducible cross-database concordance audit. Not for diagnosis, medical decisions or individual risk prediction. The snapshot includes 1,000 benchmark rsIDs and three separate pilot rsIDs. There are no runtime API calls; source links need internet.

## Open
Open `index.html` in Chrome or another modern browser. Search rs334, rs1801133, rs6025 or rs10033581. For rs334, switch alternative alleles to see distinct evidence. The project owner confirmed the preview works on their Chromebook.

## Verified results
- 1,000 benchmark rsIDs; 1,102 eligible ClinVar associations; 1,348 unique Ensembl allele keys.
- 1,027 exact matches (93.19% reference recovery); 75 unrecovered reference associations.
- 527/1,554 deliberately permissive rsID-only candidate pairs differ in the alternative allele (33.91%).
- BCFtools 1.19 exact intersection agrees with Python on all 1,027 keys; neither has exclusive matches.
- Population comparisons (10,784): 485 explicit frequencies, 1,655 inferred observed zeros in complete panels, 8,640 population records not returned, four inconsistent panels.
- Pilot XML condition-specific records are separate from benchmark aggregate VCF classifications.

## Reproduce offline
Python 3.10+:
```
python build_snapshot.py
python cpm_compare_bcftools.py cpm_milestone06.zip --out comparison --prepare-only
python verify_archived_comparison.py
```
For an external comparator rerun, install BCFtools and omit `--prepare-only`. The original BCFtools output is preserved in `CPM_Final_Comparison.zip`. The source benchmark and pilot archives are supplied; the complete original ClinVar VCF is not included. The original live benchmark script requires requests, internet access and the dated ClinVar VCF. Optional browser test: install Playwright and Chromium, adjust executable path in `test_browser.py`, then run that script. Archived browser results record 13/13 passed. The browser test uses content loading, rather than local file navigation.

## Scientific scope
Only eligible autosomal biallelic SNV reference rows from the dated VCF and forward-strand GRCh38 chromosome mappings are benchmarked. This is an audit of archived data and exact key matching, not independent clinical accuracy, a new matching algorithm or superiority over established tools. The deliberately permissive baseline is not a proxy for production bioinformatics tools. Unrecovered associations do not establish which source is correct. Population missingness is not proof of ancestral inequity; zero observed copies are not proof of population-wide absence. The fourth pilot allele's frequency was not evaluated. Condition-specific XML was not benchmarked at scale. No patient data or individualized recommendations are used. No generalized live lookup is supplied by the interface.

## Data sources and attribution
- NCBI ClinVar, GRCh38 VCF dated 2026-12-08; provenance and file checksums in benchmark archive. https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/
- Ensembl REST API, release 116 as reported in the benchmark archive. https://rest.ensembl.org/ ; https://www.ensembl.org/
- 1000 Genomes Project phase 3 population data via Ensembl. https://www.internationalgenome.org/
- BCFtools 1.19. https://samtools.github.io/bcftools/
- Source terms: https://www.ebi.ac.uk/about/terms-of-use/ and https://www.ncbi.nlm.nih.gov/home/about/policies/
- Source data retain their original terms and potential third-party rights; no project software license would relicense them.

## Release status
The source files and benchmark archives are publicly available in this repository. The curated software archive was published on Zenodo on 14 December 2026 (DOI: [10.5281/zenodo.25172746](https://doi.org/10.5281/zenodo.25172746)). A formal GitHub release is separate and has not been created. Maintained by Olajide Hammed Abolade, with AI-assisted software development and live data retrieval, benchmark execution and device testing by the project owner. Original project software is licensed under the [MIT License](LICENSE). Third-party genomic data and embedded source material retain their applicable terms; see [DATA_LICENSES.md](DATA_LICENSES.md). The Zenodo archive excludes unused third-party population records; the raw GitHub archives retain additional source data subject to their own terms. Do not automatically archive the full working tree. The conference submission draft is maintained separately and is not part of this repository.

## Cite this software

Olajide, H. A. (2026). *Genomic Evidence Explorer: Curated Research Release* (Version 0.1.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25172746

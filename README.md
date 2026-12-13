# Genomic Evidence Explorer | CPM v0.1.0

A reproducible computational genomics framework and frozen-data offline evidence explorer for allele-specific ClinVar–Ensembl concordance auditing and population frequency analysis.

**Status:** Research release candidate. This repository is being initialized; the application, scripts and benchmark archives are not all uploaded yet. No formal release or DOI has been issued. Not for diagnosis, medical decisions or individual risk prediction.

## Project overview

The snapshot includes 1,000 benchmark rsIDs and three separate pilot rsIDs. The offline interface has no runtime API calls; external source links require internet. The project owner confirmed that the preview works on their Chromebook.

## Verified benchmark results

| Metric | Result |
| --- | ---: |
| Benchmark rsIDs | 1,000 |
| Eligible ClinVar reference associations | 1,102 |
| Unique Ensembl genomic allele keys | 1,348 |
| Exact matches | 1,027 (93.19%) |
| Unrecovered reference associations | 75 |
| Nonconcordant rsID-only candidate pairs | 527 / 1,554 (33.91%) |
| Exact intersection agreement with BCFtools 1.19 | 1,027 / 1,027 |
| Population comparisons | 10,784 |

Population comparisons comprised 485 explicit frequencies, 1,655 inferred observed zeros in complete panels, 8,640 population records not returned, and four inconsistent panels.

## Scientific scope and limitations

The benchmark covers eligible autosomal biallelic SNV reference rows and forward-strand GRCh38 mappings. This is an archived cross-database concordance audit, not an independent clinical validation, novel matching algorithm, or demonstration of superiority over established tools. The deliberately permissive rsID-only baseline is not a proxy for production tools. Unrecovered associations do not establish which source is correct. Population missingness is not proof of ancestry-related inequity. Observed zero allele counts are not proof of population-wide absence. Condition-specific XML was evaluated only in the pilot. No patient data or individual recommendations are used.

## Data sources

- [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/) — GRCh38 VCF dated 2026-12-08.
- [Ensembl REST API](https://rest.ensembl.org/) — release 116 as reported in the benchmark archive.
- [1000 Genomes Project](https://www.internationalgenome.org/) — phase 3 population data via Ensembl.
- [BCFtools](https://samtools.github.io/bcftools/) — version 1.19.

Source data retain their original terms and potential third-party rights. See [EMBL-EBI terms](https://www.ebi.ac.uk/about/terms-of-use/) and [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/).

## Development and attribution

Maintained by Olajide Hammed Abolade. Developed with AI coding assistance, with live data retrieval, benchmark execution and device testing by the project owner. Software licensing and third-party data redistribution review remain pending; no license is implied by public visibility.


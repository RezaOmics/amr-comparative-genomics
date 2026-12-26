# Comparative Bacterial Genomics and Antimicrobial Resistance

**MSc research portfolio | Reza Faraji | University of Padua**

This repository documents computational work associated with my MSc thesis, *Integrated Bioinformatics Workflows for Bacterial Whole-Genome Sequencing Analysis and Antimicrobial Resistance Characterization*. It highlights source-table quality control and the reproducible grouping of genomic-context records.

## Research question

How can heterogeneous annotations be checked for source errors and grouped consistently while retaining a record of analytical uncertainty?

## What to inspect

- [`scripts/audit_master_table_source_errors.py`](scripts/audit_master_table_source_errors.py) checks identifiers, numeric fields, coordinate consistency, and spelling variation in gene labels. Findings are written to a TSV file and a summary with an input-file SHA-256 digest.
- [`scripts/01_build_pattern_membership.py`](scripts/01_build_pattern_membership.py) groups rows by six context fields, selects representatives using an explicit ordering, and compares group counts with a separate summary.
- [`example_data/`](example_data/) contains **synthetic demonstration records**. All identifiers and gene labels in these fixtures were invented for this portfolio and are not clinical observations.
- [`tests/test_examples.py`](tests/test_examples.py) exercises both scripts and checks their output on the synthetic fixtures.
- [`docs/contributions_and_limitations.md`](docs/contributions_and_limitations.md) describes provenance, changes made for this portfolio, and limitations.

## Run the examples

Python 3 with the standard library is sufficient. From the repository root, run:

```bash
python scripts/audit_master_table_source_errors.py --input example_data/synthetic_annotations.tsv --output-dir demo_output/audit
python scripts/01_build_pattern_membership.py --input example_data/synthetic_candidates.tsv --summary example_data/synthetic_pattern_summary.tsv --output-dir demo_output/patterns
python -m unittest discover -s tests -v
```

Run the same `python` commands in Windows PowerShell or Command Prompt. Generated files appear in `demo_output/`. The QC fixture has three rows and produces six findings. The pattern fixture has three rows in two groups and produces zero count mismatches.

## Inputs and outputs

| Script | Required input | Output |
| --- | --- | --- |
| Source QC | Tab-separated table with isolate, contig, and gene identifier columns | `MASTER_TABLE_SOURCE_QC_ISSUES.tsv`, `MASTER_TABLE_SOURCE_QC_SUMMARY.txt` |
| Pattern membership | Ranked candidate TSV and separately produced pattern summary TSV | `pattern_membership.tsv`, `pattern_membership_validation.tsv` |

The examples demonstrate the software behavior on synthetic data. They do not establish the biological validity of an annotation, a resistance prediction, or the findings of the thesis.

## Data availability

Clinical data, institutional datasets, patient-related information, and confidential research outputs are excluded. The complete institutional pipeline and its original inputs are not included here.

## Acknowledgements

The original Bash workflow was provided by my academic supervisors. I adapted it into a dynamic version during my MSc research. I defined analytical requirements for complementary Python scripts and contributed to their implementation with guidance from supervisors and laboratory colleagues and with AI-assisted programming tools. See the contribution notes for the scope of the scripts shown here.

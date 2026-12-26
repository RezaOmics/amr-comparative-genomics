# Provenance, contributions, and limitations

The two Python scripts in this repository were selected from scripts developed during Reza Faraji's MSc research. Reza defined the analytical questions and requirements and contributed to implementation with support from laboratory colleagues, supervisors, and AI-assisted programming tools. The public copies retain the research logic of the supplied scripts. For this portfolio, the path configuration was adapted to accept explicit command-line arguments, synthetic fixtures were created, and automated example tests and documentation were added with AI assistance.

The university supervisors provided the original Bash workflow. Reza modified that workflow into a dynamic version. The Bash workflow itself is not part of this demonstration because it depends on additional institutional scripts, containers, databases, and project inputs. Its absence must not be interpreted as a complete runnable WGS pipeline here.

The QC script reports potential problems for review. Case-folded gene labels are used to flag spelling variants. A flag is not proof that two biological entities are identical. The pattern script groups rows by six context fields. The resulting group labels depend on the input records and ordering and must not be interpreted as a taxonomic classification or a biological resistance profile. Its validation compares generated group sizes against a separately supplied summary and assumes compatible identifiers and definitions in that summary.

The synthetic examples exercise selected behaviors and are not substitutes for validation on authorized research datasets. Real project results and source data are intentionally absent.

# ecotypes 0.1.0

First version, from the ecotype pilot of the MAG catalogue (Marine Honour + PRJNA1340876,
19 species, 134 genomes; scripts ecotipos_v3).

- `make_members.py` builds the members table from mag-pipeline results (one or several
  studies; several studies need clusters of the study representatives, e.g. galah).
- `ecotypes_run.sh`: ANI (skani), genes (Prodigal), pangenome (MMseqs2), hydrocarbon
  markers (CANT-HYD, HADEG), tables and single-copy core-gene tree (MAFFT, IQ-TREE).
  Reads genome and depth paths from the members table, for any number of studies.
- Reports `R/explore.R` (accessory-gene patterns, depth vs GC) and `R/markers.R`
  (hydrocarbon markers per genome versus the tree), bilingual (EN/ES).
- Output tables and columns in English.

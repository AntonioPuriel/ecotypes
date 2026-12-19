# ecotypes (development)

- Reports: collapsible summary table, variable-marker tables and depth-vs-GC figure (the
  tree always shows); open/close all; the marker filter shows "n of m".
- `CONDITIONS=<file.tsv>`: trees coloured by the condition of every sample (e.g. oxic /
  anoxic), with a dot on every leaf and a strip next to the matrix.
- Light and dark versions with a light-bulb button (the first time, the one of the system); the figures stay
  on a light panel. Justified text; wide tables scroll inside their box.
- Fixed: block titles of the marker matrix cut off in species with few markers.
- Fixed: NA in the per-category variable-marker counts.
- Markers report: every marker has a role (`R/marker_roles.tsv`, or
  `MARKER_ROLES=<file.tsv>`): activation (bold; every CANT-HYD model and the initial
  oxygenases of HADEG), pathway, or generic/central (esterases, broad-family P450 and BVMO,
  oxidative stress, central aromatic pathways). Generic markers get a folded matrix of their
  own, are hidden in the tables until ticked in the filter, and do not count for the
  ecotype signal or the summary.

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

# Method

## Species and members

A species is a cluster of genomes at 95 % ANI. With mag-pipeline, every study is
dereplicated with galah (`--dereplicate`); with several studies, the study
representatives are clustered again, and a species holds every member of every
study cluster whose representative falls in the global cluster. Genomes that come
from the same reads as another study (for example the same samples sequenced
twice) should be left out with `--exclude`, or they will look like a separate
population.

## Per species

1. **ANI**: `skani triangle -E` between all genomes. A minimum ANI close to 95 %
   means the species boundary is near: a difference between clades may then be
   between two species rather than two ecotypes.
2. **Genes**: Prodigal in single mode on every genome. Gene names are
   `<genome>|<contig>_<n>`.
3. **Pangenome**: `mmseqs easy-cluster --min-seq-id 0.8 -c 0.8 --cov-mode 0`
   over the proteins of the species.
4. **Hydrocarbon markers**: CANT-HYD HMMs with `hmmsearch --cut_tc`; HADEG
   proteins with `diamond blastp --sensitive --id 50 --query-cover 70
   --subject-cover 70 --max-target-seqs 1`. The same rules as mag-pipeline.
5. **Tables**:
   - core cluster: in every genome; single-copy core: exactly one gene in every genome;
   - reliable accessory cluster: missing from at least one genome ≥ 90 % complete
     (an absence from a less complete bin is not evidence);
   - markers per genome, with the complete genomes that lack each one.
6. **Tree**: the single-copy core genes (nucleotides) aligned one by one with MAFFT
   (`--auto`), concatenated (missing genomes as gaps) and analysed with IQ-TREE
   (GTR+G, 1000 ultrafast bootstraps with 4 genomes or more).

## Contig checks

With a depth table, every contig gets its GC and its mean depth (`totalAvgDepth`
of the MetaBAT2 table of its assembly). In `R/markers.R` a contig with a marker is
flagged when its depth is more than 1.5 times the genome median and above its 95th
percentile (multicopy plasmid or foreign contig), or its GC is more than 0.05 from
the genome median and outside its 5th–95th percentiles (foreign contig). A depth
below 0.5 times the median and below the 5th percentile is shown apart: the gene
may be carried by only part of the population.

## Markers versus the tree

The tree is rooted on the genome farthest from the rest (the root is arbitrary;
the groups do not depend on it). Each internal node splits the genomes in two. A
variable marker (missing from some complete genome) is classified as:

| kind | meaning |
|---|---|
| clade | present in exactly one side of a split with bootstrap ≥ 95 (gain), or missing from exactly one side (loss), among complete genomes |
| weak_clade | the same with bootstrap < 95 |
| one | present in one genome only (often bin contamination or a plasmid) |
| missing1 | missing from one complete genome only |
| scattered | does not follow any split (isolated gains or losses, horizontal transfer) |
| only_incomplete | present only in genomes < 90 % complete (inconclusive) |

A candidate ecotype is a clade with markers of its own (or missing), with no
flagged contig, ideally several markers of the same pathway.

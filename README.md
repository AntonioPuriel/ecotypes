# ecotypes

Within-species comparison of metagenome-assembled genomes (MAGs) recovered from
several assemblies or studies. For every species (95 % ANI cluster) with enough
genomes, it builds the pangenome, a single-copy core-gene tree and the
hydrocarbon-degradation markers of every genome, and checks the depth and GC of
the contigs that carry them. The question is whether a group of genomes (a
candidate ecotype) has genes of its own, for example to degrade aromatics.

It reads the results of [mag-pipeline](https://github.com/AntonioPuriel/mag-pipeline),
but any set of genomes works through the members table.

## What it does

```
members.tsv ──► genomes ─┬─► skani triangle ─────────────────────────► ani/
 (species,               ├─► Prodigal ─► MMseqs2 (80 % id, 80 % cov) ─► pangenome/
  genome, study,         │       └─► CANT-HYD (hmmsearch --cut_tc)
  completeness,          │           HADEG (DIAMOND, 50 % id, 70 % cov) ─► hydrocarbons/
  fasta, depth)          └─► GC and depth of every contig
                                         │
                         ecotypes_tables.py ─► tables/ ─► single-copy core genes
                                                             └─► MAFFT + IQ-TREE ─► trees/
                         R/explore.R, R/markers.R ─► HTML reports
```

An absence only counts in genomes ≥ 90 % complete: in a less complete bin a gene
may be missing just because the bin is incomplete. See [docs/method.md](docs/method.md).

## Installation

```bash
git clone https://github.com/AntonioPuriel/ecotypes.git
cd ecotypes
conda env create -f envs/ecotypes.yml        # or mamba / micromamba
cp config.example.sh config.sh               # then edit the database paths
```

Databases: [CANT-HYD](https://github.com/dgittins/CANT-HYD-HydrocarbonBiodegradation)
(`CANT-HYD.hmm`) and a clone of [HADEG](https://github.com/jarojasva/HADEG), the same
as mag-pipeline `--canthyd_db` and `--hadeg_db`.

The reports need R with ape, ggtree, ggplot2, ggiraph, dplyr, readr, tidyr,
htmltools and stringr.

## Usage

### 1. Members table

`members.tsv` has one row per genome, `species` as the first column:

| column | |
|---|---|
| `species` | species label (letters, digits, `.`, `_`, `-`) |
| `genome` | unique genome name, the same characters; prefixing it with the study helps |
| `study` | study or sample set, used for colours and counts |
| `completeness` | CheckM2 completeness (%) |
| `fasta` | genome FASTA (may be gzipped) |
| `depth` | optional: MetaBAT2 depth table (`jgi_summarize_bam_contig_depths`) of the assembly the genome comes from |

Species need at least 3 genomes. From mag-pipeline results:

```bash
# one study: species = clusters of its dereplication (--dereplicate)
bin/make_members.py --study MH=/path/to/results -o members.tsv

# several studies: dereplicate each one, then cluster the representatives of all of
# them (e.g. galah at 95 % ANI, names prefixed with the study: MH_T0.concoct.1)
bin/make_members.py --study MH=/path/to/results_mh --study BB=/path/to/results_bb \
    --global-clusters clusters_global.tsv --exclude 'BB_T0.*' -o members.tsv
```

It keeps species with at least 3 genomes, 2 of them ≥ 90 % complete, from at least
2 studies (`--min-genomes`, `--min-complete`, `--min-studies`), and also writes
`species.tsv`. Bins are looked for in `04_binning/dastool/` (`--fasta` changes it).
If a study was archived, extract its `05_quality/` tables first; the paths to bins
and depth tables are written anyway, with a warning, so you can extract just those.

### 2. Run

```bash
. ./config.sh
bin/ecotypes_run.sh members.tsv out/
# on a Slurm cluster (example for Pyrene, UPPA):
sbatch slurm/pyrene.sbatch members.tsv out/
```

19 species and 134 genomes took about 50 min with 16 cores and 30 GB.

### 3. Reports

```bash
Rscript R/explore.R out/                       # ecotypes_explore.html
Rscript R/markers.R out/ markers.html          # all species
Rscript R/markers.R out/ markers.html Alcanivorax_borkumensis Marinobacter_nauticus
CONDITIONS=conditions.tsv Rscript R/markers.R out/ markers.html   # trees coloured by condition
STUDIES=studies.tsv Rscript R/explore.R out/                        # with a "Studies and samples" section
```

`CONDITIONS` (optional) is a TSV with a column `condition` and a column `sample` (the
genome name before its first `.`, e.g. `BB_T1-D`) or `genome`; lines starting with `#`
are comments. Both reports then colour every leaf of the tree, and a strip next to the
matrix, by condition (e.g. oxic / anoxic), to see whether a condition follows a clade.
The colours go from light to dark in the order the conditions first appear in the
file, or come from an optional column `colour`; genomes without a condition are grey.

`STUDIES` (optional) is a TSV that tells readers who do not know the studies what each one
is. One row per study, with columns `study` (the genome prefix, e.g. `MH`), `name`,
`source` (BioProject, article) and, in Spanish and English, `what_es`/`what_en` (what the
study is) and `samples_es`/`samples_en` (its samples and how they were assembled). Rows
with `study` = `note` are general notes, with their text in `what_es`/`what_en`. Both
reports then open with a collapsible "Studies and samples" section: one row per study
with genomes in the report, how many, and, with `CONDITIONS`, the condition of each of its
samples.

`out/ecotypes_results.tar.gz` holds everything the reports read, to copy to another
computer. Each report is a single self-contained HTML file (scripts and styles
inside, ~2–10 MB for 19 species), ready to send and open in any browser. The pages
switch between English and Spanish.

## Output

```
out/
├── run_info.tsv          # date, members table, tool versions, databases
├── members.tsv           # copy of the input
├── ani/<sp>.skani.tsv    # skani triangle -E
├── pangenome/<sp>_cluster.tsv, <sp>_rep_seq.fasta
├── hydrocarbons/         # canthyd.tbl, hadeg.tsv, hadeg_pathways.csv
├── tables/
│   ├── genomes.tsv               # members without paths, plus complete_90
│   ├── summary.tsv               # one row per species
│   ├── contig_gc_depth.tsv.gz    # genome, contig, length, gc, depth
│   ├── <sp>_pangenome.tsv        # clusters x genomes (number of genes)
│   ├── <sp>_accessory.tsv        # reliable accessory clusters and their markers
│   ├── <sp>_hydrocarbons.tsv     # markers x genomes, reliable_absence_in
│   └── <sp>_core_single_copy.txt
├── trees/<sp>/core.aln, core.treefile, core.iqtree
└── ecotypes_results.tar.gz
```

`summary.tsv`: `species`, `genomes`, `studies` (`MH:5;BB:3`), `complete_90`,
`clusters`, `core`, `core_single_copy`, `reliable_accessory` (missing from at least
one genome ≥ 90 % complete), `singletons`, `accessory_with_marker`, `markers`,
`ani_min`, `ani_median`.

## Tests

```bash
python3 test/test_scripts.py     # needs pandas only
```

## Citation

See [CITATION.cff](CITATION.cff). Please also cite the tools: skani, Prodigal,
MMseqs2, HMMER, DIAMOND, MAFFT, IQ-TREE, CANT-HYD and HADEG.

## License

MIT

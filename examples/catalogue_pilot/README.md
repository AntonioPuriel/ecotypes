# Catalogue pilot: Marine Honour + PRJNA1340876

The first use of ecotypes: species of the MAG catalogue with genomes from two
studies of crude-oil degradation, run on the Pyrene cluster (UPPA) on 06/12/2026.
It reproduces the pilot scripts `ecotipos_v3` exactly (same 19 species and 134
genomes; same pangenome, marker and summary tables).

| | study | BioProject | assemblies |
|---|---|---|---|
| MH | Marine Honour | PRJNA1263040 | co-assembly per time point, T0–T7 |
| BB | PRJNA1340876 | PRJNA1340876 | co-assembly per time point and condition, T0–T4, D and W |

## Inputs

- Each study run with mag-pipeline (`--refine --dereplicate`), so every study has
  `05_quality/mag_quality.tsv`, `05_quality/dereplication/dereplication_clusters.tsv`,
  DAS_Tool bins and MetaBAT2 depth tables. PRJNA1340876 was archived: its tables,
  bins and depth tables come from `1340876_catalogo_insumos.tar.gz`.
- Global clusters: galah at 95 % ANI over the representatives of both studies, names
  prefixed with the study (`catalogo_global/arbol_global/galah/clusters_global.tsv`).
- `--exclude 'BB_T0.*'`: the T0 co-assembly of PRJNA1340876 comes from the same reads
  as Marine Honour T2, so its genomes would be duplicates, not another population.

## Commands

```bash
D=/work/aphernand001/catalogo_global/ecotypes_dev
TAR=/work/aphernand001/catalogo_global/PRJNA1340876/1340876_catalogo_insumos.tar.gz

# tables of the archived study
mkdir -p $D/bb && tar xzf $TAR -C $D/bb \
    results/05_quality/dereplication/dereplication_clusters.tsv results/05_quality/mag_quality.tsv

bin/make_members.py \
    --study MH=/work/aphernand001/catalogo_global/PRJNA1263040/results_marine_honour \
    --study BB=$D/bb/results \
    --global-clusters /work/aphernand001/catalogo_global/arbol_global/galah/clusters_global.tsv \
    --exclude 'BB_T0.*' -o $D/members.tsv

# bins and depth tables of the BB members only
grep -o "$D/bb/results/[^[:space:]]*" $D/members.tsv | sed "s#^$D/bb/##" | sort -u > bb_list.txt
tar xzf $TAR -C $D/bb -T bb_list.txt

sbatch slurm/pyrene.sbatch $D/members.tsv $D/out      # the validation (job 794677) ran these same steps
```

`config.sh` on Pyrene:

```bash
export PATH=$HOME/envs/ecotipos/bin:$HOME/envs/galah_deps/bin:$HOME/envs/hydrocarbon/bin:$PATH
export CANTHYD_HMM=/work/aphernand001/dbs/canthyd/CANT-HYD.hmm
export HADEG_DIR=/work/aphernand001/dbs/HADEG
```

## Results

`species.tsv` (from `make_members.py`) and `summary.tsv` (from the run) are in this
folder. The HTML reports are not kept in the repository (tens of MB): rebuild them
from `ecotypes_results.tar.gz` with `R/explore.R` and `R/markers.R`.

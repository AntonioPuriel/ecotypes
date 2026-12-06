#!/bin/bash
# ecotypes: within-species comparison of MAGs from several assemblies or studies.
#
# For every species of the members table:
#   1. copies the genomes and, if there is a depth table, writes GC and depth of every contig;
#   2. fine ANI between its genomes (skani triangle);
#   3. genes (Prodigal, single mode) and pangenome (MMseqs2, 80 % identity, 80 % coverage of both);
#   4. hydrocarbon markers (CANT-HYD with --cut_tc, HADEG with DIAMOND; same thresholds as mag-pipeline);
#   5. tables (ecotypes_tables.py): pangenome, accessory genes, markers per genome, summary;
#   6. tree of single-copy core genes (nucleotides; MAFFT + IQ-TREE GTR+G, 1000 ultrafast bootstraps).
#
# Usage: ecotypes_run.sh members.tsv OUTDIR
# Settings come from the environment (see config.example.sh): CPUS, CANTHYD_HMM, HADEG_DIR,
# HADEG_ID, HADEG_COV, KEEP (1 = keep genomes, proteins and genes), SEED (IQ-TREE seed, default 1).
# Tools in the PATH: skani, prodigal, mmseqs, hmmsearch, diamond, mafft, iqtree3 (or iqtree2/iqtree), python3 with pandas.
set -euo pipefail

usage() { sed -n '2,15p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
[ $# -eq 2 ] || usage
MEMBERS=$(readlink -f "$1")
OUT=$2
HERE=$(dirname "$(readlink -f "$0")")
CPUS=${CPUS:-${SLURM_CPUS_PER_TASK:-4}}
CANTHYD_HMM=${CANTHYD_HMM:?set CANTHYD_HMM to CANT-HYD.hmm}
HADEG_DIR=${HADEG_DIR:?set HADEG_DIR to the HADEG repository}
HADEG_ID=${HADEG_ID:-50}
HADEG_COV=${HADEG_COV:-70}
KEEP=${KEEP:-0}
SEED=${SEED:-1}   # IQ-TREE random seed: the same seed gives the same tree
HADEG_FAA=$(ls "$HADEG_DIR"/HADEG_protein_database_*.faa | tail -n 1)
HADEG_PATHWAYS=$HADEG_DIR/Tables/7_All_pathways.csv

for b in skani prodigal mmseqs hmmsearch diamond mafft python3; do
  command -v "$b" >/dev/null || { echo "Missing $b in the PATH" >&2; exit 1; }
done
IQTREE=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree || true)
[ -n "$IQTREE" ] || { echo "Missing IQ-TREE in the PATH" >&2; exit 1; }
[ -s "$CANTHYD_HMM" ] && [ -s "$HADEG_FAA" ] && [ -s "$HADEG_PATHWAYS" ] \
  || { echo "Missing CANT-HYD or HADEG files" >&2; exit 1; }

python3 "$HERE/ecotypes_tables.py" --check "$MEMBERS"
mkdir -p "$OUT"
cd "$OUT"
echo "Start: $(date). $(tail -n +2 "$MEMBERS" | cut -f1 | sort -u | wc -l) species, $(tail -n +2 "$MEMBERS" | wc -l) genomes; $CPUS cpus"
{
  echo "date	$(date '+%Y-%m-%d %H:%M')"
  echo "members	$MEMBERS"
  echo "ecotypes	$(cd "$HERE/.." && git describe --tags --always --dirty 2>/dev/null || echo unknown)"
  echo "skani	$(skani --version | awk '{print $2}')"
  echo "prodigal	$(prodigal -v 2>&1 | grep -oE 'V[0-9.]+' | head -n1)"
  echo "mmseqs	$(mmseqs version)"
  echo "hmmer	$(hmmsearch -h | grep -m1 -oE 'HMMER [0-9.]+')"
  echo "diamond	$(diamond version | awk '{print $3}')"
  echo "mafft	$(mafft --version 2>&1 | awk '{print $1}')"
  echo "iqtree	$("$IQTREE" --version | grep -m1 -oE 'version [0-9.]+' | awk '{print $2}')"
  echo "iqtree_seed	$SEED"
  echo "canthyd	$CANTHYD_HMM"
  echo "hadeg	$HADEG_FAA (identity $HADEG_ID, coverage $HADEG_COV)"
} > run_info.tsv
rm -rf genomes proteins genes ani pangenome hydrocarbons trees tables
mkdir -p genomes proteins genes ani pangenome hydrocarbons trees tables
cp "$MEMBERS" members.tsv
SPECIES=$(tail -n +2 members.tsv | cut -f1 | awk '!s[$0]++')   # species is always the first column

# 1. Genomes and GC/depth of every contig (depth = totalAvgDepth of the assembly's depth table)
col() { head -n1 members.tsv | tr '\t' '\n' | grep -nx "$1" | cut -d: -f1 || true; }
CG=$(col genome); CF=$(col fasta); CD=$(col depth)
tail -n +2 members.tsv | awk -F'\t' -v g="$CG" -v f="$CF" -v d="$CD" 'BEGIN{OFS="\t"} {print $g, $f, (d ? $d : "")}' > genome_paths.tsv
while IFS=$'\t' read -r g f d; do
  case "$f" in *.gz) gzip -dc "$f" ;; *) cat "$f" ;; esac > "genomes/$g.fa"
done < genome_paths.tsv
{
  printf "genome\tcontig\tlength\tgc\tdepth\n"
  while IFS=$'\t' read -r g f d; do
    [ -n "$d" ] && [ -s "$d" ] || continue
    awk -v g="$g" 'BEGIN{OFS="\t"} NR==FNR{ if(/^>/){n=substr($1,2); next} L[n]+=length($0); s=$0; GC[n]+=gsub(/[GCgc]/,"",s); next}
        ($1 in L){print g, $1, L[$1], GC[$1]/L[$1], $3}' "genomes/$g.fa" "$d"
  done < genome_paths.tsv
} | gzip > tables/contig_gc_depth.tsv.gz
echo "Genomes: $(ls genomes | wc -l); contigs with GC and depth: $(zcat tables/contig_gc_depth.tsv.gz | tail -n +2 | wc -l)"

# 2. ANI within each species
for sp in $SPECIES; do
  tail -n +2 members.tsv | awk -F'\t' -v s="$sp" -v g="$CG" '$1==s{print "genomes/"$g".fa"}' > "ani/$sp.list"
  skani triangle -t "$CPUS" -l "ani/$sp.list" -E > "ani/$sp.skani.tsv"
done

# 3. Genes: protein and nucleotide sequences named <genome>|<contig>_<n>
ls genomes/*.fa | xargs -P "$CPUS" -I{} bash -c '
  n=$(basename {} .fa)
  prodigal -i {} -p single -q -a "proteins/$n.tmp.faa" -d "genes/$n.tmp.fna" -o /dev/null
  sed "s/^>\([^ ]*\).*/>$n|\1/; /^>/! s/\*//g" "proteins/$n.tmp.faa" > "proteins/$n.faa"
  sed "s/^>\([^ ]*\).*/>$n|\1/" "genes/$n.tmp.fna" > "genes/$n.fna"
  rm -f "proteins/$n.tmp.faa" "genes/$n.tmp.fna"'
echo "Proteomes: $(ls proteins/*.faa | wc -l)"

# 4. Pangenome of each species
for sp in $SPECIES; do
  sed 's#^genomes/\(.*\)\.fa$#proteins/\1.faa#' "ani/$sp.list" | xargs cat > "pangenome/$sp.faa"
  mmseqs easy-cluster "pangenome/$sp.faa" "pangenome/$sp" "pangenome/tmp_$sp" \
    --min-seq-id 0.8 -c 0.8 --cov-mode 0 --threads "$CPUS" -v 1
  rm -rf "pangenome/tmp_$sp" "pangenome/${sp}_all_seqs.fasta" "pangenome/$sp.faa"
done

# 5. Hydrocarbon markers
cat proteins/*.faa > hydrocarbons/all.faa
hmmsearch --cut_tc --cpu "$CPUS" --tblout hydrocarbons/canthyd.tbl -o /dev/null "$CANTHYD_HMM" hydrocarbons/all.faa
diamond makedb --in "$HADEG_FAA" -d hydrocarbons/hadeg --quiet
diamond blastp -q hydrocarbons/all.faa -d hydrocarbons/hadeg -p "$CPUS" --quiet --sensitive \
  --id "$HADEG_ID" --query-cover "$HADEG_COV" --subject-cover "$HADEG_COV" --max-target-seqs 1 \
  -f 6 qseqid sseqid pident length qcovhsp evalue bitscore -o hydrocarbons/hadeg.tsv
cp "$HADEG_PATHWAYS" hydrocarbons/hadeg_pathways.csv
rm -f hydrocarbons/all.faa hydrocarbons/hadeg.dmnd

# 6. Tables
python3 "$HERE/ecotypes_tables.py" .

# 7. Single-copy core-gene tree of each species
for sp in $SPECIES; do
  d=trees/$sp
  [ -s "tables/${sp}_core_single_copy.txt" ] || { echo "WARNING: $sp has no single-copy core genes"; continue; }
  mkdir -p "$d/genes"
  python3 "$HERE/core_alignment.py" split "$sp" "$d/genes"
  ls "$d"/genes/*.fna | xargs -P "$CPUS" -I{} sh -c 'f={}; mafft --auto --quiet --thread 1 "$f" > "${f%.fna}.aln"'
  python3 "$HERE/core_alignment.py" concat "$d/genes" "$d/core.aln"
  rm -rf "$d/genes"
  if [ "$(grep -c '^>' "$d/core.aln")" -ge 4 ]; then
    "$IQTREE" -s "$d/core.aln" -m GTR+G -B 1000 -T "$CPUS" --seed "$SEED" --prefix "$d/core" -redo -quiet
  else
    "$IQTREE" -s "$d/core.aln" -m GTR+G -T "$CPUS" --seed "$SEED" --prefix "$d/core" -redo -quiet
  fi
done

# 8. Bundle of the light results (what the R reports read)
tar czf ecotypes_results.tar.gz run_info.tsv members.tsv ani/*.skani.tsv tables \
  trees/*/core.treefile trees/*/core.iqtree hydrocarbons/canthyd.tbl hydrocarbons/hadeg.tsv hydrocarbons/hadeg_pathways.csv
rm -f genome_paths.tsv
[ "$KEEP" = 1 ] || rm -rf genomes proteins genes
echo "End: $(date). Results: $OUT/ecotypes_results.tar.gz"

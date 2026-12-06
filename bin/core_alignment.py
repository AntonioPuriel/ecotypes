#!/usr/bin/env python3
"""Single-copy core-gene alignment of one species (called by ecotypes_run.sh, from OUTDIR).

  core_alignment.py split SPECIES GENEDIR   one FASTA per single-copy core cluster (nucleotides), with
                                            sequences named by genome, from tables/<sp>_core_single_copy.txt
                                            and genes/<genome>.fna
  core_alignment.py concat GENEDIR OUT      concatenates GENEDIR/*.aln (missing genomes as gaps) into OUT
"""
import glob
import sys


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name is not None:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def split(species, outdir):
    rows = [l.split("\t") for l in open("members.tsv").read().splitlines()]
    sp, gen = rows[0].index("species"), rows[0].index("genome")
    genomes = [r[gen] for r in rows[1:] if r[sp] == species]
    nuc = {}
    for g in genomes:
        nuc.update(read_fasta(f"genes/{g}.fna"))
    n = 0
    with open(f"tables/{species}_core_single_copy.txt") as fh:
        for line in fh:
            cl, *genes = line.rstrip("\n").split("\t")
            with open(f"{outdir}/{cl.replace('|', '__')}.fna", "w") as out:
                for gene in genes:
                    out.write(f">{gene.split('|')[0]}\n{nuc[gene]}\n")
            n += 1
    print(f"{species}: {n} single-copy core genes")


def concat(gendir, out):
    files = sorted(glob.glob(f"{gendir}/*.aln"))
    aln = {f: read_fasta(f) for f in files}
    taxa = sorted({t for a in aln.values() for t in a})
    parts = {t: [] for t in taxa}
    for f in files:
        length = len(next(iter(aln[f].values())))
        for t in taxa:
            parts[t].append(aln[f].get(t, "-" * length))
    with open(out, "w") as fh:
        for t in taxa:
            fh.write(f">{t}\n{''.join(parts[t])}\n")
    print(f"{out}: {len(files)} genes, {len(''.join(parts[taxa[0]]))} bp")


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "split":
        split(sys.argv[2], sys.argv[3])
    elif len(sys.argv) == 4 and sys.argv[1] == "concat":
        concat(sys.argv[2], sys.argv[3])
    else:
        sys.exit(__doc__)

#!/usr/bin/env python3
"""Tables of ecotypes.

Usage:
  ecotypes_tables.py OUTDIR            reads OUTDIR/members.tsv, pangenome/, hydrocarbons/, ani/
  ecotypes_tables.py --check MEMBERS   only checks the members table and exits

Writes in OUTDIR/tables/, for every species <sp>:
  <sp>_pangenome.tsv         clusters x genomes, number of genes
  <sp>_accessory.tsv         reliable accessory clusters: missing from at least one genome >= 90 % complete,
                             with n_present, absent_in_complete and the hydrocarbon markers of their genes
  <sp>_hydrocarbons.tsv      markers x genomes (genes with the marker), with reliable_absence_in
  <sp>_core_single_copy.txt  one line per cluster with exactly one gene in every genome (cluster, genes)
and genomes.tsv (members without paths, plus complete_90) and summary.tsv (one row per species).
An absence only counts in genomes >= 90 % complete: in a less complete bin a gene may be missing
just because the bin is incomplete.
"""
import os
import sys
from collections import defaultdict

import pandas as pd

COMPLETE = 90.0
REQUIRED = ["species", "genome", "study", "completeness", "fasta"]


def check_members(path):
    m = pd.read_csv(path, sep="\t", dtype={"genome": str, "species": str, "study": str})
    errors = []
    miss = [c for c in REQUIRED if c not in m.columns]
    if miss:
        sys.exit(f"{path}: missing columns {', '.join(miss)} (needed: {', '.join(REQUIRED)}; optional: depth)")
    if m.columns[0] != "species":
        errors.append("the first column must be species")
    dup = m["genome"][m["genome"].duplicated()].unique()
    if len(dup):
        errors.append(f"repeated genomes: {', '.join(dup[:5])}")
    bad = m["genome"][~m["genome"].str.fullmatch(r"[A-Za-z0-9._\-]+")]
    if len(bad):
        errors.append(f"genome names with characters other than letters, digits, . _ -: {', '.join(bad[:5])}")
    bad = m["species"][~m["species"].str.fullmatch(r"[A-Za-z0-9._\-]+")].unique()
    if len(bad):
        errors.append(f"species names with characters other than letters, digits, . _ -: {', '.join(bad[:5])}")
    if pd.to_numeric(m["completeness"], errors="coerce").isna().any():
        errors.append("completeness must be a number for every genome")
    for f in m["fasta"]:
        if not os.path.isfile(f):
            errors.append(f"missing FASTA {f}")
    if "depth" in m.columns:
        for f in m["depth"].dropna().unique():
            if f and not os.path.isfile(f):
                errors.append(f"missing depth table {f}")
    small = m.groupby("species").size()
    small = small[small < 3]
    if len(small):
        errors.append(f"species with fewer than 3 genomes: {', '.join(small.index[:5])}")
    if errors:
        sys.exit(f"{path}:\n  " + "\n  ".join(errors[:20]))
    return m


def markers_per_gene(out):
    marks = defaultdict(set)
    for line in open(f"{out}/hydrocarbons/canthyd.tbl"):
        if not line.startswith("#"):
            f = line.split()
            marks[f[0]].add(f"CANT-HYD:{f[2]}")
    for line in open(f"{out}/hydrocarbons/hadeg.tsv"):
        f = line.rstrip("\n").split("\t")
        if len(f) > 1:
            marks[f[0]].add(f"HADEG:{f[1]}")
    return marks


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--check":
        check_members(sys.argv[2])
        return
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    out = sys.argv[1]
    m = pd.read_csv(f"{out}/members.tsv", sep="\t", dtype={"genome": str, "species": str, "study": str})
    m["complete_90"] = m["completeness"] >= COMPLETE
    marks = markers_per_gene(out)

    summary = []
    for sp, sub in m.groupby("species", sort=False):
        gens = list(sub["genome"])
        complete = list(sub.loc[sub["complete_90"], "genome"])
        cl = pd.read_csv(f"{out}/pangenome/{sp}_cluster.tsv", sep="\t", header=None, names=["cluster", "gene"])
        cl["genome"] = cl["gene"].str.split("|").str[0]
        mat = cl.groupby(["cluster", "genome"]).size().unstack(fill_value=0).reindex(columns=gens, fill_value=0)
        mat.to_csv(f"{out}/tables/{sp}_pangenome.tsv", sep="\t")

        pres = mat > 0
        core = pres.all(axis=1)
        single = pres.sum(axis=1) == 1
        acc = pres.any(axis=1) & ~pres[complete].all(axis=1) if complete else pd.Series(False, index=mat.index)
        acc_tab = mat[acc].copy()
        acc_tab["n_present"] = pres[acc].sum(axis=1)
        acc_tab["absent_in_complete"] = [",".join(g for g in complete if not pres.at[i, g]) for i in acc_tab.index]
        genes_of = cl.groupby("cluster")["gene"].apply(list)
        acc_tab["markers"] = [";".join(sorted({x for gn in genes_of[i] for x in marks.get(gn, ())}))
                              for i in acc_tab.index]
        acc_tab.to_csv(f"{out}/tables/{sp}_accessory.tsv", sep="\t")

        hc = defaultdict(lambda: dict.fromkeys(gens, 0))
        for gn, g in zip(cl["gene"], cl["genome"]):
            for x in marks.get(gn, ()):
                hc[x][g] += 1
        hdf = pd.DataFrame(hc).T.reindex(columns=gens).sort_index()
        hdf.index.name = "marker"
        if not hdf.empty:
            hdf["reliable_absence_in"] = [",".join(g for g in complete if hdf.at[x, g] == 0) for x in hdf.index]
        else:
            hdf = pd.DataFrame(columns=["marker"] + gens + ["reliable_absence_in"]).set_index("marker")
        hdf.to_csv(f"{out}/tables/{sp}_hydrocarbons.tsv", sep="\t")

        csc = mat.index[(mat == 1).all(axis=1)]
        with open(f"{out}/tables/{sp}_core_single_copy.txt", "w") as fh:
            for c, grp in cl[cl["cluster"].isin(set(csc))].groupby("cluster"):
                fh.write(c + "\t" + "\t".join(grp["gene"]) + "\n")

        ani = pd.read_csv(f"{out}/ani/{sp}.skani.tsv", sep="\t")
        col = "ANI" if "ANI" in ani.columns else ani.columns[2]
        studies = sub["study"].value_counts().sort_index()
        summary.append({"species": sp, "genomes": len(gens),
                        "studies": ";".join(f"{k}:{v}" for k, v in studies.items()),
                        "complete_90": len(complete), "clusters": len(mat), "core": int(core.sum()),
                        "core_single_copy": len(csc), "reliable_accessory": int(acc.sum()),
                        "singletons": int(single.sum()),
                        "accessory_with_marker": int((acc_tab["markers"] != "").sum()),
                        "markers": len(hdf),
                        "ani_min": ani[col].min() if len(ani) else None,
                        "ani_median": ani[col].median() if len(ani) else None})

    keep = [c for c in m.columns if c not in ("fasta", "depth")]
    m[keep].to_csv(f"{out}/tables/genomes.tsv", sep="\t", index=False)
    s = pd.DataFrame(summary)
    s.to_csv(f"{out}/tables/summary.tsv", sep="\t", index=False)
    print(s.to_string(index=False))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Build the members table (members.tsv) of ecotypes from mag-pipeline results.

A species is a cluster of genomes at 95 % ANI. With one study, the species are the
clusters of its dereplication (05_quality/dereplication/dereplication_clusters.tsv).
With several studies, each study is dereplicated on its own and the study
representatives are clustered again (--global-clusters, e.g. galah over the
representatives of every study, with genome names prefixed by the study: MH_T0.concoct.1);
a species then holds every member of every study cluster whose representative falls in
the global cluster.

Candidate species keep at least --min-genomes genomes, at least --min-complete of them
>= 90 % complete, from at least --min-studies studies (after --exclude).

Usage:
  make_members.py --study MH=/path/to/results_mh [--study BB=/path/to/results_bb]
                  [--global-clusters clusters_global.tsv] [--exclude 'BB_T0.*']
                  [--min-genomes 3] [--min-complete 2] [--min-studies 2]
                  [--fasta '04_binning/dastool/{assembly}_dastool_bins/{bin}.fa']
                  [--depth '03_mapping/{assembly}.depth.txt'] -o members.tsv

Writes members.tsv (one row per genome) and, next to it, species.tsv (one row per
candidate species). Paths are written even if the file is missing (with a warning), so
the table can be built before extracting an archived study.
"""
import argparse
import csv
import fnmatch
import os
import re
import sys
from collections import defaultdict

COMPLETE = 90.0


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def label(text):
    return re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--study", action="append", required=True, metavar="NAME=RESULTS",
                    help="study name and its mag-pipeline results directory (repeat for each study)")
    ap.add_argument("--global-clusters", help="TSV with representative and member columns, "
                    "genome names prefixed with NAME_ (required with more than one study)")
    ap.add_argument("--exclude", action="append", default=[], metavar="GLOB",
                    help="leave out genomes whose prefixed name matches (repeatable)")
    ap.add_argument("--min-genomes", type=int, default=3)
    ap.add_argument("--min-complete", type=int, default=2, help="genomes >= 90 %% complete")
    ap.add_argument("--min-studies", type=int, default=None,
                    help="default: 2 with several studies, 1 with one")
    ap.add_argument("--fasta", default="04_binning/dastool/{assembly}_dastool_bins/{bin}.fa",
                    help="bin FASTA path inside a results directory (default: %(default)s)")
    ap.add_argument("--depth", default="03_mapping/{assembly}.depth.txt",
                    help="MetaBAT2 depth table of the bin's assembly (default: %(default)s); '' for none")
    ap.add_argument("-o", "--output", required=True)
    a = ap.parse_args()

    studies = {}
    for s in a.study:
        name, _, path = s.partition("=")
        if not name or not path or "_" in name:
            sys.exit(f"--study must be NAME=RESULTS, with no '_' in NAME: {s}")
        studies[name] = path
    if len(studies) > 1 and not a.global_clusters:
        sys.exit("--global-clusters is needed with more than one study")
    min_studies = a.min_studies or (2 if len(studies) > 1 else 1)

    # Quality and taxonomy of every bin (05_quality/mag_quality.tsv), keyed by prefixed name
    info = {}
    for name, res in studies.items():
        for r in read_tsv(os.path.join(res, "05_quality/mag_quality.tsv")):
            info[f"{name}_{r['bin']}"] = r

    # Study clusters: representative -> members (every bin is its own cluster without dereplication)
    members_of = defaultdict(list)
    for name, res in studies.items():
        f = os.path.join(res, "05_quality/dereplication/dereplication_clusters.tsv")
        if os.path.exists(f):
            for r in read_tsv(f):
                members_of[f"{name}_{r['representative']}"].append(f"{name}_{r['member']}")
        else:
            print(f"WARNING: no {f}; each bin of {name} is its own cluster", file=sys.stderr)
            for g in info:
                if g.startswith(name + "_"):
                    members_of[g].append(g)

    # Species: global clusters of the study representatives, or the study clusters themselves
    if a.global_clusters:
        species = defaultdict(list)
        for r in read_tsv(a.global_clusters):
            species[r["representative"]].append(r["member"])
    else:
        species = {rep: [rep] for rep in members_of}

    rows, summary, used = [], [], set()
    for rep, reps in species.items():
        genomes = sorted({g for x in reps for g in members_of.get(x, [x])})
        genomes = [g for g in genomes if not any(fnmatch.fnmatchcase(g, p) for p in a.exclude)]
        missing = [g for g in genomes if g not in info]
        if missing:
            sys.exit(f"Not in any mag_quality.tsv: {', '.join(missing[:5])}")
        complete = [g for g in genomes if float(info[g]["completeness"] or 0) >= COMPLETE]
        n_studies = len({g.split("_", 1)[0] for g in genomes})
        if len(genomes) < a.min_genomes or len(complete) < a.min_complete or n_studies < min_studies:
            continue
        q = info.get(rep, {})
        sp, genus = (q.get("species") or "NA"), (q.get("genus") or "NA")
        rep_bin = rep.split("_", 1)[1]
        if sp not in ("NA", ""):
            name = label(sp)
        elif genus not in ("NA", ""):
            name = label(f"{genus}_{rep_bin}")
        else:
            name = label(f"unclassified_{rep_bin}")
        if name in used:
            name = label(f"{name}_{rep_bin}")
        used.add(name)
        summary.append({"species": name, "representative": rep, "genomes": len(genomes),
                        "complete_90": len(complete), "studies": n_studies,
                        "genus": genus, "gtdb_species": sp})
        for g in genomes:
            study, b = g.split("_", 1)
            q = info[g]
            fields = {"assembly": q["assembly"], "bin": b}
            fasta = f"{studies[study].rstrip('/')}/{a.fasta.format(**fields)}"
            depth = f"{studies[study].rstrip('/')}/{a.depth.format(**fields)}" if a.depth else ""
            for f in (fasta, depth):
                if f and not os.path.exists(f):
                    print(f"WARNING: missing {f}", file=sys.stderr)
            rows.append({"species": name, "genome": g, "study": study,
                         "completeness": q["completeness"], "fasta": fasta, "depth": depth})

    if not rows:
        sys.exit("No species passes the filters")
    with open(a.output, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    out_sp = os.path.join(os.path.dirname(os.path.abspath(a.output)), "species.tsv")
    summary.sort(key=lambda r: -r["genomes"])
    with open(out_sp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(summary)
    print(f"{len(summary)} species, {len(rows)} genomes -> {a.output}, {out_sp}")


if __name__ == "__main__":
    main()

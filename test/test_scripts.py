#!/usr/bin/env python3
"""Tests of make_members.py, ecotypes_tables.py and core_alignment.py with small made-up inputs.

Run from the repository: python3 test/test_scripts.py   (needs pandas only)
"""
import csv
import os
import subprocess
import sys
import tempfile

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bin")


def run(*args, cwd=None, ok=True):
    p = subprocess.run([sys.executable, *args], cwd=cwd, capture_output=True, text=True)
    if ok and p.returncode != 0:
        raise AssertionError(f"{args} failed:\n{p.stdout}\n{p.stderr}")
    if not ok and p.returncode == 0:
        raise AssertionError(f"{args} should have failed")
    return p


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="\n") as fh:
        fh.write(text)


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_make_members(tmp):
    q = "assembly\tbinner\tbin\tcompleteness\tgenus\tspecies\n"
    # study A: species X in 3 bins (one dereplication cluster) and Y alone; study B: X in 1 bin
    for st, rows, derep in [
        ("A", ["T1\tdastool\tT1.m.1\t95\tAlcanivorax\tAlcanivorax borkumensis",
               "T2\tdastool\tT2.m.4\t92\tAlcanivorax\tAlcanivorax borkumensis",
               "T0\tdastool\tT0.m.9\t60\tAlcanivorax\tAlcanivorax borkumensis",
               "T1\tdastool\tT1.m.2\t99\tJAVJUV01\tNA"],
         "T1.m.1\tT1.m.1\nT1.m.1\tT2.m.4\nT1.m.1\tT0.m.9\nT1.m.2\tT1.m.2\n"),
        ("B", ["S1\tdastool\tS1.c.7\t91\tAlcanivorax\tAlcanivorax borkumensis"], "S1.c.7\tS1.c.7\n")]:
        res = f"{tmp}/{st}"
        write(f"{res}/05_quality/mag_quality.tsv", q + "\n".join(rows) + "\n")
        write(f"{res}/05_quality/dereplication/dereplication_clusters.tsv", "representative\tmember\n" + derep)
        for r in rows:
            asm, _, b = r.split("\t")[:3]
            write(f"{res}/04_binning/dastool/{asm}_dastool_bins/{b}.fa", ">c1\nACGT\n")
            write(f"{res}/03_mapping/{asm}.depth.txt", "contigName\tcontigLen\ttotalAvgDepth\n")
    write(f"{tmp}/global.tsv", "representative\tmember\nA_T1.m.1\tA_T1.m.1\nA_T1.m.1\tB_S1.c.7\nA_T1.m.2\tA_T1.m.2\n")
    out = f"{tmp}/m/members.tsv"
    os.makedirs(f"{tmp}/m")
    run(f"{BIN}/make_members.py", "--study", f"A={tmp}/A", "--study", f"B={tmp}/B",
        "--global-clusters", f"{tmp}/global.tsv", "-o", out)
    m = read(out)
    assert [r["genome"] for r in m] == ["A_T0.m.9", "A_T1.m.1", "A_T2.m.4", "B_S1.c.7"], m
    assert {r["species"] for r in m} == {"Alcanivorax_borkumensis"}
    assert m[0]["fasta"].endswith("A/04_binning/dastool/T0_dastool_bins/T0.m.9.fa")
    assert m[3]["depth"].endswith("B/03_mapping/S1.depth.txt")
    sp = read(f"{tmp}/m/species.tsv")
    assert sp[0]["genomes"] == "4" and sp[0]["complete_90"] == "3" and sp[0]["studies"] == "2"
    # --exclude drops the T0 bin; with --min-genomes 4 the species no longer passes
    run(f"{BIN}/make_members.py", "--study", f"A={tmp}/A", "--study", f"B={tmp}/B",
        "--global-clusters", f"{tmp}/global.tsv", "--exclude", "A_T0.*", "--min-genomes", "4", "-o", out, ok=False)
    # one study: species are its dereplication clusters
    run(f"{BIN}/make_members.py", "--study", f"A={tmp}/A", "-o", f"{tmp}/one_study.tsv")
    assert len(read(f"{tmp}/one_study.tsv")) == 3
    print("make_members.py: ok")
    return out


def test_tables(tmp, members):
    out = f"{tmp}/out"
    os.makedirs(out)
    g = ["A_T0.m.9", "A_T1.m.1", "A_T2.m.4", "B_S1.c.7"]
    sp = "Alcanivorax_borkumensis"
    with open(members) as fh:
        write(f"{out}/members.tsv", fh.read())
    run(f"{BIN}/ecotypes_tables.py", "--check", members)
    # clusters: c1 core single copy, c2 core with 2 copies in one genome, c3 missing from a complete genome
    # (reliable accessory, with markers), c4 missing only from the 60 % genome (not reliable accessory)
    cl = [("c1", f"{x}|c1_1") for x in g] + [("c2", f"{x}|c1_2") for x in g] + [("c2", f"{g[1]}|c1_9")] + \
         [("c3", f"{x}|c1_3") for x in g[:2]] + [("c4", f"{x}|c1_4") for x in g[1:]]
    write(f"{out}/pangenome/{sp}_cluster.tsv", "".join(f"{a}\t{b}\n" for a, b in cl))
    write(f"{out}/hydrocarbons/canthyd.tbl", f"# header\n{g[0]}|c1_3 - AlkB - 1e-50 200\n{g[1]}|c1_3 - AlkB - 1e-50 200\n")
    write(f"{out}/hydrocarbons/hadeg.tsv", f"{g[1]}|c1_3\tP12693|alkH\t80\t300\t95\t1e-90\t500\n")
    write(f"{out}/ani/{sp}.skani.tsv", "Ref_file\tQuery_file\tANI\nx\ty\t99.1\nx\tz\t98.5\n")
    os.makedirs(f"{out}/tables")
    run(f"{BIN}/ecotypes_tables.py", out)
    s = read(f"{out}/tables/summary.tsv")[0]
    assert (s["genomes"], s["studies"], s["complete_90"], s["clusters"], s["core"], s["core_single_copy"],
            s["reliable_accessory"], s["accessory_with_marker"], s["markers"]) == \
        ("4", "A:3;B:1", "3", "4", "2", "1", "1", "1", "2"), s
    assert float(s["ani_min"]) == 98.5
    acc = read(f"{out}/tables/{sp}_accessory.tsv")
    assert acc[0]["cluster"] == "c3" and acc[0]["absent_in_complete"] == "A_T2.m.4,B_S1.c.7"
    assert acc[0]["markers"] == "CANT-HYD:AlkB;HADEG:P12693|alkH"
    hc = {r["marker"]: r for r in read(f"{out}/tables/{sp}_hydrocarbons.tsv")}
    assert hc["CANT-HYD:AlkB"][g[0]] == "1" and hc["HADEG:P12693|alkH"]["reliable_absence_in"] == "A_T2.m.4,B_S1.c.7"
    gen = read(f"{out}/tables/genomes.tsv")
    assert "fasta" not in gen[0] and gen[0]["complete_90"] == "False"
    print("ecotypes_tables.py: ok")
    return out, g, sp


def test_core_alignment(out, g, sp):
    for i, x in enumerate(g):
        write(f"{out}/genes/{x}.fna", f">{x}|c1_1\nATG{'C' * i}\n>{x}|c1_2\nTTT\n")
    os.makedirs(f"{out}/trees/{sp}/genes")
    run(f"{BIN}/core_alignment.py", "split", sp, f"trees/{sp}/genes", cwd=out)
    files = os.listdir(f"{out}/trees/{sp}/genes")
    assert files == ["c1.fna"], files
    # pretend alignment: two genes, one missing a genome
    write(f"{out}/trees/{sp}/genes/a.aln", "".join(f">{x}\nATG-\n" for x in g))
    write(f"{out}/trees/{sp}/genes/b.aln", "".join(f">{x}\nCC\n" for x in g[:3]))
    run(f"{BIN}/core_alignment.py", "concat", f"trees/{sp}/genes", f"trees/{sp}/core.aln", cwd=out)
    with open(f"{out}/trees/{sp}/core.aln") as fh:
        aln = fh.read().split("\n")
    assert aln[aln.index(f">{g[3]}") + 1] == "ATG---", aln
    print("core_alignment.py: ok")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        members = test_make_members(tmp)
        test_core_alignment(*test_tables(tmp, members))
    print("All tests passed")

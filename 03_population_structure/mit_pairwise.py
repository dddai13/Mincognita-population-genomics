#!/usr/bin/env python3
"""Pairwise differences in an aligned nucleotide FASTA. Python 3.8+."""
import argparse
import re
from itertools import combinations
from pathlib import Path
from statistics import median

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("-i", default="FULL.aln", help="aligned FASTA")
p.add_argument("-g", default="populations.tsv", help="ID and L1/L2, no header")
p.add_argument("-o", default="mit_recalc", help="new output directory")
p.add_argument("--old", help="old four-column MIT_SNP.plot for ID comparison")
a = p.parse_args()
seq = {}
name = None
with open(a.i, encoding="utf-8-sig") as f:
    for n, line in enumerate(f, 1):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            ids = line[1:].split()
            if not ids or ids[0] in seq:
                p.error(f"Empty or duplicate FASTA ID at line {n}: {line}")
            name = ids[0]
            seq[name] = []
        elif name is None:
            p.error("Expected aligned FASTA starting with >")
        else:
            seq[name].append(line.upper())
seq = {s: "".join(v) for s, v in seq.items()}
lengths = {len(v) for v in seq.values()}
if len(seq) < 2 or len(lengths) != 1 or 0 in lengths:
    p.error(f"Need >=2 equal-length, nonempty sequences. Lengths: {lengths}")
for s, v in seq.items():
    if re.search(r"[^ACGTNRYKMSWBDHV?.-]", v):
        p.error(f"Unexpected nucleotide symbol in {s}")
pop = {}
with open(a.g, encoding="utf-8-sig") as f:
    for n, line in enumerate(f, 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        row = line.split()
        if len(row) != 2 or row[0] in pop:
            p.error(f"Expected two fields and unique ID at group line {n}: {line}")
        pop[row[0]] = row[1]
bad = [s for s in seq if pop.get(s) not in ("L1", "L2")]
if bad:
    for s in bad:
        print(f"{s}\t{pop.get(s, 'MISSING')}")
    p.error(f"Fix {len(bad)} missing/invalid group assignments above. No IDs dropped.")
old = set()
if a.old:
    with open(a.old) as f:
        for line in f:
            old.update(line.split()[:2])

# Four bit masks mark the A/C/G/T positions. All other sites are missing.
def encode(v):
    masks = tuple(int(v.translate(str.maketrans(
        {c: "1" if c == b else "0" for c in set(v)})), 2) for b in "ACGT")
    return sum(masks), masks

count = getattr(int, "bit_count", lambda x: bin(x).count("1"))
data = {s: encode(v) for s, v in seq.items()}
out = Path(a.o)
if out.exists():
    p.error("Output path already exists. Choose another -o directory.")
out.mkdir(parents=True)
names = sorted(seq)
print("Aligned IDs:", len(names), "Alignment length:", lengths.pop())
for g in ("L1", "L2"):
    print(g, sum(pop[s] == g for s in names))
if a.old:
    print("Old plot IDs:", len(old), "New only:", len(set(seq)-old),
          "Old only:", len(old-set(seq)))
used = set()
stats = {g: [] for g in ("L1_vs_L1", "L2_vs_L2", "L1_vs_L2")}
with (out/"pairs.tsv").open("w") as f, (out/"MIT_SNP.plot").open("w") as plot:
    print("Sample1","Sample2","SNP_differences","Comparison","Compared_sites",
          "P_distance",sep="\t",file=f)
    for s,t in combinations(names, 2):
        v,x = data[s]
        w,y = data[t]
        k = count(v & w)
        g = "_vs_".join(sorted([pop[s],pop[t]]))
        d = k - sum(count(i & j) for i,j in zip(x,y)) if k else "NA"
        print(s,t,d,g,k,d/k if k else "NA",sep="\t",file=f)
        stats[g].append((k,d))
        if k:
            used.update([s,t])
            print(s,t,d,g,sep="\t",file=plot)
with (out/"samples.tsv").open("w") as f:
    print("ID","Group","In_alignment","ACGT_sites","In_new_plot","In_old_plot",sep="\t",file=f)
    for s in sorted(set(seq)|old|set(pop)):
        print(s,pop.get(s,"NA"),int(s in seq),count(data[s][0]) if s in seq else "NA",
              int(s in used),int(s in old) if a.old else "NA",sep="\t",file=f)
with (out/"summary.tsv").open("w") as f:
    print("Comparison","All_pairs","Plot_pairs","Zero_overlap","Median_SNPs",
          "Min_sites","Median_sites","Max_sites",sep="\t",file=f)
    for g,rows in stats.items():
        sites = [k for k,d in rows if k]
        diffs = [d for k,d in rows if k]
        values = [median(diffs),min(sites),median(sites),max(sites)] if sites else ["NA"]*4
        print(g,len(rows),len(sites),len(rows)-len(sites),*values,sep="\t",file=f)
print("IDs in new plot:", len(used))
print((out/"summary.tsv").read_text())

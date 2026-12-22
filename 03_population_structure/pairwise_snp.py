#!/usr/bin/env python3

import os

# Prevent excessive thread creation
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["BLIS_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
import multiprocessing as mp
from itertools import combinations
import sys

threads = int(sys.argv[1]) if len(sys.argv) > 1 else 50

# Load sample names
samples = pd.read_csv(
    "samples.txt", header=None, dtype=str
)[0].tolist()

# Load population information
pop = pd.read_csv(
    "populations.tsv",
    sep=r"\s+",
    header=None,
    names=["Sample", "Population"],
    dtype=str
)

if pop["Sample"].duplicated().any():
    raise ValueError("Duplicated samples in populations.tsv")

pop_dict = dict(zip(pop["Sample"], pop["Population"]))

# Encode diploid genotypes
gt_map = {
    "0/0": 0, "0|0": 0,
    "0/1": 1, "1/0": 1,
    "0|1": 1, "1|0": 1,
    "1/1": 2, "1|1": 2
}

print("Loading genotype matrix...", flush=True)

rows = []

with open("genotypes.tsv") as f:
    for line in f:
        fields = line.strip().split("\t")

        if len(fields) != len(samples):
            raise ValueError("Incorrect number of samples")

        rows.append(
            [gt_map.get(gt, -1) for gt in fields]
        )

G = np.ascontiguousarray(
    np.asarray(rows, dtype=np.int8).T
)

del rows

print(f"Number of samples: {G.shape[0]}")
print(f"Number of SNPs: {G.shape[1]}")

# Retain samples assigned to L1 or L2
indices = [
    i for i, s in enumerate(samples)
    if pop_dict.get(s) in ["L1", "L2"]
]

print(f"Selected samples: {len(indices)}")
print(f"Excluded samples: {len(samples)-len(indices)}")

pairs = list(combinations(indices, 2))

print(f"Number of pairwise comparisons: {len(pairs)}")


def calculate_pair(pair):

    i, j = pair

    a = G[i]
    b = G[j]

    # Exclude missing genotypes
    valid = (a >= 0) & (b >= 0)

    compared = np.count_nonzero(valid)

    differences = np.count_nonzero(
        (a != b) & valid
    )

    rate = (
        differences / compared
        if compared > 0 else np.nan
    )

    p1 = pop_dict[samples[i]]
    p2 = pop_dict[samples[j]]

    if p1 == p2:
        group = p1 + "-" + p2
    else:
        group = "L1-L2"

    return (
        samples[i],
        samples[j],
        p1,
        p2,
        group,
        differences,
        compared,
        rate
    )


print("Calculating pairwise SNP differences...", flush=True)

with mp.get_context("fork").Pool(threads) as pool:
    results = list(
        pool.imap(
            calculate_pair,
            pairs,
            chunksize=100
        )
    )

df = pd.DataFrame(
    results,
    columns=[
        "Sample1",
        "Sample2",
        "Population1",
        "Population2",
        "Comparison",
        "SNP_differences",
        "Compared_sites",
        "Difference_rate"
    ]
)

df.to_csv(
    "pairwise_SNP_differences.tsv",
    sep="\t",
    index=False
)

# Exclude pairs with no comparable sites
df = df[df["Compared_sites"] > 0]

# Summary statistics
summary = df.groupby("Comparison").agg(
    N_pairs=("SNP_differences", "count"),
    Median=("SNP_differences", "median"),
    Mean=("SNP_differences", "mean"),
    SD=("SNP_differences", "std"),
    Min=("SNP_differences", "min"),
    Q25=("SNP_differences", lambda x: x.quantile(0.25)),
    Q75=("SNP_differences", lambda x: x.quantile(0.75)),
    Max=("SNP_differences", "max"),
    Median_compared_sites=("Compared_sites", "median"),
    Median_difference_rate=("Difference_rate", "median")
)

summary.to_csv(
    "pairwise_SNP_summary.tsv",
    sep="\t",
    float_format="%.6f"
)

print(summary.to_string())

print("Analysis completed.")

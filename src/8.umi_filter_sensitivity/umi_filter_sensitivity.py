"""
UMI-filter sensitivity test for the Fig. 4 metrics.

Recomputes richness per cell (or UMI) and the % pool size of the top 10 clones from the MiXCR
clone tables under several UMI filters, and compares them with the published version:

  default    results/combinedGSIDs/*.1.clones.txt            MiXCR automatic per-library filter
  no_filter  results/combinedGSIDs_nofilter/*.1.clones.txt   filter off, all UMIs kept
  uniform_N  results/combinedGSIDs_nofilter/*.N.clones.txt   filter off, >= N reads per UMI consensus

The no-filter tables come from `snakemake --configfile config.nofilter.yaml` in src/1.align/combinedGSIDs.
Processing follows gatherResultsCombinedGSIDs.py and clone_per_cell_plots.py (chain split, merge by
CDR3 nt, naive cleanup, cell-number rescaling, >= 500 UMIs). Nothing in the existing pipeline is changed.

Run on the machine that holds the MiXCR outputs:
  cd src/8.umi_filter_sensitivity && python umi_filter_sensitivity.py
"""
import argparse
import glob
import itertools
import os
import re

import numpy as np
import pandas as pd
from scipy import stats

HIT_COLS = ["allVHitsWithScore", "allDHitsWithScore", "allJHitsWithScore", "allCHitsWithScore"]
CLEANUP_RULES = {("CD4NCD31", "CD4NCD31-"): ["CD4CM", "CD4EM"], ("CD8N",): ["CD8EM"]}
GROUPS = {"T": "Thymectomized", "A": "Aged", "Y": "Young"}
METRICS = ["richness_per_cell_or_umi", "top10_percent"]
MIN_UMI = 500

parser = argparse.ArgumentParser()
parser.add_argument("--default-dir", default="../../results/combinedGSIDs")
parser.add_argument("--nofilter-dir", default="../../results/combinedGSIDs_nofilter")
parser.add_argument("--metadata", default="../../data/metadata/metadata.csv")
parser.add_argument("--out-dir", default="../../results/umi_filter_sensitivity")
args = parser.parse_args()

metadata = pd.read_csv(args.metadata).set_index("Sample number Genomescan")
metadata["subset"] = metadata["subset"].replace({"CD4CD31N": "CD4NCD31", "CD4CD31-N": "CD4NCD31-"})


def load_variant(results_dir, suffix):
    """One row per sample and chain: {cdr3: umi count}, after merging identical CDR3s."""
    rows = []
    for path in sorted(glob.glob(os.path.join(results_dir, f"*.{suffix}.clones.txt"))):
        gsid = os.path.basename(path).split(".")[0]
        if gsid not in metadata.index:
            continue
        # only the needed columns: the tag-count column holds every UMI of a clone and is very large
        clones = pd.read_csv(path, sep="\t", usecols=HIT_COLS + ["nSeqCDR3", "uniqueMoleculeCount"])
        meta = metadata.loc[gsid]
        for chain in ["TRA", "TRB"]:
            mask = clones[HIT_COLS].apply(lambda col: col.astype(str).str.contains(chain)).any(axis=1)
            umis = clones[mask].groupby("nSeqCDR3")["uniqueMoleculeCount"].sum()
            rows.append({"gsid": gsid, "individual": meta["individual"], "subset": meta["subset"],
                         "chain": chain, "cells": meta["Cell Number"], "umis": umis.to_dict()})
    return pd.DataFrame(rows)


def naive_cleanup(group):
    """Remove memory-subset CDR3s from the naive subsets of the same individual and chain."""
    for targets, sources in CLEANUP_RULES.items():
        to_remove = set()
        for umis in group.loc[group["subset"].isin(sources), "umis"]:
            to_remove.update(umis)
        for idx in group.index[group["subset"].isin(targets)]:
            umis = group.at[idx, "umis"]
            kept = {seq: n for seq, n in umis.items() if seq not in to_remove}
            if len(kept) < len(umis):
                # cell number scaled by the share of UMIs kept, as in clone_per_cell_plots.py
                group.at[idx, "cells"] = round(group.at[idx, "cells"] / sum(umis.values()) * sum(kept.values()))
                group.at[idx, "umis"] = kept
    return group


def metrics(variant, data):
    data = pd.concat([naive_cleanup(g.copy()) for _, g in data.groupby(["individual", "chain"])])
    out = data[["gsid", "individual", "subset", "chain", "cells"]].copy()
    out.insert(0, "variant", variant)
    out["group"] = out["individual"].str[0].map(GROUPS)
    counts = data["umis"].apply(lambda d: sorted(d.values(), reverse=True))
    out["umi_count"] = counts.apply(sum)
    out["clonotypes"] = counts.apply(len)
    out["richness_per_cell_or_umi"] = out["clonotypes"] / np.minimum(out["umi_count"], out["cells"])
    out["top10_percent"] = [100 * sum(c[:10]) / sum(c) if c else np.nan for c in counts]
    return out


# --- load every variant that exists ---
variants = {"default": (args.default_dir, "1")}
suffixes = {re.search(r"\.(\d+)\.clones\.txt$", f).group(1)
            for f in glob.glob(os.path.join(args.nofilter_dir, "*.clones.txt"))}
for suffix in sorted(suffixes, key=int):
    variants["no_filter" if suffix == "1" else f"uniform_{suffix}"] = (args.nofilter_dir, suffix)

tables = []
for variant, (results_dir, suffix) in variants.items():
    data = load_variant(results_dir, suffix)
    print(f"{variant}: {data.gsid.nunique() if len(data) else 0} samples from {results_dir} (*.{suffix}.clones.txt)")
    if len(data):
        tables.append(metrics(variant, data))
if len(tables) < 2:
    raise SystemExit("Need the default tables and at least one no-filter variant.")
per_sample = pd.concat(tables, ignore_index=True)
per_sample["passes_min_umi"] = per_sample["umi_count"] >= MIN_UMI

os.makedirs(args.out_dir, exist_ok=True)
per_sample.to_csv(os.path.join(args.out_dir, "per_sample.tsv"), sep="\t", index=False)
kept = per_sample[per_sample["passes_min_umi"]]

# --- 1. agreement with the default version, per chain ---
key = ["gsid", "chain"]
default = kept[kept.variant == "default"]
rows = []
for variant in [v for v in kept.variant.unique() if v != "default"]:
    both = default.merge(kept[kept.variant == variant], on=key, suffixes=("_default", "_other"))
    for chain, sub in both.groupby("chain"):
        row = {"variant": variant, "chain": chain, "n": len(sub),
               "median_umi_fold": (sub["umi_count_other"] / sub["umi_count_default"]).median(),
               "median_clonotype_fold": (sub["clonotypes_other"] / sub["clonotypes_default"]).median()}
        for metric in METRICS:
            row[f"{metric}_spearman"] = stats.spearmanr(sub[f"{metric}_default"], sub[f"{metric}_other"])[0]
            row[f"{metric}_median_fold"] = (sub[f"{metric}_other"] / sub[f"{metric}_default"]).median()
        rows.append(row)
agreement = pd.DataFrame(rows)
agreement.to_csv(os.path.join(args.out_dir, "agreement_with_default.tsv"), sep="\t", index=False)

# --- 2. group comparisons under each filter (Mann-Whitney U, as in Fig. 4) ---
rows = []
for (variant, chain, subset), sub in kept.groupby(["variant", "chain", "subset"]):
    for metric in METRICS:
        medians = sub.groupby("group")[metric].median()
        for g1, g2 in itertools.combinations(GROUPS.values(), 2):
            x, y = sub.loc[sub.group == g1, metric], sub.loc[sub.group == g2, metric]
            if len(x) == 0 or len(y) == 0:
                continue
            rows.append({"variant": variant, "chain": chain, "subset": subset, "metric": metric,
                         "group_1": g1, "group_2": g2, "n_1": len(x), "n_2": len(y),
                         "median_1": medians[g1], "median_2": medians[g2],
                         "p_mannwhitney": stats.mannwhitneyu(x, y)[1]})
tests = pd.DataFrame(rows)
tests.to_csv(os.path.join(args.out_dir, "group_tests.tsv"), sep="\t", index=False)

# --- 3. which conclusions change? (p <= 0.05/3, the Bonferroni level used in Fig. 4) ---
alpha = 0.05 / 3
index = ["chain", "subset", "metric", "group_1", "group_2"]
# outcome: 0 = not significant, +1 / -1 = significant with group_1 higher / lower
wide = tests.assign(outcome=(tests.p_mannwhitney <= alpha) * np.sign(tests.median_1 - tests.median_2))
sig = wide.pivot(index=index, columns="variant", values="outcome")
changed = sig.ne(sig["default"], axis=0).any(axis=1)
p_wide = wide.pivot(index=index, columns="variant", values="p_mannwhitney")
p_wide[changed].to_csv(os.path.join(args.out_dir, "changed_conclusions.tsv"), sep="\t")

pd.set_option("display.width", 250)
print("\nAgreement with the default version (samples with >= 500 UMIs):")
print(agreement.round(3).to_string(index=False))
print(f"\nGroup comparisons: {len(sig)} per variant; "
      f"{int(changed.sum())} gain, lose or reverse significance (p <= {alpha:.4f}) under at least one variant.")
if changed.any():
    print(p_wide[changed].round(4).to_string())
print(f"\nTables written to {args.out_dir}")

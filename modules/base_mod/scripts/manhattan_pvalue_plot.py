"""stats_test.py 결과로 -log10(q) manhattan plot 렌더링.

비유의 사이트는 렌더링 속도를 위해 point_cap까지 다운샘플링하되,
유의 사이트(q<=alpha)는 전부 그대로 그려서 피크를 놓치지 않는다.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from chrom_utils import load_chrom_offsets


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stats-tsv", required=True)
    ap.add_argument("--ref-fai", required=True)
    ap.add_argument("--fdr-alpha", type=float, default=0.05)
    ap.add_argument("--point-cap", type=int, default=300000)
    ap.add_argument("--out-png", required=True)
    args = ap.parse_args()

    chrom_order, chrom_offset, _ = load_chrom_offsets(args.ref_fai)
    df = pd.read_csv(args.stats_tsv, sep="\t")
    df["neglog10q"] = -np.log10(df["qvalue"].clip(lower=1e-300))
    df["x"] = df["chrom"].map(chrom_offset).astype("float64") + df["pos"].astype("float64")

    sig = df[df["qvalue"] <= args.fdr_alpha]
    rest = df[df["qvalue"] > args.fdr_alpha]
    if len(rest) > args.point_cap:
        rest = rest.sample(n=args.point_cap, random_state=0)

    fig, ax = plt.subplots(figsize=(16, 5))
    colors = ["#b0b0b0", "#808080"]
    for i, c in enumerate(chrom_order):
        sub = rest[rest["chrom"] == c]
        if not sub.empty:
            ax.scatter(sub["x"], sub["neglog10q"], s=3, color=colors[i % 2], linewidths=0)
    if not sig.empty:
        ax.scatter(sig["x"], sig["neglog10q"], s=6, color="#d62728", linewidths=0)
    ax.axhline(-np.log10(args.fdr_alpha), color="blue", linestyle="--", linewidth=0.8)
    ax.set_xlabel("Genomic position (bp, concatenated chroms)")
    ax.set_ylabel("-log10(q-value)")
    ax.set_title(f"5mC change significance (control vs drug_a), FDR<={args.fdr_alpha}: n_sig={len(sig)}")
    fig.tight_layout()
    fig.savefig(args.out_png, dpi=150)
    plt.close(fig)
    print(f"n_significant={len(sig)}")


if __name__ == "__main__":
    main()

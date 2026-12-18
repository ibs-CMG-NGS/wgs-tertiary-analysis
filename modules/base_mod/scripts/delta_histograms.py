"""filter_significant_sites.py 결과로 델타 분포 히스토그램 렌더링 (임계값 타당성 확인용)."""
import argparse

import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sig-tsv", required=True)
    ap.add_argument("--out-png", required=True)
    args = ap.parse_args()

    df = pd.read_csv(args.sig_tsv, sep="\t")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    axes[0].hist(df["5mC_delta_drugA_vs_ctrl"].dropna(), bins=100)
    axes[0].set_title("5mC delta (drug_a vs ctrl) distribution")
    axes[1].hist(df["5hmC_ratio_delta_drugA_vs_ctrl"].dropna(), bins=100)
    axes[1].set_title("5hmC ratio delta (drug_a vs ctrl) distribution")
    fig.tight_layout()
    fig.savefig(args.out_png, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()

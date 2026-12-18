"""filter_significant_sites.py 결과로 5mC rescue 효과 산점도 렌더링."""
import argparse

import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sig-tsv", required=True)
    ap.add_argument("--point-cap", type=int, default=200000)
    ap.add_argument("--out-png", required=True)
    args = ap.parse_args()

    df = pd.read_csv(args.sig_tsv, sep="\t")
    n = len(df)
    plot_df = df if n <= args.point_cap else df.sample(n=args.point_cap, random_state=0)

    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(plot_df["5mC_delta_drugA_vs_ctrl"], plot_df["5mC_delta_rescue"], s=4, alpha=0.3, linewidths=0)
    ax.axhline(0, color="grey", linewidth=0.5)
    ax.axvline(0, color="grey", linewidth=0.5)
    ax.set_xlabel("5mC delta (drug_a vs control)")
    ax.set_ylabel("5mC delta (rescue: drug_ab vs drug_a)")
    ax.set_title(f"5mC rescue effect (n={n}, plotted={len(plot_df)})")
    fig.tight_layout()
    fig.savefig(args.out_png, dpi=150)
    plt.close(fig)
    print(f"n_significant_sites={n}")


if __name__ == "__main__":
    main()

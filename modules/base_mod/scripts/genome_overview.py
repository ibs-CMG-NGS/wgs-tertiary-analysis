"""전체 게놈 1Mb-bin 평균 |델타| manhattan-style 개요 플롯 (통계 검정 아님, 크기만 봄)."""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import duckdb
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from chrom_utils import load_chrom_offsets


def plot_manhattan(df, value_col, chrom_order, chrom_offset, bin_size, title, out_png):
    fig, ax = plt.subplots(figsize=(16, 4))
    colors = ["#1f77b4", "#ff7f0e"]
    for i, c in enumerate(chrom_order):
        sub = df[df["chrom"] == c]
        if sub.empty:
            continue
        # bin은 duckdb에서 int32로 캐스팅되므로, 게놈 누적 offset(수십억)과 곱하기 전에
        # int64로 올려야 함 -- 안 하면 오버플로우로 좌표가 깨짐
        x = chrom_offset[c] + sub["bin"].astype("int64") * bin_size
        ax.scatter(x, sub[value_col], s=3, color=colors[i % 2], linewidths=0)
    ax.set_xlabel("Genomic position (bp, concatenated chroms)")
    ax.set_ylabel(value_col)
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parquet", required=True)
    ap.add_argument("--ref-fai", required=True)
    ap.add_argument("--min-total-coverage", type=int, default=10)
    ap.add_argument("--bin-size", type=int, default=1000000)
    ap.add_argument("--out-5mc-png", required=True)
    ap.add_argument("--out-5hmc-png", required=True)
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    chrom_order, chrom_offset, _ = load_chrom_offsets(args.ref_fai)

    con = duckdb.connect()
    con.sql(f"SET threads TO {args.threads};")
    bins = con.sql(f"""
        SELECT chrom,
               CAST(pos / {args.bin_size} AS INTEGER) AS bin,
               avg(abs("5mC_delta_drugA_vs_ctrl"))        AS mean_5mC_delta,
               avg(abs("5hmC_ratio_delta_drugA_vs_ctrl")) AS mean_5hmC_ratio_delta,
               count(*) AS n_sites
        FROM read_parquet('{args.parquet}')
        WHERE (control_5mC_cov + drug_a_5mC_cov + drug_b_5mC_cov + drug_ab_5mC_cov) >= {args.min_total_coverage}
        GROUP BY chrom, bin
    """).df()

    plot_manhattan(
        bins, "mean_5mC_delta", chrom_order, chrom_offset, args.bin_size,
        f"Genome-wide mean |5mC delta| (drug_a vs ctrl), {args.bin_size}bp bins, cov>={args.min_total_coverage}",
        args.out_5mc_png,
    )
    plot_manhattan(
        bins, "mean_5hmC_ratio_delta", chrom_order, chrom_offset, args.bin_size,
        f"Genome-wide mean |5hmC ratio delta| (drug_a vs ctrl), {args.bin_size}bp bins, cov>={args.min_total_coverage}",
        args.out_5hmc_png,
    )
    print(f"n_bins={len(bins)}")


if __name__ == "__main__":
    main()

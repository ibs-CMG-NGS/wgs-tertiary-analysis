"""stats_test.py 결과 중 q-value 상위 N개 사이트를 GTF 유전자에 annotate.

bedtools closest -d 로 가장 가까운 gene feature와 거리(bp)를 붙인다.
"""
import argparse
import os
import subprocess
import tempfile

import pandas as pd


def extract_gene_bed(gtf_path, out_bed):
    with open(out_bed, "w") as fout:
        proc = subprocess.run(
            f"zcat -f {gtf_path}", shell=True, check=True, capture_output=True, text=True
        )
        for line in proc.stdout.splitlines():
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9 or cols[2] != "gene":
                continue
            chrom, start, end, attr = cols[0], cols[3], cols[4], cols[8]
            gene_name = ""
            for field in attr.split(";"):
                field = field.strip()
                if field.startswith("gene_name"):
                    gene_name = field.split('"')[1]
                    break
            fout.write(f"{chrom}\t{int(start) - 1}\t{end}\t{gene_name}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stats-tsv", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--top-n", type=int, default=200)
    ap.add_argument("--out-tsv", required=True)
    args = ap.parse_args()

    df = pd.read_csv(args.stats_tsv, sep="\t")
    top = df.nsmallest(args.top_n, "qvalue").copy()
    top["start"] = top["pos"] - 1
    top["end"] = top["pos"]
    other_cols = [c for c in top.columns if c not in ("chrom", "start", "end")]
    top = top[["chrom", "start", "end"] + other_cols]

    with tempfile.TemporaryDirectory() as td:
        query_bed = os.path.join(td, "query.bed")
        query_sorted = os.path.join(td, "query.sorted.bed")
        gene_bed = os.path.join(td, "genes.bed")
        gene_sorted = os.path.join(td, "genes.sorted.bed")
        result_bed = os.path.join(td, "closest.bed")

        top.to_csv(query_bed, sep="\t", header=False, index=False)
        subprocess.run(f"sort -k1,1 -k2,2n {query_bed} > {query_sorted}", shell=True, check=True)

        extract_gene_bed(args.gtf, gene_bed)
        subprocess.run(f"sort -k1,1 -k2,2n {gene_bed} > {gene_sorted}", shell=True, check=True)

        subprocess.run(
            f"bedtools closest -a {query_sorted} -b {gene_sorted} -d > {result_bed}",
            shell=True, check=True,
        )

        colnames = list(top.columns) + ["gene_chrom", "gene_start", "gene_end", "gene_name", "distance_bp"]
        result = pd.read_csv(result_bed, sep="\t", header=None, names=colnames)

    result.to_csv(args.out_tsv, sep="\t", index=False)
    print(f"annotated_top_hits={len(result)}")


if __name__ == "__main__":
    main()

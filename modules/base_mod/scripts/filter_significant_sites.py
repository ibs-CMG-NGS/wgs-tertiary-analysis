"""known_mods parquet에서 그룹별 커버리지 + 델타 임계값을 만족하는 유의 사이트만 추출.

그룹당 합산 커버리지가 아니라 4개 그룹 각각에 개별 최소 커버리지를 요구해서,
한 그룹만 리드가 몰려있는 저신뢰 사이트(=산점도 가장자리 ±100 아티팩트)를 제거한다.
"""
import argparse
import duckdb

GROUPS = ("control", "drug_a", "drug_b", "drug_ab")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parquet", required=True)
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--min-per-group-coverage", type=int, default=5)
    ap.add_argument("--min-5mc-delta", type=float, default=10.0)
    ap.add_argument("--min-5hmc-ratio-delta", type=float, default=0.1)
    ap.add_argument("--combine", choices=["and", "or"], default="and")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    con = duckdb.connect()
    con.sql(f"SET threads TO {args.threads};")

    op = "AND" if args.combine == "and" else "OR"
    cov_clause = " AND ".join(
        f'"{g}_5mC_cov" >= {args.min_per_group_coverage} '
        f'AND "{g}_5hmC_cov" >= {args.min_per_group_coverage}'
        for g in GROUPS
    )
    query = f"""
        SELECT * FROM read_parquet('{args.parquet}')
        WHERE {cov_clause}
          AND (abs("5mC_delta_drugA_vs_ctrl") >= {args.min_5mc_delta}
               {op} abs("5hmC_ratio_delta_drugA_vs_ctrl") >= {args.min_5hmc_ratio_delta})
    """
    con.sql(f"COPY ({query}) TO '{args.out_tsv}' (FORMAT CSV, DELIMITER '\t', HEADER)")
    n = con.sql(f"SELECT count(*) FROM ({query})").fetchone()[0]
    print(f"n_significant_sites={n}")


if __name__ == "__main__":
    main()

"""control vs drug_a 5mC 변화의 사이트별 유의성 검정.

주의: 그룹당 BAM이 1개(replicate 없음)라 진짜 beta-binomial(DSS 등, 그룹 간
분산을 replicate로 추정)에 필요한 입력이 없다. 대신 각 사이트의 modkit
valid_coverage/percent_modified에서 modified/unmodified read count를
복원해 control vs drug_a 2x2 분할표에 대한 벡터화 G-test(우도비 카이제곱)를
전체 사이트에 대해 numpy로 한 번에 계산한다 -- scipy.stats.fisher_exact를
행 단위로 도는 것보다 수백~수천 배 빠르며, read-count 수준 과대산포는
반영하지만 생물학적 replicate 변동은 반영하지 못한다는 한계는 남는다.

커버리지 상한(--max-per-group-coverage): 파일럿 실측 결과 커버리지 분포는
99.9 percentile까지 ~93x로 촘촘하다가 그 이후 수천x로 불연속 점프한다
(멀티매핑/반복서열이 레퍼런스 한 좌표로 뭉쳐 collapse된 아티팩트, chrUn_* 같은
미배치 스캐폴드에서 특히 흔함). G-test는 커버리지가 클수록 아주 작은 delta도
유의하게 만들어버리므로, 이런 사이트를 거르지 않으면 상위 유의 사이트가
전부 반복서열 아티팩트로 뒤덮인다. 기본값 150은 정상 커버리지 분포의
99.9 percentile(~93x)보다는 넉넉하고 아티팩트 클러스터(~5000x+)보다는
훨씬 낮은 값으로 잡은 것.
"""
import argparse

import duckdb
import numpy as np
from scipy.stats import chi2
from statsmodels.stats.multitest import multipletests


def g_test_2x2(mod1, unmod1, mod2, unmod2):
    n1 = mod1 + unmod1
    n2 = mod2 + unmod2
    total_mod = mod1 + mod2
    total = n1 + n2
    p_pool = np.divide(total_mod, total, out=np.zeros_like(total, dtype=float), where=total > 0)

    e11 = n1 * p_pool
    e12 = n1 * (1 - p_pool)
    e21 = n2 * p_pool
    e22 = n2 * (1 - p_pool)

    def term(o, e):
        r = np.zeros_like(o, dtype=float)
        mask = (o > 0) & (e > 0)
        r[mask] = o[mask] * np.log(o[mask] / e[mask])
        return r

    g = 2 * (term(mod1, e11) + term(unmod1, e12) + term(mod2, e21) + term(unmod2, e22))
    g = np.clip(g, 0, None)
    pval = chi2.sf(g, df=1)
    return g, pval


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parquet", required=True)
    ap.add_argument("--min-per-group-coverage", type=int, default=5)
    ap.add_argument("--max-per-group-coverage", type=int, default=150)
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    con = duckdb.connect()
    con.sql(f"SET threads TO {args.threads};")
    df = con.sql(f"""
        SELECT chrom, pos, strand,
               control_5mC, control_5mC_cov,
               drug_a_5mC, drug_a_5mC_cov,
               "5mC_delta_drugA_vs_ctrl" AS delta_5mC
        FROM read_parquet('{args.parquet}')
        WHERE control_5mC_cov BETWEEN {args.min_per_group_coverage} AND {args.max_per_group_coverage}
          AND drug_a_5mC_cov  BETWEEN {args.min_per_group_coverage} AND {args.max_per_group_coverage}
    """).df()

    mod_ctrl = np.round(df["control_5mC"].to_numpy() / 100.0 * df["control_5mC_cov"].to_numpy())
    cov_ctrl = df["control_5mC_cov"].to_numpy(dtype=np.float64)
    unmod_ctrl = cov_ctrl - mod_ctrl

    mod_da = np.round(df["drug_a_5mC"].to_numpy() / 100.0 * df["drug_a_5mC_cov"].to_numpy())
    cov_da = df["drug_a_5mC_cov"].to_numpy(dtype=np.float64)
    unmod_da = cov_da - mod_da

    g_stat, pval = g_test_2x2(mod_ctrl, unmod_ctrl, mod_da, unmod_da)
    df["G_stat"] = g_stat
    df["pvalue"] = pval
    _, qval, _, _ = multipletests(df["pvalue"], method="fdr_bh")
    df["qvalue"] = qval

    df.to_csv(args.out_tsv, sep="\t", index=False)
    n_sig = int((df["qvalue"] <= 0.05).sum())
    print(f"n_tested_sites={len(df)}")
    print(f"n_significant_q0.05={n_sig}")


if __name__ == "__main__":
    main()

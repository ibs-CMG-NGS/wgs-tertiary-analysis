> **이 모듈은 2026-12-18 별도 저장소 `base-mod-known-mods-analysis`(원격 없음, 커밋 1개
> `f437226` 2026-07-10)에서 옮겨 왔다.** 같은 코호트·주석을 쓰는 H2O2 3차 분석과 한 저장소에 두어,
> 5mC DMR(본 파이프라인, `cpg_pileup` 기반)과 5mC·**5hmC**(이 모듈, `base_modification_known.wdl`
> parquet 기반)를 함께 해석하기 위해서다. 본 `Snakefile` 과는 아직 묶지 않은 **독립 모듈**이다 —
> 이 폴더 안에서 따로 돌린다:
>
> ```bash
> cd modules/base_mod
> snakemake --cores 8 --use-conda --configfile config_r84285_pilot.yaml
> ```
>
> 파일럿 입력 경로는 저장소 이관 후 위치(`/data24/processed/base_mod/pipeline_runs/`,
> `/data24/ref/wgs/hifi-wdl-resources/`)로 고쳤다. 파일럿 결과(약 2 GB)는 옛 저장소 폴더
> `/data24/analysis/base-mod-known-mods-analysis/output/` 에 남아 있다.

# base-mod known-mods 다운스트림 분석 (3차 파이프라인)

**목적:** `hifi-human-wgs-wdl-custom/workflows/base_modification_known.wdl` (2차 파이프라인)의
최종 산출물인 `known_mods_to_parquet` 결과(Parquet)를 입력으로 받아
필터링 / 통계 검정 / 유전자 주석 / 시각화를 수행하는 독립 파이프라인.
**도구:** Python (DuckDB · scipy · statsmodels · matplotlib) · bedtools · Snakemake

---

## 왜 WDL에서 분리했는가

WDL(2차) 파이프라인은 align → pileup → 4그룹 비교 → parquet 변환까지, **결정론적이고
비용이 큰 원본 처리**만 담당한다. 반면 필터 임계값 / 통계 방법 / 유전자 주석 반경 /
플롯 스타일은 연구자가 결과를 보면서 반복적으로 바꿔보는 **가변 구간**이라, WDL/miniwdl의
싱귤래러티 컨테이너·call cache 오버헤드 없이 초 단위로 반복 가능한 별도 파이프라인으로 뺐다.
Snakemake DAG 덕분에 임계값만 바꿔도 바뀐 룰부터만 재실행된다 (parquet부터 다시 만들 필요 없음).

---

## 파일 구조

```
base-mod-known-mods-analysis/
├── README.md
├── Snakefile                          # 전체 워크플로우
├── config.yaml                        # 템플릿 (git 추적용, 직접 실행 불가)
├── config_r84285_pilot.yaml           # 파일럿 실행 설정
├── envs/
│   └── python_analysis.yaml           # conda 환경 (duckdb/scipy/statsmodels/matplotlib/bedtools)
├── scripts/
│   ├── chrom_utils.py                 # 염색체 offset 계산 공통 유틸
│   ├── filter_significant_sites.py    # 그룹별 커버리지 + 델타 임계값 필터
│   ├── genome_overview.py             # genome-wide 평균 |델타| manhattan-style 개요
│   ├── stats_test.py                  # control vs drug_a 사이트별 유의성 검정 (G-test+FDR)
│   ├── manhattan_pvalue_plot.py       # -log10(q) manhattan plot
│   ├── gene_annotation.py             # q-value 상위 N개 사이트 → 가장 가까운 유전자
│   ├── rescue_scatter.py              # drug_ab rescue 효과 산점도
│   └── delta_histograms.py            # 델타 분포 히스토그램
└── output/
    └── {experiment}/                  # 실행 결과
```

---

## 통계 검정에 대한 중요한 주의사항

`stats_test.py`는 이름과 달리 **beta-binomial이 아니라 벡터화 G-test(우도비 카이제곱)**를 쓴다.
이유: 이 파일럿은 그룹당 BAM이 1개뿐이라 replicate가 없다. DSS 같은 진짜 beta-binomial
방법론은 그룹 간(replicate 간) 분산을 추정해 과대산포를 보정하는데, replicate가 1개면
그 분산을 추정할 방법이 없다. 대신 modkit valid_coverage/percent_modified에서
modified/unmodified read count를 복원해 control vs drug_a 2×2 분할표에 대한 G-test를
전 사이트에 numpy로 벡터화 계산한다. read-count 수준의 과대산포는 반영하지만
생물학적 replicate 변동은 반영하지 못한다는 한계가 있다.

**본 분석에서 replicate(그룹당 BAM 2개 이상)가 생기면** `stats_test.py`를 진짜
beta-binomial/DSS 방식으로 교체하는 걸 권장한다 (R `DSS` 패키지 또는
`statsmodels`의 beta-binomial GLM 등).

---

## 빠른 시작

### 1. 환경 설치 (최초 1회, snakemake가 자동으로 처리)

```bash
conda activate snakemake_env   # 또는 snakemake 9.x가 설치된 다른 env
```

### 2. 실행

```bash
cd /data_4tb/shared/base-mod-known-mods-analysis
snakemake --cores 8 --use-conda --configfile config_r84285_pilot.yaml
```

특정 결과물만:
```bash
snakemake --cores 8 --use-conda --configfile config_r84285_pilot.yaml \
    output/r84285_pilot/r84285_pilot.manhattan_qvalue.png
```

### 3. 본 분석 추가 시

1. `config_<experiment>.yaml`을 새로 만들거나 `config_r84285_pilot.yaml`에
   `experiments:` 아래 새 실험 키를 추가 (parquet/ref_fai/gtf 경로만 지정하면 됨)
2. 필요하면 `filtering:`/`stats:`/`annotation:` 임계값 조정
3. 재실행 -- 같은 파라미터의 이전 결과는 Snakemake가 재사용함

---

## 산출물 설명

| 파일 | 내용 |
|------|------|
| `{e}.significant_known_mods.tsv` | 그룹별 커버리지+델타 임계값을 만족하는 유의 사이트 전체 |
| `{e}.manhattan_5mC_delta.png` | genome-wide 평균 \|5mC delta\| 개요 (통계 검정 아님) |
| `{e}.manhattan_5hmC_ratio_delta.png` | genome-wide 평균 \|5hmC ratio delta\| 개요 |
| `{e}.manhattan_qvalue.png` | -log10(q) manhattan plot (G-test+FDR 기반, 진짜 유의성) |
| `{e}.rescue_scatter.png` | drug_a 변화 vs drug_ab에서의 되돌림(rescue) 산점도 |
| `{e}.delta_histograms.png` | 델타 분포 (임계값 타당성 확인용) |
| `{e}.top_hits_annotated.tsv` | q-value 상위 N개 사이트 + 가장 가까운 유전자/거리 |

# data/ — git에 올린 파일과 출처 · 라이선스

`data/`는 기본으로 git에서 빼고(`.gitignore`), 재배포가 허용된 공개 자료와 그 파생 표만 올린다 (2026-12-17).
나머지(발현 행렬, 슬라이드, METABRIC · Rueda, SEQUOIA · Thennavan 부록)는 `module1_recurrence/data/scripts/*_fetch.py`, `*_download.py`로 받는다.
데이터별 라이선스 판단 근거: `docs/research_datasets_models.md` 0-2, `docs/module1_cohorts_plan.md` 1-5.

| 경로 | 내용 | 출처 · 라이선스 |
|---|---|---|
| `tcga/manifest.csv`, `distant.csv`, `pseudo_rs.csv`, `rna_purity.csv`, `tcga/all/`, `tcga/other/`의 같은 이름 표 | 환자 1행 표 (슬라이드 · RNA 파일 ID, 원격 재발, 유사 RS, RNA 조각 종양 비율) | NCI GDC TCGA-BRCA open access (인용: Grossman et al. *NEJM* 2016), 생존 열은 TCGA-CDR (Liu et al. *Cell* 2018) |
| `tcga/raw/nationwidechildrens.org_clinical_*.txt`, `dx_slides.tsv`, `rnaseq.tsv` | GDC 임상 BCR 파일, 진단 슬라이드 · RNA-seq 파일 목록 | NCI GDC open access |
| `hsi/clinical.xlsx`, `hsi/*.csv` | HistologyHSI-BC-Recurrence 임상 표와 이 모듈의 예측 점수 | TCIA, **CC BY 4.0** (출처: The Cancer Imaging Archive, HistologyHSI-BC-Recurrence, *Sci Data* 2025) |
| `scanb/raw/scanb_clinical_2023-01-13.xlsx`, `scanb/raw/Gene.ID.ann.txt` | SCAN-B 임상 · 유전자 주석 | Staaf et al. 2022, Mendeley Data doi:10.17632/yzxtxn4nmd.3, **CC BY 4.0** |
| `scanb/raw/GSE96058-*_series_matrix.txt.gz` | GEO 샘플 메타데이터 | NCBI GEO GSE96058 |
| `scanb/*.csv` | 위 SCAN-B 자료로 만든 코호트 · 기준선 · 점수 표 | 파생 (CC BY 4.0, 출처 위와 같음) |
| `expr_common_genes.txt` | METABRIC · SCAN-B 공통 유전자 기호 목록 | 유전자 기호만 |

올리지 않은 것: `tcga/grade.csv` · `tcga/raw/thennavan2021_mmc3.xlsx` (Thennavan 2021 Data S2, CC BY-NC-ND 4.0), `sequoia/` (CC BY-NC-ND 4.0), `gene_sets.csv` (SEQUOIA 부록의 유전자 목록 포함), `metabric/` 전부 (cBioPortal · Rueda 부록, 재배포 조건 표기 없음), `tcga/raw/TCGA-CDR-SupplementalTableS1.xlsx` (원본 부록 대신 쓴 열만 manifest에), 발현 행렬 · 슬라이드 · 썸네일 (용량).

`local/c2_db/` (git에 있음): 재발 점수 모델(`models.joblib`, TCGA H&E 특징으로 학습)과 TCGA 슬라이드 513장 평균 벡터(`tcga_means.npz`, H-optimus-0 Apache 2.0). 시작용 DB를 다시 만들 때 쓴다 (`c2_report_db init` · `import-tcga`).

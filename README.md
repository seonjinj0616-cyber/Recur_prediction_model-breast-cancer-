# Recur_prediction_model-breast-cancer- — H&E 기반 원격 재발 위험 (모듈 1)

수술 H&E 슬라이드 → H&E로 읽히는 재발 유전자 272개 → **10년 원격 재발 확률** (저 < 5% / 중 5–10% / 고 ≥ 10%) + 유전자 설명 그림.
선행항암을 받지 않은 HR+/HER2− 조기 유방암 대상, Oncotype DX 검사 전 선별용 **연구 추정치**입니다 (Oncotype 결과가 아니며, 진단 · 처방에 쓰지 않습니다).

통합 화면 [breast-cancer-multimodal-cdss](https://github.com/Br-CDSS-Konyang-University-bootcamp/breast-cancer-multimodal-cdss)의 `modules/recurrence/`가 이 레포를 그대로 가져다 씁니다 (git subtree). **화면에서 결과만 보려면 통합 레포만 받으면 됩니다** (시작용 DB가 거기 들어 있음).
이 레포는 모델을 만들고 리포트 DB를 다시 만드는 곳입니다.

## 받자마자 되는 것 / 따로 필요한 것

| 하는 일 | 받자마자 | 필요한 것 |
|---|---|---|
| 시험 (`pytest`) | 됨 | 아래 기본 패키지 |
| 리포트 DB 만들기 (TCGA 가상 환자 423명 결과) | 됨 | 기본 패키지 + 처방 레포의 `source_map.csv` (아래 "빠른 시작") |
| 새 환자 슬라이드 분석 (`c2_report_db add`) | 안 됨 | GPU 권장, `torch` · `timm` · `openslide` · `h5py`, H-optimus-0 가중치 |
| 모델을 처음부터 다시 학습 · 평가 | 안 됨 | 원천 데이터 받기 (스크립트 있음) + GPU 서버 (아래 "처음부터 다시 만들기") |

## 설치

파이썬 3.11 이상 (팀은 conda 환경 `team_project`, 파이썬 3.14).

```powershell
python -m pip install numpy pandas matplotlib scikit-learn joblib lifelines pytest
```

conda를 쓰면 `conda install -n team_project -c conda-forge numpy pandas matplotlib scikit-learn joblib lifelines pytest`.

## 빠른 시작: 리포트 DB 만들기

모든 명령은 이 레포 최상위에서 실행합니다. 가상 환자 번호(VH-T…) ↔ TCGA 대응표는 처방 레포
[prescription_model_breast_cancer](https://github.com/Br-CDSS-Konyang-University-bootcamp/prescription_model_breast_cancer)의
`data/virtual_hospital/local/source_map.csv`에 있습니다 (git에 있음). 두 레포를 같은 상위 폴더에 받았다고 가정합니다.

```powershell
python -m pytest
```

```powershell
python -m module1_recurrence.models.scripts.c2_report_db init --db local/recurrence.db --models local/c2_db/models.joblib
```

```powershell
python -m module1_recurrence.models.scripts.c2_report_db import-tcga --db local/recurrence.db --source_map ../prescription_model_breast_cancer/data/virtual_hospital/local/source_map.csv --means local/c2_db/tcga_means.npz
```

```powershell
python -m module1_recurrence.models.scripts.c2_report_db agree --db local/recurrence.db --pseudo_rs data/tcga/pseudo_rs.csv
```

```powershell
python -m module1_recurrence.models.scripts.c2_report_db show --db local/recurrence.db --patient VH-T0003
```

`import-tcga`가 `results 423 (tcga_cv)`를 출력하면 됩니다. `local/recurrence.db`는 git에 올라가지 않습니다.
통합 화면에 넣을 시작용 DB는 `c2_report_db seed --db local/recurrence.db --out <통합 레포>/modules/recurrence/db/recurrence.db`로 만듭니다.
명령 전체와 DB 표 설명: [`module1_recurrence/models/scripts/c2_report_db.py`](module1_recurrence/models/scripts/c2_report_db.py) 맨 위.

## 새 환자 슬라이드 분석 (선택)

```powershell
python -m module1_recurrence.models.scripts.c2_report_db add --db local/recurrence.db --patient VH-X0001 --slide 슬라이드.svs
```

- 패키지: `python -m pip install h5py openslide-python openslide-bin timm torch huggingface_hub` (GPU는 https://pytorch.org 에서 CUDA에 맞는 torch)
- 가중치: Hugging Face에서 `bioptimus/H-optimus-0` 이용 동의 → `hf auth login` (처음 한 번)
- 시간: GPU 약 5분, CPU 약 1~7시간 (`--fp32 --batch_size 8` 권장)
- 특징 파일이 이미 있으면 `--features 특징.h5`로 넣습니다.

## 폴더 구조

```
module1_recurrence/
  data/scripts/       원천 데이터 받기 · 정리 (GDC TCGA, METABRIC, SCAN-B, HistologyHSI, 슬라이드 QC)
  labels/scripts/     유사 RS(Oncotype 21-gene 공식), 원격 재발 연관 유전자(R 목록)
  features/scripts/   슬라이드 → 타일 → H-optimus-0 특징 (GPU 서버)
  models/scripts/     H&E → 유전자(P 목록), 재발 점수(C2) 학습 · 평가 · 보정, 환자 리포트 (c2_report*)
  scripts/            코호트 정의, 분할, 학습 · 평가 공용
  tests/              시험
data/                 재배포가 허용된 공개 자료와 파생 표만 (출처 · 라이선스: data/README.md)
local/c2_db/          리포트 모델(models.joblib)과 TCGA 슬라이드 평균 벡터(tcga_means.npz) — 리포트 DB 재료
outputs/module1/      평가 결과 표 · 그림
docs/                 코호트 · 단계 설계(module1_cohorts_plan.md), 데이터 조사 문서
```

## 처음부터 다시 만들기 (담당자)

git에 없는 것: 발현 행렬, 슬라이드, 슬라이드 특징(`.h5`), METABRIC · SEQUOIA · Thennavan 부록 (라이선스 또는 용량).
모두 스크립트로 다시 받습니다.

- **RNA 갈래 (일반 PC)**: `external_fetch --expression` → `external_cohort` → `expression` → `pseudo_rs_prognosis` → `r_genes` → `baselines`
- **H&E 갈래**: `gdc_fetch` → `manifest` → `slide_qc` (일반 PC) → `slide_download` → `features.scripts.run_batch` (GPU 서버)

순서 · 입출력 · 어느 컴퓨터에서 돌리는지는 [`docs/module1_cohorts_plan.md`](docs/module1_cohorts_plan.md) 7장 "실행 순서"에 있습니다.
명령은 모두 `python -m module1_recurrence.<폴더>.scripts.<이름>` 꼴이고, 옵션은 각 스크립트 맨 위 설명에 있습니다.

## 데이터 · 라이선스

- TCGA-BRCA: NCI GDC open access (인용 Grossman et al. *NEJM* 2016, 생존 Liu et al. *Cell* 2018)
- SCAN-B: CC BY 4.0 (Staaf et al. 2022) · HistologyHSI-BC-Recurrence: TCIA CC BY 4.0
- METABRIC · SEQUOIA · Thennavan 부록: 재배포하지 않고 받는 코드만 올립니다
- H-optimus-0: Apache 2.0

파일별 출처는 [`data/README.md`](data/README.md).

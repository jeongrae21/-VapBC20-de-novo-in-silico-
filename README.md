# -VapBC20-de-novo-in-silico-
연구제안서 작성에 사용한 AI 디버깅 기록 및 작성 코드 업로드

# VapC20 De Novo Binder Design (`Rv2549c` / `Rv2550c`)

결핵균(*Mycobacterium tuberculosis*) 제2형 독소–항독소(TA) 시스템 **VapBC20**에서 촉매 활성 부위(`Asp5, Glu43, Asp98, Asp117`)와 23S rRNA SRL 결합면(`avoid_all` 60개 잔기)을 피하면서, 자연계 항독소 **VapB20** 결합만 입체적으로 차단하는 **전략 A-1(외곽 차단)** *in silico* 설계·검증 저장소입니다.

## Repository Structure

```text
vapc20-binder-design/
├── README.md
├── docs/
│   └── AI_debugging_log.md                # 오류 진단·수정 전후·검증 결과 기록
├── scripts/
│   ├── 01_analyze_vapc20_hotspot.pml      # PyMOL 계면 추출, Avoid/Hotspot 확정, 시각화
│   ├── 02_filter_rfdiffusion_backbones.pml # 5WZF 동종이합체 충돌 및 65개 백본 일괄 필터링
│   ├── 03_verify_af3_poses.pml            # AF3 2자 재예측 poseR·충돌·미세 원자쌍 검증
│   ├── 04_run_prodigy_batch.bat           # Windows PRODIGY 일괄 실행 배치 스크립트
│   ├── 05_make_sim_mst_csv.py             # PRODIGY Kd 기반 가상 MST 1:1 CSV 생성기
│   ├── check_step2.py                     # (로컬 추가) Step 2 오브젝트·서열·pLDDT 점검
│   ├── relax_openmm.py                    # (로컬 추가) OpenMM CPU 에너지 최소화
│   └── analyze_vapbc20.py                 # (로컬 추가) 보고서용 통계·시각화 스크립트
└── results/
    ├── prodigy_out/                       # PRODIGY 출력 .txt 4건 (로컬 추가)
    └── figures/                           # PyMOL 계면 지도 및 분석 그래프 (로컬 추가)
```

## Pipeline Overview

1. **표적 예측 & 대조 (AF3 → PyMOL):** VapC20(131 aa, 동종이합체 PDB `5WZF`/`5WZ4`) + $\text{Mg}^{2+}$ 및 VapC20–VapB20(73 aa) 복합체 예측, `avoid_all` 60개 잔기(촉매·포켓 52개 + `avoid_srl` 11개, 중복 제외) 확정
2. **De novo 설계 (RFdiffusion3 → ProteinMPNN → AF3):** 동종이합체 충돌 없는 **Track A(13–16)** 중심 65개 백본(`trackA_v2` 40 + `trackA_tight` 25) 생성 → 40개 서열 배정(자유 Cys 제거) → AF3 2자 재예측 및 3자 경쟁 검증
3. **합리적 개량 (PyMOL Mutagenesis):** `trackA_tight_0001_id4`의 노출 소수성 잔기 `W36` 제거 및 경계 거리 완화를 위한 `E33Q/W36R` 설계 (`E33–K24` 거리 `2.36 → 3.01 Å`)
4. **물리적 정제 & 평가 (OpenMM → PRODIGY):** CPU 환경(`implicit/gbn2.xml`, 1차 150회 + 2차 150회 완화) 정제 후 25.0 °C 기준 결합 자유에너지($\Delta G$) 및 예측 $K_d$ 산출

## Key Quantitative Summary

### AF3 2-Chain Re-prediction & PyMOL Clash Check

| 후보 ID | ipTM / pTM | tgtR / poseR (Å) | dSelf / dAvoid (Å) | dCat / dMg (Å) | vb / dm / hs4 | avoid4A | 판정 |
| --- | :---: | :---: | :---: | :---: | :---: | --- | --- |
| `af_v2_0015_id5` | 0.91 / 0.93 | 0.41 / 0.82 | 2.55 / 4.21 | 10.44 / 17.19 | 114 / 0 / 26 | `[]` | 1순위 통과 |
| `af_v2_0015_id1` | 0.89 / 0.93 | 0.41 / 0.87 | 2.37 / 4.14 | 10.38 / 17.15 | 116 / 1 / 27 | `[]` | 2순위 통과 (dm=1 확인) |
| `af_tight_0001_id8` | 0.83 / 0.91 | 0.37 / 1.26 | 2.61 / 3.86 | 9.14 / 15.46 | 145 / 0 / 10 | TRP9, LYS24 | 예비 통과 |
| `af_tight_0001_id4` | 0.89 / 0.93 | 0.34 / 1.25 | 2.26 / 2.36 | 9.01 / 15.50 | 161 / 0 / 22 | TRP9, LYS24 | 조건부 (E33Q/W36R 개량) |
| `af_v2_0014_id2` | 0.67 / 0.85 | 0.43 / 25.39 | 2.51 / 1.84 | 7.62 / 13.43 | 80 / 7 / 7 | TRP9, LYS30, ARG64 | 탈락 |

### PRODIGY Binding Affinity (Post-OpenMM Relax, 25.0 °C)

| 복합체 ID | ICs | ΔG (kcal/mol) | ΔΔG vs Baseline | 예측 Kd (M) | Baseline 대비 배수 |
| --- | :---: | :---: | :---: | :---: | :---: |
| `baseline_vapc_vapb` | 127 | -12.0 | 0.0 | 1.60e-09 | 1.0× |
| `v2_0015_id1` | 77 | -7.6 | +4.4 | 2.69e-06 | 1,679.7× |
| `v2_0015_id5` | 76 | -7.3 | +4.7 | 4.46e-06 | 2,786.9× |
| `id4_E33Q_W36R` | 66 | -6.1 | +5.9 | 3.38e-05 | 21,121.8× |

* **3자 경쟁 검증 결과:** 상위 4종 모두 패배(VapC20–VapB20 접촉 88.0–97.8% 잔존, ipTM 49–90% 하락). `iface_4A` dSASA(`1,116.2 Å²`) 중 핵심 극성·염다리 `42.6%`(`475.1 Å²`)가 `avoid_all`에 편중된 구조적 병목이 주원인.
* **주의:** PRODIGY는 $\text{Mg}^{2+}$, 23S rRNA, 물 매개 수소결합을 정밀 반영하지 못하므로 절대 $K_d$가 아닌 상대 순위로 해석해야 함. `mst_sim_data/`는 **실측값이 아닌 시뮬레이션(Simulated) 데이터**임.

## How to Reproduce

```bash
# 1) PyMOL 분석 (VapC20+Mg 파일명을 mg_file, VapC20+VapB20를 comp_file로 지정 후 실행)
pymol @scripts/01_analyze_vapc20_hotspot.pml
# -> 5WZF 로드 및 RFdiffusion3 결과 로드 후:
pymol @scripts/02_filter_rfdiffusion_backbones.pml
pymol @scripts/03_verify_af3_poses.pml

# 2) OpenMM 완화 (로컬 relax_openmm.py 실행 후) -> PRODIGY 일괄 계산
conda activate prodigy_env
scripts\04_run_prodigy_batch.bat

```

## Notes & Pending Additions

# -VapBC20-de-novo-in-silico-
연구제안서 작성에 사용한 AI 디버깅 기록 및 작성 코드 업로드

# VapC20 De Novo Binder Design (`Rv2549c` / `Rv2550c`)

결핵균(*Mycobacterium tuberculosis*) 제2형 독소–항독소(TA) 시스템 **VapBC20**에서 촉매 활성 부위(`Asp5, Glu43, Asp98, Asp117`)와 23S rRNA SRL 결합면(`avoid_all` 60개 잔기)을 피하면서, 자연계 항독소 **VapB20** 결합만 입체적으로 차단하는 **전략 (외곽 차단)** *in silico* 설계·검증 저장소입니다.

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


# AI Debugging & Code Audit Log

본 문서는 VapC20 외곽 차단 바인더 *in silico* 설계 파이프라인 구축 과정에서 AI 협업으로 진단·수정한 **코드 오류, 생물학적/구조적 판정 결함, 환경·문법 오류 및 통계 편향**을 재현·검증 가능하도록 요약한 기록입니다.

---

## 1. PyMOL 전처리 스크립트 안정화 (`check_step2.py`)

* **발견된 문제:**
  1. 오브젝트 존재 여부 확인 누락으로 `Selector-Error` 발생 가능
  2. 선택 결과가 비어 있을 때 인덱싱으로 `IndexError` 발생 가능
  3. 선택 조건에 `polymer.protein` 제한 누락(이온/비단백질 혼입 위험)
  4. 서열 불일치와 잔기 번호 밀림(offset)을 구분하지 못함
  5. 콘솔에 `def` 블록을 연속 붙여넣을 때 파싱 실패 위험
* **수정 및 검증:** 오브젝트 사전 검사(`if obj not in cmd.get_names("objects")`), 빈 리스트 가드, `polymer.protein` 명시, 서열/번호 대조 분리 출력, 단일 블록 실행 구조로 개편하여 안정적으로 체인·원자수·pLDDT 점검 완료.

---

## 2. SRL 회피 구역(`avoid_srl`) 판정 및 극성 결합 필터 교정

* **2-1. 라벨 미표시 오류:**
  * **원인:** `CA` 원자가 단백질 내부에 매몰되어 라벨이 표면에 가려짐.
  * **수정:** 측쇄 끝단 극성 원자(`CZ`, `NZ`, `NE2`) 기준 지정 + `label_position` 조정으로 가시성 확보.
* **2-2. 시점 오인으로 인한 `LYS30` 누락:**
  * **원인:** 2번/5번 시점 판정 오인으로 SRL 결합 후보 잔기인 `LYS30`이 제외 구역에서 빠져 있었음.
  * **수정:** `avoid_srl` 목록에 `LYS30` 추가 (`10개 → 11개`: `19, 24, 25, 30, 50, 51, 64, 70, 92, 106, 129`), `avoid_all` 총 60개 잔기로 확정.
* **2-3. 극성 결합 필터 탄소 혼입 및 가짜 수소결합 제거:**
  * **원인:** PyMOL `find_pairs(..., mode=1)` 사용 시 탄소(C) 원자가 극성 후보로 혼입되어 `GLY16`, `ALA62`가 가짜 극성 후보로 분류됨. 또한 `GLY13.O–PHE54.O (3.34 Å)`는 백본 카보닐 산소 간 근접으로 실제 수소결합 불가.
  * **수정:** `elem N+O` 및 `mode=0`으로 엄격 제한해 `GLY16`, `ALA62`를 비극성으로 정정하고, `O–O` 근접을 수동 검증에서 제외. 진짜 `GLY13` 수소결합 후보(`SER53.N 3.08 Å`, `GLY52.N 3.34 Å`, `PHE54.N 3.40 Å`)만 유지.
* **2-4. 경계 및 저신뢰도 접촉 주의점 식별:**
  * `d_srl = 1.34 Å`가 나온 5개 잔기(`ALA18, HIS20, CYS52, ILE63, VAL69`)는 서열상 바로 옆 `avoid_srl` 잔기(`ARG19, ARG51, ARG64, ARG70`)와의 **펩타이드 결합(`C–N`) 거리**임을 규명 → 직접 Hotspot에서 배제(`hotspot_caution`).
  * `THR67`의 `vapb` 접촉 최저 pLDDT `67.3`은 `ASP45`(92.9)가 아닌 인접 유연 구간(`GLN41`) 스침임을 식별.

---

## 3. 동종이합체(`5WZF`) 충돌 및 `avoid` 버퍼 진단 (RFdiffusion3)

* **발견된 문제:** 단량체 모델 기준으로 선정한 Track B(`56, 59, 67`)가 실제 결정 구조(`5WZF`) 기준 **8/8 전원 반대 서브유닛 충돌**(`dimer=1~36`). 또한 초기 16개 백본 전원이 `avoid ≥ 1`로 엄격 기준 탈락.
* **원인 진단:** `avoid_all`이 131 aa 중 60개 잔기를 차지하고 Hotspot과 최인접 `avoid_srl` 거리가 약 `5.9~7.3 Å`에 불과해, `5.0 Å` 버퍼를 걸면 정상 밀착 바인더도 경계 스침으로 탈락함.
* **수정 및 검증:**
  * Track B 배제, `dimer=0` (8/8)인 **Track A(`13–16`)**로 단일화.
  * 거리 기준을 `3.5 / 4.0 / 5.0 Å` + 촉매 핵심 4잔기 `8.0 Å`로 세분화하여 `trackA_v2`(40개) + `trackA_tight`(25개) 총 65개 백본 일괄 채점 → ProteinMPNN(40개 서열, `v2_0015`의 자유 시스테인 `C39` 포함 전원 `C=0` 확인) 및 AF3 재예측 성공.

---

## 4. Miniconda 환경 점검 및 OpenMM 정체 진단

* **4-1. `freesasa.__version__` `AttributeError`:**
  * **진단:** 설치 실패가 아니라 해당 패키지가 `__version__` 속성을 제공하지 않는 문제. `conda list freesasa`로 정상 설치 확인.
* **4-2. `relax_openmm.py` 무출력 정체 현상:**
  * **증상:** CPU `71.5%`, 메모리 `94%` 점유 상태에서 콘솔 출력이 멈춘 것처럼 보임.
  * **원인:** GPU 없는 CPU 환경에서 `implicit/gbn2.xml` 기반 `1,000 + 2,000 = 3,000`회 반복을 중간 출력 없이 수행했고, Windows CMD의 빠른 편집 모드(`Select`) 클릭 시 일시정지 위험도 존재.
  * **수정:** 단계별 실시간 `log(msg)` 출력 및 경과 시간 로깅 추가, CPU 충돌 해소 목적에 맞춰 `1차 150회 + 2차 150회`(50회 단위 출력) 경량 버전으로 교체 → 4종 모두 `[DONE]` 완료.

---

## 5. Windows CMD 문법 오류 및 PRODIGY 수식 검증

* **5-1. 배치 파일(`%%F`) vs 직접 실행(`%F`) 혼동:**
  * **원인:** 배치 파일용 `for %%F` 문법을 Anaconda Prompt 명령창에 직접 붙여넣어 실행 실패.
  * **수정:** 명령창 직접 실행 시 `%F`, `.bat` 파일 저장 시 `%%F`로 구분 (`scripts/04_run_prodigy_batch.bat`).
* **5-2. PRODIGY 선형 회귀식 계수 오타 검증 (Vangone & Bonvin, 2015):**
  * **증상:** term-by-term $\Delta\Delta G$ 분해 검증 시 `%NIS_charged` 계수를 `0.3810`으로 대입하자 예측값이 `[-3.44, 1.17, 1.36, 1.77]` kcal/mol로 관측치(`[-12.0, -7.6, -7.3, -6.1]`)와 크게 불일치.
  * **수정:** 실제 PRODIGY 표준 계수 `0.13810`으로 정정 → `[-12.04, -7.65, -7.33, -6.09]` kcal/mol로 실측 출력과 오차 0.09 kcal/mol 이내 일치 확인.

---

# ==============================================================================
# scripts/01_analyze_vapc20_hotspot.pml
# VapC20 촉매 활성부위 / 23S rRNA(SRL) 결합면 / VapB20 계면 분리 및 Hotspot 확정
# 사전 준비: File -> Open으로 아래 두 파일 로드 후 우측 패널에서 이름 변경
#   1) VapC20(monomer) + Mg2+    -> mg_file
#   2) VapC20(monomer) + VapB20  -> comp_file
# 실행: PyMOL 명령창에서 @scripts/01_analyze_vapc20_hotspot.pml
# ==============================================================================

# 0단계. 체인 및 신뢰도(pLDDT) 확인
python
for obj in ["mg_file", "comp_file"]:
    if obj not in cmd.get_names("objects"):
        print("[경고] '%s' 오브젝트가 없습니다. 이름을 확인하세요." % obj)
    else:
        for ch in cmd.get_chains(obj):
            ca_n = cmd.count_atoms("%s and chain %s and name CA" % (obj, ch))
            mg_n = cmd.count_atoms("%s and chain %s and elem Mg" % (obj, ch))
            b_vals = [a.b for a in cmd.get_model("%s and chain %s and name CA" % (obj, ch)).atom]
            b_info = "pLDDT=%.1f~%.1f(평균 %.1f)" % (min(b_vals), max(b_vals), sum(b_vals)/len(b_vals)) if b_vals else "pLDDT=N/A"
            print("%s | chain %s | CA=%d | Mg=%d | %s" % (obj, ch, ca_n, mg_n, b_info))
python end

# 1단계. 구조 정렬 및 개별 오브젝트 분리
python
VAPC_CH_MG   = "A"   # mg_file 안의 VapC20 체인 (환경에 맞게 수정)
VAPC_CH_COMP = "A"   # comp_file 안의 VapC20 체인
VAPB_CH_COMP = "B"   # comp_file 안의 VapB20 체인

res = cmd.align(
    "mg_file and chain %s and polymer.protein" % VAPC_CH_MG,
    "comp_file and chain %s and polymer.protein" % VAPC_CH_COMP
)
print("Align RMSD: %.3f A (aligned atoms: %d)" % (res[0], res[1]))

for o in ["vapc", "vapb", "mg_all"]:
    if o in cmd.get_names("objects"):
        cmd.delete(o)

cmd.create("vapc",   "comp_file and chain %s and polymer.protein" % VAPC_CH_COMP)
cmd.create("vapb",   "comp_file and chain %s and polymer.protein" % VAPB_CH_COMP)
cmd.create("mg_all", "mg_file and elem Mg")

cmd.disable("comp_file")
cmd.disable("mg_file")

print("vapc CA:", cmd.count_atoms("vapc and name CA"), "| chains:", cmd.get_chains("vapc"))
print("vapb CA:", cmd.count_atoms("vapb and name CA"), "| chains:", cmd.get_chains("vapb"))
print("mg_all count:", cmd.count_atoms("mg_all"))

print("촉매 잔기 번호 대조 (ASP5, GLU43, ASP98, ASP117 정상):")
cmd.iterate("vapc and resi 5+43+98+117 and name CA", "print(' ', resn, resi)")
python end

# 2단계. 조건 ① 촉매 활성부위 및 포켓 Mg2+ 검증 (avoid_1_active)
select cat_res, vapc and resi 5+43+98+117
select cat_oxy, cat_res and name OD*+OE*
distance mg_to_cat_oxy, mg_all, cat_oxy, 8.0

python
def euclid(c1, c2):
    return ((c1[0]-c2[0])**2 + (c1[1]-c2[1])**2 + (c1[2]-c2[2])**2)**0.5

mg_atoms = cmd.get_model("mg_all").atom
if not mg_atoms:
    print("[경고] mg_all에 Mg 이온이 없습니다.")
else:
    for i, mg in enumerate(mg_atoms, 1):
        print("\n[Mg #%d: %s:%s%s]" % (i, mg.chain, mg.resn, mg.resi))
        for r in [5, 43, 98, 117]:
            ox = cmd.get_model("vapc and resi %d and name OD*+OE*" % r).atom
            if not ox:
                print("  resi %d: OD/OE 산소 없음 -> 번호 확인 필요" % r)
                continue
            dmin = min(euclid(mg.coord, a.coord) for a in ox)
            state = "직접 배위권" if dmin <= 2.5 else ("물 매개 근접권" if dmin <= 4.5 else "원거리")
            print("  %s%d 산소 최소거리: %.2f A (%s)" % (ox[0].resn, r, dmin, state))
python end

select active_mg, mg_all within 4.5 of cat_oxy
count_atoms active_mg

select active_pocket_12A, byres ((vapc and not elem H) within 12.0 of active_mg)
select avoid_1_active, byres (cat_res or active_pocket_12A)

python
if cmd.count_atoms("active_mg") == 0:
    print("[주의] active_mg=0! 컷오프 조정 또는 cat_res 기준 12.0 A로 대체 필요.")
s1 = set()
cmd.iterate("avoid_1_active and name CA", "s1.add((resv, resn))", space={"s1": s1})
print("avoid_1_active (%d):" % len(s1), ["%s%d" % (n, i) for i, n in sorted(s1)])
python end

# 3단계. 조건 ② 23S rRNA(SRL) 결합면 최종 확정 목록 (LYS30 추가 후 11개)
# (원본 대화의 3단계 정전기/시점 확인 과정을 거쳐 최종 확정된 잔기 번호 반영)
select avoid_2_srl, vapc and resi 19+24+25+30+50+51+64+70+92+106+129

# 4단계. 조건 ③ VapB20 계면 추출 및 엄격 N/O-N/O 필터링·dSASA 정량 평가표
select iface_4A, byres ((vapc and not elem H) within 4.0 of (vapb and not elem H))
select polar_3_5A, byres ((vapc and elem N+O) within 3.5 of (vapb and elem N+O))

select avoid_all, byres (avoid_1_active or avoid_2_srl)
select iface_overlap_avoid, iface_4A and avoid_all
select hotspot_cand_4A, iface_4A and not avoid_all
select hotspot_polar_3_5A, polar_3_5A and not avoid_all

# 시각화 단계 호환 별칭
select avoid_active, avoid_1_active
select avoid_srl, avoid_2_srl
select iface_overlap, iface_overlap_avoid

distance hotspot_polar_lines, (hotspot_cand_4A and elem N+O), (vapb and elem N+O), 3.5, mode=0

python
cmd.set("dot_solvent", 1)
cmd.set("dot_density", 3)

cmd.create("_vc", "vapc and not elem H")
cmd.create("_vb", "vapb and not elem H")
cmd.alter("_vc", "segi='VC'")
cmd.alter("_vb", "segi='VB'")
cmd.create("_cx", "_vc or _vb")
cmd.get_area("_vc", load_b=1, quiet=1)
cmd.get_area("_cx", load_b=1, quiet=1)

sasa_free = {}
for a in cmd.get_model("_vc").atom:
    sasa_free[a.resi_number] = sasa_free.get(a.resi_number, 0.0) + a.b
sasa_comp = {}
for a in cmd.get_model("_cx and segi VC").atom:
    sasa_comp[a.resi_number] = sasa_comp.get(a.resi_number, 0.0) + a.b

def euclid(c1, c2):
    return ((c1[0]-c2[0])**2 + (c1[1]-c2[1])**2 + (c1[2]-c2[2])**2)**0.5

def min_dist(ca, cb):
    if not ca or not cb:
        return -1.0
    return min(euclid(x, y) for x in ca for y in cb)

vc_no = {a.index: a for a in cmd.get_model("vapc and elem N+O").atom}
vb_no = {a.index: a for a in cmd.get_model("vapb and elem N+O").atom}
polar_pairs = []
polar_res = set()
bb_atoms = {"N", "O", "OXT"}

for (m1, i1), (m2, i2) in cmd.find_pairs("vapc and elem N+O", "vapb and elem N+O", mode=0, cutoff=3.5):
    if m1 != "vapc":
        (m1, i1), (m2, i2) = (m2, i2), (m1, i1)
    a1, a2 = vc_no.get(i1), vb_no.get(i2)
    if not a1 or not a2:
        continue
    d = euclid(a1.coord, a2.coord)
    t1 = "BB" if a1.name in bb_atoms else "SC"
    t2 = "BB" if a2.name in bb_atoms else "SC"
    flag = " [충돌주의]" if d < 2.3 else ""
    polar_res.add(a1.resi_number)
    polar_pairs.append((a1.resi_number, "%s%d.%s(%s)" % (a1.resn, a1.resi_number, a1.name, t1),
                        "%s%d.%s(%s)" % (a2.resn, a2.resi_number, a2.name, t2), d, flag))

vb_coords  = [a.coord for a in cmd.get_model("vapb and not elem H").atom]
mg_coords  = [a.coord for a in cmd.get_model("active_mg").atom]
srl_coords = [a.coord for a in cmd.get_model("avoid_2_srl and not elem H").atom]

cand_info = {}
cmd.iterate("hotspot_cand_4A and name CA", "cand_info[resv] = (resn, b)", space={"cand_info": cand_info})

rows = []
for resv, (resn, plddt) in cand_info.items():
    rc = [a.coord for a in cmd.get_model("vapc and not elem H and resi %d" % resv).atom]
    d_vb = min_dist(rc, vb_coords)
    d_mg = min_dist(rc, mg_coords)
    d_srl = min_dist(rc, srl_coords)
    dsasa = sasa_free.get(resv, 0.0) - sasa_comp.get(resv, 0.0)
    is_pol = "Y" if resv in polar_res else "-"
    rows.append((is_pol == "Y", dsasa, resn, resv, plddt, d_vb, is_pol, d_mg, d_srl))

rows.sort(key=lambda r: (r[0], r[1]), reverse=True)
print("\n[hotspot_cand_4A (총 %d개): ③<=4.0A 접촉 & ①·② 비겹침]" % len(rows))
print("RES     | d_vapb(A) | polar(N/O<=3.5A) | dSASA(A^2) | pLDDT | d_mg(A) | d_srl(A)")
for _, dsasa, resn, resv, plddt, d_vb, is_pol, d_mg, d_srl in rows:
    s_mg  = "%.2f" % d_mg  if d_mg >= 0  else "N/A"
    s_srl = "%.2f" % d_srl if d_srl >= 0 else "N/A"
    print("%s%-4d | %9.2f | %16s | %10.1f | %5.1f | %7s | %8s" % (resn, resv, d_vb, is_pol, dsasa, plddt, s_mg, s_srl))

print("\n[hotspot_polar_3_5A 내 엄격 N/O–N/O 극성 결합 후보 쌍]")
cand_ids = set(cand_info.keys())
for resv, s1, s2, d, flag in sorted(polar_pairs):
    if resv in cand_ids:
        print("  %s -- %s : %.2f A%s" % (s1, s2, d, flag))

ov = set()
cmd.iterate("iface_overlap_avoid and name CA", "ov.add((resv, resn))", space={"ov": ov})
print("\n[③과 ①·②가 겹쳐 제외된 잔기 (%d개)]:" % len(ov), ["%s%d" % (n, i) for i, n in sorted(ov)])

for tmp in ["_vc", "_vb", "_cx"]:
    cmd.delete(tmp)
python end

# 6-2단계. 최종 오브젝트 분리 · 시각화 정리 · 파일 저장
print("PATCH_CA_DIST:", [(r1, r2, round(((a.coord[0]-b.coord[0])**2+(a.coord[1]-b.coord[1])**2+(a.coord[2]-b.coord[2])**2)**0.5, 1)) for r1 in [13,14,15,16] for r2 in [56,59,66,67] for a in cmd.get_model("vapc and resi %d and name CA" % r1).atom for b in cmd.get_model("vapc and resi %d and name CA" % r2).atom])
set_color c_1st_purple, [0.58, 0.20, 0.98]
set_color c_2nd_pink, [1.00, 0.68, 0.78]
delete hotspot_1st
delete hotspot_2nd
delete hotspot_caution
create hotspot_1st, vapc and resi 13+14+15+67
create hotspot_2nd, vapc and resi 12+16+27+56+59+66
create hotspot_caution, vapc and resi 17+18+20+48+52+60+62+63+68+69
hide everything, vapc or vapb or active_mg or hotspot_1st or hotspot_2nd or hotspot_caution
show cartoon, vapc or vapb
show surface, vapc
set transparency, 0.55, vapc
set cartoon_transparency, 0.55, vapb
color gray85, vapc
color skyblue, vapb
color salmon, avoid_active
color tv_red, cat_res
color marine, avoid_srl and not avoid_active
color orange, iface_overlap
show sticks, cat_res or avoid_srl or iface_overlap
show spheres, active_mg
color magenta, active_mg
show sticks, hotspot_1st
set stick_radius, 0.30, hotspot_1st
show surface, hotspot_1st
set transparency, 0.15, hotspot_1st
set surface_color, c_1st_purple, hotspot_1st
color c_1st_purple, hotspot_1st
show sticks, hotspot_2nd
set stick_radius, 0.22, hotspot_2nd
show surface, hotspot_2nd
set transparency, 0.25, hotspot_2nd
set surface_color, c_2nd_pink, hotspot_2nd
color c_2nd_pink, hotspot_2nd
show sticks, hotspot_caution
color wheat, hotspot_caution
disable hotspot_caution
delete hbond_top
distance hbond_top, (hotspot_1st or hotspot_2nd) and elem N+O, vapb and elem N+O, 3.5, mode=2
color cyan, hbond_top
hide labels, all
label hotspot_1st and name CA, "%s%s" % (resn, resi)
label hotspot_2nd and name CA, "%s%s" % (resn, resi)
set label_color, white, hotspot_1st
set label_color, pink, hotspot_2nd
set label_outline_color, black
set label_size, 15
set float_labels, on
zoom hotspot_1st or hotspot_2nd or avoid_all or active_mg, buffer=5

pwd
save vapc20_final_hotspot.pse
save vapc_only.pdb, vapc
save vapc_only.cif, vapc
save vapc20_vapb20_complex.pdb, vapc or vapb
save vapc20_vapb20_complex.cif, vapc or vapb
save vapc_active_mg.pdb, vapc or active_mg
print("TXT_SAVED:", [(f.write("VapC20 Hotspot/Avoid Summary\n" + "\n".join("%s: %s" % (k, ["%s%d" % (n, i) for i, n in sorted(set((a.resi_number, a.resn) for a in cmd.get_model(k + " and name CA").atom))]) for k in ["cat_res", "avoid_active", "avoid_srl", "avoid_all", "iface_4A", "iface_overlap", "hotspot_1st", "hotspot_2nd", "hotspot_caution"]) + "\n"), f.close())[0] for f in [open("vapc20_hotspot_avoid.txt", "w")]])
png vapc20_hotspot_overview.png, width=1600, height=1200, dpi=300, ray=1

# ==============================================================================
# scripts/02_filter_rfdiffusion_backbones.pml
# 전제: vapc20_final_hotspot.pse 세션에 trackA_v2, trackA_tight PDB가 로드된 상태
# ==============================================================================

# 1) 5WZF 동종이합체 기준 정렬 및 Track A/B 충돌 점검
fetch 5WZF
print("5WZF chains:", cmd.get_chains("5WZF"))
super 5WZF and chain A and polymer.protein, vapc
select dimer_ov_A, (vapc and resi 13+14+15+16) within 4.0 of (5WZF and not chain A and polymer.protein)
select dimer_ov_B, (vapc and resi 56+59+66+67) within 4.0 of (5WZF and not chain A and polymer.protein)
count_atoms dimer_ov_A
count_atoms dimer_ov_B

# 2) State 분리 · 개수 · 정렬 RMSD 확인
split_states trackA_v2
disable trackA_v2
split_states trackA_tight
disable trackA_tight
print("COUNTS (v2/tight):", len([n for n in cmd.get_names("objects") if n.startswith("trackA_v2_")]), len([n for n in cmd.get_names("objects") if n.startswith("trackA_tight_")]))
print("RMSD_MAX:", round(max([cmd.super(n + " and chain A and polymer.protein", "vapc")[0] for n in sorted(cmd.get_names("objects")) if n.startswith(("trackA_v2_", "trackA_tight_"))] or [-1]), 2))

# 3) 65개 통합 채점 (T0 주력 / T1 보조 / T2 탈락) - 상위 30개 출력
print("\n".join(["T%d %s | s=%d a35=%d a40=%d a50=%d c8=%d mg=%d vb=%d d35=%d d40=%d hs3=%d hs4=%d | %s" % r for r in sorted([(0 if (s==0 and a40==0 and c8==0 and mg==0 and d40==0 and vb>=80 and hs4>=25) else (1 if (s==0 and a40==0 and c8==0 and mg==0 and d40==0 and vb>=1) else 2), n, s, a35, a40, a50, c8, mg, vb, d35, d40, hs3, hs4, near) for n in sorted(cmd.get_names("objects")) if n.startswith(("trackA_v2_", "trackA_tight_")) for b in ["(%s and chain B and polymer.protein and not elem H)" % n] for s in [cmd.count_atoms("%s within 2.3 of (%s and chain A and polymer.protein and not elem H)" % (b, n))] for a35 in [cmd.count_atoms("%s within 3.5 of (avoid_all and not elem H)" % b)] for a40 in [cmd.count_atoms("%s within 4.0 of (avoid_all and not elem H)" % b)] for a50 in [cmd.count_atoms("%s within 5.0 of (avoid_all and not elem H)" % b)] for c8 in [cmd.count_atoms("%s within 8.0 of (vapc and resi 5+43+98+117 and not elem H)" % b)] for mg in [cmd.count_atoms("%s within 10.0 of active_mg" % b)] for vb in [cmd.count_atoms("%s within 3.5 of (vapb and not elem H)" % b)] for d35 in [cmd.count_atoms("%s within 3.5 of (5WZF and not chain A and polymer.protein and not elem H)" % b)] for d40 in [cmd.count_atoms("%s within 4.0 of (5WZF and not chain A and polymer.protein and not elem H)" % b)] for hs3 in [cmd.count_atoms("%s within 4.5 of (vapc and resi 13+14+15 and not elem H)" % b)] for hs4 in [cmd.count_atoms("%s within 4.5 of (vapc and resi 13+14+15+16 and not elem H)" % b)] for near in [sorted(set((a.resi_number, a.resn) for a in cmd.get_model("(byres ((avoid_all and not elem H) within 5.0 of %s)) and name CA" % b).atom))], key=lambda x: (x[0], x[4], x[5], x[10], -x[8], -x[12]))[:30]))

# ==============================================================================
# scripts/03_verify_af3_poses.pml
# 전제: vapc20_final_hotspot.pse 세션에 AF3 재예측 .cif 5개 및 설계 원본 백본 3개 로드
# ==============================================================================

python
from pymol import cmd
import math

pairs = [
    ("af_v2_0015_id5",    "trackA_v2_0015"),
    ("af_v2_0015_id1",    "trackA_v2_0015"),
    ("af_tight_0001_id4", "trackA_tight_0001"),
    ("af_tight_0001_id8", "trackA_tight_0001"),
    ("af_v2_0014_id2",    "trackA_v2_0014"),
]

def min_dist_capped(sel1, sel2, cap):
    s1 = "(%s) within %.1f of (%s)" % (sel1, cap, sel2)
    s2 = "(%s) within %.1f of (%s)" % (sel2, cap, sel1)
    m1 = cmd.get_model(s1).atom
    m2 = cmd.get_model(s2).atom
    if not m1 or not m2:
        return None
    d2 = min((x.coord[0]-y.coord[0])**2 + (x.coord[1]-y.coord[1])**2 + (x.coord[2]-y.coord[2])**2 for x in m1 for y in m2)
    return d2**0.5

def fmt(val, cap):
    return "%.2f" % val if val is not None else ">%.1f" % cap

def ca_coords(sel):
    atoms = sorted(cmd.get_model(sel).atom, key=lambda at: (at.resi_number, at.resi))
    return [at.coord for at in atoms]

def raw_rmsd(c1, c2):
    if not c1 or len(c1) != len(c2):
        return None
    return math.sqrt(sum((a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2 for a, b in zip(c1, c2)) / len(c1))

objs = set(cmd.get_names("objects"))

for des in sorted(set(d for _, d in pairs)):
    if des in objs:
        cmd.super(des + " and chain A and polymer.protein", "vapc")

has_dimer = "5WZF" in objs
if has_dimer:
    cmd.super("5WZF and chain A and polymer.protein", "vapc")

for af, des in pairs:
    if af not in objs:
        print(af, "-> 현재 세션에 없음")
        continue
    t_rmsd = cmd.super(af + " and chain A and polymer.protein", "vapc")[0]
    b = "(%s and chain B and polymer.protein and not elem H)" % af
    a = "(%s and chain A and polymer.protein and not elem H)" % af

    if des in objs:
        pr = raw_rmsd(ca_coords(af + " and chain B and name CA"), ca_coords(des + " and chain B and name CA"))
        pose_str = "%.2f" % pr if pr is not None else "LEN_ERR"
    else:
        pose_str = "NO_DES"

    d_self = min_dist_capped(b, a, 3.5)
    d_avoid = min_dist_capped(b, "avoid_all and not elem H", 6.0)
    d_cat = min_dist_capped(b, "vapc and resi 5+43+98+117 and not elem H", 15.0)
    d_mg = min_dist_capped(b, "active_mg", 25.0)
    vb = cmd.count_atoms("%s within 3.5 of (vapb and not elem H)" % b)
    hs4 = cmd.count_atoms("%s within 4.5 of (vapc and resi 13+14+15+16 and not elem H)" % b)
    dm = cmd.count_atoms("%s within 4.0 of (5WZF and not chain A and polymer.protein and not elem H)" % b) if has_dimer else -1
    near4 = sorted(set((at.resi_number, at.resn) for at in cmd.get_model("(byres ((avoid_all and not elem H) within 4.0 of %s)) and name CA" % b).atom))
    print("%s | tgtR=%.2f poseR=%s | dSelf=%s dAvoid=%s dCat=%s dMg=%s | vb=%d dm=%d hs4=%d | avoid4A=%s" % (
        af, t_rmsd, pose_str, fmt(d_self, 3.5), fmt(d_avoid, 6.0), fmt(d_cat, 15.0), fmt(d_mg, 25.0), vb, dm, hs4, near4
    ))

# 미세 경계 쟁점 원자쌍 상세 점검
def report_pairs(label, sel1, sel2, cutoff):
    m1 = cmd.get_model("(%s) within %.1f of (%s)" % (sel1, cutoff, sel2)).atom
    m2 = cmd.get_model("(%s) within %.1f of (%s)" % (sel2, cutoff, sel1)).atom
    pairs_out = []
    for a in m1:
        for b in m2:
            d = ((a.coord[0]-b.coord[0])**2 + (a.coord[1]-b.coord[1])**2 + (a.coord[2]-b.coord[2])**2)**0.5
            if d <= cutoff:
                pairs_out.append((round(d, 2), "%s:%s%s.%s" % (a.chain, a.resn, a.resi, a.name), "%s:%s%s.%s" % (b.chain, b.resn, b.resi, b.name)))
    pairs_out.sort()
    print("[%s] count=%d | closest=%s" % (label, len(pairs_out), pairs_out[:8]))

report_pairs("v2_0015_id1 vs 5WZF_other", "af_v2_0015_id1 and chain B and polymer.protein and not elem H", "5WZF and not chain A and polymer.protein and not elem H", 4.0)
report_pairs("tight_0001_id4 vs avoid_all", "af_tight_0001_id4 and chain B and polymer.protein and not elem H", "avoid_all and not elem H", 4.0)
report_pairs("tight_0001_id8 vs avoid_all", "af_tight_0001_id8 and chain B and polymer.protein and not elem H", "avoid_all and not elem H", 4.0)
report_pairs("tight_0001_id4 W36 vs vapc", "af_tight_0001_id4 and chain B and resi 36 and not elem H", "af_tight_0001_id4 and chain A and polymer.protein and not elem H", 5.0)
python end


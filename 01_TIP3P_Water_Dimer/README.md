# 01. TIP3P Water Dimer : 물 이합체의 수소결합 구조

## 📌 Overview
- **목표**: TIP3P 물 모형으로 물 분자 두 개(물 이합체)를 최적화하고, 수소결합의 구조와 에너지 분석
- **도구**: Python, ASE 3.22.1 (`TIP3P`, `FixBondLengths`, `BFGS`), matplotlib, ase gui
- **핵심 결과**: r(O···H) = 1.79 Å, ∠O–H···O = 174°, 두 분자 평면 수직(90°), ΔE = −6.54 kcal/mol

---

## 📖 Background

### ASE (Atomic Simulation Environment)
- 원자·분자 시뮬레이션을 Python으로 다루는 라이브러리
- `Atoms`(구조) + `Calculator`(에너지·힘) + `Optimizer`/MD 조합으로 계산
- 계산기만 바꾸면 같은 코드로 고전 힘장, DFT(NWChem), 머신러닝 퍼텐셜(MACE) 모두 사용 가능

### TIP3P 물 모형
- 물 분자를 **점 3개(부분 전하)** 로 나타낸 고전 힘장
- **강체 모형**: O–H 길이와 H–O–H 각도 고정 → 분자 사이 상호작용만 계산 (단일 분자 에너지 = 0)
- 분자 사이 에너지 = 모든 원자 쌍의 **쿨롱 힘** + **O–O 사이 Lennard-Jones 힘**

$$
E_{AB} = \sum_{i \in A}\sum_{j \in B} \frac{q_i q_j}{4\pi\varepsilon_0 r_{ij}}
+ 4\varepsilon\left[\left(\frac{\sigma}{r_{\mathrm{OO}}}\right)^{12} - \left(\frac{\sigma}{r_{\mathrm{OO}}}\right)^{6}\right]
$$

| 매개변수 | 값 |
|---|---|
| 부분 전하 | O: −0.834 e, H: +0.417 e |
| LJ σ / ε (O–O) | 3.1506 Å / 0.1521 kcal/mol |
| O–H 길이 / H–O–H 각도 (고정) | 0.9572 Å / 104.52° |

- **어디에?** 단백질·유기 분자 MD에서 용매(물)로 가장 많이 쓰는 모형 중 하나
- **왜?** DFT보다 훨씬 가벼워 물 분자 수천 개도 계산 가능, 액체 물의 밀도 등을 잘 맞추도록 설계됨

---

## 🛠 Method & Code

| 단계 | 파일 | 내용 |
|---|---|---|
| 1 | [`1_build_dimer.py`](code/1_build_dimer.py) | TIP3P 고정 구조로 물 분자 생성 → 복사·이동(2 Å)·회전(90°)으로 이합체 초기 구조 생성 |
| 2 | [`2_optimize_dimer.py`](code/2_optimize_dimer.py) | 분자 내부 거리 고정 + TIP3P 계산기 + BFGS 최적화 (수렴 기준 f<sub>max</sub> < 10⁻⁴ eV/Å) |
| 3 | [`3_analyze_hbond.py`](code/3_analyze_hbond.py) | 수소결합 거리·각도·에너지 계산, 최적화 에너지 그래프 작성 |

**① 이합체 초기 구조 만들기**
```python
t = np.radians(angleHOH)
water = Atoms('OH2', positions=[(0, 0, 0),
                                (rOH, 0, 0),
                                (rOH * np.cos(t), rOH * np.sin(t), 0)])

water2 = water.copy()
water2.positions[:, 2] += 2.0
water2.rotate(-90, 'x', center=(0, 0, 0))
dimer = water + water2
```

**② 강체 제약 + BFGS 최적화**
```python
pairs = [(3 * i + j, 3 * i + (j + 1) % 3) for i in range(2) for j in range(3)]
dimer.set_constraint(FixBondLengths(pairs))
dimer.calc = TIP3P(rc=4.5)

opt = BFGS(dimer, trajectory='results/BFGS.traj', logfile='results/BFGS.log')
opt.run(fmax=1e-4)
```
- `pairs`: 각 분자의 (O, H₁), (H₁, H₂), (H₂, O) 쌍 → 세 거리를 고정하면 길이와 각도 모두 고정
- BFGS: 힘의 변화로 헤시안을 근사해 가며 최저점을 찾는 준뉴턴 방법

**③ 수소결합 찾기 + 상호작용 에너지**
```python
cand = [(dimer.get_distance(h, 3), 0, h, 3) for h in (1, 2)] + \
       [(dimer.get_distance(h, 0), 3, h, 0) for h in (4, 5)]
d_HO, Od, Hd, Oa = min(cand)
angle_OHO = dimer.get_angle(Od, Hd, Oa)

dE = (E_dimer - 2 * E_mono) / (units.kcal / units.mol)
```
- 상대 분자 산소와 가장 가까운 수소 = 수소결합 수소
- 상호작용 에너지 ΔE = E<sub>dimer</sub> − 2E<sub>monomer</sub> (eV → kcal/mol 변환)

---

## 🖼 Results

### 최적화 전 → 후 구조 (ase gui)

| 초기 구조 | 최적 구조 |
|:---:|:---:|
| <img src="images/ase_gui_dimer_initial.png" width="360"> | <img src="images/ase_gui_dimer_optimized.png" width="360"> |
| O–O 2.0 Å, H···O 1.10 Å (지나치게 가까움) | O–O 2.75 Å, H···O 1.79 Å (수소결합) |

- 초기 구조는 일부러 단순하게 만든 구조 → 한 수소가 상대 산소와 1.10 Å까지 붙어 있어 ase gui가 결합으로 표시
- 최적화 후 이 거리가 1.79 Å으로 늘어나며 O–H···O가 거의 일직선으로 정렬

### BFGS 최적화 에너지

<img src="images/bfgs_energy.png" width="720">

| 구간 | 에너지 (eV) | 구조 변화 |
|---|---|---|
| 0–10단계 | +5.01 → −0.07 | 반발을 피해 두 분자가 멀어짐 (O–O 2.0 → 3.2 Å) |
| 10–30단계 | −0.07 → −0.27 | 방향을 바꾸며 다시 접근, 수소결합 형성 |
| 30–60단계 | −0.274 → −0.284 | 받개 분자가 수소결합 축을 중심으로 회전 (평면 각도 약 2° → 90°) |

### 최종 결과

| 항목 | 값 |
|---|---|
| BFGS 단계 수 | 60 |
| 최종 에너지 | −0.28360 eV |
| 수소결합 거리 r(O···H) | 1.793 Å |
| 산소 간 거리 r(O–O) | 2.747 Å |
| 수소결합 각도 ∠O–H···O | 174.0° |
| 두 분자 평면 사이 각도 | 90.0° |
| 상호작용 에너지 ΔE | −6.54 kcal/mol |
| 참고: 실험값 (강의자료) | ΔH = 1.9 kcal/mol |

원자료: [`hbond_summary.txt`](results/hbond_summary.txt), [`BFGS.log`](results/BFGS.log)

---

## 💡 Discussion
- **선형 수소결합 + 수직 배향**: O–H···O 174°, 두 분자 평면 90° → 물 이합체의 평형 구조로 알려진 C<sub>s</sub> 대칭 배열과 일치
- **평평한 회전 방향**: 평면 배치와 수직 배치의 에너지 차이가 약 0.1 kcal/mol로 상온 열에너지(k<sub>B</sub>T ≈ 0.6 kcal/mol)보다 작음 → 받개 분자가 수소결합 축을 중심으로 쉽게 흔들릴 수 있음. BFGS가 60단계 중 약 절반을 이 회전에 사용
- **실험값과의 차이 (−6.54 vs 1.9 kcal/mol)**
  - TIP3P는 **액체 물**에 맞춘 모형 → 액체 속 분극 효과를 고정 전하에 미리 반영 → 기체 이합체에서는 결합을 과대평가
  - 계산값은 0 K 퍼텐셜 에너지 최저점, 실험값은 영점 진동·온도 효과가 포함된 엔탈피 → 서로 다른 물리량

## ✍️ 배운 점
- ASE에서 구조·계산기·최적화기가 분리되어 있어, 계산기만 바꿔 다른 이론 수준을 적용할 수 있다는 점
- 강체 모형을 쓸 때는 제약 조건(`FixBondLengths`)이 필수라는 점
- 최종값만 보지 않고 최적화 경로(`.traj`)를 따라가 보면 퍼텐셜 에너지 곡면의 모양(평평한 방향)까지 알 수 있다는 점

---

## 📂 Files
```
01_TIP3P_Water_Dimer/
├─ code/      1_build_dimer.py, 2_optimize_dimer.py, 3_analyze_hbond.py
├─ results/   water_monomer.traj, dimer_initial.traj, dimer_optimized.traj,
│             BFGS.traj, BFGS.log, hbond_summary.txt
└─ images/    ase_gui_dimer_initial.png, ase_gui_dimer_optimized.png, bfgs_energy.png
```
- 실행: `01_TIP3P_Water_Dimer` 폴더에서 `python code/1_build_dimer.py` → `2_optimize_dimer.py` → `3_analyze_hbond.py`

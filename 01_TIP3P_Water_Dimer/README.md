# 01. TIP3P Water Dimer

> 물 분자 두 개를 TIP3P 힘장으로 최적화해서, 두 분자가 **수소결합**으로 어떻게 붙는지 확인했습니다.

**사용한 도구**: Python, ASE 3.22.1 (TIP3P 계산기, BFGS), ase gui, matplotlib

---

## 1. 개념

### ASE란?
**ASE (Atomic Simulation Environment)** 는 원자와 분자를 Python으로 다루는 라이브러리입니다.

- **Atoms**: 원자 종류와 좌표를 담는 객체입니다. 분자 구조를 만들고, 원자 사이 거리와 각도를 잽니다.
- **Calculator (계산기)**: 구조를 넣으면 에너지와 힘을 돌려줍니다. 같은 Atoms에 TIP3P, Lennard-Jones, NWChem(DFT), MACE(머신러닝)처럼 서로 다른 계산기를 바꿔 끼울 수 있습니다.
- **Optimizer / MD**: 계산기가 주는 힘으로 구조를 최적화(BFGS)하거나 분자동역학을 돌립니다.
- **ase gui**: 결과 파일(`.traj`)을 열어 구조를 3D로 보고, 에너지 변화를 그래프로 확인합니다.

### TIP3P란?
**TIP3P** (Transferable Intermolecular Potential, 3-Point) 는 물 분자를 **점 3개**로 나타내는 고전 힘장(force field)입니다.

| 항목 | 값 |
|---|---|
| 부분 전하 | O: −0.834 e, H: +0.417 e (×2) |
| Lennard-Jones (O–O 사이에만) | σ = 3.1506 Å, ε = 0.1521 kcal/mol |
| 구조 (고정) | O–H = 0.9572 Å, ∠H–O–H = 104.52° |

- **에너지 계산 방식**: 서로 다른 물 분자 원자 사이의 **쿨롱 힘**(전하끼리 끌고 미는 힘)과 **O–O 사이 Lennard-Jones 힘**을 더합니다. 분자 안의 결합 길이와 각도는 고정되어 있어서, 분자끼리의 상호작용만 계산합니다.
- **어디에 쓰나**: 단백질이나 유기 분자를 물속에서 시뮬레이션할 때 **용매(물)** 로 가장 많이 쓰는 모형 중 하나입니다.
- **왜 쓰나**: 양자화학(DFT) 계산보다 훨씬 빨라서 물 분자 수백~수천 개를 다룰 수 있습니다. 또 액체 물의 밀도 같은 성질을 꽤 잘 맞추도록 만들어졌습니다.
- **어떻게 쓰나**: ASE에서 `TIP3P()` 계산기를 붙이고, 분자 모양이 변하지 않도록 `FixBondLengths`로 분자 안의 세 거리(O–H, O–H, H–H)를 고정합니다.

---

## 2. 코드

| 단계 | 코드 | 하는 일 |
|---|---|---|
| 1 | [`1_build_dimer.py`](code/1_build_dimer.py) | TIP3P 고정 구조로 물 분자를 만들고, 복사해서 2 Å 옮기고 90° 돌려 이합체 시작 구조를 만듭니다 |
| 2 | [`2_optimize_dimer.py`](code/2_optimize_dimer.py) | 분자 안 거리를 고정하고 TIP3P + BFGS로 힘이 거의 0(fmax < 10⁻⁴ eV/Å)이 될 때까지 최적화합니다 |
| 3 | [`3_analyze_hbond.py`](code/3_analyze_hbond.py) | 수소결합 거리·각도·에너지를 계산하고 BFGS 에너지 그래프를 그립니다 |

**1단계: 물 분자와 이합체 만들기**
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

**2단계: 분자 모양 고정 + TIP3P + BFGS 최적화**
```python
pairs = [(3 * i + j, 3 * i + (j + 1) % 3) for i in range(2) for j in range(3)]
dimer.set_constraint(FixBondLengths(pairs))
dimer.calc = TIP3P(rc=4.5)

opt = BFGS(dimer, trajectory='results/BFGS.traj', logfile='results/BFGS.log')
opt.run(fmax=1e-4)
```

**3단계: 수소결합 찾기와 에너지 계산**
```python
cand = [(dimer.get_distance(h, 3), 0, h, 3) for h in (1, 2)] + \
       [(dimer.get_distance(h, 0), 3, h, 0) for h in (4, 5)]
d_HO, Od, Hd, Oa = min(cand)
angle_OHO = dimer.get_angle(Od, Hd, Oa)

dE = (E_dimer - 2 * E_mono) / (units.kcal / units.mol)
```
수소 4개 중 다른 분자의 산소와 가장 가까운 것을 찾아 수소결합 수소로 정하고, 이합체 에너지에서 물 분자 2개 에너지를 빼서 수소결합 에너지를 구합니다.

---

## 3. 사진

| 최적화 전 (시작 구조) | 최적화 후 |
|:---:|:---:|
| <img src="images/ase_gui_dimer_initial.png" width="360"> | <img src="images/ase_gui_dimer_optimized.png" width="360"> |
| O–O 2.0 Å, 한 수소가 다른 산소와 1.10 Å까지 붙어 있음 | 수소 하나가 다른 분자의 산소를 일직선으로 가리킴 |

**시작 구조에 대해**: 일부러 대충 만든 구조라서, 한 분자의 수소가 다른 분자의 산소와 1.10 Å까지 붙어 있습니다. 그래서 ase gui가 결합 막대를 하나 더 그리고, 첫 에너지도 +5.0 eV로 높습니다. 최적화가 이 구조를 실제 수소결합 구조로 바꿔 갑니다. 최적화 후 수소결합(1.79 Å)은 결합 막대로 그려지지 않아서 두 분자 사이가 비어 보입니다.

**BFGS 최적화 중 에너지 변화**

<img src="images/bfgs_energy.png" width="720">

왼쪽은 전체 단계, 오른쪽은 1단계 이후를 확대한 그래프입니다. 약 30단계에서 거의 수렴하고, 60단계에서 −0.2836 eV로 끝납니다.

---

## 4. 결과

| 항목 | 값 |
|---|---|
| BFGS 단계 수 | 60 |
| 최종 에너지 | −0.28360 eV |
| 수소결합 거리 O···H | 1.793 Å |
| O–O 거리 | 2.747 Å |
| O–H···O 각도 | 174.0° |
| 두 물 분자 평면 사이 각도 | 90.0° |
| 수소결합 에너지 | −6.54 kcal/mol (슬라이드 실험값 1.9 kcal/mol) |

전체 값은 [`results/hbond_summary.txt`](results/hbond_summary.txt)에 있습니다.

**해석**
- **수소결합 거리 1.79 Å, O–O 2.75 Å**: O–H 공유결합(0.96 Å)보다 약 2배 깁니다. 수소결합이 공유결합보다 훨씬 약하고 길다는 것을 보여 줍니다.
- **O–H···O 174°**: 거의 일직선입니다. 수소결합은 O–H···O가 일직선일 때 가장 강합니다.
- **두 분자 평면 사이 90°**: 수소를 받는 쪽 분자가 주는 쪽 분자와 수직으로 섭니다. 받는 쪽 산소의 비공유 전자쌍이 수소를 향하도록 놓이기 때문입니다.
- **수소결합 에너지 −6.54 kcal/mol** (슬라이드 실험값 1.9 kcal/mol): 차이가 나는 이유는 두 가지입니다.
  1. **TIP3P는 액체 물에 맞춘 모형입니다.** 액체 속에서는 주변 분자 때문에 물 분자가 더 강하게 분극되는데, TIP3P의 고정 전하에는 이 효과가 미리 들어가 있습니다. 그래서 기체 상태의 물 두 개만 있을 때는 실제보다 더 세게 묶습니다.
  2. **계산값과 실험값은 같은 종류의 값이 아닙니다.** 계산값은 에너지 최저점의 값이고, 실험값 ΔH는 영점 진동과 온도 효과가 들어간 엔탈피입니다.

---

## 파일 구성
```
01_TIP3P_Water_Dimer/
├─ code/      1_build_dimer.py, 2_optimize_dimer.py, 3_analyze_hbond.py
├─ results/   water_monomer.traj, dimer_initial.traj, dimer_optimized.traj,
│             BFGS.traj, BFGS.log, hbond_summary.txt
└─ images/    ase_gui_dimer_initial.png, ase_gui_dimer_optimized.png, bfgs_energy.png
```
실행은 `01_TIP3P_Water_Dimer` 폴더에서 `python code/1_build_dimer.py` → `2` → `3` 순서로 합니다.

# 08. Reaction Energy DFT : 메테인 염소화와 에텐 수소화의 반응 엔탈피

## 📌 Overview
- **목표**: DFT로 두 기체 반응의 반응 엔탈피 ΔH(298 K)를 계산해 실험값 (NIST)과 비교
  - CH₄ + Cl₂ → CH₃Cl + HCl
  - C₂H₄ + H₂ → C₂H₆
- **도구**: Python, ASE 3.22.1 (`BFGS`, `Vibrations`, `IdealGasThermo`), NWChem 7.3.1 (B3LYP, cc-pVDZ / cc-pVTZ / cc-pVQZ), NumPy, matplotlib
- **방법**: 분자 7개 구조 최적화 → 진동 계산으로 ZPE와 열 보정 → 큰 기저로 전자 에너지 → 반응식 계수로 더하기
- **핵심 결과**: 반응 에너지는 **cc-pVTZ에서 수렴** (TZ와 QZ 차이 0.04~0.26 kcal/mol), 수렴한 값은 실험과 **1.0~1.5 kcal/mol** 차이, 에텐 수소화는 ΔZPE가 **+8.4 kcal/mol**이라 전자 에너지만 쓰면 실험과 5.6 kcal/mol 차이

---

## 📖 Background

### 반응 엔탈피
- ΔH = Σ ν<sub>i</sub> H<sub>i</sub> (생성물은 ν > 0, 반응물은 ν < 0)
- DFT가 주는 것은 0 K에서 핵이 멈춰 있는 전자 에너지 E<sub>elec</sub> → 실험 (298 K)과 비교하려면 두 가지를 더해야 함

ΔH(298 K) = ΔE<sub>elec</sub> + ΔZPE + Δ[H(298) − H(0)]

| 항 | 의미 | 구하는 법 |
|---|---|---|
| ΔE<sub>elec</sub> | 결합이 바뀌며 생기는 전자 에너지 차이 | B3LYP 단일점 계산 |
| ΔZPE | 0 K에서도 남는 진동 에너지 (Σ ½hν)의 차이 | 진동수 |
| Δ[H(298) − H(0)] (Δ열 보정) | 0 → 298 K로 데울 때 병진·회전·진동·pV에 들어가는 에너지의 차이 | 이상 기체 근사 |

### 실험값: 생성 엔탈피로 계산
- ΔH° = Σ ν<sub>i</sub> Δ<sub>f</sub>H°<sub>i</sub>, 오차는 각 값의 오차를 제곱합

| 분자 | Δ<sub>f</sub>H° (kJ/mol) | 분자 | Δ<sub>f</sub>H° (kJ/mol) |
|---|---|---|---|
| CH₄ | −74.6 ± 0.3 | C₂H₄ | 52.4 ± 0.5 |
| Cl₂ | 0 | H₂ | 0 |
| CH₃Cl | −81.9 ± 1.5 | C₂H₆ | −84.0 ± 0.4 |
| HCl | −92.31 ± 0.10 | | |

- → 염소화 **−23.8 ± 0.4 kcal/mol**, 수소화 **−32.6 ± 0.2 kcal/mol**

### 기저를 나눠 쓰는 이유
- 구조, 진동 (ZPE와 열 보정): cc-pVDZ / 전자 에너지: cc-pVDZ → cc-pVTZ → cc-pVQZ
- 진동 계산은 원자 하나당 계산이 6번 필요해서 비쌈 → 작은 기저로
- ZPE와 열 보정은 기저에 둔감함 (CH₄ ZPE: cc-pVDZ 27.85, [07](../07_Vibrational_Analysis/README.md)의 cc-pVTZ 27.96 kcal/mol → 차이 0.1) → 기저에 민감한 전자 에너지만 큰 기저로 다시 계산

---

## 🛠 Method & Code

| 단계 | 파일 | 내용 |
|---|---|---|
| — | [`rxn_tools.py`](code/rxn_tools.py) | 분자 7개와 대칭수, 반응식 2개, NIST 생성 엔탈피, B3LYP 계산기, 이동·회전을 뺀 진동수 |
| 1 | [`1_optimize_vib.py`](code/1_optimize_vib.py) | cc-pVDZ 최적화 → 진동 → ZPE, H(298) − H(0) |
| 2 | [`2_single_points.py`](code/2_single_points.py) | cc-pVDZ 구조에서 cc-pVTZ, cc-pVQZ 단일점 계산 (14개) |
| 3 | [`3_reaction.py`](code/3_reaction.py) | 기저별 ΔE<sub>elec</sub>, ΔZPE, Δ열 보정, ΔH와 실험값 비교 |
| 4 | [`4_plot.py`](code/4_plot.py) | 기저에 따른 ΔH, ΔH를 항목별로 나눈 막대 |

| 계산 조건 | 값 |
|---|---|
| 함수 | B3LYP, SCF 수렴 에너지 10⁻⁹ / 밀도 10⁻⁷, `fine` 격자 |
| 최적화 | BFGS, fmax = 0.002 eV/Å (cc-pVDZ) |
| 진동 | 원자를 ±0.01 Å씩 움직이는 수치 미분, 이동·회전 제거 ([07](../07_Vibrational_Analysis/README.md)과 같은 방법) |
| 대칭수 σ | C₂H₆ 6, C₂H₄ 4, CH₃Cl 3, CH₄ 12, Cl₂ 2, HCl 1, H₂ 2 |
| 온도 / 압력 | 298.15 K / 1 atm |

- 계산 시간: 약 30분 (최적화+진동 19분, 단일점 11분, 분자 2개씩 동시에)
- NWChem 작업 파일은 06·07과 같은 이유 (한글·공백 경로를 못 엶)로 WSL 홈의 `~/nwchem_work_08`에 만듦

**① 반응식 계수로 더하기** (`rxn_tools.py`, `3_reaction.py`)
```python
REACTIONS = {'CH4 + Cl2 -> CH3Cl + HCl': {'CH4': -1, 'Cl2': -1, 'CH3Cl': 1, 'HCl': 1},
             'C2H4 + H2 -> C2H6': {'C2H4': -1, 'H2': -1, 'C2H6': 1}}

d_zpe = sum(n * corr[m]['zpe'] for m, n in nu.items()) * EV_KCAL
d_th = sum(n * corr[m]['thermal'] for m, n in nu.items()) * EV_KCAL
for b in BASES:
    d_e = sum(n * E[m][b] for m, n in nu.items()) * EV_KCAL
    d_h = d_e + d_zpe + d_th
```

**② ZPE와 열 보정** (`1_optimize_vib.py`)
```python
thermo = IdealGasThermo(vib_energies=cm * units.invcm, geometry=geometry, potentialenergy=0.0, atoms=atoms,
                        symmetrynumber=sigma, spin=0)
zpe = thermo.get_ZPE_correction()
h_corr = thermo.get_enthalpy(T0, verbose=False)
```
- `potentialenergy=0`으로 두면 `get_enthalpy`가 ZPE + H(298) − H(0)을 줌 → 열 보정 = `h_corr − zpe`

---

## 🖼 Results

### ① 분자별 보정값 (B3LYP/cc-pVDZ, kcal/mol)

| 분자 | ZPE | H(298) − H(0) |
|---|---|---|
| C₂H₆ | 46.50 | 2.78 |
| C₂H₄ | 31.86 | 2.51 |
| CH₃Cl | 23.45 | 2.50 |
| CH₄ | 27.85 | 2.40 |
| Cl₂ | 0.76 | 2.20 |
| HCl | 4.19 | 2.07 |
| H₂ | 6.25 | 2.07 |

- 원자료 (진동수 포함): [`thermal_corrections.txt`](results/thermal_corrections.txt), 전자 에너지: [`electronic_energies.txt`](results/electronic_energies.txt)

### ② 기저별 반응 에너지 (kcal/mol)

| 반응 | 기저 | ΔE<sub>elec</sub> | ΔZPE | Δ열 보정 | **ΔH(298)** | 실험 | 오차 |
|---|---|---|---|---|---|---|---|
| CH₄ + Cl₂ → CH₃Cl + HCl | cc-pVDZ | −23.10 | −0.96 | −0.03 | **−24.09** | −23.8 ± 0.4 | −0.28 |
| | cc-pVTZ | −21.29 | −0.96 | −0.03 | **−22.28** | | +1.53 |
| | cc-pVQZ | −21.33 | −0.96 | −0.03 | **−22.32** | | +1.49 |
| C₂H₄ + H₂ → C₂H₆ | cc-pVDZ | −40.27 | +8.39 | −1.80 | **−33.68** | −32.6 ± 0.2 | −1.08 |
| | cc-pVTZ | −38.43 | +8.39 | −1.80 | **−31.84** | | +0.76 |
| | cc-pVQZ | −38.17 | +8.39 | −1.80 | **−31.58** | | +1.02 |

- 원자료: [`reaction_energies.txt`](results/reaction_energies.txt)

### ③ 기저에 따른 반응 엔탈피

<img src="images/reaction_vs_basis.png" width="820">

- 회색 띠: 실험값 범위, 회색 점선: ΔE<sub>elec</sub>만 쓴 값, 빨간 선: ΔH(298)
- DZ → TZ에서 1.8 kcal/mol 바뀌고, TZ → QZ에서는 0.04 (염소화), 0.26 (수소화)만 바뀜

### ④ ΔH를 이루는 세 항

<img src="images/reaction_parts.png" width="700">

---

## 💡 Discussion
- **염소화에서 DZ가 실험 범위 안에 들어온 것은 오차 상쇄로 보임**
  - DZ는 두 반응 모두 TZ보다 약 1.8 kcal/mol 더 음수 → 기저가 작아서 생기는 오차
  - 수렴한 값 (QZ)은 두 반응 모두 실험보다 1.0~1.5 kcal/mol 덜 음수 → 이 방향이 B3LYP 자체의 오차로 보이고, 염소화에서는 두 오차가 우연히 상쇄됨
  - 수소화에서는 DZ도 실험과 1.1 차이 (반대 방향) → 작은 기저가 더 정확한 것이 아님, 판단은 수렴한 값으로 해야 함
- **수소화의 ΔZPE가 +8.4 kcal/mol로 큰 이유**
  - H–H 결합 하나 (ZPE 6.25)가 사라지고 진동수가 높은 C–H 결합 두 개가 새로 생김 → C₂H₆ 46.50 − C₂H₄ 31.86 − H₂ 6.25 = +8.39
  - ZPE를 빼면 ΔE<sub>elec</sub> (−38.2)만으로는 실험과 5.6 kcal/mol 차이 → ZPE를 꼭 넣어야 하는 반응
  - 염소화는 끊기는 C–H와 생기는 H–Cl이 서로 비슷해서 ΔZPE −0.96으로 작음 → 이런 반응에서는 ΔE<sub>elec</sub>만으로도 비슷한 값이 나옴
- **수소화의 Δ열 보정이 −1.80인 이유**
  - 분자 2개 → 1개: 병진 (3/2 RT)과 pV (RT)가 한 분자만큼, 회전은 H₂ (RT)만큼 줄어듦 → −7/2 RT = −2.07 kcal/mol
  - 여기에 진동 몫 +0.27 (C₂H₆의 낮은 C–C 비틀림 진동 316 cm⁻¹ 등)을 더하면 −1.80
  - H₂와 HCl의 H(298) − H(0)이 정확히 7/2 RT (2.07)인 것도 같은 이유 → 진동이 상온에서 들뜨지 않음
  - 염소화는 분자 수가 바뀌지 않아 −0.03
- **남은 1.0~1.5 kcal/mol 오차의 원인**
  - B3LYP 함수 자체의 오차 (기저를 키워도 없어지지 않음)
  - 조화 근사로 구한 ZPE ([07](../07_Vibrational_Analysis/README.md)에서 조화 진동수가 실험보다 2~4% 높았음 → ZPE도 조금 크게 나옴)
  - cc-pVDZ 구조 사용
  - 이 계산만으로는 이 중 어느 것이 큰지 구분할 수 없음

## ✍️ 배운 점
- 기저 수렴은 TZ와 QZ의 차이로 확인해야 하고, 실험값과 가까운지로 판단하면 안 된다는 점
- ZPE를 빼먹으면 반응에 따라 수 kcal/mol이 틀린다는 점 (결합의 종류가 바뀌는 반응일수록 큼)
- 분자 수가 바뀌는 반응은 병진·회전 때문에 열 보정이 따로 생긴다는 점

---

## 📂 Files
```
08_Reaction_Energy_DFT/
├─ code/      rxn_tools.py, 1_optimize_vib.py, 2_single_points.py, 3_reaction.py, 4_plot.py
├─ results/   C2H6_opt.traj, C2H4_opt.traj, CH3Cl_opt.traj, CH4_opt.traj, Cl2_opt.traj, HCl_opt.traj, H2_opt.traj,
│             thermal_corrections.json/.txt, electronic_energies.json/.txt, reaction_energies.json/.txt
└─ images/    reaction_vs_basis.png, reaction_parts.png
```
- 실행: `08_Reaction_Energy_DFT` 폴더에서 `python code/1_optimize_vib.py` → `2_single_points.py` → `3_reaction.py` → `4_plot.py`

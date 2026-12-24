# 07. Vibrational Analysis : HCl, H₂O, CH₄의 진동수와 열역학 보정

## 📌 Overview
- **목표**: DFT로 분자의 진동수를 계산해 실험과 비교하고, 그 진동수로 엔탈피·엔트로피 같은 열역학 값을 계산
- **도구**: Python, ASE 3.22.1 (`Vibrations`, `IdealGasThermo`), NWChem 7.3.1 (B3LYP/cc-pVTZ), NumPy, matplotlib
- **방법**: 구조 최적화 → 원자를 조금씩 움직여 힘 계산 (수치 미분) → 진동수와 진동 모양 → 이상 기체 열역학
- **핵심 결과**: 조화 진동수는 실험보다 **2~4% 높음**, 보정 배율 0.965를 곱하면 **±2% 안**, 298 K의 H(T) − H(0)과 엔트로피는 실험과 **0.5% 안**에서 일치

---

## 📖 Background

### 조화 진동 근사
- 평형 구조 근처의 퍼텐셜 에너지를 2차식(포물선)으로 근사: E ≈ E₀ + ½ Σ H<sub>ij</sub> Δx<sub>i</sub> Δx<sub>j</sub>
- H<sub>ij</sub> = ∂²E/∂x<sub>i</sub>∂x<sub>j</sub> (헤시안) → 질량으로 나눈 헤시안의 고윳값 = 진동수², 고유벡터 = 진동 모양
- ASE `Vibrations`: 원자 하나를 x, y, z로 ±0.01 Å씩 움직여 힘을 계산 → 힘의 차이로 헤시안을 구함 (원자당 계산 6번)

### 진동의 개수
- 원자 N개 → 자유도 3N = 이동 3 + 회전 3 (선형 분자는 2) + **진동 3N − 6 (선형 3N − 5)**
- HCl 1개, H₂O 3개, CH₄ 9개 (대칭 때문에 같은 진동수끼리 묶이면 4종류: 3중, 2중, 1개, 3중)

### 진동수에서 열역학 값으로 (이상 기체)
- 영점 에너지 ZPE = Σ ½hν: 0 K에서도 남는 진동 에너지
- H(T) − H(0) = 병진 (3/2 RT) + 회전 (RT, 비선형 3/2 RT) + pV (RT) + 진동 (들뜬 진동 준위의 기여)
- 엔트로피 S = 병진 + 회전 + 진동 (분자의 대칭수 σ로 회전 상태 수를 보정: HCl 1, H₂O 2, CH₄ 12)

---

## 🛠 Method & Code

| 단계 | 파일 | 내용 |
|---|---|---|
| — | [`vib_tools.py`](code/vib_tools.py) | 분자 목록, B3LYP/cc-pVTZ 계산기 (엄격한 SCF 수렴, fine 격자), 비교용 실험값 |
| 1 | [`1_optimize.py`](code/1_optimize.py) | 세 분자 BFGS 최적화 (fmax = 0.002 eV/Å) |
| 2 | [`2_vibrations.py`](code/2_vibrations.py) | 수치 미분 헤시안 → 이동·회전 제거 → 진동수, 진동 모양, 진동 궤적 파일 |
| 3 | [`3_thermo.py`](code/3_thermo.py) | ZPE, H(298) − H(0), S(298) 및 50~1000 K 곡선 |
| 4 | [`4_plot.py`](code/4_plot.py) | 진동수 비교, H₂O 진동 그림, 온도에 따른 H와 S |

- 계산 시간: 약 11분 (분자 2개씩 동시에)
- 진동 계산은 힘이 정확해야 하므로 SCF 수렴 기준을 기본값보다 엄격하게 (에너지 10⁻⁹, 밀도 10⁻⁷) 하고 적분 격자를 `fine`으로 설정
- NWChem 작업 파일은 06과 같은 이유로 WSL 홈의 `~/nwchem_work_07`에 만듦

**① 이동·회전 제거** (`2_vibrations.py` 핵심 부분)
```python
hm = hessian / np.sqrt(np.outer(m, m))
for axis in np.eye(3):
    rigid.append(np.tile(axis, len(atoms)))
    rigid.append(np.cross(axis, r).ravel())
u, sv, _ = np.linalg.svd((np.array(rigid) * np.sqrt(m)).T, full_matrices=False)
proj = np.eye(len(m)) - u @ u.T
w, v = np.linalg.eigh(proj @ hm @ proj)
```
- 수치 미분 오차 때문에 원래 0이어야 할 이동·회전 진동수가 H₂O 56 cm⁻¹, CH₄ 26 cm⁻¹로 나옴 → 이것이 진동 모양에 섞여 H₂O 비대칭 신축에서 두 H의 움직임 크기가 달라 보였음
- 질량으로 나눈 헤시안에서 이동 3개·회전 3개 방향을 빼고 고윳값을 구함 → 진동수는 그대로 (차이 0.0 cm⁻¹), 진동 모양만 바르게 대칭

**② 이상 기체 열역학** (`3_thermo.py`)
```python
t = IdealGasThermo(vib_energies=energies, geometry=SETUP[name]['geometry'], potentialenergy=0.0,
                   atoms=atoms, symmetrynumber=SETUP[name]['symmetry'], spin=0)
dH = (t.get_enthalpy(T0, verbose=False) - zpe) * KJ
S = t.get_entropy(T0, P0, verbose=False) * KJ * 1000
```

---

## 🖼 Results

### ① 구조

| | 계산 (B3LYP/cc-pVTZ) | 실험 |
|---|---|---|
| HCl r(H–Cl) | 1.283 Å | 1.275 Å |
| H₂O r(O–H), ∠HOH | 0.961 Å, 104.6° | 0.957 Å, 104.5° |
| CH₄ r(C–H) | 1.088 Å | 1.087 Å |

### ② 진동수

<img src="images/frequencies.png" width="820">

| 진동 | 계산 (cm⁻¹) | × 0.965 | 실험 | 오차 | 보정 후 오차 |
|---|---|---|---|---|---|
| HCl 신축 | 2945 | 2842 | 2886 | +2.0% | −1.5% |
| H₂O 굽힘 | 1639 | 1581 | 1595 | +2.7% | −0.9% |
| H₂O 대칭 신축 | 3804 | 3671 | 3657 | +4.0% | +0.4% |
| H₂O 비대칭 신축 | 3906 | 3769 | 3756 | +4.0% | +0.4% |
| CH₄ 굽힘 (t₂, 3중) | 1341 | 1294 | 1306 | +2.7% | −0.9% |
| CH₄ 굽힘 (e, 2중) | 1559 | 1504 | 1534 | +1.6% | −1.9% |
| CH₄ 대칭 신축 (a₁) | 3028 | 2922 | 2917 | +3.8% | +0.2% |
| CH₄ 비대칭 신축 (t₂, 3중) | 3130 | 3020 | 3019 | +3.7% | +0.0% |

- 실험값은 기체 상태의 기본 진동수 (NIST)
- 원자료: [`frequencies.txt`](results/frequencies.txt)

### ③ H₂O의 진동 모양

<img src="images/h2o_modes.png" width="760">

- 굽힘: 두 H가 같이 아래로 → H–O–H 각도가 변함
- 대칭 신축: 두 O–H가 동시에 늘었다 줄었다
- 비대칭 신축: 한 O–H가 늘 때 다른 하나는 줄어듦
- 진동 궤적 파일 (`results/*_mode*.traj`)을 `ase gui`로 열면 움직임을 볼 수 있음

### ④ 열역학 값 (298.15 K, 1 atm)

| | ZPE (kJ/mol) | H(298) − H(0) (kJ/mol) | 실험 | S (J/mol K) | 실험 |
|---|---|---|---|---|---|
| HCl | 17.6 | 8.68 | 8.64 | 186.8 | 186.9 |
| H₂O | 55.9 | 9.92 | 9.90 | 188.6 | 188.8 |
| CH₄ | 117.0 | 10.01 | 10.02 | 186.0 | 186.3 |

<img src="images/thermo_vs_T.png" width="820">

- 원자료: [`thermo.txt`](results/thermo.txt), [`thermo_vs_T.txt`](results/thermo_vs_T.txt)

---

## 💡 Discussion
- **계산 진동수가 실험보다 높은 이유**: 조화 근사는 결합을 포물선 퍼텐셜로 봄
  - 실제 퍼텐셜은 결합이 늘어날수록 완만해지는 비조화성이 있어 실제 진동수가 더 낮음
  - 그래서 오차는 X–H 신축 (+3.7~4.0%)에서 가장 크고, 굽힘 (+1.6~2.7%)에서 작음
  - B3LYP 자체의 오차도 섞여 있음 → 이 둘을 한꺼번에 보정하는 경험적 배율 0.965를 곱하면 모든 진동이 ±2% 안
- **겹친 진동**: CH₄는 9개 진동이 3 + 2 + 1 + 3으로 같은 진동수끼리 묶여 나옴 (계산에서도 묶인 진동수가 서로 같음) → 정사면체 대칭의 결과
- **열역학 값은 진동수 오차에 거의 영향받지 않음**
  - HCl의 H(298) − H(0) = 8.676 kJ/mol은 병진 + 회전 + pV만 더한 7/2 RT (8.676 kJ/mol)와 같음 → 진동수 2900 cm⁻¹는 상온 에너지(kT ≈ 207 cm⁻¹)보다 훨씬 커서 진동은 거의 들뜨지 않음
  - CH₄만 낮은 굽힘 진동(1306 cm⁻¹) 덕분에 진동 기여가 조금 있음 (약 0.1 kJ/mol) → 그래프에서 고온으로 갈수록 CH₄가 가장 빠르게 커짐
  - 그래서 0.965를 곱해도 298 K의 H와 S는 거의 바뀌지 않음 (0.02 kJ/mol, 0.1 J/mol K 이하)
- **진동이 크게 남는 곳은 ZPE**: CH₄의 ZPE 117 kJ/mol은 열 보정(10 kJ/mol)보다 10배 이상 큼 → 반응 에너지를 계산할 때는 ZPE가 중요하고, ZPE는 진동수 오차(2~4%)를 그대로 따라감

## ✍️ 배운 점
- 진동수는 헤시안 하나에서 나오지만, 수치 미분 오차가 이동·회전에 섞이면 진동 모양까지 틀어질 수 있다는 점
- 조화 근사의 오차가 어떤 진동에서 크고 어떤 값(ZPE, 열 보정)에 영향을 주는지 나눠서 봐야 한다는 점
- 상온에서 대부분의 진동은 들뜨지 않아서 열 보정의 대부분이 병진과 회전에서 온다는 점

---

## 📂 Files
```
07_Vibrational_Analysis/
├─ code/      vib_tools.py, 1_optimize.py, 2_vibrations.py, 3_thermo.py, 4_plot.py
├─ results/   HCl_opt.traj, H2O_opt.traj, CH4_opt.traj, geometry.txt,
│             HCl_vib.json, H2O_vib.json, CH4_vib.json (진동수와 진동 모양), frequencies.txt,
│             HCl_mode1.traj, H2O_mode1~3.traj, CH4_mode1~9.traj (진동 움직임),
│             thermo.txt, thermo_vs_T.txt
└─ images/    frequencies.png, h2o_modes.png, thermo_vs_T.png
```
- 실행: `07_Vibrational_Analysis` 폴더에서 `python code/1_optimize.py` → `2_vibrations.py` → `3_thermo.py` → `4_plot.py`

# 09. PES Scan : H₂O의 퍼텐셜 에너지 표면과 O–H 결합 끊기

## 📌 Overview
- **목표**: H₂O의 두 O–H 길이를 바꿔 가며 DFT 에너지를 계산해 퍼텐셜 에너지 표면 (PES)을 그리고, 그 모양에서 진동수와 해리 에너지를 구함
- **도구**: Python, ASE 3.22.1 (`BFGS`, `Vibrations`), NWChem 7.3.1 (B3LYP/cc-pVDZ, 해리 에너지는 cc-pVTZ·cc-pVQZ까지), NumPy, SciPy, matplotlib
- **방법**: 최적화 → 각도를 고정한 2D 스캔 (r₁, r₂) → 평형점 주변을 다항식으로 맞춰 힘 상수 → GF 방법으로 진동수 / 결합 하나를 3.5 Å까지 늘리기 / OH + H 조각 계산으로 해리 에너지
- **핵심 결과**: 지도의 곡률로 구한 비대칭 신축 진동수가 헤시안 계산과 **0.3 cm⁻¹** 차이, 닫힌 껍질 계산은 결합이 끊어지는 것을 표현하지 못함 (OH + H보다 **2.44 eV** 높음), 해리 에너지 D₀는 cc-pVQZ에서 실험과 **0.14 eV** 차이

---

## 📖 Background

### 퍼텐셜 에너지 표면 (PES)
- 원자 위치에 따른 전자 에너지 E(R): 원자가 움직일 때 느끼는 "지형"
- 극솟값 = 안정한 구조, 극솟값 주변의 곡률 (2차 미분) = 힘 상수 → 진동수
- H₂O는 자유도가 3개 (r₁, r₂, ∠HOH) → 각도를 고정하면 r₁, r₂ 두 변수의 2D 지도로 그릴 수 있음

### GF 방법: 내부 좌표의 힘 상수에서 진동수로
- 원자 좌표 대신 결합 길이로 힘 상수를 구했으므로, 질량 효과는 G 행렬로 넣음
- 진동수² ∝ GF의 고윳값
  - F: 힘 상수 (f₁₁ = ∂²E/∂r₁², f₁₂ = ∂²E/∂r₁∂r₂)
  - G: 두 O–H 신축에 대해 G₁₁ = 1/m<sub>H</sub> + 1/m<sub>O</sub>, G₁₂ = cos θ / m<sub>O</sub>
- 대칭 신축 (r₁ = r₂ 방향): (G₁₁ + G₁₂)(f₁₁ + f₁₂), 비대칭 신축 (r₁ = −r₂ 방향): (G₁₁ − G₁₂)(f₁₁ − f₁₂)

### 결합이 끊어질 때: 닫힌 껍질과 열린 껍질
- 닫힌 껍질 (mult = 1, 제한 계산): 모든 전자를 α·β 한 쌍씩 같은 궤도에 넣음
- O–H 결합이 끊어지면 결합 전자 두 개가 OH와 H로 하나씩 갈라져야 함 → 짝지어 둔 계산은 이를 표현하지 못해 에너지가 너무 높게 나옴
- 해리 극한은 OH (전자 하나가 짝이 없는 이중항)와 H 원자 (이중항)를 열린 껍질로 따로 계산해 더함

### 해리 에너지 D<sub>e</sub>와 D₀
- D<sub>e</sub> = E(OH) + E(H) − E(H₂O): 지형의 바닥에서 잰 깊이
- D₀ = D<sub>e</sub> − ZPE(H₂O) + ZPE(OH): 실제로 실험에서 재는 값 (영점 진동 에너지만큼 얕아짐)
- 실험 D₀(H–OH) = 41145.9 cm⁻¹ = **5.101 eV**

---

## 🛠 Method & Code

| 단계 | 파일 | 내용 |
|---|---|---|
| — | [`pes_tools.py`](code/pes_tools.py) | B3LYP 계산기, 길이·각도로 H₂O 만들기, 에너지 계산 (실패하면 빈칸), 이동·회전을 뺀 진동수, 실험값 |
| 1 | [`1_optimize.py`](code/1_optimize.py) | H₂O, OH 최적화 + 진동 (ZPE), H 원자 에너지 |
| 2 | [`2_scan_2d.py`](code/2_scan_2d.py) | 2D 스캔: 넓은 격자 15 × 15 (지도용), 촘촘한 격자 7 × 7 (곡률용) |
| 3 | [`3_scan_1d.py`](code/3_scan_1d.py) | O–H 하나만 0.7 → 3.5 Å로 늘리기 (닫힌 껍질) |
| 4 | [`4_analyze.py`](code/4_analyze.py) | 4차 다항식 맞춤 → 힘 상수 → GF 진동수, 해리 에너지 |
| 5 | [`5_plot.py`](code/5_plot.py) | 2D 지도, 1D 곡선 |
| 6 | [`6_dissociation_basis.py`](code/6_dissociation_basis.py) | 해리 에너지를 cc-pVTZ, cc-pVQZ로 다시 계산 (기저 오차 확인) |

| 계산 조건 | 값 |
|---|---|
| 함수 / 기저 | B3LYP / cc-pVDZ, `fine` 격자 |
| SCF 수렴 | 에너지 10⁻⁹, 밀도 10⁻⁷ (OH, H는 10⁻⁶) |
| 넓은 격자 | r₁, r₂ = 0.75 ~ 2.5 Å, 0.125 Å 간격 |
| 촘촘한 격자 | r<sub>e</sub> ± 0.06 Å, 0.02 Å 간격 |
| 고정 각도 | 최적화한 102.54° |

- 계산 시간: 약 20분 (2코어), 대칭 (r₁ ↔ r₂)을 이용해 r₁ ≤ r₂인 148점만 계산, 실패한 점 없음
- OH의 밀도 기준을 10⁻⁶으로 둔 이유: 에너지는 10⁻¹⁰ eV까지 안정됐는데 β 전자 밀도의 변화가 5 × 10⁻⁷에서 더 줄지 않아 300번 반복 후 실패로 끝났음
- NWChem 작업 파일은 06~08과 같은 이유 (한글·공백 경로를 못 엶)로 WSL 홈의 `~/nwchem_work_09`에 만듦

**① 길이와 각도로 H₂O 만들기** (`pes_tools.py`)
```python
def water(r1, r2, theta):
    half = np.radians(theta) / 2
    return Atoms('OHH', positions=[[0, 0, 0], [r1 * np.sin(half), 0, r1 * np.cos(half)],
                                   [-r2 * np.sin(half), 0, r2 * np.cos(half)]])
```

**② 4차식 맞춤과 GF 진동수** (`4_analyze.py`)
```python
A = np.column_stack([np.ones_like(x1), x1 + x2, x1 ** 2 + x2 ** 2, x1 * x2, x1 ** 3 + x2 ** 3, x1 ** 2 * x2 + x1 * x2 ** 2,
                     x1 ** 4 + x2 ** 4, x1 ** 3 * x2 + x1 * x2 ** 3, x1 ** 2 * x2 ** 2])
c, *_ = np.linalg.lstsq(A, e, rcond=None)
f11, f12 = 2 * c[2], c[3]
g11, g12 = 1 / m_h + 1 / m_o, np.cos(np.radians(theta)) / m_o
nu_sym = eigen_to_cm((g11 + g12) * (f11 + f12))
nu_asym = eigen_to_cm((g11 - g12) * (f11 - f12))
```
- x₁, x₂ = 평형 길이에서 벗어난 정도, r₁ ↔ r₂ 대칭인 항만 사용

---

## 🖼 Results

### ① 평형 구조

| | 계산 (B3LYP/cc-pVDZ) | 실험 |
|---|---|---|
| r(O–H) | 0.969 Å | 0.957 Å |
| ∠HOH | 102.5° | 104.5° |
| OH 라디칼 r(O–H) | 0.984 Å | |

### ② 2D 퍼텐셜 에너지 표면

<img src="images/pes_2d.png" width="620">

- 흰 점: 계산한 점, 빨간 별: 극솟값, 화살표: 대칭·비대칭 신축 방향
- 원자료: [`scan_2d.npz`](results/scan_2d.npz), [`scan_2d.txt`](results/scan_2d.txt)

### ③ 곡률에서 구한 신축 진동수 (cm⁻¹)

| 진동 | 스캔 + GF (4차식) | 스캔 + GF (3차식) | 헤시안 (같은 기저) | 실험 |
|---|---|---|---|---|
| 대칭 신축 | 3753.5 | 3780.3 | 3748.1 | 3657 |
| 비대칭 신축 | 3847.4 | 3874.3 | 3847.7 | 3756 |
| 굽힘 (스캔에 없음) | — | — | 1658.0 | 1595 |

- 힘 상수 f₁₁ = 50.37 eV/Å² (8.07 mdyn/Å), f₁₂ = −0.60 eV/Å², 맞춤 오차 0.006 meV
- 원자료: [`analysis.txt`](results/analysis.txt)

### ④ O–H 하나를 늘릴 때

<img src="images/pes_1d.png" width="760">

- 원자료: [`scan_1d.txt`](results/scan_1d.txt)

### ⑤ H–OH 해리 에너지 (eV)

| 기저 | D<sub>e</sub> | D₀ | 실험 D₀ | 오차 |
|---|---|---|---|---|
| cc-pVDZ | 5.093 | 4.744 | 5.101 | −0.358 |
| cc-pVTZ | 5.276 | 4.927 | | −0.175 |
| cc-pVQZ | 5.306 | 4.957 | | −0.144 |

- ZPE는 모두 cc-pVDZ 값 (H₂O 0.574 eV, OH 0.225 eV), TZ·QZ는 cc-pVDZ 구조에서 단일점 계산
- 원자료: [`dissociation_basis.txt`](results/dissociation_basis.txt), [`reference.txt`](results/reference.txt)

---

## 💡 Discussion
- **지도에서 보이는 것**
  - 골짜기가 두 축을 따라 뻗어 있음: 한 결합만 늘리는 길 (OH + H로 가는 길)이 가장 완만함
  - 두 결합을 같이 늘리면 거의 두 배로 가파름: (1.5, 1.0 Å) 2.60 eV, (1.5, 1.5 Å) 5.02 eV → 두 O–H가 서로 거의 독립적 (f₁₂ = −0.6은 f₁₁ = 50.4의 1%)
- **비대칭은 정확히 맞고 대칭은 5 cm⁻¹ 차이 나는 이유**
  - 비대칭 신축은 굽힘과 대칭이 달라 섞이지 않음 → 각도를 고정한 스캔으로도 헤시안과 같은 값 (차이 0.3 cm⁻¹)
  - 대칭 신축은 굽힘과 대칭이 같아 조금 섞임 → 각도를 고정하면 이 섞임이 빠져 5 cm⁻¹ 높게 나옴
- **조화 근사가 맞는 범위**
  - 1.1 Å (평형 + 0.13 Å)에서 포물선은 0.43 eV, 실제는 0.32 eV → 늘리는 쪽은 실제가 더 완만
  - 0.8 Å (평형 − 0.17 Å)에서 포물선은 0.72 eV, 실제는 1.10 eV → 줄이는 쪽은 실제가 더 가파름
  - 이 비대칭 (비조화성) 때문에 실제 진동수는 조화 진동수보다 낮음 → [07](../07_Vibrational_Analysis/README.md)에서 계산 진동수가 실험보다 2~4% 높았던 이유
- **닫힌 껍질 계산의 한계**
  - 결합 하나를 3.5 Å까지 늘려도 에너지가 계속 올라감 (7.53 eV) → 실제 극한인 OH + H (5.09 eV)보다 2.44 eV 높음
  - 결합이 끊어지는 과정은 열린 껍질 (짝 없는 전자)로 계산해야 함
- **해리 에너지 오차의 원인 나누기**
  - cc-pVDZ의 오차 0.36 eV 중 0.21 eV는 기저 때문 (TZ와 QZ 차이는 0.03 eV로 수렴)
  - 남은 0.14 eV (3.3 kcal/mol)는 B3LYP 자체의 오차로 보임 → [08](../08_Reaction_Energy_DFT/README.md)에서 반응 엔탈피가 실험과 1~1.5 kcal/mol 차이 났던 것과 같은 종류

## ✍️ 배운 점
- 맞춤 식의 차수 하나 (3차 → 4차)로 진동수가 30 cm⁻¹ 바뀔 수 있어서, 맞춤 범위와 차수를 꼭 확인해야 한다는 점
- 에너지 지도의 곡률만으로도 진동수를 정확히 구할 수 있지만, 고정한 좌표 (각도)와 섞이는 진동은 빠진다는 점
- 결합이 끊어지는 계산에서는 스핀 상태 (닫힌 껍질 / 열린 껍질)를 먼저 생각해야 한다는 점

---

## 📂 Files
```
09_PES_Scan/
├─ code/      pes_tools.py, 1_optimize.py, 2_scan_2d.py, 3_scan_1d.py, 4_analyze.py, 5_plot.py, 6_dissociation_basis.py
├─ results/   H2O_opt.traj, OH_opt.traj, reference.json/.txt, scan_2d.npz, scan_2d.txt, scan_1d.txt,
│             analysis.json/.txt, dissociation_basis.json/.txt
└─ images/    pes_2d.png, pes_1d.png
```
- 실행: `09_PES_Scan` 폴더에서 `python code/1_optimize.py` → `2_scan_2d.py` → `3_scan_1d.py` → `4_analyze.py` → `5_plot.py` → `6_dissociation_basis.py`

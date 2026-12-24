# 04. Water Box TIP3P MD : 물 216개 상자로 액체 물의 밀도와 구조 계산

## 📌 Overview
- **목표**: TIP3P 물 216개 상자로 액체 물의 밀도, 구조(RDF), 수소결합, 확산 계수 계산
- **도구**: Python, ASE 3.22.1 (`TIP3P`, `Langevin`, `VelocityVerlet`), NumPy, matplotlib, ase gui
- **방법**: 격자 상자 → NVT 평형 (10 ps) → NPT로 부피 최적화 (20 ps) → NVT 생산 계산 (40 ps) → 분석
- **핵심 결과**: 밀도 **0.991 g/cm³** (실험값 0.997), O–O 첫 봉우리 2.78 Å, 분자당 수소결합 3.5개, 압력을 원자째 늘려 계산하면 밀도가 **0.2 g/cm³까지 무너짐**

---

## 📖 Background

### 물 상자와 주기 경계 조건 (PBC)
- 물 216개만으로 "끝없이 이어진 물"을 흉내 내기 위해 상자를 모든 방향으로 반복
- 상자 밖으로 나간 분자는 반대편으로 들어온 것과 같음 → 표면 없는 액체

### NVT와 NPT
| | 고정 | 맞추는 것 | 얻는 것 |
|---|---|---|---|
| NVT | 입자 수, 부피, 온도 | 온도 (열욕) | 평형 구조, 생산 계산 |
| NPT | 입자 수, 압력, 온도 | 온도 + 압력 (상자 크기 조절) | **밀도** |

- **Langevin**: 마찰력과 무작위 힘으로 온도 유지 (NVT)
- **Berendsen**: 온도와 압력을 목표값 쪽으로 서서히 당김 (NPT)
  - 속도 배율 λ = √[1 + (Δt/τ<sub>T</sub>)(T₀/T − 1)]
  - 상자 배율 μ = 1 + (Δt/τ<sub>P</sub>)(β/3)(P − P₀), β = 물의 압축률 4.57×10⁻⁵ bar⁻¹

### 분자 압력 (강체 물)
- ASE `TIP3P`는 에너지와 힘만 주고 압력(stress)은 주지 않음 → 직접 계산
- 강체 물에서는 **분자 중심만 늘리고 분자 모양은 그대로** 둔 채 부피를 바꿈

$$
P = \frac{1}{3V}\sum_{\text{분자}} \frac{\mathbf{p}_{\text{COM}}^2}{M} - \frac{U(V_+) - U(V_-)}{V_+ - V_-}, \qquad V_\pm = V(1 \pm 3\times10^{-4})
$$

- 첫째 항: 분자 중심 운동에 의한 압력 / 둘째 항: 부피를 ±0.03% 바꿨을 때 에너지 변화 (−dU/dV)

### RDF와 배위수
- **g(r)**: 한 원자에서 거리 r에 다른 원자가 평균 밀도보다 몇 배 많은지
- 첫 봉우리 = 바로 옆 이웃, 첫 극소까지 적분 = **배위수** (4πρ∫g(r)r²dr)

### 확산 계수
- 평균 제곱 변위 MSD(t) = ⟨|**r**(t) − **r**(0)|²⟩ = 6Dt → 직선의 기울기 / 6

### ase gui 온도
- 강체 물의 자유도는 분자당 6 (병진 3 + 회전 3), 전체 6N − 3
- ase gui는 원자 수 기준 3 × 648 자유도로 나눔 → **실제 온도의 약 2/3**로 보임 (03과 같은 이유)

---

## 🛠 Method & Code

| 단계 | 파일 | 내용 |
|---|---|---|
| — | [`water_tools.py`](code/water_tools.py) | 상자 만들기, 빠른 강체 제약 `RigidWater`, 강체 기준 온도, 분자 압력 / 원자 압력, Berendsen NPT 루프, 밀도 |
| 0 | [`0_check_rigid_water.py`](code/0_check_rigid_water.py) | ASE 기본 제약과 `RigidWater` 비교 (같은 궤적인지, 속도) |
| 1 | [`1_build_waterbox.py`](code/1_build_waterbox.py) | 물 216개를 6×6×6 격자에 배치 (0.9982 g/cm³, 한 변 18.64 Å) |
| 2 | [`2_nvt_equilibrate.py`](code/2_nvt_equilibrate.py) | Langevin 300 K, 마찰 5 ps⁻¹, 10 ps (dt = 2 fs) |
| 3 | [`3_npt_atomic_scaling.py`](code/3_npt_atomic_scaling.py) | **원자째 늘리는 압력**으로 NPT 5 ps (실패 재현) |
| 4 | [`4_npt_molecular.py`](code/4_npt_molecular.py) | **분자 압력**으로 NPT 20 ps (τ<sub>T</sub> = 0.1 ps, τ<sub>P</sub> = 1 ps) |
| 5 | [`5_nvt_production.py`](code/5_nvt_production.py) | NPT 평균 부피로 상자를 맞춘 뒤 Langevin 40 ps (마찰 1 ps⁻¹) |
| 6 | [`6_analyze.py`](code/6_analyze.py) | 밀도, RDF, 수소결합, MSD, 그래프 |

- 설정: TIP3P 컷오프 7 Å (상자 한 변의 절반보다 작게), 300 K, 1 atm
- 계산 시간: 약 1시간 (3번과 4번은 동시에 실행)

**① 분자 압력** (`water_tools.py` 핵심 부분)
```python
p = atoms.get_momenta().reshape(-1, 3, 3).sum(1)
M = atoms.get_masses().reshape(-1, 3).sum(1)
p_kin = ((p ** 2).sum(1) / M).sum() / (3 * V)
for v in (1 + eps, 1 - eps):
    trial = atoms.copy()
    scale_molecules(trial, v ** (1 / 3))
    E.append(trial.get_potential_energy())
    vol.append(trial.get_volume())
return p_kin - (E[0] - E[1]) / (vol[0] - vol[1])
```
- `scale_molecules`: 분자 중심만 배율만큼 옮기고 O–H 거리와 방향은 그대로
- 실패 재현(3번)은 압력 함수만 `atomic_pressure`로 바꾼 것: 모든 원자 좌표를 늘리고(`set_cell(..., scale_atoms=True)`, O–H도 같이 늘어남) 운동에너지 항도 원자 기준, 나머지 NPT 루프는 같음

**② Berendsen NPT 루프** (`water_tools.py` 핵심 부분)
```python
lam = np.clip(np.sqrt(1 + dt / taut * (T_TARGET / T - 1)), 0.9, 1.1)
atoms.set_momenta(atoms.get_momenta() * lam)
factor = 1 + dt / taup * COMPRESSIBILITY / 3 * (P - P_TARGET)
scale_molecules(atoms, factor)
md.run(1)
```
- 한 걸음마다 온도 → 압력 → 상자 크기 조절 → Velocity Verlet 한 단계

**③ 빠른 강체 제약 `RigidWater`**
- ASE 기본 `FixBondLengths`는 PBC가 켜져 있으면 결합 하나하나마다 최소 이미지 거리를 다시 계산 → 물 상자에서는 계산 시간 대부분을 차지
- MD는 원자를 상자 안으로 다시 넣지 않으므로 분자가 항상 붙어 있음 → 최소 이미지 계산 없이 같은 RATTLE 식을 모든 분자에 한 번에 적용

| ([`rigid_water_check.txt`](results/rigid_water_check.txt)) | ASE 기본 | `RigidWater` |
|---|---|---|
| 물 216개, 한 걸음 | 3649 ms | **50 ms** (73배 빠름) |
| 같은 궤적인가 (물 27개, 100걸음) | — | 위치 차이 최대 1.1×10⁻¹⁰ Å |

---

## 🖼 Results

### ① 격자 → 액체

| 처음 (격자, 모두 같은 방향) | 70 ps 뒤 (생산 계산 끝) |
|:---:|:---:|
| <img src="images/ase_gui_box_init.png" width="380"> | <img src="images/ase_gui_liquid.png" width="380"> |

- 오른쪽은 분자 단위로 상자 안에 다시 넣은 구조 ([`liquid_wrapped.traj`](results/liquid_wrapped.traj)), 원래 궤적에서는 확산으로 분자 일부가 상자 밖에 보임

### ② NVT 평형

<img src="images/nvt_equilibration.png" width="560">

- 격자에서 출발해 처음에 1400 K까지 튐 (어색한 배치의 위치에너지가 운동에너지로 바뀜) → 약 1.5 ps 만에 300 K로 안정
- 5–10 ps 평균: 실제 온도 295.5 ± 10.9 K, **ase gui 온도 196.6 K** (약 2/3)

### ③ NPT: 밀도

<img src="images/npt_convergence.png" width="720">

| 항목 (10–20 ps 평균) | 값 |
|---|---|
| **밀도** | **0.991 ± 0.008 g/cm³** (실험값 0.997, 300 K) |
| 부피 | 6519 Å³ (한 변 18.68 Å) |
| 온도 | 299.8 K |
| 압력 | 21 ± 642 bar |

### ④ 구조: RDF

<img src="images/rdf.png" width="720">

| | 값 |
|---|---|
| O–O 첫 봉우리 | 2.78 Å (g = 2.66) |
| O–O 첫 극소 / 배위수 | 3.63 Å / 6.0 |
| O–H 수소결합 봉우리 (다른 분자) | 1.83 Å (g = 1.24) |
| O–H 두 번째 봉우리 | 3.23 Å (g = 1.44) |
| 분자당 수소결합 (H···O < 2.5 Å, O–H···O > 130°) | 3.48 ± 0.06 |

### ⑤ 확산

<img src="images/msd.png" width="480">

- 5–20 ps 구간 직선 맞춤 → **D = 3.18 × 10⁻⁵ cm²/s** (실험값 2.3 × 10⁻⁵)

원자료: [`analysis.txt`](results/analysis.txt), [`nvt_eq.txt`](results/nvt_eq.txt), [`npt_molecular.txt`](results/npt_molecular.txt), [`npt_atomic.txt`](results/npt_atomic.txt), [`nvt_prod.txt`](results/nvt_prod.txt)

---

## 💡 Discussion
- **압력을 원자째 늘려 계산하면 왜 무너질까**: 처음 실습에서 밀도가 0.3 g/cm³까지 떨어진 원인을 다시 확인해 봄
  - 같은 NPT 루프에서 압력 계산만 바꾸면 5 ps 만에 0.998 → **0.200 g/cm³** (한 변 18.6 → 31.9 Å), 평균 압력 +7047 bar

  <img src="images/npt_atomic_vs_molecular.png" width="720">

  - 원인: 부피를 늘려 보는 계산에서 O–H 결합까지 같이 늘어남 → 분자의 쌍극자가 커져 서로 더 강하게 끌어당김 → "부피를 키울수록 에너지가 낮아진다"는 가짜 결과 → 압력이 크게 양수 → 상자가 계속 커짐
  - 강체 물은 O–H가 고정된 모형이라 압력도 분자 모양을 그대로 둔 채 계산해야 함
  - 부풀어 버린 상자 (5 ps 뒤): 상자만 커지고 물은 한쪽에 물방울처럼 뭉침

  <img src="images/ase_gui_atomic_expanded.png" width="420">

- **밀도**: 0.991 vs 실험 0.997 (0.6% 차이)
  - 압력이 ±640 bar로 크게 흔들리지만 분자 216개의 작은 상자에서는 정상적인 크기의 요동, 평균은 1 atm 근처 (21 bar)
- **RDF**: 첫 봉우리 위치(2.78 Å)는 실험(약 2.8 Å)과 맞음
  - 실험에서 보이는 약 4.5 Å의 두 번째 봉우리(사면체 수소결합 구조)가 거의 없음 → 점전하 3개로 된 TIP3P 모형의 한계
  - 첫 극소가 얕아서(g ≈ 0.92) 배위수가 6.0으로 크게 나옴
- **확산 계수**: 3.18 vs 실험 2.3 × 10⁻⁵ cm²/s
  - 작은 상자(18.7 Å)와 Langevin 마찰(1 ps⁻¹)은 확산을 느리게 만드는 쪽으로 작용 → 이 효과를 빼면 TIP3P의 실제 확산은 더 빠를 것
- **계산 속도**: 강체 제약 하나가 한 걸음 3.6초 → 0.05초 → 전체 계산이 며칠에서 약 1시간으로

## ✍️ 배운 점
- 같은 NPT라도 압력을 "어떻게" 계산하느냐에 따라 결과가 완전히 달라질 수 있다는 점
- 그래프에 찍힌 값(ase gui 온도, 상자 밖으로 나간 분자)이 무엇을 기준으로 한 값인지 알아야 바르게 읽을 수 있다는 점
- 느린 계산은 기다리기 전에 어디가 느린지 먼저 재 보는 것이 중요하다는 점

---

## 📂 Files
```
04_Water_Box_TIP3P_MD/
├─ code/      water_tools.py, 0_check_rigid_water.py, 1_build_waterbox.py, 2_nvt_equilibrate.py,
│             3_npt_atomic_scaling.py, 4_npt_molecular.py, 5_nvt_production.py, 6_analyze.py
├─ results/   box_init.traj, nvt_eq.traj, npt_atomic.traj, npt_molecular.traj, nvt_prod.traj,
│             liquid_wrapped.traj, nvt_eq.txt, npt_atomic.txt, npt_molecular.txt, nvt_prod.txt,
│             analysis.txt, rigid_water_check.txt
└─ images/    ase_gui_box_init.png, ase_gui_liquid.png, ase_gui_atomic_expanded.png, nvt_equilibration.png,
              npt_convergence.png, npt_atomic_vs_molecular.png, rdf.png, msd.png
```
- 실행: `04_Water_Box_TIP3P_MD` 폴더에서 `python code/0_check_rigid_water.py` → `1_build_waterbox.py` → … → `6_analyze.py`

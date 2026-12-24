# 05. Water Box MACE-OFF23 : 머신러닝 퍼텐셜로 계산한 액체 물

## 📌 Overview
- **목표**: 머신러닝 퍼텐셜 MACE-OFF23으로 물 64개 상자를 계산하고, 04의 TIP3P(고정 구조 물)와 실험값에 비교
- **도구**: Python, ASE 3.22.1 (`Langevin`, `VelocityVerlet`, `NPTBerendsen`), MACE-OFF23 small, PyTorch (CPU), NumPy, matplotlib, ase gui
- **방법**: 속도 테스트 → NVT 평형 (5 ps) → dt 테스트 (NVE) → NPT로 밀도 (10 ps) → NVT 생산 계산 (10 ps) → 분석
- **핵심 결과**: 밀도 **1.114 g/cm³** (실험값 0.997, TIP3P 0.991), O–O 첫 봉우리 2.78 Å (TIP3P와 같음), O–H 0.974 Å·H–O–H 105.6°로 분자 모양이 움직임, 확산 계수 1.37 × 10⁻⁵ cm²/s (실험값 2.3 × 10⁻⁵)

---

## 📖 Background

### TIP3P와 MACE-OFF23
| | TIP3P (04) | MACE-OFF23 (05) |
|---|---|---|
| 에너지 | 점전하 3개 + LJ 식 | DFT 계산으로 학습한 신경망 |
| 분자 모양 | O–H 0.9572 Å, H–O–H 104.52° **고정** | 결합이 늘어나고 휘는 것까지 계산 |
| 압력 | 직접 구현 (분자 압력) | MACE가 stress를 바로 줌 |
| 한 걸음 | 물 216개 50 ms (04) | 물 64개 약 0.3 s |

- 분자 모양이 움직이므로 O–H 길이·각도 분포와 진동 스펙트럼까지 얻을 수 있음
- 대신 빠른 O–H 진동(약 10 fs 주기) 때문에 time step을 다시 확인해야 함

### dt 테스트 (NVE 에너지 보존)
- 열욕 없는 NVE에서는 총 에너지가 일정해야 함 → dt가 너무 크면 총 에너지가 흔들리거나 한쪽으로 흘러감(drift)
- 총 에너지를 시간에 대해 직선 맞춤 → 기울기 = drift (meV/ps/분자)

### 진동 스펙트럼 (VDOS)
- 원자 속도를 푸리에 변환하면 원자가 어떤 진동수로 움직이는지 나옴

$$
\text{VDOS}(\nu) \propto \sum_i m_i \left| \int v_i(t)\, w(t)\, e^{-2\pi i \nu t}\, dt \right|^2
$$

- w(t): 양 끝을 부드럽게 줄이는 Hann 창

### RDF, 배위수, 확산
- 정의는 04와 같음 (g(r), 4πρ∫g(r)r²dr, MSD = 6Dt)
- 배위수는 두 모형 모두 **같은 거리 3.5 Å까지** 적분해서 비교 (첫 극소 위치가 모형마다 달라서)

---

## 🛠 Method & Code

| 단계 | 파일 | 내용 |
|---|---|---|
| — | [`mace_tools.py`](code/mace_tools.py) | 스레드 수, MACE 계산기, 상자 만들기, 분자 중심 배율, 온도, 밀도 |
| 0 | [`0_speed_test.py`](code/0_speed_test.py) | 정밀도(float64/32) × 스레드 수 × 물 개수별 한 번 계산 시간 |
| 1 | [`1_nvt_equilibrate.py`](code/1_nvt_equilibrate.py) | 물 64개 격자(4×4×4) → Langevin 300 K, 마찰 5 ps⁻¹, 5 ps |
| 2 | [`2_dt_test.py`](code/2_dt_test.py) | NVE 0.5 ps를 dt = 0.25, 0.5, 1.0 fs로 동시에 실행 |
| 3 | [`3_npt.py`](code/3_npt.py) | `NPTBerendsen` 300 K, 1 atm, 10 ps (τ<sub>T</sub> = 0.1 ps, τ<sub>P</sub> = 1 ps) |
| 4 | [`4_nvt_production.py`](code/4_nvt_production.py) | NPT 뒤 5 ps 평균 부피로 상자를 맞춘 뒤 Langevin 10 ps (마찰 1 ps⁻¹), 4 fs마다 속도 저장 |
| 5 | [`5_analyze.py`](code/5_analyze.py) | 밀도, RDF, 수소결합, O–H·H–O–H 분포, MSD, VDOS, 그래프 |

- 설정: dt = 0.5 fs (2번 결과로 결정), float32, 4스레드 (0번 결과로 결정), 300 K
- 계산 시간: 1번 51분, 2번 11분, **3번 209분**, 4번 96분 (stress 계산 때문에 NPT가 NVT보다 약 2배 느림)

**① MACE 계산기** (`mace_tools.py`)
```python
def mace_calculator(dtype='float32'):
    from mace.calculators import mace_off
    return mace_off(model='small', device='cpu', default_dtype=dtype)
```

**② NPT** (`3_npt.py` 핵심 부분)
```python
md = NPTBerendsen(water, timestep=DT * units.fs, temperature_K=T_TARGET, taut=100 * units.fs,
                  pressure_au=1.01325 * units.bar, taup=1000 * units.fs,
                  compressibility_au=4.57e-5 / units.bar)
```
- 04에서는 압력을 직접 구현해야 했지만, MACE는 stress를 주므로 ASE의 `NPTBerendsen`을 그대로 사용

**③ 진동 스펙트럼** (`5_analyze.py` 핵심 부분)
```python
v = v - v.mean(0)
win = np.hanning(len(v))[:, None, None]
spec = (m[None, :, None] * np.abs(np.fft.rfft(v * win, axis=0)) ** 2).sum((1, 2))
nu = np.fft.rfftfreq(len(v), dt_v * 1e-15) / C_CM
```

---

## 🖼 Results

### ① 계산 속도

| ([`speed_test.txt`](results/speed_test.txt)) | 물 27개 | 물 64개 | 물 216개 |
|---|---|---|---|
| float64, 1스레드 | 562 ms | — | 5340 ms |
| float64, 4스레드 | 210 ms | — | 2239 ms |
| float64, 22스레드 | 4536 ms | — | 9589 ms |
| **float32, 4스레드** | 142 ms | **326 ms** | 1380 ms |

- 스레드를 늘린다고 빨라지지 않음 (22스레드는 오히려 20배 느림) → 4스레드
- float32가 float64보다 약 1.6배 빠름 → float32
- 물 216개는 NPT 20,000걸음에 약 8시간 → 물 64개 (처음 한 변 12.4 Å)

### ② 격자 → 액체

| 처음 (격자) | 생산 계산 끝 (약 25 ps 뒤) |
|:---:|:---:|
| <img src="images/ase_gui_box_init.png" width="380"> | <img src="images/ase_gui_liquid.png" width="380"> |

### ③ NVT 평형

<img src="images/nvt_equilibration.png" width="560">

- 600 K로 속도를 주고 출발 → 격자 배치의 위치에너지가 풀리면서 1000 K까지 튐 → 약 1 ps 만에 300 K로 안정
- 2.5–5 ps 평균: 294.5 ± 16.5 K

### ④ dt 테스트

<img src="images/dt_test.png" width="560">

| dt ([`dt_test.txt`](results/dt_test.txt)) | drift (meV/ps/분자) | 흔들림 std (meV/분자) | 평균 온도 |
|---|---|---|---|
| 0.25 fs | 0.012 | 0.071 | 290.3 K |
| **0.5 fs** | **−0.004** | **0.095** | 289.5 K |
| 1.0 fs | 0.045 | 0.267 | 287.0 K |

- 1.0 fs는 출발하자마자 총 에너지가 약 0.5 meV/분자 뛰고 흔들림도 3배 → 빠른 O–H 진동을 따라가지 못함
- 0.5 fs는 0.25 fs와 거의 같은 수준 → **0.5 fs 사용** (04 TIP3P는 강체라 2 fs 가능)

### ⑤ NPT: 밀도

<img src="images/npt_convergence.png" width="720">

| 항목 (5–10 ps 평균) | 값 |
|---|---|
| **밀도** | **1.114 ± 0.010 g/cm³** (실험값 0.997, TIP3P 0.991) |
| 부피 | 1719 Å³ (한 변 11.98 Å) |
| 온도 | 299.4 K |
| 압력 | 105 ± 2655 bar |

- 0.998에서 출발해 약 3 ps 만에 1.11 근처로 올라간 뒤 그대로 유지

### ⑥ 구조: RDF와 분자 모양

<img src="images/rdf_mace_vs_tip3p.png" width="720">

| | MACE-OFF23 | TIP3P (04) |
|---|---|---|
| O–O 첫 봉우리 | 2.78 Å (g = 2.70) | 2.78 Å (g = 2.66) |
| O–O 첫 극소 | 3.78 Å | 3.63 Å |
| 배위수 (r < 3.5 Å) | 6.34 | 5.30 |
| O–H 수소결합 봉우리 | 1.83 Å (g = 1.24) | 1.83 Å (g = 1.24) |
| 분자당 수소결합 | 3.65 ± 0.11 | 3.48 ± 0.06 |

<img src="images/geometry.png" width="720">

- O–H **0.974 ± 0.025 Å**, H–O–H **105.6 ± 4.9°** (TIP3P 고정값 0.9572 Å, 104.52°)

### ⑦ 확산과 진동

| MSD | 진동 스펙트럼 |
|:---:|:---:|
| <img src="images/msd.png" width="380"> | <img src="images/vibrational_spectrum.png" width="420"> |

- 1–5 ps 직선 맞춤 → **D = 1.37 × 10⁻⁵ cm²/s** (실험값 2.3 × 10⁻⁵, TIP3P 3.18 × 10⁻⁵)
- 굽힘 **1687 cm⁻¹**, 신축 **3651 cm⁻¹**, 1000 cm⁻¹ 아래는 분자가 흔들리는 넓은 띠 (libration)

원자료: [`analysis.txt`](results/analysis.txt), [`nvt_eq.txt`](results/nvt_eq.txt), [`npt.txt`](results/npt.txt), [`nvt_prod.txt`](results/nvt_prod.txt)

---

## 💡 Discussion
- **밀도가 12% 높음**: 1.114 vs 실험 0.997
  - 3 ps 이후 7 ps 동안 1.10–1.14 사이에서 유지 → 순간적인 요동이 아니라 이 모형(MACE-OFF23 small)이 주는 결과로 봄
  - 같은 조건의 TIP3P(0.991)는 실험에 가까움 → "분자 모양이 움직이는 모형"이 곧 "더 정확한 밀도"는 아님
- **구조**: 첫 봉우리 위치는 두 모형이 같음 (2.78 Å, 실험 약 2.8 Å)
  - 같은 거리(3.5 Å)까지 센 이웃 수가 MACE에서 1개 많음 (6.34 vs 5.30) → 더 조밀한 물이라는 밀도 결과와 맞음
- **확산**: 실험보다 느림 (1.37 vs 2.3 × 10⁻⁵ cm²/s)
  - 더 조밀하게 뭉친 물이 덜 움직이는 것과 맞는 방향
  - 작은 상자(12 Å)와 Langevin 마찰도 확산을 느리게 하는 쪽으로 작용
- **진동**: 액체 물 실험값(굽힘 약 1645, 신축 약 3400 cm⁻¹)과 비교하면 신축이 약 250 cm⁻¹ 높음
  - 고전 MD라 원자핵의 양자 효과(영점 진동)가 빠져 있음
- **한계**: 물 64개, NPT 10 ps, 생산 10 ps로 짧고 작음 → 압력이 ±2700 bar로 크게 흔들림
  - 더 큰 상자와 긴 계산은 한 걸음 0.3 s인 CPU 계산으로는 어려움

## ✍️ 배운 점
- 분자 모양을 고정하던 모형(TIP3P)에서 움직이는 모형(MACE)으로 바꾸면 time step부터 다시 확인해야 한다는 점
- 계산 비용이 큰 모형은 스레드 수·정밀도·상자 크기를 먼저 재 보고 정해야 한다는 점
- 더 정교한 모형이 모든 값을 더 잘 맞히는 것은 아니라는 점 (밀도는 TIP3P가 더 가까움)

---

## 📂 Files
```
05_Water_Box_MACE-OFF23/
├─ code/      mace_tools.py, 0_speed_test.py, 1_nvt_equilibrate.py, 2_dt_test.py, 3_npt.py,
│             4_nvt_production.py, 5_analyze.py
├─ results/   box_init.traj, nvt_eq.traj, npt.traj, nvt_prod.traj, nvt_eq.txt, npt.txt, nvt_prod.txt,
│             dt_test.npz, dt_test.txt, velocities.npz, speed_test.txt, analysis.txt
└─ images/    ase_gui_box_init.png, ase_gui_liquid.png, nvt_equilibration.png, dt_test.png,
              npt_convergence.png, rdf_mace_vs_tip3p.png, geometry.png, msd.png, vibrational_spectrum.png
```
- 실행: `05_Water_Box_MACE-OFF23` 폴더에서 `python code/0_speed_test.py` → `1_nvt_equilibrate.py` → … → `5_analyze.py` (5번은 04의 결과 파일도 읽음)

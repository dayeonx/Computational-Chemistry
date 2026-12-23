# 03. Simulated Annealing : 담금질로 물 헥사머의 안정한 구조 찾기

## 📌 Overview
- **목표**: 물 분자 6개(헥사머)의 가장 안정한 구조를 담금질(simulated annealing)로 찾기
- **도구**: Python, ASE 3.22.1 (`TIP3P`, `Langevin`, `FixBondLengths`, `BFGS`), NumPy, matplotlib, ase gui
- **방법**: 무작위 출발 구조 5개 → 800 K에서 10 K까지 10단계로 식히는 MD → BFGS 최적화 → 수소결합 개수로 구조 판정
- **핵심 결과**: 5번 중 4번은 수소결합 7개(book) 구조, 가장 낮은 에너지 **−1.976 eV** (참고값 −2.03 eV보다 0.054 eV 높음), 1번은 두 조각으로 갈라짐

---

## 📖 Background

### 에너지 지형과 극소점
- 물 6개는 수소결합 연결 방식에 따라 ring, book, cage, prism 등 **극소점이 여러 개**
- BFGS 같은 최적화는 출발점에서 가장 가까운 극소점으로만 내려감 → 더 낮은 극소점이 있어도 갇힘

### 담금질(Simulated Annealing)
- 금속을 뜨겁게 달궜다가 천천히 식히면 결함이 적은 결정이 되는 원리를 계산에 적용
- **높은 온도**: 에너지 장벽을 넘어 여러 골짜기를 돌아다님
- **천천히 식힘**: 점점 낮은 골짜기에 머무는 시간이 길어지다가 깊은 극소점에 자리 잡음
- 마지막에 BFGS로 극소점 바닥까지 정확히 내려감

### Langevin 열욕 (NVT)
- 운동방정식에 마찰력과 무작위 힘을 더해 온도를 목표값 근처로 유지
- 마찰 계수 5 ps⁻¹ → 약 0.2 ps마다 열욕과 에너지를 주고받음

### 강체 TIP3P 물
- O–H 거리와 H···H 거리를 고정(`FixBondLengths`) → 결합 길이와 H–O–H 각이 바뀌지 않음
- 분자 하나의 자유도 = 병진 3 + 회전 3 = 6 → 전체 6N − 3 = 33 (질량 중심 운동 3 제외)
- **ase gui의 T 값**은 원자 수 기준 3 × 18 = 54 자유도로 나눔 → 실제 온도의 약 0.61배로 보임

### 수소결합 개수로 구조 판정
| 수소결합 수 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|
| 구조 | ring | book | cage | prism |

- 수소결합 기준: H···O 거리 < 2.5 Å, O–H···O 각 > 130°

---

## 🛠 Method & Code

| 단계 | 파일 | 내용 |
|---|---|---|
| — | [`hexamer_tools.py`](code/hexamer_tools.py) | 강체 물 제약, PBC로 흩어진 분자를 한 덩어리로 모으기, 수소결합 수, 조각 수 (모든 단계 공통 사용) |
| 1 | [`1_build_hexamer.py`](code/1_build_hexamer.py) | 무작위 출발 구조 5개 (7 Å 정육면체 안에 분자 6개를 무작위 방향으로 배치, 15 Å 상자, PBC) |
| 2 | [`2_simulated_annealing.py`](code/2_simulated_annealing.py) | 800 → 10 K, 10단계 × 10 ps (dt = 2 fs), 5개를 동시에 실행 |
| 3 | [`3_relax_and_identify.py`](code/3_relax_and_identify.py) | 마지막 장면을 한 덩어리로 모아 BFGS 최적화 (fmax 10⁻⁴ eV/Å) → 수소결합 수로 구조 판정 |
| 4 | [`4_plot_annealing.py`](code/4_plot_annealing.py) | 담금질 과정 그래프, 5번 실행 비교 그래프 |
| 5 | [`5_cutoff_check.py`](code/5_cutoff_check.py) | 컷오프 4.5 Å → 12 Å → 4.5 Å로 바꿔 가며 다시 최적화 |

**① 온도를 계단식으로 내리는 담금질** (`2_simulated_annealing.py` 핵심 부분)
```python
water.set_constraint(rigid_water(water))
water.calc = TIP3P(rc=4.5)
MaxwellBoltzmannDistribution(water, temperature_K=800, rng=rng)

for stage, T in enumerate(np.linspace(800, 10, 10)):
    md = Langevin(water, 2.0 * units.fs, temperature_K=T,
                  friction=5 / (1000 * units.fs), rng=rng)
    md.attach(record, interval=50)
    md.run(5000)
```
- 단계마다 목표 온도만 바꾼 새 Langevin으로 이어서 계산 (위치와 속도는 그대로 이어짐)
- 온도: 800 → 712 → 624 → 537 → 449 → 361 → 273 → 186 → 98 → 10 K

**② 구조 판정** (`3_relax_and_identify.py` 핵심 부분)
```python
cluster = unwrap_cluster(last)
cluster.set_constraint(rigid_water(cluster))
cluster.calc = TIP3P(rc=4.5)
BFGS(cluster, logfile=None).run(fmax=1e-4, steps=5000)
nhb = len(hydrogen_bonds(cluster))
```
- PBC 상자 경계에 걸쳐 나뉘어 보이는 분자들을 가장 가까운 위치로 옮겨 한 덩어리로 만든 뒤 최적화

---

## 🖼 Results

### ① 800 K: 흩어진 물 분자들

<img src="images/ase_gui_hot_box.png" width="480">

- seed 4, 5 ps 시점 (800 K), View → Repeat 2×2×2로 상자를 반복해서 표시
- 분자들이 수소결합 없이 따로 떨어져 상자 안을 돌아다님

### ② 담금질 과정

<img src="images/annealing_profile.png" width="640">

- 위: 온도가 목표 계단(검은 선)을 따라 내려감, 주황(ase gui 기준 T)은 파랑(실제 T)의 약 0.61배
- 아래: 400 K 이상에서는 에너지가 0 ~ −0.6 eV 사이에서 크게 흔들림 → 70–90 ps(186–98 K)에서 크게 떨어지며 구조가 자리 잡음
- seed 1(파랑)만 −1.5 eV에서 멈춤

### ③ 5번 실행 결과

| seed | 조각 수 | 담금질 끝 E (eV) | BFGS 뒤 E (eV) | 수소결합 | 구조 |
|---|---|---|---|---|---|
| 1 | 2 | −1.506 | −1.516 | 5 | 두 조각 |
| 2 | 1 | −1.898 | −1.907 | 7 | book |
| 3 | 1 | −1.891 | −1.907 | 7 | book |
| **4** | 1 | −1.958 | **−1.976** | 7 | book |
| 5 | 1 | −1.787 | −1.806 | 7 | book |

<img src="images/runs_comparison.png" width="560">

- 점선: 수업에서 제시된 참고값 (book, −2.03 eV)

### ④ 가장 낮은 구조 (seed 4, −1.976 eV)

<img src="images/ase_gui_best_hexamer.png" width="420">

- View → Settings에서 원자 크기 0.7, Show bonds로 O–H 결합 표시 (수소결합은 선으로 표시되지 않음)

원자료: [`sa_summary.txt`](results/sa_summary.txt), [`sa_seed1.txt`](results/sa_seed1.txt) – [`sa_seed5.txt`](results/sa_seed5.txt), [`cutoff_check.txt`](results/cutoff_check.txt)

---

## 💡 Discussion
- **참고값에 닿지 못함**: 가장 낮은 값 −1.976 eV, 참고값 −2.03 eV보다 0.054 eV 높음
  - 한 단계 10 ps로 식히는 속도가 빨랐거나, 5번으로는 시도 횟수가 부족했을 가능성
- **출발이 달라도 같은 극소점**: seed 2와 3은 출발 구조가 달랐지만 같은 구조(−1.9068 eV)에 도착
- **수소결합 개수만으로는 부족함**: 4개 모두 수소결합 7개(book)로 판정됐지만 에너지가 −1.81 ~ −1.98 eV로 서로 다름
  - 수소결합 수는 같아도 연결 방식이나 방향이 다른 구조일 수 있음
- **seed 1은 왜 조각났을까**: 컷오프 4.5 Å → 4.5 Å보다 멀리 떨어진 두 조각 사이에는 힘이 전혀 없음 → 식는 동안 다시 만나지 못함
  - 12 Å로 늘리면 서로 끌어당겨 한 덩어리로 합쳐지고, 다시 4.5 Å로 최적화하면 −1.919 eV (seed 2·3보다 낮음)

  | seed | 4.5 Å | 12 Å | 12 Å → 4.5 Å |
  |---|---|---|---|
  | 1 | −1.516 (2조각) | **−2.072** (1덩어리) | −1.919 |
  | 2, 3 | −1.907 | −1.896 | −1.907 |
  | 4 | **−1.976** | −1.929 | −1.966 |
  | 5 | −1.806 | −1.841 (수소결합 8) | −1.826 |

  <img src="images/ase_gui_seed1_merged.png" width="360">

- **컷오프에 따라 1등이 바뀜**: 12 Å에서는 seed 1, 4.5 Å에서는 seed 4가 가장 낮음
  - seed 4·5는 컷오프를 바꿨다 돌아오면 처음과 다른 값 → 바로 옆의 다른 극소점으로 옮겨 감 (에너지 지형이 울퉁불퉁함)
- **계산 시간**: 5개 동시 실행에 약 2시간 10분, 대부분은 힘 계산이 아니라 PBC에서 강체 제약(`FixBondLengths`)을 맞추는 계산에 쓰임

## ✍️ 배운 점
- 담금질은 출발이 달라도 같은 답에 도착하기도 하지만, 몇 번 돌려야 충분한지는 결과를 비교해 보고 판단해야 한다는 점
- 컷오프는 속도만을 위한 설정이 아니라, 어느 구조가 가장 안정한지라는 결론까지 바꿀 수 있는 선택이라는 점
- ase gui의 T 값처럼 프로그램이 보여 주는 숫자가 내 계산 조건(강체 물)과 맞는지 확인해야 한다는 점

---

## 📂 Files
```
03_Simulated_Annealing_Water_Hexamer/
├─ code/      hexamer_tools.py, 1_build_hexamer.py, 2_simulated_annealing.py,
│             3_relax_and_identify.py, 4_plot_annealing.py, 5_cutoff_check.py
├─ results/   init_seed1–5.traj, sa_seed1–5.traj, sa_seed1–5.txt, relaxed_seed1–5.traj,
│             best_hexamer.traj, sa_summary.txt, cutoff_seed1–5.traj, cutoff_check.txt
└─ images/    ase_gui_hot_box.png, annealing_profile.png, runs_comparison.png,
              ase_gui_best_hexamer.png, ase_gui_seed1_merged.png
```
- 실행: `03_Simulated_Annealing_Water_Hexamer` 폴더에서 `python code/1_build_hexamer.py` → `2_simulated_annealing.py` → … → `5_cutoff_check.py`

# 02. Ar2 NVE MD : 아르곤 이합체 분자동역학과 Velocity Verlet 직접 구현

## 📌 Overview
- **목표**: 아르곤 원자 두 개의 운동을 NVE-MD로 계산하고, Velocity Verlet 적분기를 직접 구현해 ASE 결과와 비교
- **도구**: Python, ASE 3.22.1 (`LennardJones`, `VelocityVerlet`), NumPy, matplotlib, ase gui
- **핵심 결과**: 직접 구현한 VV = ASE VV (위치 차이 3×10⁻¹³ Å), 에너지 오차 ∝ dt², 결합 유지 한계 = −E<sub>pot</sub>(d₀) (4 Å 출발 시 10.6 meV ≈ 123 K), 진동수 28.1 cm⁻¹

---

## 📖 Background

### 분자동역학(MD)과 NVE
- 원자에 작용하는 힘으로 뉴턴 운동방정식(F = ma)을 작은 시간 간격 Δt마다 풀어 원자 궤적을 얻는 방법
- **NVE**: 입자 수·부피·총 에너지 일정 (외부와 열 교환 없음) → **총 에너지 보존**이 계산이 맞는지 확인하는 기준

### Lennard-Jones 퍼텐셜

$$
V(r) = 4\varepsilon\left[\left(\frac{\sigma}{r}\right)^{12} - \left(\frac{\sigma}{r}\right)^{6}\right]
$$

- r⁻¹²: 가까울 때 반발, r⁻⁶: 분산력(인력)

| 매개변수 | 값 |
|---|---|
| ε (우물 깊이) | 0.01155 eV (= 93.2 cm⁻¹ ≈ 134 K) |
| σ | 3.372 Å |
| 평형 거리 r₀ = 2<sup>1/6</sup>σ | 3.785 Å |
| 컷오프 r<sub>c</sub> = 3σ (ASE 기본) | 10.1 Å (이 거리에서 V = 0이 되도록 이동) |

- **어디에?** 비활성 기체, 고전 힘장의 반데르발스 항 (01 TIP3P의 O–O 항도 LJ)

### Velocity Verlet
1. a(t) = F(t) / m
2. r(t+Δt) = r(t) + v(t)Δt + ½a(t)Δt²
3. a(t+Δt) = F(r(t+Δt)) / m
4. v(t+Δt) = v(t) + ½[a(t) + a(t+Δt)]Δt

- 한 단계에 힘 계산 한 번, 시간 가역적 → 오래 돌려도 총 에너지가 한쪽으로 벗어나지 않음
- **Δt 선택**: 너무 작으면 느리고, 너무 크면 에너지 보존이 깨짐

---

## 🛠 Method & Code

| 단계 | 파일 | 내용 |
|---|---|---|
| — | [`velocity_verlet.py`](code/velocity_verlet.py) | 직접 구현한 VV 함수 + Ar₂ 생성 함수 (2~5단계 공통 사용) |
| 1 | [`1_ase_nve.py`](code/1_ase_nve.py) | ASE 내장 VV로 NVE-MD (d₀ = 4.0 Å, dt = 1 fs, 10 ps) |
| 2 | [`2_my_velocity_verlet.py`](code/2_my_velocity_verlet.py) | 직접 구현한 VV로 충돌 계산 (8 Å에서 서로 접근) + 같은 조건의 ASE 결과와 비교 |
| 3 | [`3_timestep_test.py`](code/3_timestep_test.py) | dt = 1–50 fs, 느린/빠른 충돌에서 총 에너지 오차 비교 |
| 4 | [`4_bound_or_escape.py`](code/4_bound_or_escape.py) | 처음 운동에너지를 늘려 가며 충돌 후 붙어 있는지 / 날아가는지 판정 |
| 5 | [`5_vibration.py`](code/5_vibration.py) | 평형 근처에서 진동시켜 주기 측정 → 진동수, 조화 근사와 비교 |

**① 직접 구현한 Velocity Verlet** (`velocity_verlet.py` 핵심 부분)
```python
a = atoms.get_forces() / m
for step in range(nsteps):
    r = r + v * dt + 0.5 * a * dt ** 2
    atoms.set_positions(r)
    a_new = atoms.get_forces() / m
    v = v + 0.5 * (a + a_new) * dt
    a = a_new
```
- 위 4단계 공식을 그대로 옮긴 코드, ASE는 힘 계산(`get_forces`)에만 사용
- `a`를 다음 단계로 넘겨 힘 계산을 한 단계에 한 번만 함

**② 계산기 설정**
```python
atoms.calc = LennardJones(epsilon=0.01155, sigma=3.372)
```
- 인자 이름은 `epsilon` → `eps=`로 쓰면 ASE가 **오류 없이 무시**하고 기본값 ε = 1 eV로 계산 (💡 Discussion 참고)

**③ 내 VV와 ASE VV 비교**
```python
dyn = VelocityVerlet(ref, timestep=dt * units.fs)
dyn.attach(lambda: ase_dist.append(ref.get_distance(0, 1)), interval=1)
dyn.run(nsteps)
diff = np.abs(dist - ase_dist).max()
```
- 같은 처음 조건으로 두 적분기를 돌려 매 단계 원자 사이 거리 비교

---

## 🖼 Results

### ① ASE NVE-MD (d₀ = 4.0 Å, 10 ps)

<img src="images/ase_nve_energy.png" width="560">

- 4.0 Å(평형보다 늘어난 상태)에서 정지 출발 → 3.63–4.00 Å 사이 진동, 주기 1.25 ps
- 운동·위치에너지가 서로 바뀌고 총 에너지는 일정 (−10.57 meV)

### ② 직접 구현한 VV로 충돌 계산

| ase gui: 가장 가까운 순간 (1.90 ps) | ase gui: Tools → Graphs (`i, ekin, epot, e`) |
|:---:|:---:|
| <img src="images/ase_gui_ar2_collision.png" width="330"> | <img src="images/ase_gui_graphs.png" width="420"> |
| 두 원자가 3.33 Å까지 접근 | 파랑 운동 / 초록 위치 / 보라 총 에너지<br>(가로축: 장면 번호, 1장면 = 10 fs / 세로축: eV) |

<img src="images/my_vv_collision.png" width="560">

| 항목 | 값 |
|---|---|
| 처음 조건 | d₀ = 8.0 Å, 원자마다 0.001 Å/fs로 접근, dt = 1 fs |
| 가장 가까운 거리 | 3.330 Å (1.90 ps) |
| 6 ps 뒤 거리 | 12.3 Å (다시 멀어짐) |
| 총 에너지 변화 | 4×10⁻⁴ meV |
| **내 VV와 ASE VV 위치 차이** | **3.4×10⁻¹³ Å** |

- matplotlib 그래프와 ase gui Graphs 창이 같은 모양 → 같은 결과
- 총 에너지(약 +4 meV)가 0보다 커서 한 번 튕긴 뒤 날아감

### ③ 시간 간격(dt)과 에너지 보존

<img src="images/timestep_test.png" width="720">

| dt (fs) | 느린 충돌 (0.001 Å/fs) 최대 오차 | 빠른 충돌 (0.005 Å/fs) 최대 오차 |
|---|---|---|
| 1 | 2.2×10⁻⁴ meV (0.005%) | 7.4×10⁻³ meV (0.007%) |
| 5 | 5.4×10⁻³ meV (0.13%) | 0.19 meV (0.18%) |
| 10 | 0.022 meV (0.53%) | 0.69 meV (0.67%) |
| 20 | 0.088 meV (2.1%) | 2.9 meV (2.8%) |
| 50 | 0.62 meV (15%) | 28 meV (27%) |

- 괄호: 처음 운동에너지 대비 비율
- 오차 ∝ dt² (오른쪽 log-log 그래프의 점선), 오차는 **충돌 순간에만** 생김

### ④ 충돌 뒤 붙어 있을까, 날아갈까

<img src="images/bound_or_escape.png" width="720">

| 출발 거리 d₀ | E<sub>pot</sub>(d₀) | MD에서 찾은 경계 | 이론값 −E<sub>pot</sub>(d₀) | 온도 환산 (E = k<sub>B</sub>T) |
|---|---|---|---|---|
| 4.0 Å | −10.57 meV | 10.0–11.0 meV | 10.57 meV | 122.6 K |
| 6.0 Å | −1.35 meV | 1.2–1.4 meV | 1.35 meV | 15.6 K |

- 왼쪽: 경계를 넘으면 최대 거리가 갑자기 컷오프(10.1 Å)까지 감 → 날아감
- 오른쪽: 경계 바로 아래(실선)는 계속 진동, 바로 위(점선)는 날아감

### ⑤ 진동수

<img src="images/vibration.png" width="720">

| d₀ (Å) | 주기 (fs) | 진동수 (cm⁻¹) |
|---|---|---|
| 3.80 | 1186.9 | 28.10 |
| 3.85 | 1193.7 | 27.94 |
| 4.00 | 1250.5 | 26.67 |
| 4.20 | 1383.8 | 24.10 |
| 4.50 | 1671.7 | 19.95 |
| 조화 근사 (k = V″(r₀) = 0.0580 eV/Å²) | 1186.5 | 28.11 |

원자료: [`my_vv_vs_ase.txt`](results/my_vv_vs_ase.txt), [`timestep_test.txt`](results/timestep_test.txt), [`bound_or_escape.txt`](results/bound_or_escape.txt), [`vibration.txt`](results/vibration.txt), [`ase_nve.log`](results/ase_nve.log)

---

## 💡 Discussion
- **`eps` vs `epsilon`**: 처음 실습 코드는 `LennardJones(eps=0.01155)`로 썼는데, ASE는 모르는 인자를 오류 없이 무시 → ε = 1 eV(87배 깊은 우물)로 계산됨
  - 그때 나온 E<sub>pot</sub> = −0.915 eV가 이 경우와 정확히 일치 (바르게 쓰면 −0.0106 eV)
  - 결과 값의 크기가 물리적으로 맞는지 확인해야 하는 이유
- **dt와 에너지 오차**: VV는 2차 방법 → 에너지 오차 ∝ dt²
  - 오차는 가파른 반발벽에서 빠르게 움직이는 충돌 순간에 집중 → **가장 빠르고 가파른 순간이 dt의 기준**
  - dt ≤ 20 fs: 충돌이 끝나면 에너지가 원래대로 돌아옴 / 빠른 충돌 + dt 50 fs: 충돌 뒤 −19 meV 어긋난 채 남음 (적분 불안정)
- **붙어 있을 조건 = 총 에너지 < 0**: 최대 운동에너지는 출발 거리에 따라 달라짐 (−E<sub>pot</sub>(d₀))
  - **아주 멀리서 출발한 원자 두 개는 절대 붙지 않음** → 총 에너지 ≥ 0이고, 에너지를 가져갈 세 번째 입자가 없음
  - 실제 기체에서 Ar₂는 세 원자가 동시에 부딪힐 때 생김
- **비조화성**: 작은 진폭에서는 조화 근사(28.1 cm⁻¹)와 일치, 많이 늘릴수록 진동수 감소 (4.5 Å에서 20.0 cm⁻¹)
  - LJ 우물은 바깥쪽이 더 완만 → 크게 진동할수록 느려짐
  - 참고: 흔히 인용되는 "93.2 cm⁻¹"은 진동수가 아니라 **우물 깊이 ε**를 cm⁻¹로 바꾼 값

## ✍️ 배운 점
- 4단계 공식만으로 MD 적분기를 직접 만들 수 있고, 라이브러리 결과와 비교해 검증할 수 있다는 점
- dt는 계산 전체가 아니라 가장 빠르고 가파른 순간(충돌)을 기준으로 정해야 한다는 점
- 인자 이름 하나가 틀려도 오류 없이 다른 값으로 계산될 수 있어, 결과 값의 크기를 물리적으로 확인하는 습관이 필요하다는 점

---

## 📂 Files
```
02_Ar2_NVE_MD/
├─ code/      velocity_verlet.py, 1_ase_nve.py, 2_my_velocity_verlet.py,
│             3_timestep_test.py, 4_bound_or_escape.py, 5_vibration.py
├─ results/   ase_nve.traj, ase_nve.log, my_vv_collision.traj, my_vv_vs_ase.txt,
│             timestep_test.txt, bound_or_escape.txt, vibration.txt
└─ images/    ase_gui_ar2_collision.png, ase_gui_graphs.png, ase_nve_energy.png,
              my_vv_collision.png, timestep_test.png, bound_or_escape.png, vibration.png
```
- 실행: `02_Ar2_NVE_MD` 폴더에서 `python code/1_ase_nve.py` → `2_my_velocity_verlet.py` → … → `5_vibration.py`

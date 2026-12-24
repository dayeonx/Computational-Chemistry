# 06. NWChem MO Diagram : H₂, HF, HCl, HBr, CH₄의 분자 궤도 도표

## 📌 Overview
- **목표**: DFT(B3LYP)로 작은 분자들의 분자 궤도(MO) 에너지와 모양을 계산하고, 어떤 원자 궤도(AO)가 어떤 MO를 만드는지 분석
- **도구**: Python, ASE 3.22.1, NWChem 7.3.1 (B3LYP, cc-pVDZ / TZ / QZ, dplot), NumPy, matplotlib
- **방법**: 기저 함수 수렴 확인 (DZ → TZ → QZ 구조 최적화) → 수렴된 기저로 단일점 계산 → MO 에너지·AO 기여 정리 → 궤도 단면 그림
- **핵심 결과**: 결합 길이는 cc-pVTZ에서 실험값과 0.2~0.7% 차이, HF의 HOMO는 **F 2p 비공유 전자쌍(π)**, HF → HCl → HBr로 갈수록 **HOMO가 −11.1 → −9.2 → −8.5 eV로 올라감**

---

## 📖 Background

### 분자 궤도 = 원자 궤도의 선형 결합 (LCAO)
- 분자 궤도 φᵢ를 원자에 놓인 기저 함수 χ의 합으로 표현: φᵢ = Σ c<sub>αi</sub> χ<sub>α</sub>
- SCF 계산으로 계수 c와 궤도 에너지 εᵢ를 구함 → 계수가 큰 AO가 그 MO의 "재료"
- 이 노트의 AO 기여(%)는 NWChem 출력에 찍힌 계수의 제곱 비율 (대략적인 비중)

### 기저 함수 (cc-pVXZ)
| | H 원자의 함수 | 의미 |
|---|---|---|
| cc-pVDZ | 2s1p | 원자가 궤도를 2개씩 (double zeta) + 분극 함수 |
| cc-pVTZ | 3s2p1d | 3개씩 (triple zeta) |
| cc-pVQZ | 4s3p2d1f | 4개씩 (quadruple zeta) |
- 기저가 클수록 궤도를 더 자유롭게 표현 → 에너지가 낮아지며 한 값으로 수렴

### HOMO와 LUMO
- **HOMO**: 전자가 채워진 가장 높은 궤도 / **LUMO**: 비어 있는 가장 낮은 궤도
- 근사적으로 −ε<sub>HOMO</sub> ≈ 이온화 에너지 (Koopmans), 단 B3LYP는 이 값을 작게 주는 경향이 있음
- 같은 에너지의 궤도가 여러 개면 **겹침(축퇴)** → 선형 분자의 π (2중), 메테인의 t₂ (3중)

---

## 🛠 Method & Code

| 단계 | 파일 | 내용 |
|---|---|---|
| — | [`mo_tools.py`](code/mo_tools.py) | 시작 구조, B3LYP 계산기, NWChem 출력에서 MO 읽기, AO 기여 정리, dplot으로 궤도 cube 파일 쓰기 |
| 1 | [`1_basis_convergence.py`](code/1_basis_convergence.py) | H₂, HF, HCl, HBr × cc-pVDZ / TZ / QZ BFGS 최적화 (12개, 8개씩 동시에) |
| 2 | [`2_mo_diatomics.py`](code/2_mo_diatomics.py) | cc-pVTZ 구조에서 단일점 계산 → MO 표, 궤도 단면 |
| 3 | [`3_methane.py`](code/3_methane.py) | 메테인 B3LYP/cc-pVDZ 최적화 + 단일점 계산 → MO 표, 궤도 단면 |
| 4 | [`4_plot.py`](code/4_plot.py) | 수렴 그래프, MO 도표, 궤도 그림 |

- 설정: B3LYP, 닫힌 껍질(singlet), BFGS fmax = 0.01 eV/Å
- 계산 시간: 약 16분 (1번과 3번은 동시에 실행)
- NWChem은 경로에 한글이나 띄어쓰기가 있으면 파일을 열지 못함 → 작업 파일은 WSL 홈의 `~/nwchem_work_06`에 만들고, 결과 표와 그림 데이터만 이 폴더에 저장
- HBr은 ASE 분자 목록에 없어서 직접 만듦

**① NWChem 출력에서 MO 읽기** (`mo_tools.py`)
```python
text = open(nwo).read().split('DFT Final Molecular Orbital Analysis')[-1]
for block in re.split(r'(?= Vector\s+\d+)', text)[1:]:
    m = _VECTOR.search(block)
    coeffs = [(float(c), int(a), el, fn) for _, c, a, el, fn in _COEFF.findall(block)]
    mos.append(dict(index=int(m.group(1)), occ=float(m.group(2).replace('D', 'E')),
                    energy=float(m.group(3).replace('D', 'E')) * HARTREE, coeffs=coeffs))
```
- 각 MO 블록에서 번호, 점유 수, 에너지, (계수, 원자, AO 종류)를 읽음 → AO 종류별로 계수 제곱을 더해 비율로 표시

**② 궤도 모양: NWChem dplot** (`mo_tools.py`)
```python
lines += ['dplot', f'  vectors {name}.movecs', '  LimitXYZ',
          *[f'  {-half} {half} {n}'] * 3, '  spin total', '  gaussian',
          f'  orbitals view; 1; {k}', f'  output {name}_mo{k}.cube', 'end', 'task dplot']
```
- 단일점 계산이 남긴 궤도 파일(`.movecs`)을 다시 읽어 ±4 Å 격자(81³) 위의 궤도 값을 cube 파일로 씀 → 분자 평면(xz)에서 자른 단면만 저장해 그림
- 에너지가 같은 궤도(π, t₂)는 NWChem이 p<sub>x</sub>·p<sub>y</sub>를 섞어서 내놓으므로, 분자 평면에 가장 많이 놓이도록 다시 조합해서 그림

---

## 🖼 Results

### ① 기저 함수 수렴

<img src="images/basis_convergence.png" width="820">

| 결합 길이 (Å) | cc-pVDZ | cc-pVTZ | cc-pVQZ | 실험 |
|---|---|---|---|---|
| H₂ | 0.762 | **0.743** | 0.742 | 0.741 |
| HF | 0.927 | **0.922** | 0.922 | 0.917 |
| HCl | 1.297 | **1.283** | 1.282 | 1.275 |
| HBr | 1.433 | **1.425** | 1.424 | 1.415 |

- 에너지는 TZ → QZ에서도 15~330 meV 더 내려가지만, 결합 길이(차이 2 mÅ 이하)와 HOMO 에너지(0.01~0.24 eV)는 TZ에서 거의 수렴 → MO 분석은 **cc-pVTZ** 사용
- 원자료: [`basis_convergence.txt`](results/basis_convergence.txt)

### ② H₂와 HF

<img src="images/mo_diagram_H2_HF.png" width="820">

<img src="images/orbitals_H2_HF.png" width="720">

| HF의 MO | 에너지 (eV) | 주요 AO | 성격 |
|---|---|---|---|
| 1 | −671.3 | F 1s | 내각 (그림에서 생략) |
| 2 | −32.5 | F s 95% | 거의 F 2s |
| 3 | −14.9 | F p<sub>z</sub> 60%, F s 22%, H s 17% | **σ 결합** |
| 4, 5 (HOMO) | −11.1 | F p<sub>x</sub>, p<sub>y</sub> 100% | **π 비공유 전자쌍** |
| 6 (LUMO) | 0.45 | H s 62%, F s 31% | **σ\* 반결합** |

- H₂: HOMO = 두 H 1s가 같은 부호로 합쳐진 σ<sub>g</sub>, LUMO = 반대 부호로 합쳐져 가운데 마디가 생긴 σ<sub>u</sub>\*
- 원자료: [`mo_H2.txt`](results/mo_H2.txt), [`mo_HF.txt`](results/mo_HF.txt)

### ③ HF → HCl → HBr

<img src="images/mo_diagram_HX.png" width="620">

<img src="images/orbitals_HX.png" width="720">

| | HF | HCl | HBr |
|---|---|---|---|
| σ 결합 궤도 (eV) | −14.85 | −12.94 | −12.21 |
| π HOMO (eV) | −11.14 | −9.15 | −8.49 |
| σ\* LUMO (eV) | 0.45 | −0.14 | −0.60 |
| HOMO–LUMO 차이 (eV) | 11.59 | 9.01 | 7.89 |
| 실험 이온화 에너지 (eV) | 16.03 | 12.75 | 11.67 |
| σ 결합에서 할로젠 / H 비중 | 82% / 17% | 77% / 23% | 76% / 24% |

- 원자료: [`mo_HCl.txt`](results/mo_HCl.txt), [`mo_HBr.txt`](results/mo_HBr.txt)

### ④ 메테인 (B3LYP/cc-pVDZ)

| MO 도표 | 궤도 단면 (C와 H 2개가 놓인 평면) |
|:---:|:---:|
| <img src="images/mo_diagram_CH4.png" width="330"> | <img src="images/orbitals_CH4.png" width="520"> |

- 구조: C–H 1.099 Å (실험 1.087), H–C–H 109.47° (정사면체)
- MO 2 (−18.8 eV): C s 61% + H s 39%, 네 H와 모두 같은 부호로 겹친 a₁ 결합 궤도
- MO 3·4·5 (HOMO, −10.6 eV): C 2p + H 1s, **세 개가 같은 에너지 (t₂)**
- MO 6 (LUMO, 1.95 eV): C s와 H s가 반대 부호인 a₁\* 반결합 궤도
- 원자료: [`mo_CH4.txt`](results/mo_CH4.txt)

---

## 💡 Discussion
- **기저 수렴**: 전체 에너지는 기저가 커질수록 계속 내려가서 TZ와 QZ 사이에도 차이가 남음
  - 그러나 구조와 궤도 에너지처럼 화학적으로 쓰는 값은 TZ에서 거의 바뀌지 않음 → "무엇이 수렴했는가"를 따로 봐야 함
  - DZ에서는 결합 길이가 10~22 mÅ 길게 나와 실험과의 차이 대부분이 기저 부족에서 옴
- **HF는 극성 결합**: σ 결합 궤도의 82%가 F 쪽 (F 2p<sub>z</sub> + F 2s), H는 17%
  - 결합 전자쌍이 F 쪽으로 치우침 → H는 부분 양전하, F는 부분 음전하
  - 반대로 σ\* (LUMO)는 H 쪽 비중이 큼 (H s 62%) → 전자를 받을 때는 H 쪽으로 들어감
- **HOMO는 결합에 참여하지 않는 π 궤도**: F 2p<sub>x</sub>·2p<sub>y</sub>는 H 1s와 대칭이 맞지 않아 섞이지 않음 → 순수한 비공유 전자쌍
- **HF → HCl → HBr**
  - 할로젠의 원자가 궤도가 2p → 3p → 4p로 커지고 핵에서 멀어짐 → 전자를 덜 단단히 붙잡아 HOMO가 올라감 (−11.1 → −9.2 → −8.5 eV)
  - 실험 이온화 에너지도 같은 순서로 작아짐 (16.0 → 12.7 → 11.7 eV)
  - 다만 −ε<sub>HOMO</sub>는 실험값보다 3.2~4.9 eV 작음 → B3LYP 궤도 에너지는 경향은 맞지만 절대값으로 이온화 에너지를 대신할 수는 없음
  - 결합 길이가 길어지고 (0.92 → 1.28 → 1.42 Å) σ와 σ\* 사이 간격이 좁아짐 → 결합이 약해지는 방향과 일치
- **메테인의 3중 겹침**: 정사면체에서는 C 2p<sub>x</sub>, 2p<sub>y</sub>, 2p<sub>z</sub>가 네 H와 똑같은 방식으로 겹침 → 세 궤도의 에너지가 같음
  - 그래서 메테인의 원자가 전자 8개는 a₁ (2개) + t₂ (6개)로 채워짐 → sp³ 혼성 그림(같은 결합 4개)과 달리 에너지 준위는 두 종류

## ✍️ 배운 점
- MO 도표의 각 준위가 어떤 AO로 만들어졌는지 출력의 계수로 직접 확인할 수 있다는 점
- 기저 수렴은 "전체 에너지"가 아니라 보고 싶은 값을 기준으로 판단해야 한다는 점
- 같은 에너지로 겹친 궤도는 프로그램이 내놓는 모양이 하나로 정해져 있지 않다는 점

---

## 📂 Files
```
06_NWChem_MO_Diagram/
├─ code/      mo_tools.py, 1_basis_convergence.py, 2_mo_diatomics.py, 3_methane.py, 4_plot.py
├─ results/   basis_convergence.txt, H2_opt.traj, HF_opt.traj, HCl_opt.traj, HBr_opt.traj (DZ, TZ, QZ 구조),
│             CH4_opt.traj, mo_H2.txt, mo_HF.txt, mo_HCl.txt, mo_HBr.txt, mo_CH4.txt,
│             orbital_slices_diatomics.npz, orbital_slices_CH4.npz (궤도 단면)
└─ images/    basis_convergence.png, mo_diagram_H2_HF.png, mo_diagram_HX.png, mo_diagram_CH4.png,
              orbitals_H2_HF.png, orbitals_HX.png, orbitals_CH4.png
```
- 실행: `06_NWChem_MO_Diagram` 폴더에서 `python code/1_basis_convergence.py` → `2_mo_diatomics.py` → `3_methane.py` → `4_plot.py`
- NWChem 작업 파일(궤도 파일, cube 파일)은 용량이 커서 올리지 않음, 코드로 다시 만들 수 있음

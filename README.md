# Computational Chemistry

- 계산화학을 공부하며 직접 코드를 짜고 돌려 본 분자 시뮬레이션 정리 
- 고전 힘장, 분자동역학(MD), 양자화학(DFT), 머신러닝 퍼텐셜까지 주제별로 구성
- 각 주제: 개념 → 코드 → 결과(그림·값) → 고찰

---

## ⭐ Main Project: Solvent Effects on the Conformational Structure and Dynamics of 1,2-Difluoroethane

<img src="Main_Project_DFE/analysis/results_compare_200ps/fig_dihedral_hist.png" width="480">

- 머신러닝 퍼텐셜 MACE-OFF23으로 DFE의 진공 MD와 물 속 MD를 같은 조건에서 비교
- B3LYP 회전 곡선으로 MACE 검증 → 진공 4 × 500 ps, 물 4 × 200 ps MD → 가설 3개 검증
- 결과: 물에서 gauche 각 73.3° → 66.5°, 전환·회전 약 3배 느려짐, 원인은 물이 높인 회전 장벽(+0.70 kcal/mol)
- 👉 [프로젝트 보기](Main_Project_DFE/README.md) · [Full Report](Main_Project_DFE/REPORT.md)

---

## 📚 Contents

| # | 주제 | 핵심 내용 | 핵심 결과 | 노트 |
|:---:|---|---|---|:---:|
| 01 | TIP3P Water Dimer | TIP3P 물 모형 + BFGS로 물 이합체 평형 구조 계산 | r(O···H) = 1.79 Å, ∠O–H···O = 174°, ΔE = −6.54 kcal/mol | [보기](01_TIP3P_Water_Dimer/README.md) |
| 02 | Ar2 NVE MD | Lennard-Jones 아르곤 이합체 NVE-MD + Velocity Verlet 직접 구현 | 내 VV = ASE VV (차이 3×10⁻¹³ Å), 에너지 오차 ∝ dt², 진동수 28.1 cm⁻¹ | [보기](02_Ar2_NVE_MD/README.md) |
| 03 | Simulated Annealing Water Hexamer | Langevin MD로 800 → 10 K 담금질 + BFGS로 물 6개의 안정한 구조 탐색 | 5번 중 4번 book(수소결합 7), 최저 −1.976 eV (참고값 −2.03 eV), 컷오프에 따라 1등이 바뀜 | [보기](03_Simulated_Annealing_Water_Hexamer/README.md) |
| 04 | Water Box TIP3P MD | 물 216개 상자로 NVT → NPT(분자 압력 직접 구현) → 생산 MD, RDF·확산 분석 | 밀도 0.991 g/cm³ (실험 0.997), O–O 첫 봉우리 2.78 Å, 원자째 늘린 압력은 밀도 0.2로 붕괴 | [보기](04_Water_Box_TIP3P_MD/README.md) |
| 05 | Water Box MACE-OFF23 | 머신러닝 퍼텐셜 MACE-OFF23으로 물 64개 상자: dt 테스트 → NPT → 생산 MD, 04 TIP3P와 비교 | 밀도 1.114 g/cm³ (실험 0.997, TIP3P 0.991), O–H 0.974 Å·H–O–H 105.6°로 분자 모양이 움직임, 유연한 O–H 때문에 dt 0.5 fs 필요 | [보기](05_Water_Box_MACE-OFF23/README.md) |
| 06 | NWChem MO Diagram | B3LYP로 H₂, HF, HCl, HBr, CH₄의 MO 에너지·AO 기여·궤도 모양 계산 | 결합 길이 실험과 0.2~0.7% 차이(cc-pVTZ), HF의 HOMO는 F 2p 비공유쌍, HOMO −11.1 → −9.2 → −8.5 eV (HF → HCl → HBr) | [보기](06_NWChem_MO_Diagram/README.md) |
| 07 | Vibrational Analysis | B3LYP/cc-pVTZ 수치 미분 헤시안으로 HCl, H₂O, CH₄ 진동수 + 이상 기체 열역학 | 조화 진동수 실험보다 2~4% 높음(×0.965면 ±2%), H(298) − H(0)·S는 실험과 0.5% 안 | [보기](07_Vibrational_Analysis/README.md) |
| 08 | Reaction Energy DFT | B3LYP로 메테인 염소화·에텐 수소화의 ΔH(298 K): 전자 에너지 + ZPE + 열 보정, 기저 DZ → QZ 수렴 | TZ에서 수렴, 실험과 1.0~1.5 kcal/mol 차이, 수소화는 ΔZPE +8.4 kcal/mol | [보기](08_Reaction_Energy_DFT/README.md) |
| 09 | PES Scan | B3LYP로 H₂O의 두 O–H 길이에 따른 에너지 지도, 곡률로 진동수(GF), 결합 끊기와 해리 에너지 | 비대칭 신축 진동수가 헤시안과 0.3 cm⁻¹ 차이, 닫힌 껍질은 결합 끊기를 표현 못 함(+2.44 eV), D₀ 실험과 0.14 eV 차이(cc-pVQZ) | [보기](09_PES_Scan/README.md) |

---

## ⚙️ Environment

| 패키지 | 버전 |
|---|---|
| Python | 3.10.22 |
| ASE | 3.22.1 |
| NumPy / SciPy | 1.26.4 / 1.13.1 |
| matplotlib | 3.7.2 |
| NWChem | 7.3.1 |
| PyTorch (CPU) / mace-torch | 2.6.0 / 0.3.14 |

- 실행 환경: Windows 11 + WSL2 (Ubuntu 24.04), conda 환경
- 각 주제의 코드는 해당 폴더에서 실행 (예: `cd 01_TIP3P_Water_Dimer` → `python code/1_build_dimer.py`)

## 📂 Repository Structure
```
computational-chemistry/
├─ README.md
├─ LICENSE
├─ 01_TIP3P_Water_Dimer/
│  ├─ README.md     주제 노트
│  ├─ code/         실행 코드 (1_, 2_, 3_ 순서)
│  ├─ results/      결과 파일 (.traj, 로그, 값 정리)
│  └─ images/       ase gui 화면, 그래프
├─ 02_Ar2_NVE_MD/   (같은 구성)
├─ 03_Simulated_Annealing_Water_Hexamer/   (같은 구성)
├─ 04_Water_Box_TIP3P_MD/   (같은 구성)
├─ 05_Water_Box_MACE-OFF23/   (같은 구성)
├─ 06_NWChem_MO_Diagram/   (같은 구성)
├─ 07_Vibrational_Analysis/   (같은 구성)
├─ 08_Reaction_Energy_DFT/   (같은 구성)
├─ 09_PES_Scan/   (같은 구성)
└─ Main_Project_DFE/   메인 프로젝트 (README, REPORT, 계산 코드와 결과)
```
- 10MB가 넘는 결과 파일(MD 궤적 등)은 용량 문제로 올리지 않음 → 해당 주제 README에 표시, 코드로 다시 만들 수 있음

## 📄 License
- [MIT License](LICENSE)

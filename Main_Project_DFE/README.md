# Solvent Effects on the Conformational Structure and Dynamics of 1,2-Difluoroethane

B3LYP/cc-pVDZ로 검증한 머신러닝 퍼텐셜 MACE-OFF23으로 1,2-difluoroethane(DFE)의 진공 MD와 물 속 MD를 같은 설정으로 수행하고, 물이 분자의 형태 평형·구조·동역학을 어떻게 바꾸는지 정량적으로 비교한 프로젝트이다.

<p align="center">
  <img src="analysis/results_slides/fig_struct_water_box.png" height="280">
  &nbsp;&nbsp;
  <img src="analysis/results_compare_200ps/fig_dihedral_hist.png" height="280">
</p>
<p align="center"><sub>물 60개 상자 속 DFE(왼쪽)와 진공·물에서의 F–C–C–F 이면각 분포(오른쪽, 300 K).</sub></p>

## Key Results

| 관측량 (300 K) | 진공 | 물 | 변화 |
|:---|:---:|:---:|:---:|
| P(gauche) | 0.820 ± 0.015 | 0.879 ± 0.036 | ΔΔG = +0.28 ± 0.21 kcal/mol (1.3σ) |
| gauche φ(F–C–C–F) | 73.3 ± 0.1° | 66.5 ± 0.3° | −6.8° |
| r(C–F) | 1.3935 Å | 1.4061 Å | +0.013 Å |
| gauche ↔ anti 전환 빈도 | 110.5 ± 4.1 ns⁻¹ | 37.5 ± 6.0 ns⁻¹ | 2.9배 느림 |
| C–C 축 회전 상관시간 τ | 0.66 ± 0.02 ps | 2.00 ± 0.27 ps | 3.0배 느림 |
| gauche → anti 자유에너지 장벽 | 2.26 ± 0.12 kcal/mol | 2.96 ± 0.18 kcal/mol | +0.70 ± 0.21 kcal/mol |

<sub>오차는 replica 4개 사이의 표준오차. 물의 전환 빈도에는 gauche(+) ↔ gauche(−) 직접 전환 1회가 포함되어 있다.</sub>

- 물에서 gauche 이면각이 좁아지고 C–F 결합이 늘어남 → 극성인 gauche 형태가 용매에 맞춰 구조 변화
- 형태 전환과 분자 회전이 모두 약 3배 느려짐 → 마찰 대조 계산과 자유에너지 곡선으로 원인이 thermostat이 아닌 회전 장벽 증가임을 확인
- gauche 비율 증가는 예상과 같은 방향이나 1.3σ → 경향으로만 판단

## Approach

```mermaid
flowchart LR
    A["B3LYP/cc-pVDZ<br/>torsion scan"] --> B["MACE-OFF23<br/>validation"]
    B --> C["Vacuum MD<br/>4 × 500 ps"]
    B --> D["Water MD<br/>DFE + 60 H₂O<br/>4 × 200 ps"]
    C --> E["Analysis<br/>population · structure · dynamics"]
    D --> E
    E --> F["Mechanism<br/>friction control · PMF"]
```

- **Potential**: MACE-OFF23 (small). B3LYP/cc-pVDZ relaxed torsion scan 대비 RMSE 0.36 kcal/mol, ΔE(anti − gauche) 0.57 vs 0.48 kcal/mol
- **MD**: Langevin 300 K, dt 1 fs, γ = 0.01 fs⁻¹, 진공과 물에서 모든 설정을 같게 두고 용매만 다르게 함. 물 상자는 실험 밀도(0.997 g/cm³)로 고정
- **Statistics**: gauche·anti 시작 구조 각 2개, 총 4 replica의 평균 ± 표준오차

방법, 검증, 결과, 한계의 전체 내용은 [Full Report](REPORT.md)에 정리하였다.

## Limitations & Future Work
- gauche 비율 차이(H1)는 1.3σ → 물 MD를 약 2 ns로 늘리면 2σ, 약 7 ns면 3σ 수준으로 판단 가능
- 밀도 고정(0.997 g/cm³)과 MACE 장벽 과소평가(약 0.6 kcal/mol)가 주요 한계
- 다음 단계: 물 속 구조의 쌍극자 계산, F 주변 수화 구조 분석으로 장벽 증가의 원인 규명 (자세한 내용은 [Full Report](REPORT.md#discussion))

## Reproducibility

- **Environment**: Python 3.10, ASE 3.22.1, mace-torch 0.3.14, PyTorch 2.6.0 (CPU), NWChem 7.3.1, NumPy, matplotlib
- **Pipeline**: `dft_input` → `mace_validation` → `vacuum_md` → `water_md` → `analysis` 순서로 각 폴더에서 실행 (단계별 명령은 [Report: Reproducibility](REPORT.md#reproducibility))
- **Data**: MD 궤적과 로그는 용량 문제로 제외. 궤적에서 추출한 이면각(`analysis/results_pmf/*.npz`)을 포함하여 주요 수치는 궤적 없이 재현 가능:

```bash
cd analysis
python slide_values.py
```

## Repository Structure

```
Main_Project_DFE/
├── README.md
├── REPORT.md           전체 보고서 (방법, 검증, 결과, 고찰)
├── dft_input/          B3LYP/cc-pVDZ gauche 최적화와 relaxed torsion scan (NWChem)
├── mace_validation/    MACE-OFF23 vs B3LYP 회전 곡선 비교
├── vacuum_md/          시작 구조, 진공 MD, NVE 확인, 마찰 대조 계산
├── water_md/           물 상자 구성과 물 MD
└── analysis/           공용 함수, 분석 코드와 결과
```

## References

1. D. P. Kovács, J. H. Moore, N. J. Browning, et al., "MACE-OFF: Short-Range Transferable Machine Learning Force Fields for Organic Molecules," *J. Am. Chem. Soc.* **147**, 17598–17611 (2025). https://doi.org/10.1021/jacs.4c07099
2. A. H. Larsen, J. J. Mortensen, J. Blomqvist, et al., "The atomic simulation environment—a Python library for working with atoms," *J. Phys.: Condens. Matter* **29**, 273002 (2017). https://doi.org/10.1088/1361-648X/aa680e

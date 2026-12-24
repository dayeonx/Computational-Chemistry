# Solvent Effects on the Conformational Structure and Dynamics of 1,2-Difluoroethane — Full Report

<sub>[← README](README.md)</sub>

<p align="center">
  <img src="analysis/results_slides/fig_struct_water_box.png" height="300">
  &nbsp;&nbsp;
  <img src="analysis/results_compare_200ps/fig_dihedral_hist.png" height="300">
</p>
<p align="center"><sub><b>Figure 1.</b> 물 60개 상자 속 DFE(왼쪽)와 진공·물에서의 F–C–C–F 이면각 분포(오른쪽, 300 K, MACE-OFF23 MD).</sub></p>

---

## Abstract

1,2-Difluoroethane(DFE)은 두 F가 가까운 gauche 형태가 anti보다 안정한 gauche 효과를 보이는 대표 분자이며, gauche만 큰 쌍극자를 가지므로 극성 용매에서 형태 평형과 동역학이 달라질 것으로 예상된다. 본 프로젝트는 B3LYP/cc-pVDZ 회전 곡선으로 검증한 MACE-OFF23 퍼텐셜을 사용해, 진공(4 × 500 ps)과 물 60개를 포함한 주기 상자(4 × 200 ps)에서 300 K 분자동역학을 동일한 설정으로 수행하였다. 물에서 gauche F–C–C–F 이면각은 73.3°에서 66.5°로 좁아지고 C–F 결합은 0.013 Å 늘어났으며, gauche ↔ anti 전환과 분자 회전은 각각 2.9배, 3.0배 느려졌다. Langevin 마찰을 바꾼 대조 계산과 이면각 자유에너지 곡선(PMF)으로부터, 이 감속은 thermostat이 아니라 물이 gauche → anti 장벽을 0.70 kcal/mol 높인 결과임을 정량적으로 확인하였다. gauche 비율 증가(0.820 → 0.879)는 예상과 같은 방향이지만 통계적 유의성은 1.3σ에 그쳤다.

---

## Contents
1. [Key Results](#key-results)
2. [Background and Hypotheses](#background-and-hypotheses)
3. [Computational Methods](#computational-methods)
4. [Validation](#validation)
5. [Results](#results)
6. [Discussion](#discussion)
7. [Reproducibility](#reproducibility)
8. [References](#references)

---

## Key Results

<div align="center">

| 관측량 (300 K) | 진공 | 물 | 변화 | 가설 |
|:---|:---:|:---:|:---:|:---:|
| P(gauche) | 0.820 ± 0.015 | 0.879 ± 0.036 | ΔΔG = +0.28 ± 0.21 kcal/mol | H1 경향 (1.3σ) |
| gauche φ(F–C–C–F) | 73.3 ± 0.1° | 66.5 ± 0.3° | −6.8° | H2 지지 |
| r(C–F) | 1.3935 Å | 1.4061 Å | +0.013 Å | H2 지지 |
| gauche ↔ anti 전환 빈도 | 110.5 ± 4.1 ns⁻¹ | 37.5 ± 6.0 ns⁻¹ | 2.9배 느림 | H3 지지 |
| C–C 축 회전 상관시간 τ | 0.66 ± 0.02 ps | 2.00 ± 0.27 ps | 3.0배 느림 | H3 지지 |
| gauche → anti 자유에너지 장벽 | 2.26 ± 0.12 kcal/mol | 2.96 ± 0.18 kcal/mol | +0.70 ± 0.21 kcal/mol | 감속 원인 |

</div>

<sub>오차는 replica 4개 사이의 표준오차(SEM). 물의 전환 빈도에는 gauche(+) ↔ gauche(−) 직접 전환 1회가 포함되어 있다(전체 30회 중 gauche ↔ anti 29회).</sub>

---

## Background and Hypotheses

DFE의 gauche 형태에서는 두 C–F 결합 쌍극자가 더해져 분자 쌍극자가 약 2.5 D가 되지만, anti에서는 서로 상쇄되어 0 D가 된다. 따라서 극성 용매인 물은 gauche를 상대적으로 더 안정화하고, 용매 분자와의 상호작용으로 회전 운동을 방해할 것으로 예상하였다. 이를 바탕으로 진공과 물에서 DFE의 구조와 동역학이 어떻게 달라지는지에 대해 다음 세 가설을 세웠다.

| 가설 | 내용 (진공 → 물) | 확인 방법 |
|:---:|:---|:---|
| **H1** | gauche 비율이 증가한다 | P(gauche), ΔG = −kT ln(P<sub>anti</sub>/P<sub>gauche</sub>) |
| **H2** | gauche 이면각이 변하고 C–F 결합이 늘어난다 | 이면각·결합 길이·결합각 평균 |
| **H3** | 형태 전환과 분자 회전이 느려진다 | 전환 빈도, 회전 상관시간 τ |

---

## Computational Methods

### Workflow

```mermaid
flowchart LR
    A["B3LYP/cc-pVDZ<br/>gauche optimization<br/>relaxed torsion scan"] --> B["MACE-OFF23<br/>validation"]
    B --> C["Starting structures<br/>gauche / anti"]
    C --> D["Vacuum MD<br/>4 × 500 ps"]
    C --> E["Solvated box<br/>DFE + 60 H₂O"]
    E --> F["Water MD<br/>4 × 200 ps"]
    D --> G["Analysis<br/>H1 · H2 · H3"]
    F --> G
    G --> H["Mechanism<br/>friction control · PMF"]
```

### Choice of potential

| 방법 | 판단 | 이유 |
|:---|:---:|:---|
| **MACE-OFF23** (small) | 사용 | DFT 데이터로 학습한 범용 유기분자 퍼텐셜 [1]; 진공과 물에 동일한 퍼텐셜 적용 가능 |
| TIP3P + GAFF | 제외 | F–C–C–F 비틀림 항이 일반값으로, DFE의 gauche 효과에 맞춰져 있지 않음 |
| Ab initio MD | 제외 | 물 상자에서 수백 ps 샘플링에 비용이 과도함 |

### Reference calculations
- **Level of theory**: B3LYP/cc-pVDZ, NWChem 7.3.1 (ASE 인터페이스 [2])
- **gauche 최적화**: BFGS, f<sub>max</sub> = 0.001 eV/Å → φ = 71.43°, r(C–C) = 1.5069 Å
- **Relaxed torsion scan**: F–C–C–F를 `FixInternals`로 고정하고 나머지를 BFGS(f<sub>max</sub> = 0.001 eV/Å)로 최적화, 0–360° 구간 3° 간격 121점

### Molecular dynamics

| 항목 | 진공 | 물 |
|:---|:---|:---|
| 계 | DFE (원자 8개) | DFE + 물 60개 (원자 188개), 정육면체 주기 경계 |
| 상자 | — | L = 12.41 Å (ρ = 0.997 g/cm³, 300 K 실험값으로 고정) |
| 퍼텐셜 | MACE-OFF23 small, float32 | 동일 |
| 적분기 / 온도 조절 | Langevin, T = 300 K, γ = 0.01 fs⁻¹ | 동일 |
| 시간 간격 / 저장 간격 | 1 fs / 10 fs | 동일 |
| 순서 | 평형 20 ps → 생산 500 ps → NVE 20 ps | NVT 5 ps → NVE 5 ps → 생산 200 ps |
| replica | 4개 (gauche 시작: seed 1, 2 / anti 시작: seed 3, 4) | 동일 |

- 두 계에서 퍼텐셜과 MD 설정을 모두 동일하게 두어, 관측된 차이를 용매 효과로 해석할 수 있도록 하였다.
- 물 상자는 DFE 주위 4×4×4 격자에 물을 배치하고 DFE와 2.0 Å 이내인 물을 제거한 뒤, 빈 공간에 무작위로 채워 gauche·anti 상자 모두 물 60개로 맞추고 MACE BFGS(f<sub>max</sub> = 0.05 eV/Å)로 겹침을 제거하였다.
- NPT는 stress 계산으로 약 2배 느려, 실험 밀도로 상자를 고정한 NVT를 사용하였다.
- MD 시작 구조는 B3LYP gauche 구조와 그 anti 회전체를 MACE-OFF23으로 다시 최적화하여 만들었다.

### Analysis
- **Conformer assignment**: |φ| < 120°를 gauche, 그 외를 anti로 분류하였다.
- **Transition counting**: 장벽 근처의 재교차를 중복해서 세지 않도록, core 영역(gauche 40–100°, anti > 150°)에 진입할 때만 상태를 갱신하였다.
- **Rotational dynamics**: C–C 단위 벡터 **u**의 회전 상관함수 C₂(t) = ⟨P₂(**u**(0)·**u**(t))⟩를 계산하고, C₂(t)가 처음 0 아래로 내려가는 시점까지 적분하여 τ를 구하였다.
- **Free-energy profile**: |φ|의 분포를 5° 간격으로 구하고 W(φ) = −kT ln P(|φ|)로 변환하였다.
- **Statistics**: replica 4개를 독립 측정으로 간주하여 평균 ± SEM으로 나타내었다. 주기 상자에서는 모든 거리·각도에 minimum-image convention을 적용하였다.

<details>
<summary><b>Key code: core-region state assignment</b> (<code>analysis/dfe_tools.py</code>)</summary>

```python
def committed_states(phi, gauche_core=GAUCHE_CORE, anti_core=ANTI_CORE):
    s = np.full(len(phi), np.nan)
    cur = np.nan
    for i, p in enumerate(phi):
        ap = abs(p)
        if gauche_core[0] <= ap <= gauche_core[1]:
            cur = 1.0 if p > 0 else -1.0
        elif ap >= anti_core:
            cur = 0.0
        s[i] = cur
    return s
```
</details>

<details>
<summary><b>Key code: constrained torsion relaxation</b> (<code>mace_validation/mace_scan_compare.py</code>)</summary>

```python
def relax(atoms, calc, angle=None, steps=1000):
    atoms = atoms.copy()
    atoms.set_constraint()
    if angle is not None:
        atoms.set_constraint(FixInternals(dihedrals_deg=[[angle, TORSION]]))
    atoms.calc = calc
    ok = BFGS(atoms, logfile=None).run(fmax=FMAX, steps=steps)
    e = atoms.get_potential_energy()
    atoms.set_constraint()
    return atoms, e, ok
```
</details>

<details>
<summary><b>Key code: solvated box construction</b> (<code>water_md/build_box.py</code>)</summary>

```python
mass = N_WATER_TARGET * 18.01528 + dfe.get_masses().sum()
L = (mass / DENSITY / AVOGADRO * 1e24) ** (1 / 3)
...
                if d.min() < CLASH:
                    continue
```
</details>

---

## Validation

### MACE-OFF23 vs B3LYP/cc-pVDZ torsion profile

<p align="center"><img src="mace_validation/results/fig_scan_compare.png" width="520"></p>
<p align="center"><sub><b>Figure 2.</b> F–C–C–F 회전 곡선. 위: B3LYP relaxed scan, 같은 구조의 MACE single point, MACE relaxed scan. 아래: MACE − B3LYP.</sub></p>

<div align="center">

| kcal/mol | B3LYP/cc-pVDZ | MACE single point | MACE relaxed |
|:---|:---:|:---:|:---:|
| ΔE(anti − gauche) | 0.483 | 0.594 | **0.570** |
| 장벽 gauche → 120° | 2.745 | 2.235 | 2.150 |
| 장벽 gauche → 0° (cis) | 7.531 | 6.000 | 5.929 |
| RMSE (E < 20 kJ/mol, 101점) | — | 0.312 | **0.356** |
| gauche 최소점 φ | 71.4° | — | 71.0° |

</div>

- 사전에 정한 채택 기준(RMSE < 0.5 kcal/mol, ΔE(anti − gauche) 차이 < 0.3 kcal/mol)을 모두 만족하였다.
- MACE는 gauche → anti 장벽을 약 0.6 kcal/mol 낮게 예측한다. 이 오차는 진공과 물 계산에 공통으로 포함되므로 용매에 의한 **차이**의 비교에는 영향이 작지만, 전환 속도의 절대값은 실제보다 클 것이다.

### Energy conservation
- 진공 생산 MD 이후 20 ps NVE 구간에서 총 에너지 drift는 최대 0.039 meV/ps로, kT(25.9 meV) 대비 무시할 수 있는 수준이다 ([`results_nve`](vacuum_md/results_nve/)).

### Internal consistency
- **Population vs kinetics**: 세부 균형 k<sub>g→a</sub>/k<sub>a→g</sub> = P<sub>anti</sub>/P<sub>gauche</sub>로 구한 P(gauche)가 직접 센 값과 일치한다(진공 0.822 vs 0.820, 물 0.888 vs 0.879).
- **Sampling vs potential**: 진공 MD의 PMF와 MACE 회전 곡선의 차이는 RMSE 0.08 kcal/mol로, 진공 MD가 퍼텐셜에 맞게 샘플링되었음을 보여 준다.
- **Initial-condition dependence**: gauche 시작과 anti 시작 replica의 P(gauche)가 같은 범위로 수렴하였다(진공 0.79–0.86).

---

## Results

### H1. Conformational equilibrium

<p align="center"><img src="analysis/results_slides/fig_struct_dipole.png" width="420"></p>
<p align="center"><sub><b>Figure 3.</b> C–F 결합 쌍극자(검은 화살표)와 분자 쌍극자(빨간 화살표). gauche 2.5 D, anti 0 D.</sub></p>

<div align="center">

| | P(gauche) | ΔG = G<sub>anti</sub> − G<sub>gauche</sub> (kcal/mol) |
|:---|:---:|:---:|
| 진공 (4 × 500 ps) | 0.820 ± 0.015 | 0.903 ± 0.062 |
| 물 (4 × 200 ps) | 0.879 ± 0.036 | 1.182 ± 0.203 |
| **ΔΔG (물 − 진공)** | | **+0.28 ± 0.21 (1.3σ)** |

</div>

물에서 gauche 비율은 가설과 같은 방향으로 증가하였으나, 차이가 표준오차의 1.3배에 그쳐 경향으로만 판단한다. 물 replica의 P(gauche)가 0.81–0.98로 넓게 분포하는데, 이는 물에서 전환이 느려져 200 ps 동안 replica당 전환이 수 회에 불과하기 때문이다.

### H2. Molecular structure

<p align="center">
  <img src="analysis/results_slides/fig_gauche_angle_methods.png" width="470">
  &nbsp;
  <img src="analysis/results_slides/fig_struct_overlay.png" width="300">
</p>
<p align="center"><sub><b>Figure 4.</b> 계산 방법별 gauche F–C–C–F 이면각(왼쪽)과 진공·물 MD 대표 gauche 구조의 Newman 투영(오른쪽).</sub></p>

<div align="center">

| | 진공 | 물 | Δ |
|:---|:---:|:---:|:---:|
| gauche φ(F–C–C–F) | 73.3 ± 0.1° | 66.5 ± 0.3° | **−6.8°** |
| r(C–F) | 1.3935 Å | 1.4061 Å | **+0.013 Å** |
| r(C–C) | 1.5095 Å | 1.5058 Å | −0.004 Å |
| ∠FCC | 110.1° | 109.4° | −0.8° |
| gauche 봉우리 폭 (표준편차) | 13.0° | 12.9° | ≈ 0 |

</div>

0 K 최소점(B3LYP 71.4°, MACE 71.0°)은 300 K 진공 MD에서 73.3°로 열적으로 넓어지며, 물에서는 66.5°로 6.8° 좁아진다. 이면각이 좁아지면 두 C–F 쌍극자가 더 평행해져 분자 쌍극자가 커지므로 용매화에 유리하다. C–F 결합의 신장(+0.013 Å)도 같은 방향의 분극 효과로 해석된다. 이 두 변화는 replica 간 오차보다 20배 이상 커 H2를 지지하며, gauche 분포 폭은 변하지 않았다.

**Comparison with experiment.** 결정 상태의 DFE는 gauche 형태로 존재하며 F–C–C–F 이면각은 68°로 보고되었다 [3]. 응축상에서 고립 분자의 최소점(B3LYP 71.4°, MACE 71.0°)보다 이면각이 좁아진다는 점에서 물 MD의 경향(66.5°)과 방향이 같다. 다만 결정은 이웃 DFE 분자로 둘러싸인 환경이므로 물 속 구조와 정량적으로 비교할 수는 없다.

### H3. Dynamics

<p align="center">
  <img src="analysis/results_compare_200ps/fig_dihedral_timeseries.png" width="330">
  &nbsp;
  <img src="analysis/results_rot_tau/fig_rot_acf_tau.png" width="460">
</p>
<p align="center"><sub><b>Figure 5.</b> replica별 F–C–C–F 이면각 시계열(왼쪽)과 C–C 축 회전 상관함수 C₂(t)(오른쪽).</sub></p>

<div align="center">

| | 진공 | 물 | 비 |
|:---|:---:|:---:|:---:|
| gauche ↔ anti 전환 빈도 | 110.5 ± 4.1 ns⁻¹ | 37.5 ± 6.0 ns⁻¹ | 2.9 |
| 한 상태에 머무는 평균 시간 | 8.9 ps | 25.0 ps | 2.8 |
| τ (적분) | 0.66 ± 0.02 ps | 2.00 ± 0.27 ps | 3.0 |
| τ (1/e) | 0.65 ± 0.01 ps | 1.67 ± 0.13 ps | 2.6 |

</div>

<sub>물의 전환 빈도에는 gauche(+) ↔ gauche(−) 직접 전환 1회가 포함되어 있다(전체 30회 중 gauche ↔ anti 29회).</sub>

형태 전환과 분자 전체의 회전이라는 서로 독립적인 두 지표가 모두 약 3배 느려져 H3를 지지한다.

### Origin of the slowdown: barrier, not thermostat

<p align="center">
  <img src="analysis/results_slides/fig_friction_vs_rate.png" width="420">
  &nbsp;
  <img src="analysis/results_pmf/fig_pmf_vacuum_vs_water.png" width="380">
</p>
<p align="center"><sub><b>Figure 6.</b> Langevin 마찰에 따른 진공 전환 빈도(왼쪽)와 진공·물의 이면각 자유에너지 곡선 및 차이(오른쪽).</sub></p>

- **Friction control.** 동일한 seed로 진공 MD를 γ = 0.002, 0.05 fs⁻¹에서 반복하였다(각 4 × 500 ps). 전환 빈도는 118.5, 110.5, 46.0 ns⁻¹(γ = 0.002, 0.01, 0.05)로, 마찰을 5배로 높여도 물(37.5 ns⁻¹)보다 빠르다. 따라서 감속은 thermostat 마찰만으로 설명되지 않는다.
- **Free-energy barrier.** 물은 gauche → anti 장벽을 2.26 ± 0.12에서 2.96 ± 0.18 kcal/mol로 0.70 ± 0.21 kcal/mol 높인다. 장벽 변화로 예상되는 감속 exp(ΔΔG<sup>‡</sup>/kT) ≈ 3.2배는 실제 g → a 감속 3.4배와 일치한다(a → g: 장벽 +0.52 ± 0.29 kcal/mol, 예상 2.4배 / 실제 2.0배).
- 물은 작은 이면각 영역(|φ| ≈ 37.5°)을 0.91 ± 0.11 kcal/mol 안정화하며, 이는 H2에서 본 gauche 각 감소와 같은 방향이다.

---

## Discussion

**Robust conclusions.** gauche 이면각 감소와 C–F 신장(H2), 그리고 약 3배의 동역학 감속(H3)은 오차 대비 크고, 대조 계산과 PMF로 원인까지 확인되었다.

**Tentative conclusion.** gauche 비율 증가(H1)는 1.3σ로 유의성이 부족하다. 물에서 전환이 느려지는 현상 자체가 샘플링을 어렵게 하여, 4 × 200 ps 동안 관측된 전환은 29회에 그쳤다.

**Limitations.**
- 물 속 DFE의 gauche 비율을 직접 측정한 실험값을 찾지 못해, H1은 실험과 비교하지 못하였다. 기체상 gauche 선호 에너지의 문헌값은 원문을 확인하지 못해 비교에서 제외하였다.
- MACE-OFF23 small은 회전 장벽을 B3LYP보다 약 0.6 kcal/mol 낮게 예측한다.
- 물 60개(L = 12.4 Å)의 작은 상자는 DFE 주위 1–2개 수화층만 포함한다.
- 상자 밀도를 실험값(0.997 g/cm³)으로 고정하였으며, NPT 평형은 수행하지 않았다. 같은 MACE-OFF23 small로 순수한 물을 NPT로 계산하면 밀도가 1.114 g/cm³로 실험보다 약 12% 높게 나오므로([05_Water_Box_MACE-OFF23](../05_Water_Box_MACE-OFF23/README.md)), 실험 밀도로 고정한 상자는 이 퍼텐셜이 선호하는 밀도보다 묽은 상태일 수 있다.

**Future work.**

| # | 현재 결과의 한계 | 다음 계산 | 기대 효과 |
|:---:|:---|:---|:---|
| 1 | H1의 차이가 1.3σ (ΔΔG = +0.28 ± 0.21 kcal/mol) | 물 MD를 약 2.6배(총 약 2 ns) 늘리면 2σ, 약 8.5배(총 약 7 ns) 늘리면 3σ 수준에 도달 | H1을 경향이 아닌 결론으로 판단 |
| 2 | "이면각이 좁아지면 쌍극자가 커진다"는 H2의 해석이 정성적 | 진공(73.3°)과 물(66.5°) MD의 gauche 구조에서 B3LYP 쌍극자 계산 | 구조 변화와 용매화의 관계를 정량적으로 확인 |
| 3 | 장벽이 0.70 kcal/mol 높아진 분자 수준의 원인이 밝혀지지 않음 | F 주변 물의 배치(F···H–O RDF, 수소결합 수)를 gauche·장벽·anti 구간별로 비교 | 장벽 증가의 미시적 원인 규명 |
| 4 | 밀도를 0.997 g/cm³로 고정했으나 MACE-OFF23 물은 1.114 g/cm³를 선호 | MACE NPT 상자와 고정 밀도 상자의 결과 비교 | 밀도 선택이 결론에 주는 영향 확인 |
| 5 | MACE-OFF23 장벽이 B3LYP보다 약 0.6 kcal/mol 낮음 | 더 큰 MACE 모델(medium)과 비교하거나, B3LYP 장벽 기준으로 전환 속도 보정 | 전환 속도 절대값의 신뢰도 향상 |

<sub>1번은 ΔΔG가 0.28 kcal/mol로 유지되고, 물 MD의 오차가 샘플링 길이 N에 대해 1/√N로 줄며, 진공 오차(0.062 kcal/mol)는 그대로라고 가정한 추정이다.</sub>

---

## Reproducibility

**Environment.** Python 3.10, ASE 3.22.1, mace-torch 0.3.14 (MACE-OFF23 small, CPU, float32), PyTorch 2.6.0, NWChem 7.3.1, NumPy, matplotlib.

**Pipeline.** 각 단계는 해당 폴더 안에서 실행한다.

| 단계 | 폴더 | 명령 |
|:---:|:---|:---|
| 1 | `dft_input/` | `python DFE_DFT_cc-pVDZ.py` · `python DFE_fullangle.py` |
| 2 | `mace_validation/` | `python mace_scan_compare.py` |
| 3 | `vacuum_md/` | `python prepare_starts.py --dft-traj ../dft_input/dfe_gauche_final_cc-pVDZ.traj` → `bash run_all_replicas.sh` → `python plot_nve_drift.py` |
| 4 | `vacuum_md/friction_test/` | `bash run_friction_test.sh` |
| 5 | `water_md/` | `python build_box.py` → `bash run_all_water.sh` → `bash run_all_water.sh --resume --prod-ps 200` |
| 6 | `analysis/` | `python analyze_md.py --set vacuum "../vacuum_md/runs/*/prod.traj" --set water "../water_md/nvt_prod/*/prod.traj" --out results_compare_200ps` → `compute_rot_tau.py` → `pmf_boltzmann.py` → `check_vacuum_blocks.py` → `slide_values.py` → `plot_slide_figs.py` → `plot_structures.py` |

**Data availability.** MD 궤적(`prod.traj`, `vacf_nve.traj`)과 MD 로그는 용량 문제로 포함하지 않았으며 위 파이프라인으로 재생성할 수 있다. 궤적에서 추출한 이면각은 `analysis/results_pmf/*.npz`에 포함되어 있어, `slide_values.py`와 `plot_slide_figs.py`는 궤적 없이 바로 실행할 수 있다.

`DFE_fullangle.py`의 출력 폴더(`dfe_scan/`)는 이 저장소에서 `dft_input/relaxed_scan_b3lyp/`로 저장되어 있다.

---

## References

1. D. P. Kovács, J. H. Moore, N. J. Browning, et al., "MACE-OFF: Short-Range Transferable Machine Learning Force Fields for Organic Molecules," *J. Am. Chem. Soc.* **147**, 17598–17611 (2025). https://doi.org/10.1021/jacs.4c07099
2. A. H. Larsen, J. J. Mortensen, J. Blomqvist, et al., "The atomic simulation environment—a Python library for working with atoms," *J. Phys.: Condens. Matter* **29**, 273002 (2017). https://doi.org/10.1088/1361-648X/aa680e
3. F. Akkerman, J. Buschmann, D. Lentz, P. Luger, E. Rödel, "Crystal and molecular structure of 1,2-difluoroethane and 1,2-diiodoethane," *J. Chem. Crystallogr.* **33**, 969–975 (2003). https://doi.org/10.1023/A:1027494101785

# Computational Chemistry

- 계산화학을 공부하며 직접 코드를 짜고 돌려 본 분자 시뮬레이션 정리 (작성 중)
- 고전 힘장, 분자동역학(MD), 양자화학(DFT), 머신러닝 퍼텐셜까지 주제별로 구성
- 각 주제: 개념 → 코드 → 결과(그림·값) → 고찰

**사용 도구**  Python, ASE, NWChem, MACE, matplotlib

---

## Contents

#### 01. TIP3P Water Dimer : 물 이합체의 수소결합 구조

✏️ 개념: TIP3P 물 모형 + BFGS 최적화로 물 이합체 평형 구조 계산

📊 코드: [코드](01_TIP3P_Water_Dimer/code)

🖼️ 결과: r(O···H) = 1.79 Å, ∠O–H···O = 174°, ΔE = −6.54 kcal/mol / [노트 보기](01_TIP3P_Water_Dimer/README.md)

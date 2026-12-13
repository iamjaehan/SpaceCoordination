# SpaceCoordination — 진행 상황 정리 (handoff)

마지막 업데이트: 2026-12-12

AAS extended abstract "Noncooperative Spacecraft Collision Avoidance Using Correlated Coordination"(Rommel, Im, Fotiadis, Bettadpur, Fridovich-Keil, Topcu)의 **coordination layer** 확장 작업.
Quentin Rommel의 위성별 기동 후보 11개(11×11 게임) 위에서 mediator가 두 위성에 공동 기동을 추천한다.
원래 스펙은 [spacecraft_ccce_implementation_notes.md](spacecraft_ccce_implementation_notes.md)에 있다. 단, 불확실성 모델은 아래 결정사항대로 바꿨다.

---

## 1. 작업 규칙 (꼭 지킬 것)

- **`../CorrelatedCoordination.jl`은 수정 금지.** 솔버만 가져다 쓴다.
  - 연결 방법: `Pkg.develop(path="../CorrelatedCoordination.jl")`. Manifest에 상대경로로 들어가 있으니, clone한 뒤에도 같은 상위 폴더에 패키지가 있어야 한다.
  - 확장 코드는 이 레포의 `src/`에 둔다.
  - 작업 후 `git -C ../CorrelatedCoordination.jl status`가 깨끗한지 확인한다.
- **요청받은 비교와 그림만 만든다.** 요청 없이 PNE baseline, unrestricted CE, 여분의 플롯 등을 추가하지 않는다. 제안은 한 줄로만 하고, 요청이 있을 때만 실행한다.
  - 예외: NE vs CE 비교는 사용자가 직접 요청했으므로 사용한다.

## 2. 모델 / 정의

| 항목 | 정의 |
|---|---|
| 게임 | 11×11. 행 = SC1 행동, 열 = SC2 행동. 라벨 `"0:100" … "100:0"`. SC1 회피 분담 = 10r %, SC2 분담 = 100 − 10s % (0-based) |
| 안전 | `P_c(a) ≤ P̄`. P̄ = 1e-6에서는 sc1 index ≥ sc2 index, 즉 합계 회피 ≥ 100%일 때 안전 (66/121) |
| 운영자 비용 | `c_i(a) = J_i(a_i) + λ_i · P_c(a)` (terminal cost J_f ≤ 0.01이라 무시) |
| Coordinator 목적함수 | `E[J1 + J2]`: 개별 기동비용만 포함하고 λP 항은 넣지 않는다 |
| **R (collision sensitivity factor)** | `R_i = λ_i × 1e-6`. 충돌확률 1e-6을 기동비용으로 환산한 값 |
| **safe CE** | 전체 게임의 CE 중 support를 `P_c ≤ P̄`인 joint action으로 제한한 것 (`solve_ce`의 `support` 옵션). IC는 운영자 비용으로 11개 행동 전체에 대해 검사한다. 목적함수는 `CustomObjective`로 준다. LP가 INFEASIBLE이면 "infeasible"로 표시한다 |
| NE baseline | 운영자 비용 게임의 pure NE (안전 제한 없음). min/max/mean(PNE 균등평균)을 보고하고, 안전하지 않은 NE에는 `!`를 붙인다 |
| Gini (n=2) | `\|J1 − J2\| / (2(J1 + J2))`, 범위 0–0.5 (패키지 `gini`와 같은 정의) |
| Feasibility 임계값 | R* ≈ 179.9 = ΔJ(300.2) / ΔP(1.69e-6). 50:50에서 한 칸 이탈할 때의 값 |

**불확실성 모델 (결정됨):** 원래 CCCE와 정확히 같은 모델을 쓴다.
- deviation cost 차이 ΔJ에 Gaussian 잡음 η_i가 붙는다. 이 잡음은 상대 행동과 무관하게 상수다.
- 패키지의 `CCCE(alpha, sigma)`를 그대로 쓰고, LP(HiGHS)로 margin `κ = Φ⁻¹(α) σ_i p_i`를 반영한다.
- md 스펙에 있던 joint action별 독립 잡음(SOCP) 모델은 폐기했다. 코드는 `src/spacegame.jl`에 legacy로 남아 있다.

## 3. 결정론적 실험 (σ = 0) — 완료

모든 CE 해는 `check_equilibrium`를 통과했다. σ=0에서 deviation rate가 모든 셀에서 0인 것도 `check_no_deviation`으로 확인했다(0이 아니면 계산 오류로 본다).
비용은 원 단위의 coordinator cost E[J1+J2]다. 데이터는 case9, P̄ = 1e-6(실험 4 제외)이고, 중앙집중 안전 최적해는 1667.5 (50:50, 50:50)이다.

### 실험 1 — 대칭 R, NE vs CE
`scripts/ce_sweep_R.jl` → `results/ce_sweep_R.csv`; `scripts/plot_ce_vs_ne_R.py` → `results/fig_ce_vs_ne_R.{png,pdf}`

| R | NE min / max | CE |
|---|---|---|
| 0–179 | 모든 NE unsafe (예: 100 → 1367.3!/1500.8!) | infeasible |
| 180–600 | min 1667.5, max 최대 2267.9 (R=300, NE 7개) | 1667.5, pure (50:50, 50:50) |
| 750 | 2034.3 / 2034.3 | 1759.9 |
| 1000 | 2034.3 / 2434.7 | 1899.5 |
| 1500 | 2034.3 / 2167.8 | 1989.1 |
| 2000 | 2034.3 / 2034.3 | 2022.9 |
| 3000 | 2401.2 / 3469.0 | 2185.1 |
| 5000 | 2401.2 / 2668.2 | 2362.1 |
| 10000 | 2401.2 / 3635.8 | 2401.2, pure (60:40, 40:60) |

메시지:
- R이 작으면 운영자가 충분히 회피하지 않아 모든 NE가 unsafe이고, 안전한 CE도 존재하지 않는다.
- 중간 R에서는 CE가 최적해를 선택해 준다(equilibrium selection).
- R ≥ 750에서는 mixed CE가 최선의 NE보다도 낫다.

### 실험 2 — 비대칭 R1×R2, CE의 NE 평균 대비 비용 절감률
Grid {100, 180, 300, 500, 750, 1000, 2000, 5000, 10000}².
`scripts/ce_sweep_R_asym.jl` → `results/ce_sweep_R_asym.csv`; `scripts/plot_ce_vs_ne_asym.py` → `results/fig_asym_heatmap.{png,pdf}`

- CE infeasible 셀은 (100,100), (100,180), (180,100)뿐이다.
- CE ≤ NE min이 모든 셀에서 성립한다. NE 평균 대비 절감률은 0–23%다.
- 두 운영자가 모두 민감할 때(R ≥ 500–750) 이득이 있다. 예: (750,750) 1759.9 vs 2034.3.
- 회피 부담은 위험에 더 민감한 운영자에게 간다. 비대칭이 강하면 한쪽이 거의 전부 회피하므로 CE = NE min이 되고 이득이 0이다.

### 실험 3 — Gini(NE) − Gini(CE)
`scripts/plot_gini_asym.py` → `results/fig_asym_gini.{png,pdf}` (데이터는 실험 2의 CSV)

- CE가 NE보다 덜 공정한 셀은 없다. feasible 78셀 중 42셀은 더 공정해졌고 36셀은 같다.
- 최대 감소폭은 0.26 ((180,300) 등).
- 목적함수가 utilitarian인데도 기동비용이 convex라서 비용 절감과 공정성 개선이 같이 나타난다.

### 실험 4 — 실험 2를 P̄ = 1e-7 / 1e-6 / 1e-5에서 반복
`scripts/ce_sweep_R_asym_Pbar.jl` → `results/ce_sweep_R_asym_Pbar.csv`; `scripts/plot_ce_vs_ne_asym_Pbar.py` → `results/fig_asym_heatmap_Pbar.{png,pdf}` (3패널, 공통 스케일 0–30%)

- λ_i = R_i / 1e-6는 모든 P̄에서 고정했다. P̄는 mediator 자신의 안전 정책이고, 운영자는 이를 내재화하지 않는다는 설정이다.
- P̄는 support 제약 `μ(a) = 0 if P_c(a) > P̄`에만 들어간다. IC 제약과 NE 자체는 그대로이고, NE의 safe/unsafe 라벨만 달라진다.
- 운영자가 P̄를 내재화하는 변형(λ = R/P̄)은 돌리지 않기로 했다.

| P̄ | 안전 joint action | CE feasible 셀 | 중앙 최적 |
|---|---|---|---|
| 1e-7 | 43/121 | 8/81 (두 R ≥ 2000) | 2401.2 |
| 1e-6 | 66/121 | 78/81 | 1667.5 |
| 1e-5 | 85/121 | 81/81 | 1067.1 (최대 29.6% 절감) |

메시지: 안전 한계 P̄는 coordination이 *가능한 영역*을 정하고, 그 영역 안에서의 이득 크기는 비슷하다. 고-R 영역은 P̄에 거의 무관하다.
사용자 해석: coordinator가 얼마나 엄격한지와 agent가 위험을 어떻게 평가하는지를 연결해 주는 실험이다.

## 4. 코드 구조

- `src/spacegame.jl` — 핵심 라이브러리
  - `load_case`, `operator_tables`, `safe_support`, `pure_nash`, `individual_objective`, `solve_safe_ce(c, λ; concept=CE())`, `metrics`, `expected_play(c, λ, σ, x)` (정확한 기댓값 계산, 400k MC로 검증)
  - legacy: `solve_ccce_socp`, `solve_ccce_lambda`, `monte_carlo*`
- `scripts/ne_helpers.jl` — `ne_summary`, `check_no_deviation`
- `scripts/export_pkl.py` — pkl을 `data/case9.json`으로 변환하고 행/열 방향을 assert로 확인
- 이전 확률적 실험 (CCCE α=0.99): `scripts/experiment_sweeps.jl` → `results/sweeps*.csv`
  - 결과 요약: naive CE는 deviation ≈ 0.59, realized cost +13%. CCCE는 deviation ≈ 0.01. 잡음이 큰 운영자가 부담을 덜 졌다(534/535 trial).
  - 그림은 사용자 요청으로 삭제했다. 재설계가 필요하다.
- `scripts/check_coordination.jl` — 초기 sanity check

실행 방법:
```bash
julia --project=. scripts/ce_sweep_R.jl            # 실험 1
julia --project=. scripts/ce_sweep_R_asym.jl       # 실험 2, 3 데이터
julia --project=. scripts/ce_sweep_R_asym_Pbar.jl  # 실험 4
python3 scripts/plot_ce_vs_ne_R.py                 # numpy, matplotlib 필요
python3 scripts/plot_ce_vs_ne_asym.py
python3 scripts/plot_gini_asym.py
python3 scripts/plot_ce_vs_ne_asym_Pbar.py
```

그림 스타일 (사용자 승인):
- 파란 sequential ramp. NE는 주황 `#f47230`, CE는 파랑 `#257de0`.
- 0인 셀은 라벨 없이 흰색으로 둔다. infeasible 셀은 hatch에 "infeas." 텍스트를 넣는다(각주 없음).
- 제목은 가운데 정렬하고 colorbar 라벨을 유지한다.

## 5. 다음 단계 후보 (아직 요청되지 않음)

- **불확실성(CCCE) 실험**: 위 결정론적 실험들을 σ > 0으로 확장한다. α, σ 크기, deviation rate, nominal vs realized cost를 본다. 원래 CCCE 논문 형식을 참고한다.
- 요청이 있으면 할 수 있는 것:
  - NE-min 기준 분해 heatmap
  - PoA 수치를 본문에 서술. utilitarian/egalitarian 최적 대비 비율은 R과 무관한 상수라 heatmap 패턴은 바뀌지 않는다.

# Card F6.12 (draft 3, FROZEN 6 Dec 2026): β of the order, the cubic static action along the exponential metric at n = kT = 4

**Status: draft 3, FROZEN by the author 6 Dec 2026 (decision 67), unchanged since decisions 65 and 66; verdict
PASSED (main 20261206T161005Z_main_seed0_2a0a1dd3, level 20261206T003832Z_level_seed0_2e3a1b87).** Draft 2: 4 Dec;
draft 1: 2 Dec. The author chose option 1 on 3 Dec (decision 60): rewrite the
volumes so that the row k = 0.045 is usable, then the development run.

**Draft 2 → 3 (after the development run of part main on the author's PC, 4 Dec, record
results/F6_order_dynamics/F6.12/20261204T193251Z_main_seed0_2e3a1b87, 48 116 s: INSTRUMENT_FAILED on I3 at T 8 and
on I5 at k 0.045; not a verdict, the card is not frozen):**
- **The reading of that run:** β₀ = 1.00006 (fit over the five k, max residual 1.8e-4); without the row k 0.045,
  0.99993. I1 OK (intercept 0.99926), I2 OK, I3 at the judged ages OK (dD₂/D₂₀ ≤ 2.7e-4, dD₃/D₂₁ ≤ 3.4e-3).
- **I3 at T 8 failed: D₃/D₀ − 4.5 = −3.2e-4 (tol 4.5e-5).** Cause found (5 Dec, reproduced in Claude's workspace):
  the fixed edge step 0.5 of the 9-point stencils (draft 2) is too coarse for a ball of radius 8. The exact slack is
  not the cause (the same error without it); the old 5-point stencil gives +3.5e-6, the step 0.1 gives +2.3e-7.
  - **Fixed (author, 5 Dec, decision 65):** the step is min(0.5, R/80), R the ball radius at that s
    (diag/ov3_beta3.py, EDGE_NREL). At the judged ages R ≥ 33, so the step is 0.42–0.5. Parts main and level are run
    again with the new code (the cache keys change with the code).
- **I5 at k 0.045 failed: 1.3e-3 (tol 1e-3);** 2.5e-4 at k 0.06 and ≤ 4e-5 above. The tolerance counted only the
  error of the reference F6.8g at T 89 (~8e-4); the null of this run at T 89 adds 2.7e-4 in D₂₀ (so in K̂_dir). Part
  level (mult 2 at k 0.045) shows on which side the difference lies. Proposal: the I5 tolerance is decided after
  part level, from the two demonstrated errors, and is not widened beyond their sum.
- **Part level (6 Dec, record results/F6_order_dynamics/F6.12/20261206T003832Z_level_seed0_2e3a1b87, new code,
  21 497 s after a restart): I4 PASSED.** κ₃ level 1 / 2: +0.122168 / +0.122273 (1.1e-4) at k 0.045, +0.676234 /
  +0.676235 at k 0.12 (tol 2e-3). K̂_dir at k 0.045: 1.008241 / 1.008262 (2.1e-5). So this code is converged at k 0.045
  to 2e-5, and the difference 1.3e-3 to F6.8g lies in the reference (F6.8g used n_s 8, found under-resolved in the
  development of this card).
  - **Decided (author, 6 Dec, decision 66):** I5 is judged at k ≥ 0.06 (agreement ≤ 2.5e-4 there, tol 1e-3) and
    reported at k 0.045 with this reason. The test file evaluates it so (param i5_kmin); the cache key is pinned to the
    computing version of the file, so the rows of part level are reused by part main.

**Draft 1 → 2 (after the development run of part main on the author's PC, 3 Dec, record
results/F6_order_dynamics/F6.12/20261203T045857Z_main_seed0_7d8ab22b: INSTRUMENT_FAILED on I5):**
- **What failed.** K̂_dir against F6.8g differed by 8e-6, 1.5e-5, 6e-5, 3.9e-4 and 1.8e-3 at k = 0.12 … 0.045. The
  difference was all in the pure optical sector: at k 0.045, K_c and K_ab agree with F6.8g to 1e-6, K_bb 0.961733
  against 0.961275.
- **Why (Claude's design errors).**
  - I3 tested the uniform null only at T = 8, not at the judged ages. There the third order was broken: at T 89 the
    null error of D₃ was −4.9e-5, against the signal D₂₁ = 1.8e-5 of k 0.045. The κ₃ of k ≤ 0.06 in that run are
    not valid.
  - I5 asked 1e-4, below F6.8g's own null at T 89 (2e-4 in K_bb units, ×4 in K̂_dir).
- **Fixed in the code (diag/ov3_beta3.py, 3–4 Dec).**
  - The radial derivatives at the ball edge that have a closed form (H₀′, H₀″, T₁′, T₁″) are no longer taken by
    finite differences.
  - The others (T₂′, H₁′) use 9-point stencils of 8th order with step 0.5.
  - The slack of the broken path y → z → x is computed without subtracting O(L) numbers (_slack: local parts along
    the axis with exact differences per mode; Fermat parts directly). Before, the first-order slack carried ~1e-12
    relative noise for long near-null pairs, which the edge terms (×R²) and the cancellation over s amplified.
  - Uniform null at T 89, third order (mult 2): dD₁ 1.5e-8 → 1.1e-10, dD₂ 1.4e-7 → 2.2e-10, dD₃ −1.26e-5 → 2.1e-9
    (1.2e-4 of D₂₁ at k 0.045). At T 67: dD₂ 8e-11, dD₃ −1.5e-9.
- **I3 now also runs at the judged ages.** At T = 4/k for every judged k, against the exact flat density s₀(T) (a 1D
  integral, in the test file): |dD₂|/|D₂₀| ≤ 1e-3 and |dD₃|/|D₂₁| ≤ 1e-2.
- **I5: tolerance 1e-3.** This is the demonstrated accuracy of F6.8g at T 89, not a widening after a frozen run.
- The rows of the run of 3 Dec are superseded (old code).
- Test file: phases/F6_order_dynamics/F6_12_beta_cubic.py (new; hash in the delivery note).
- Development code: diag/ov3_beta2.py (optics and volumes to third order) and diag/ov3_beta3.py (the action).
- Derivation: docs/derivations/order_variation_OV3.md, sections 10.1–10.7; diag/ov3_beta_sym.py (sympy).
- The card is frozen only by the author, after a full development run in which every judged point and every
  instrument has run at full resolution.

**Revision of the test file, 2 Dec (after the first development run on the author's PC was stopped at 8/714 tasks;
the whole run would have taken ~40 h on 8 workers, against Claude's estimate of 6–10 h):**
- three parts: **main** (the judged rows at n = 4, I1, I2, I3, I5 and the reading), **level** (I4) and **report**
  (n = 3 and 6, reported only);
- the verdict of the test is that of part main, provided that part level passes (otherwise INSTRUMENT_FAILED);
- every direction is cached, so an interrupted part continues where it stopped;
- cost from the first tasks on the author's PC (±50 %): main ~70, level ~85, report ~170 CPU-h.

**Draft 0 → 1:**
- the code exists (route (a), perturbative, as decided in draft 0);
- method: the order of integration swapped (s outer, the optical ball at the age cut), so no edge terms are needed;
- I3: the A³ null is replaced by the uniform null k = 0. The A³ coefficient vanishes by the phase average for any code,
  so it checks nothing. The uniform medium has the exact answer e^{3bh};
- I2 compares the volumes of the action code with the independent prolate code vol123, which is itself checked against
  brute-force volumes;
- the numerics notes from development (below).

## Why

The paper's field equation of the order is computed to first order only. β is the first number of the second order.
For the most general local static two-derivative action, the point-mass solution to second order gives β − 1 = −κ₃/8,
where κ₃ is the cubic action along the first-order solution (ω, ν) = (−U, 2U), i.e. along the exponential metric
g = −e^{−2U}dt² + e^{2U}dx² (OV3 10.1). Along it the EH action is −2(∇U)² at every order: EH has κ₃ = 0 and β = 1. The
test is therefore a null test of the order's cubic action along one direction.

## What is computed

The expected smeared BD action (3+1, ερ = 1, ℓ_k = 1) of the static planar metric

    g = −e^{−2u} dt² + e^{2u} dx²,   u = (b/2) h,   h(z) = A cos kz + C cos 2kz   (8 phases),

read at the age cut T = n/k (the young field of F6.8g), as a power series in b to third order.
- D₂₀ = the A² coefficient: K̂_dir = −8 D₂₀/k².
- D₂₁ = the A²C coefficient: κ₃ = 64 D₂₁/(3k²), β(k) − 1 = D₂₁/(3 D₂₀) = −κ₃/(8 K̂_dir).

**Method (OV3 10.7).** For each s, the past at the age cut is the optical ball T_xy(b; r) ≤ R(s) = √(T² − s/l₂). Its
radius is inverted to third order along each direction; the radial integral gains boundary terms at R. The pair
integrand m P_x P_y g_k(w₀(1 + v)) is a series in b; the interval volumes are taken to third order (T₃ of the stratified
medium; bulk, surface and δ′ terms). No finite differences in amplitude. One task of the test is one direction of one
row.

**Rows (judged):** k = 0.045, 0.06, 0.08, 0.10, 0.12 at n = 4 (T = 89 … 33), as in F6.8g.
**Reported:** the same at n = 3 and 6.

## Reading (stated before the run)

At n = 4, fit κ₃(k) = κ₃0 − k²(d₁ ln(1/k) + d₀) over the five k (the fit form of F6.8g). Then β₀ = 1 − κ₃0/8, since
K̂_dir → 1.

## Instruments (INSTRUMENT_FAILED if any fails)

- **I1, the conformal cubic.** The same code with the index fixed and density e^{4bh} gives K3_c = D₃(1,1)/(4.5k²), the
  A²C coefficient relative to EH. Its fit intercept over the five k at n = 4 must be 1 within 2e-3. (β1: 0.99926 over
  0.045–0.12.)
- **I2, the geometry.** T₃ against the exact ray (Snell, Richardson over b = 0.02, 0.01), max relative error ≤ 1e-4
  (the quick run gives 3.8e-6, the Richardson truncation of the reference); the series volumes of the action code
  against vol123, max relative difference ≤ 1e-6 (1.9e-11).
- **I3, the uniform null.** k = 0, density e^{3bh}, one phase.
  - At T 8: D₁/D₀, D₂/D₀, D₃/D₀ = 3, 4.5, 4.5, relative deviation ≤ 1e-5.
  - At the age T = 4/k of every judged row, against the exact s₀(T): |dD₂|/|D₂₀(k)| ≤ 1e-3 and
    |dD₃|/|D₂₁(k)| ≤ 1e-2 (draft 2).
- **I4, the level (part level).** The rows (0.045, n 4) and (0.12, n 4) at level 2 (mult 2: radial and angular
  nodes) against level 1: |Δκ₃| ≤ 2e-3.
- **I5, the quadratic part.** K̂_dir against the F6.8g combination (16 K̂_ab − 6 K̂_c − 8 K̂_bb)/2 at n = 4 (frozen
  record), within 1e-3 at each judged k. Draft 1 had 1e-4, below F6.8g's own null at T 89; see draft 2.

The tolerances of I2, I4 and I5 are proposals. Quick run (k 0.5, n_s 4; record
results/F6_order_dynamics/F6.12/quick/20261202T065137Z_main_seed0_63d84704): mechanically fine; I2 T₃ 3.8e-6 (the
first tolerance 1e-6 was below the reference's own error and is raised to 1e-4), volumes 1.9e-11; I3 5.5e-6 at n_s 4. The development run fixes whether they hold with margin; they are not
widened after the frozen run.

## Criterion (frozen)

- **PASSED** if |β₀ − 1| ≤ 0.01 (|κ₃0| ≤ 0.08);
- **FAILED** if |β₀ − 1| > 0.03;
- **UNDECIDED** otherwise.

## Reported, not judged

- κ₃(k), β(k), K̂_dir(k), D₂₀, D₂₁ for every row. κ₃(k) at finite k is the collinear form factor of the cubic vertex,
  not the β of a point mass at that scale (OV3 10.2).
- The fits at n = 3 and 6.
- K3_c(k) of I1.

## What this test cannot say (OV3 10.4)

- **The young-field local limit is expected to give β = 1.** The BD continuum theorem plus covariance predict it. The
  test checks this at cubic order, as F6.8g did at quadratic order.
- **It does not give the β of the Sun's field.** That field is old: ε = b(kT)² ≫ 1. F6.8j (PASSED, frozen 2 Dec) gives the cusp form of the age term there; the β of an old field is a separate question.

## Development (1–2 Dec; not results)

Checks at k = 0.5, T = 8 (OV3 10.7): conformal K₂ −0.2881086 against F6.8a −0.2881085; K3_c 1.667753 against β1
1.667746; K̂_dir 1.349275 against the F6.8 combination 1.34928; uniform null 3.0000000 / 4.4999973 / 4.5000042.

Numerics found on the rows k ≤ 0.12 (all fixed in the test file):
- **n_s = 16.** With 8 Gauss nodes per kernel panel in s, K̂_dir at k 0.08 was 1.023473 against 1.022563 at 16
  (F6.8g 1.022564).
- **The sliver digits.** S = 1 + (σ_max − 1)x kept only ~13 digits of σ − 1 (~1e-4 for long near-null pairs). The
  transverse radius from S² − 1 then had a ~1e-13 relative error. The optical bulk and surface terms of the second-order
  volume cancel ~4000-fold for these pairs, so this became ~1e-9 noise in the volume and ~1e-3 in K̂_dir at k 0.06
  (1.015195 against F6.8g 1.014082). σ − 1 is now passed directly, as F6.8c did. The noise in the volume fell from 1e-9
  to 1e-11, and one direction at k 0.06 changed by 4.7e-10 between mult 1 and 3, against 2.4e-8 before.
- **Fixed node rule.** The node counts of the volume quadrature are fixed per row (adv = 2kT), not per chunk of pairs.
- vols_v against vol123: max relative difference 1.9e-11 (three intervals, one 20 long and near-null).

The rows computed before the sliver fix (records diag/out/ov3_beta3_rows_*, 1–2 Dec) are superseded.

## Decisions for the author

1. The test file as written (one task per direction; judged n = 4; reported n = 3, 6; I1–I5 as above).
2. The development run on the author's PC with this file. Its rows decide whether the I2, I4, I5 tolerances hold with
   margin. Then the freeze.

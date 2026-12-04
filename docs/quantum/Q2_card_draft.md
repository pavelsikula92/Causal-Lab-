# Q.2 — two-route interference of the chain propagator on a 1+1 sprinkling (card, draft 1, FROZEN 4 Dec 2026)

**Status: draft 1, FROZEN by the author 4 Dec 2026 (decision 62).** Decisions 1–5 taken as proposed. Two details
of the criterion were fixed before the freeze, after a development run (section 6): the z thresholds are family-wise,
and the sign rule is judged only where it has positions to judge. Test file phases/Q_quantum/Q_02_two_route_2d.py.

Depends on Q.1 (PASSED, replicated: one sprinkled order carries Johnston's retarded propagator ½J₀(mτ) with the error
falling as ρ^(−1/2)). It does **not** use Q.1c (FAILED at seed 0: the imaginary part of the Feynman propagator has a
discreteness bias at m = 10). The route of 29 Nov ("C then A": the complex Feynman propagator first) would put a failed
instrument under Q.2; this draft therefore uses route A with the retarded propagator of Q.1 only (decision 1).

## Question

> On a single sprinkled order, does the sum over chains through two openings of a screen give a detected weight
> |K_A + K_B|² whose dependence on the detector position shows interference fringes, as the continuum two-route
> propagator predicts, and unlike the non-negative flow of the same chains?

## 1. The screen: the design problem and the proposal

**The problem.** A chain is a sequence of related elements, and one relation can span any timelike distance. Removing
the elements of a screen region does not block chains: they jump over it. Removing relations is not allowed either: the
order is transitive, so x ≺ o ≺ y through an opening o forces x ≺ y.

**Proposal (crossing classes).** Keep the order and the elements. Use the embedding of the sprinkling (this is a
calibration on the bare substrate, like Q.1). Every chain from a source below the screen line t = t_s to a detector
above it has **exactly one** relation (z_i, z_{i+1}) whose straight segment crosses t = t_s. Its crossing point
x_× is the "which-way" label:
- class A: x_× in opening A = [−s/2 − w/2, −s/2 + w/2];
- class B: x_× in opening B = [s/2 − w/2, s/2 + w/2];
- otherwise the chain is absorbed (amplitude 0).

K_A, K_B are the chain sums restricted to the classes. One forward recursion with the crossing relations masked gives
both (the cost of Q.1 per realisation). The classes are disjoint and exhaust the transmitted chains.

**Exact mean.** For a Poisson sprinkling the expected chain sum through a class is a continuum integral (Mecke):
E K_A(x, y) = ½J₀ pieces joined by the crossing relation,
    ab² ρ² ∫∫ ½J₀(mτ_xz) ½J₀(mτ_wy) [segment z→w crosses t_s in A] dz dw   (+ the end terms with z = x or w = y),
evaluated numerically once per geometry. This is the reference, exact at every density, as ½J₀ was for Q.1.

**The exact mean is computed (development, 2 Dec, diag/q2_mean.py).** The crossing relation z → w is parametrised
by its crossing point x_c, its velocity v and the times α below and β above the line (dz dw = (α + β) dα dβ dv dx_c);
the α and β integrals are separable, the v and x_c panels are split where the cone limits change branch. Check: with
the opening = the whole line, the sum of the classes must give ½J₀(mτ_xy).

| m | detector | sum of all classes | ½J₀(mτ) |
|---|---|---|---|
| 5 | (2, 0) | −0.1229705 | −0.1229679 |
| 5 | (2, 0.3) | −0.1197109 | −0.1197107 |
| 10 | (2, 0) | +0.0834785 | +0.0835123 |

(The m = 10 row is at the coarser nodes of the pattern below, 4e-4 relative; the nodes are set per point in the test.)

## 2. Geometry (proposal)

- 1+1, region the light-cone square of Q.1 scaled to hold a source x = (0, 0), the screen at t_s = 1, the detector line
  at t_d = 2; detectors y_j at x = −0.6 … 0.6 (25 positions).
- Openings: separation s = 0.4, width w = 0.1; m ∈ {5, 10} (the fringe spacing in x is set by m and s).
- Densities ρ ∈ {2000, 8000, 32000} per unit t-x area (about 6 000, 24 000 and 97 000 elements in the sprinkled
  region; the region and m are fixed, as in Q.1).
- R = 1000 realisations per (m, ρ); seeds derive_seed(base, "Q.2", m, ρ, r).

**The continuum pattern for this geometry** (t_s 1, t_d 2, openings centred at ∓0.2, width 0.1; development):

| y | m 5: E K_A | E K_B | I = 2 E K_A E K_B | m 10: E K_A | E K_B | I |
|---|---|---|---|---|---|---|
| −0.6 | −0.117 | +0.001 | −0.0003 | −0.031 | −0.014 | +0.0009 |
| −0.5 | +0.276 | −0.006 | −0.0035 | +0.264 | −0.006 | −0.0031 |
| −0.4 | +0.208 | −0.011 | −0.0044 | +0.101 | +0.007 | +0.0014 |
| −0.3 | −0.221 | −0.013 | +0.0059 | −0.240 | +0.015 | −0.0071 |
| −0.2 | −0.116 | −0.016 | +0.0038 | −0.042 | +0.017 | −0.0015 |
| −0.1 | −0.062 | −0.022 | +0.0028 | +0.006 | +0.018 | +0.0002 |
| 0 | −0.035 | −0.035 | +0.0025 | +0.016 | +0.016 | +0.0005 |

(symmetric in y → −y with A ↔ B.)
- **The interference term changes sign with y:** twice on each side at m 5, three times at m 10. The non-negative null
  cannot do this.
- **The geometric shadow dominates near y ∈ [−0.5, −0.3]:** there the single relation source → detector crosses
  inside opening A and contributes a = ½ by itself (the T0 term). The diffracted part (chains with elements) is what
  carries the sign changes elsewhere. Decision 3 below: keep the shadow, or place the detectors where the direct
  relation is blocked (|y| < 0.3 or |y| > 0.5 with these openings), so that the pattern is purely diffractive.
- **Noise of one order.** Q.1 gives 6–7 % of |½J₀| per order at m 5–10 and N_exp 16000 for τ = 1. Here τ reaches 2
  and |I| is 1e-3 to 7e-3 against |K_A| up to 0.28: a single order resolves the sign of I only where |I| is largest,
  and only at the higher densities. The ensemble mean resolves the whole pattern.
- **Cost.** The sprinkled region (the union of the diamonds from the source to the detectors) has area ~2.6, so
  ρ = 32000 means ~80 000 elements per realisation; the recursion with the crossing mask is O(N²) per class. This is
  ~25× a Q.1 realisation at N 16000. The densities of the test are therefore a decision (4).

## 3. Measured quantities

Per realisation r and detector y_j:
- P_r(y) = (K_A + K_B)², P_r^cl(y) = K_A² + K_B², I_r(y) = 2 K_A K_B (the interference term);
- the continuum pattern P(y) = (E K_A + E K_B)² and its interference term 2 E K_A E K_B.

Judged metrics per (m, N_exp):
- **M1 = the z-scores of mean_r K_A(y) and mean_r K_B(y) against the exact means E K_A, E K_B** (2 × 25 positions;
  the class amplitudes themselves have exact means, the products do not). Reported beside it: mean_r I_r(y) against
  2 E K_A E K_B, whose difference is 2 cov(K_A, K_B), a finite-ρ term;
- **M2 = median over r of rms over y of [I_r(y) − 2 E K_A E K_B]**, normalised by rms over y of 2 E K_A E K_B: the
  error of one order's fringe pattern. Expected to fall as ρ^(−1/2) (Q.1).
- **Fringe visibility** V = (P_max − P_min)/(P_max + P_min) of the continuum pattern and of one order (reported).

## 4. Null model

The same chains with non-negative weights (a → |a|, b → |b|: the classical flow of F5.1f/g counts chains with positive
weight). Its K_A, K_B are positive, so the cross term is positive at every y and has no sign changes: no fringe minima
below P^cl. The null is computed on the same realisations.

## 5. Instruments (INSTRUMENT_FAILED if any fails)

- **I1 Q.1 reproduced.** With the screen removed (all crossing points allowed), K(x, y) against ½J₀(mτ) on the
  same realisations: every |z| ≤ 3.99 (family-wise 1 % over 150 values).
- **I2 completeness.** K_A + K_B + K_absorbed = K(x, y) to rounding on every realisation (the classes are disjoint and
  exhaustive).
- **I3 exact mean.** The reference integral converged (nodes doubled: change ≤ 1e-6 of the largest |E K_A|).
- **I4 symmetry.** Mirror x → −x of one realisation swaps K_A and K_B exactly.

## 6. Criterion (frozen)

- **PASSED** (interference carried by one order): every z of M1 within z_M1 (the 300 values: 2 classes × 25 positions
  × 2 masses × 3 densities), M2 falls with ρ with exponent in [0.35, 0.65] at both masses, and at the highest density
  the sign of one order's I_r(y) matches the continuum at ≥ 90 % of the positions where |2 E K_A E K_B| exceeds
  3 × the per-order sd (median over r). The sign rule is judged for a mass only if it has at least 3 such positions,
  and at least one mass must be judged;
- **FAILED** if some |z| of M1 > 5 or the M2 exponent < 0.2 at some mass;
- **UNDECIDED** otherwise.

**Thresholds (fixed 4 Dec, decision 62).** z_M1 and the I1 threshold are family-wise at p = 0.01 (two-sided,
Bonferroni over the values of the family): z = Φ⁻¹(1 − 0.01/(2n)), so 4.15 for M1 (n = 300) and 3.99 for I1 (n = 150).
A single bound 3.5 would trip on noise in about 13 % (M1) and 7 % (I1) of runs. The sign rule needs its minimum
number of positions because at m = 10 a development run had 0–4 positions above 3 sd at ρ ≤ 8000.

The bands are fixed before the run and not widened after.

## 7. What this test cannot say

- It is interference of a **retarded** propagator with fixed real amplitudes (Q.1). It does not test the Born rule
  (that is Q.3) or the Feynman propagator (Q.1c failed).
- The crossing classes use the embedding. An order-only definition of a screen (without coordinates) is open and
  would be a separate test.
- It says nothing about measurement or records (Q.6, H4).

## Decisions (taken as proposed 4 Dec, decision 62)

1. Route A with the retarded propagator of Q.1 (proposal), instead of route C with the Feynman propagator of Q.1c
   (failed at seed 0, replication pending).
2. The screen by crossing classes (proposal), or another construction (e.g. links instead of relations, a removed
   strip plus links: chains can still jump; order-only screens are an open question).
3. The detectors: across the geometric shadow (the table above), or only where the direct relation is blocked.
4. Geometry, masses and densities of section 2 (cost ~25× Q.1 per realisation at ρ 32000).
5. The criterion of section 6.

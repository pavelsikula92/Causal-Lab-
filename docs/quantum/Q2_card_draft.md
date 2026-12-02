# Q.2 — two-route interference of the chain propagator on a 1+1 sprinkling (card, draft 0, 2 Dec 2026)

**Status: draft 0, for the author's decisions. Not frozen; no code yet.**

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

## 2. Geometry (proposal)

- 1+1, region the light-cone square of Q.1 scaled to hold a source x = (0, 0), the screen at t_s = 1, the detector line
  at t_d = 2; detectors y_j at x = −0.6 … 0.6 (25 positions).
- Openings: separation s = 0.4, width w = 0.1; m ∈ {5, 10} (the fringe spacing in x is set by m and s).
- Densities N_exp ∈ {2000, 8000, 32000} in the region (ρ scales; the region and m are fixed, as in Q.1).
- R = 1000 realisations per (m, N_exp); seeds derive_seed(base, "Q.2", m, N_exp, r).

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
  same realisations: the Q.1 band at the matching density.
- **I2 completeness.** K_A + K_B + K_absorbed = K(x, y) to rounding on every realisation (the classes are disjoint and
  exhaustive).
- **I3 exact mean.** The reference integral converged (nodes doubled: change ≤ 1e-6 of the largest |E K_A|).
- **I4 symmetry.** Mirror x → −x of one realisation swaps K_A and K_B exactly.

## 6. Criterion (proposal)

- **PASSED** (interference carried by one order): M1 within the band (every z ≤ t_crit over the 50 values, as Q.1),
  M2 falls with ρ with exponent in [0.35, 0.65], and at the highest
  density the sign pattern of one order's I_r(y) matches the continuum at ≥ 90 % of the positions where
  |2 E K_A E K_B| exceeds 3 × the per-order sd;
- **FAILED** if the mean deviates (some z > t_crit at p < 0.001) or M2 does not fall (exponent < 0.2);
- **UNDECIDED** otherwise.

The bands are fixed before the run and not widened after.

## 7. What this test cannot say

- It is interference of a **retarded** propagator with fixed real amplitudes (Q.1). It does not test the Born rule
  (that is Q.3) or the Feynman propagator (Q.1c failed).
- The crossing classes use the embedding. An order-only definition of a screen (without coordinates) is open and
  would be a separate test.
- It says nothing about measurement or records (Q.6, H4).

## Decisions for the author

1. Route A with the retarded propagator of Q.1 (proposal), instead of route C with the Feynman propagator of Q.1c
   (failed at seed 0, replication pending).
2. The screen by crossing classes (proposal), or another construction (e.g. links instead of relations, a removed
   strip plus links: chains can still jump; order-only screens are an open question).
3. Geometry, masses and densities of section 2.
4. The criterion of section 6.

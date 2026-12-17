# Card B4a (draft 0, 17 Dec 2026): the potential of a localised load in a growing 3+1 order (active side, 1/r)

**Status: draft 0, NOT frozen.** Roadmap step 2 (decision 64: F3.14a → B4 → F5.4 → F5.5/F5.7; F3.14a is done as F3.14b,
decision 69). The 3+1 continuation of B3a (F5.2d, decision 23) with a compact source and the C0 Green weight (MV8 +
counterterm, F3.16b, decision 26). The source is **inserted** (a smooth ball of load; step 2 says "here the structure is
still inserted"); the localised defect as a candidate for matter stays the separate programme B4-O/B4-S
(docs/B4_program_draft.md). Helpers: diag/b4_growth.py (growth), diag/b4_continuum.py (continuum), diag/b4_chaincal.py
(chain calibration), diag/b4_dev.py (development rows). Test after the freeze: F5.2e. Numbers in section 6 decide nothing.

## Question

> Does a 3+1 order that grows event by event, with its density and cones set by the potential that a localised load
> produces from its realised causal past through the order's own Green weight, carry the potential of the theory around
> that load: the 1/r exterior, its amplitude in proportion to the load, its first nonlinear correction, and the slowed
> clocks?

## 1. Hypothesis

The growth rule of B3a, carried to 3+1 with the C0 kernel and a compact load, makes around the load the order of the
theory −Π² dt² + Π⁻² dx², Π = e^L, with L the response box_g L = κ q (the load on the proper volume): outside the load
L = −A/r with A = (κ/4π) ∫ q e^{−2L} d³x, so A ∝ Q in the linear limit and grows above it by the proper-volume factor.

## 2. Model

As the docstring of diag/b4_growth.py, with the cone rule of mode 2. Candidates: a Poisson sprinkling of the coordinate
cylinder |x| ≤ R, t ∈ [0, T] at density ρ e^{−2 Lmin}, each with an independent mark; in time order every candidate v

1. gets L(v) = −κ c Σ_u W[n(u, v)] q(u) + κ c_td q(v), the sum over the **realised source events** u of its past shell
   τ(u, v) ≤ τ_c; c = 1/(2π√(6ρ)); W = the MV8 layer kernel of C0 (n ≤ 8, zero above); n(u, v) = the number of realised
   events in the interval; τ_c⁴ = 24λ/(πρ), λ 22; c_td the counterterm of F3.16b (−0.1355 at ρ 30);
   q(u) = s(t_u) q0(|x_u|), q0 = Q · 105/(32π a³) · (1 − r²/a²)² for r < a, s a smoothstep from t 0.25 to 1.25;
2. is realised iff mark < exp(2(Lmin − L(v))): coordinate density ρ Π⁻² = ρ √−g;
3. relates to the realised events by the cone of coordinate speed Π², taken as the optical length along the straight
   segment (the harmonic mean of Π² from the binned (t, r) means of the realised L, Simpson on 5 points; mode 2).

Mode 2 replaces the midpoint proxy of B3a (mode 1), which in 3+1 gave a bump in the profile and r_L 1.37 at κQ 1 (one
sprinkling, development); it is the same frame (the rest frame of the static source) with the light travel time along
the segment instead of the speed at one point. Parameters: ρ 30, R 5.5, T 7, a 1, Lmin −0.4, bins 0.25 × 0.25.
Loads κQ 0 (paired null), 0.01 (the linear limit), 0.25, 0.5; Q 1. 32 sprinklings, each at all four loads (common
candidates and marks).

## 3. Readouts

- **r_L(κ):** the potential of the realised events in the band r ∈ [1.5, 3.5), t ∈ [6, 7) projected on the flat linear
  continuum L_c (the exact retarded solution of box L = κ s q0): r_L = Σ L L_c / Σ L_c².
- **rel(κ) = r_L(κ)/r_L(0.01)**, per sprinkling (common candidates): the growth of the amplitude above linear.
- **η(κ) = (rel − 1)/(rel_c − 1)**, rel_c the same ratio of the continuum of the theory (box_g L = κ s q, nonlinear,
  diag/b4_continuum.py) projected the same way: 1 = the order carries the first nonlinear correction, 0 = it stays linear.
- **n:** the exponent of −L ∝ r^−n, fitted on event means in 8 radial bins of the band; n_c the same fit of the linear
  continuum times the kernel expectation k(r).
- **k_exp:** the finite-density expectation of the flat linear response: the mean MV8 Green weight over the shell (Poisson
  interval counts) convolved with the ball, over 1/(4πd) convolved with the ball (0.976 at r 1.5, 0.991 at 2, 0.999 at
  3.5), projected on the band as r_L.
- **clocks:** the near/far ratio (r < 0.5 against r ∈ [3, 3.5)) of the mean longest chain from 12 probes per window at
  t ∈ [3.5, 4) to the realised events within 0.4 straight above at Δt ∈ [2.5, 3), divided by the same ratio at κ 0;
  against the continuum (∫Π dt near / far)^p with p the local exponent of the flat longest chain at τ 2.75 (calibration
  part: flat sprinklings, f(τ) at τ 2.5, 2.75, 3).
- **density:** the number of realised events over the sum of the realisation probabilities of all candidates;
  **overflow:** candidates with L < Lmin.
- **A0 (locality):** new marks for the latest 10 % of candidates leave every earlier event and its L unchanged.

## 4. Criteria

TOLERANCES_TBD

## 5. Reading declared now

**PASSED:** a growth rule that reads only the realised past makes, around a localised inserted load in 3+1, the 1/r
potential of the theory in proportion to the load, with its first nonlinear (proper-volume) correction and the slowed
clocks: the active side of gravity for a compact source.
**FAILED:** the grown order does not carry the 1/r exterior, the linear amplitude, the nonlinear correction or the clocks
of the continuum response.
**Limits:** the source is inserted (a smooth ball, not a structure of the order); one density, one radius, two loads in
the nonlinear range (κQ ≤ 0.5; at κQ 1 the development rows fall short of box_g and touch Lmin); the cones are cut in
the rest frame of the static source (as B3a); the fall of a test body is not part; the band is the near exterior
(r ≤ 3.5, three source radii); the time is short (T 7).

## 6. Development rows (decide nothing)

DEV_TBD

## 7. Cost and where it runs

DEV_COST_TBD

## 8. Files (after the freeze)

phases/F5_gravity/F5_02e_growth_localised_3p1.py, test ID F5.2e, with the growth, the continuum and the calibration of
diag/b4_growth.py, diag/b4_continuum.py and diag/b4_chaincal.py moved into the test file (seed base derived from
"F5.2e"; seed 0 decides).

# Card B4a (draft 0, 17 Dec 2026): the potential of a localised load in a growing 3+1 order (active side, 1/r)

**Status: draft 0, FROZEN 17 Dec 2026 (decision 80).** Roadmap step 2 (decision 64: F3.14a → B4 → F5.4 → F5.5/F5.7; F3.14a is done as F3.14b,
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
- **n:** the exponent of −L ∝ r^−n, fitted on event means in 8 radial bins of the band; n_c the same fit of the box_g
  continuum times the kernel expectation k(r) (0.980, 0.972, 0.963 at κQ 0.01, 0.25, 0.5: the ball, the finite density
  and the nonlinear core make the near exterior slightly flatter than 1/r).
- **k_exp:** the finite-density expectation of the flat linear response: the mean MV8 Green weight over the shell (Poisson
  interval counts) convolved with the ball, over 1/(4πd) convolved with the ball (0.976 at r 1.5, 0.991 at 2, 0.999 at
  3.5), projected on the band as r_L.
- **clocks:** the near/far ratio (r < 0.5 against r ∈ [3, 3.5)) of the mean longest chain from 12 probes per window at
  t ∈ [3.5, 4) to the realised events within 0.4 straight above at Δt ∈ [2.5, 3), divided by the same ratio at κ 0;
  against the box_g continuum (∫Π dt near / far)^p, p = d ln f/d ln τ of the flat longest chain f(τ) at τ 2.75
  (calibration part: 8 flat sprinklings, linear fit of f over τ bins; the chain grows faster than τ at this density).
- **density:** the number of realised events over the sum of the realisation probabilities of all candidates;
  **overflow:** candidates with L < Lmin.
- **A0 (locality):** new marks for the latest 10 % of candidates leave every earlier event and its L unchanged.

## 4. Criteria

Tolerances by the rule of B3 (10 Nov): development offset + 2 SE₃₂, SE₃₂ = (development sd)/√32, rounded up. The
development rows are read by the evaluation code of the test itself (F5.2e `evaluate`, on the 16 cached development
sprinklings; section 6).

| level | condition | tolerance | derivation (offset + 2 SE₃₂) |
|---|---|---|---|
| instrument | A0: new marks for the latest 10 % of candidates leave every earlier event and its L unchanged (2 sprinklings, κQ 0.5) | exact | exact (development: R 3, T 3.5) |
| instrument | no candidate with L < Lmin (−0.4), all runs | 0 | lowest realised L −0.195 |
| instrument | \|density − 1\| + 2 SE, each load | < 0.003 | 0.0003 + 0.0008 |
| instrument | linear continuum solver against the exact retarded quadrature (band radii, t 6.5, relative) | ≤ 1e-6 | 1.3e-8 |
| instrument | rel_c(0.5) change when dr is halved | ≤ 1e-4 | 5.4e-6 |
| instrument | chain exponent p ∈ [1.05, 1.20] | — | 1.110 (8 sprinklings; 1.126 and 1.089 on halves) |
| linear amplitude | \|M1\| = \|r_L(0.01)/k_exp − 1\| | 0.06 | 0.026 + 0.024 |
| nonlinear correction | \|η − 1\|, κQ 0.25 | 0.25 | 0.105 + 0.108 |
| nonlinear correction | \|η − 1\|, κQ 0.5 | 0.25 | 0.081 + 0.102 |
| shape | \|n − n_c\|, each load | 0.15 | 0.038 + 0.096; 0.034 + 0.088; 0.064 + 0.063 |
| clocks | \|clocks/cont − 1\|, κQ 0.25 and 0.5 | 0.04 | 0.006 + 0.012; 0.027 + 0.013 (= 0.0395) |
| clocks (PASSED only) | (1 − clocks) − 2 SE > 0, κQ 0.25 and 0.5 | — | continuum 0.038 and 0.082 |

Every condition on its own; |·| + 2 SE < tolerance on the PASSED side; |·| − 2 SE > the FAILED tolerance (twice the
PASSED one: M1 0.12, η 0.5, n 0.3, clocks 0.08) on the FAILED side. Verdict order: INSTRUMENT_FAILED → FAILED → PASSED →
UNDECIDED. 32 sprinklings; seed 0 decides.

Note on the clocks at κQ 0.5: the development offset (−0.027 ± 0.009, 2.9 SE₁₆) nearly fills the tolerance; with the
rule as it stands a full run may end UNDECIDED on this condition alone. The tolerance is not widened for that.

Smoke run (17 Dec, `--quick`, after these tolerances were committed): instruments run end to end (A0 exact on the full
geometry: 292 824 earlier candidates unchanged; continuum 1.3e-8 and 5.4e-6; p 1.073 from one sprinkling; density
fails only by the SE of 2 sprinklings). The quick run uses sprinklings 0 and 1 of the decisive seed set (seed 0), so
two of the 32 decisive sprinklings have been seen: clocks/cont − 1 = −0.033 ± 0.015 (κQ 0.25) and −0.048 ± 0.007
(κQ 0.5), η 1.49 ± 0.17 and 1.12 ± 0.08. The tolerances were not changed after seeing them; those two sprinklings
stay in the full run (cached).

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

ρ 30, the model of section 2, 16 sprinklings (diag/b4_dev.py, base 41000 "B4dev"; cache diag/out/B4_cache), read by
F5.2e `evaluate`; calibration 8 flat sprinklings (base 42000 "B4cal"). Mean ± SE₁₆:

| quantity | κQ 0.01 | κQ 0.25 | κQ 0.5 |
|---|---|---|---|
| r_L (k_exp 0.9938) | 1.020 ± 0.017 (sd 0.067) | 1.105 ± 0.021 | 1.188 ± 0.025 |
| M1 | +0.026 ± 0.017 | — | — |
| rel against rel_c | — | 1.0834 ± 0.0058 (1.0755) | 1.164 ± 0.013 (1.178) |
| η | — | 1.10 ± 0.08 | 0.92 ± 0.07 |
| n against n_c | 0.94 ± 0.07 (0.980) | 0.94 ± 0.06 (0.972) | 0.90 ± 0.04 (0.963) |
| clocks against cont. (p 1.110) | 0.9991 ± 0.0011 | 0.956 ± 0.008 (0.962) | 0.894 ± 0.009 (0.918) |
| density − 1 | +0.0003 ± 0.0006 | +0.0003 ± 0.0006 | +0.0003 ± 0.0006 |
| L/L_lin by radial bin (1.5 → 3.5) | 0.98 … 1.03 | 1.08 … 1.15 | 1.17 … 1.27 |

Also (4 sprinklings, not part of the card): at κQ 1 rel 1.31 ± 0.02 against rel_c 1.51, and candidates touch Lmin; the
grown order carries the first nonlinear correction but not the second. Before these rows: flat cones (mode 0) gave r_L
0.96 without and 1.24 with the density factor at κQ 1; the midpoint proxy of B3a (mode 1) 1.37 with a bump in the
profile; mode 2 with density 0.98 (single sprinklings, R 4, T 5). ρ 10 is too coarse for the band (r_L 0.64 flat).

## 7. Cost and where it runs

130 s (κ 0) to 290 s (κQ 0.5) per growth on one core of the container (~147 000 realised events); 128 growths + 2 A0
pairs + 8 calibration sprinklings ≈ 6–7 core-hours: about 40 minutes on the author's PC with 10 processes
(`python run.py F5.2e --workers 10`). numba required; runs cached in diag/out/B4_cache.

## 8. Files (after the freeze)

phases/F5_gravity/F5_02e_growth_localised_3p1.py, test ID F5.2e (written before the freeze so that the tolerances come
from its own evaluation code). It imports diag/b4_growth.py, diag/b4_continuum.py, diag/b4_chaincal.py, diag/b4_a0.py
and diag/b4_dev.py as F5.2d imports diag/b3_growth.py; their sha256 is recorded at the freeze and they are not changed
afterwards. Seeds derived from "F5.2e"; seed 0 decides.

sha256 at the freeze (17 Dec, LF):

| file | sha256 |
|---|---|
| phases/F5_gravity/F5_02e_growth_localised_3p1.py | e7856b1b3299eb1838d9325f4757b3c25678cd6760a64aa8eeabde7e2def7128 |
| diag/b4_growth.py | 60a298ff5f230aedaa921226eb82c3a63fc8a77fd15d1482a12db90cc1f9d560 |
| diag/b4_continuum.py | 950e34358447bdc97c727e41a140710da95a995ed0e9c025a71edca604b5e1e5 |
| diag/b4_chaincal.py | 441391aa7e7e876e30ab2a0feccbbbd38cd242829dbf2386b1820bea6255b622 |
| diag/b4_a0.py | 4e59d377a08f1daf969d2025b660b7ca7f92c67b7541520fc2ecfe8b09961eb1 |
| diag/b4_dev.py | b805e87b4047451f45f629707014f3d575f356e56195e105ea8f4d1854091ddf |

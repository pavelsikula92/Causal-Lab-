# Card B4b (draft 0, 17 Dec 2026): the localised load in a growing 3+1 order, decisive (active mass, exterior, clocks)

**Status: draft 0, FROZEN 17 Dec 2026 (decision 82).** Follow-up of B4a by decision 81: F5.2e (card docs/B4_card_draft.md, decision 80) ended
UNDECIDED and the author asked for the answer from a further test, not by rewriting that verdict. Test F5.2f
(phases/F5_gravity/F5_02f_growth_localised_3p1_b.py). Same model, geometry and loads as B4a, new sprinklings, references
fixed in advance, one boundary per condition. Numbers in section 5 decide nothing.

## Question

> Does the 3+1 order grown around a localised inserted load carry the potential of the theory, measured against
> references that include, in advance, the shot noise of the discrete source and the C0 kernel's own response inside
> the source: (1) the linear 1/r amplitude, (2) an exterior that follows the realised source as the harmonic static
> field of the theory, (3) an active mass raised by the order's own density e^(−2L), (4) the clocks of its own geometry?

## 1. Why B4a did not decide, and what B4b changes

Development after F5.2e (decides nothing; diag/out/b4_kernel_interior_20261217.txt, b4_shape_mass_20261217.txt,
b4_sprinkref_20261217.txt):

- **Source shot noise.** The band field follows the realised source events. Its shape exponent scatters by sd 0.06–0.26
  per sprinkling with them; against a reference built from the same realised events (L_cond below) the scatter falls by
  a factor 3 and the offset at κQ 0.01 disappears (n − n_cond +0.005 ± 0.022 on 16 orders). B4a compared with the
  ensemble mean.
- **The kernel's interior response.** The Poisson-mean MV8 weight over the past shell plus the counterterm ctd q is, as a
  static linear Green function, deeper than the continuum inside the ball: −0.061 κQ on r < 0.5 at ρ 30 (measured on the
  grown orders −0.065 κQ, linear in κQ); it falls with density as about ρ^−0.65. Outside the ball it is the known factor
  k(r) (0.976 at r 1.5). B4a's η and clock references used box_g without it.
- **Active mass.** The realised source mass (Σ q over realised source events) is raised by the order's density
  e^(−2L): 1.087 ± 0.005 and 1.199 ± 0.012 at κQ 0.25 and 0.5 (16 orders), against box_g 1.072 and 1.163 and against
  the static self-consistent solution with the kernel 1.094 and 1.212.
- **Clocks.** The longest chain does not read the pointwise (∫Π dt)^p: on sprinklings of a given field with the
  order's own rule and readout (no growth) the clocks of box_g + kernel are 0.957 and 0.906 (400 sprinklings), against
  0.945 and 0.886 from (∫Π dt)^p. The grown orders give 0.956 and 0.903.

B4b therefore measures each property against the reference that carries these instrument properties, and replaces the
two-sided rule (PASSED, FAILED, UNDECIDED) by one boundary per condition.

## 2. Model and geometry (unchanged from B4a)

diag/b4_growth.py (B4a; not changed): candidates Poisson in |x| ≤ 5.5, t ∈ [0, 7] at ρ e^(−2 Lmin), ρ 30, Lmin −0.4;
L(v) = −κ c Σ_u W[n(u, v)] q(u) + κ ctd q(v) over the realised source events of the past shell τ ≤ τc (MV8, λ 22,
ctd −0.1355); realised iff mark < exp(2(Lmin − L)); cones of coordinate speed Π² by the optical length (mode 2). Load
q = s(t) q0(r), ball a = 1, Q = 1, switched on over t 0.25–1.25. Loads κQ 0, 0.01, 0.25, 0.5 on common candidates and
marks. Band r ∈ [1.5, 3.5), t ∈ [6, 7). Clock probes as B4a (near r < 0.5, far r ∈ [3, 3.5), t [3.5, 4), Δt [2.5, 3)).

## 3. Readouts and references (diag/b4b_metrics.py, diag/b4_sprinkref.py)

Per sprinkling, paired with κQ 0 (and 0.01) of the same candidates:

| readout | definition | theory |
|---|---|---|
| M1 | r_L(0.01)/k_exp − 1, as B4a | 0 |
| A | Σ L / Σ L_cond over the band; L_cond(v) = −κ c Σ_u W̄(τ_uv) q(u) over the realised source events (flat, Poisson-mean weight) | 1 (static exterior harmonic) |
| dn | n − n_cond, exponents of −L ~ r^−n over 8 radial bins for L and L_cond | 0 |
| m | realised source mass (t [2, 6), r < a) over that of κQ 0 | m_pred = ∫q e^(−2L)/∫q of L = −κ ḡ∗(q e^(−2L)) + κ ctd q (static, self-consistent) |
| clk | clocks near/far over κQ 0, as B4a | clk_ref: the same readout on 400 sprinklings of box_g + κ dg(r) (dg the kernel's interior response), no growth |

A is a ratio of sums, not a projection: under load the shell τ ≤ τc of the curved order picks other source events than
the flat L_cond (the shell lies near the cone, τ² shifts by about 4 L d²), which decorrelates the two event by event
while their means agree (development: the projection gives 0.86 and 0.82, the ratio of sums 1.01 and 0.99).

## 4. Criteria

**INSTRUMENT_FAILED** if any of: A0 exact (new marks for the latest 10 % of candidates leave every earlier event and its
L unchanged; 2 sprinklings, κQ 0.5); no candidate with L < Lmin; |density − 1| + 3 SE < 0.003 at each load; the realised
events of every run match the regenerated sprinkling; static mass solver grid 101 against 201 changes m_pred(0.5) by
≤ 1e-4; the static approximation (box_g's q-weighted e^(−2L) over t [2, 6) against the static continuum) within 2e-3 at
each nonlinear load; box_g linear solver against the exact quadrature ≤ 1e-6; SE of each sprinkled clock reference
≤ 0.004.

Otherwise **PASSED** if every condition below holds and **FAILED** if any does not (point estimates over 64
sprinklings, seed 0):

| condition | tolerance | development offset (48 orders) | + 3 SE₆₄ |
|---|---|---|---|
| \|M1\| | 0.045 | +0.0147 | 0.0255 |
| \|A − 1\|, κQ 0.01 / 0.25 / 0.5 | 0.025 | +0.0048 / +0.0099 / −0.0090 | 0.0070 / 0.0083 / 0.0120 |
| \|dn\|, κQ 0.01 / 0.25 / 0.5 | 0.095 | +0.0164 / −0.0107 / −0.0431 | 0.0268 / 0.0397 / 0.0494 |
| \|m/m_pred − 1\|, κQ 0.25 / 0.5 | 0.02 | −0.0048 / −0.0069 | 0.0070 / 0.0112 |
| \|clk/clk_ref − 1\|, κQ 0.25 / 0.5 | 0.025 | −0.0014 / −0.0031 | 0.0186 / 0.0181 (with the reference SE) |

Rule: tolerance = the largest |development offset| + 3 SE scaled to 64 sprinklings over the loads, rounded up to 0.005.
The development offsets come from F5.2f's own `evaluate` on 48 orders (16 development sprinklings 'B4dev' and the 32
F5.2e runs) with 400 development sprinkled references (base 43000). If the property is as the development shows, a
condition misses its tolerance by noise with probability about 0.1 % (about 1 % for the eleven conditions
together).

What the tolerances separate: the plain continuum without the kernel response gives m/m_pred − 1 = −0.020 (κQ 0.25)
and −0.040 (κQ 0.5), so the active-mass condition at κQ 0.5 decides between the order's own density with its own
interior potential and the continuum alone; at κQ 0.25 it does not.

## 5. Development numbers (decide nothing)

F5.2f `evaluate` on the 48 development orders (all instruments OK; every condition holds):
- sprinkled clock references 0.9572 ± 0.0024, 0.9055 ± 0.0027; grown clocks 0.9559 ± 0.0063, 0.9027 ± 0.0057;
- active mass 1.0887 ± 0.0030 and 1.2039 ± 0.0053 against m_pred 1.0940 and 1.2123 (continuum alone 1.0723, 1.1644);
- static approximation 2.8e-4 and 1.3e-3; static grid 6.2e-9; box_g linear solver 1.3e-8; lowest realised L −0.195.

Reported, not judged: dn at κQ 0.5 is −0.043 ± 0.019 (2.3 SE): the exterior given the source may fall slightly more
slowly than the harmonic field under the largest load (a U-shaped L/L_cond, ±5 % over the band). B4b's tolerance does
not resolve it; a dedicated test would need more sprinklings or a larger load.

Smoke run (17 Dec, `--quick --seed 7`, after the tolerances were committed; 2 sprinklings, decides nothing): every
part runs end to end (A0 exact on the full geometry, 294 020 earlier candidates unchanged; static and continuum checks
as above); INSTRUMENT_FAILED only by the SE of 2 sprinklings (density, sprinkled references from 4 sprinklings). No
decisive sprinkling (seed 0) has been seen.

Check after the smoke run (decides nothing, tolerances not changed): the active mass at κQ 0.5 on 8 sprinklings of
base 7 is 1.237 ± 0.013 (sd 0.036), above the 48 development orders (1.204 ± 0.005) by 2.4 SE; the three groups of
development orders (16 'B4dev' 1.199, 32 F5.2e 1.206, 8 base 7 1.237) scatter with χ² 6.2 on 2 degrees of freedom
(p 0.045). On all 56 the mean is 1.209 against m_pred 1.212. If the decisive mean falls as high as base 7, the
active-mass condition at κQ 0.5 fails (m/m_pred − 1 +0.025 against 0.02).

## 6. What the outcome says

**PASSED:** the grown order around an inserted localised load carries the 1/r amplitude, an exterior that follows its
realised source as the harmonic static field, an active mass raised exactly by its own density with its own interior
potential, and clocks that read its own geometry. Together with B3a (2+1) this closes the active side of step 2 with
an inserted source; the kernel's interior response is a resolution effect of the instrument (it falls with ρ), not a
departure of the theory.

**FAILED:** at least one of these does not hold at the stated precision; the failing condition names which.

## 7. Files

Test phases/F5_gravity/F5_02f_growth_localised_3p1_b.py (ID F5.2f; written before the freeze so that the tolerances
come from its own evaluation code). It imports diag/b4_growth.py, b4_a0.py, b4_continuum.py, b4_dev.py (unchanged since
decision 80) and diag/b4b_metrics.py, b4_sprinkref.py (new); their sha256 is recorded at the freeze. Seeds derived from
"F5.2f", "F5.2f-A0", "F5.2f-sref"; seed 0 decides. Smoke runs use `--quick --seed 7`, never seed 0, so that no decisive
sprinkling is seen before the run. Cost about 19 core-hours (about 2.2 h with 10 workers).

sha256 at the freeze (17 Dec, LF):

| file | sha256 |
|---|---|
| phases/F5_gravity/F5_02f_growth_localised_3p1_b.py | 00d7f9caa24b8c1b2615e4a4c49347f6f818c8bfcb742e62ca092a8e6d237278 |
| diag/b4_growth.py | 60a298ff5f230aedaa921226eb82c3a63fc8a77fd15d1482a12db90cc1f9d560 |
| diag/b4_a0.py | 4e59d377a08f1daf969d2025b660b7ca7f92c67b7541520fc2ecfe8b09961eb1 |
| diag/b4_continuum.py | 950e34358447bdc97c727e41a140710da95a995ed0e9c025a71edca604b5e1e5 |
| diag/b4_dev.py | b805e87b4047451f45f629707014f3d575f356e56195e105ea8f4d1854091ddf |
| diag/b4b_metrics.py | 71863a25262c05f980d1e74984c7d23c83d9b55acae0a88bb3e7014bd771ccd1 |
| diag/b4_sprinkref.py | b78b08f3db762930b948f8ad6c32346f3eab73d134d84f06fc61795069164593 |

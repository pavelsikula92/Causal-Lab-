# Card F8.1b (draft 2, FROZEN 16 Dec 2026): the age term of a point mass and its far field

**Status: draft 2, FROZEN by the author 16 Dec 2026 (decision 78).** Draft 1 was frozen the same day with part B-C5
(decision 77) and reopened by the author before any run for two instrument corrections found while writing the test:
I1 (A = 1 at M = 0 to 1e-12) holds only for the gridless needle; the grid needles reach ~1e-8 (axis grid) and
~2.3e-4 (annulus) at M = 0; and I2 (the D7 control at ε 30 against F6.8j to 1e-6) was 5.6e-6 in development, from the
needle window (F6.8j builds one needle for its four γ, D7 one per γ). No criterion, metric or band changed. Plan and
checks from decision 71 (10 Dec). Draft 1 keeps part A of draft 0 unchanged and wrote part B in two variants, B-BD and B-C5; after the H6
verdict (F6.13, docs/H6_card_draft.md: INSTRUMENT_FAILED, every judged metric holding) the author kept B-C5. No run
of the test had been made before this freeze. All numbers in section 5 come from development (docs/derivations/f81b_dev.md §8–23,
docs/derivations/age_T_review.md §8) and decide nothing.

Origin:
- planned_tests F8.1 (point-mass field): run 29 Oct, RECORDED, but its input F6.8c FAILED (the linear model of the
  optical age term does not hold); revision F8.1b after F6.8e;
- f81b_dev §1–5 (10 Dec): the plane-wave cusp, transferred to the Sun, gave ~1e57 of the Newtonian stiffness (red flag);
- decision 71: a point mass needs its own caustic; D1 geometry, D2 the BD interval and the survival of the moments
  (no exponent assumed), D3 mass scaling and the order of limits; seven checks frozen before the computation.

## Why

The optical age term of an old plane wave has a cusp part ∝ γ^{11/7}, enhanced over the smooth γ³ by γ^{−10/7}
(F6.8j). If a point mass had the same, the solar system would falsify the theory by tens of orders of magnitude. A
point lens has no cusp: its critical curve is the Einstein ring and its caustic a point. What the BD moments leave of
its needle, and how that scales with M and γ, decides whether the far field of a point mass is Newtonian to the
precision of solar-system tests.

## Question

> Which powers of γ survive the BD moments for the needle of a point lens, is the age term analytic in M off the
> caustic, and what is the resulting far-field correction of a point mass?

Hypothesis tested (H): **the point lens adds no fractional power of γ to the pair-integrated age term**: off the
caustic the first survivor is γ³ at order M² (no order-M part), near alignment J = γ^{1/3} j(Y/γ^{4/3}), whose pair
integral is γ³ [(4/3)K ln(1/γ) + finite] with a finite K. PASSED confirms H; FAILED means a fractional power survives
(the red flag would then need its own estimate).

## Two parts

- **Part A (judged): the structure.** The six results A1–A6 of section 1 against the checks of decision 71.
- **Part B (reported, not judged): the far field and the laboratory, variant B-C5 (chosen by the author at the
  freeze, decision 77);** the input of F8.7b, not a verdict here.
  - **B-C5 (the kernel of H6, G(½) = G(1) = G(3/2) = G(2) = 0):** the quantities of B-BD (δU/U outside R_E from
    the linear response, f81b_dev §18; the chain inside R_E, §19; the laboratory with the Earth's cap, §22–23) with the F8.1b tools run on C5
    (diag/kern_c5_lens.py): G(2/3), G(2) and G(5/2) of C5; the order-M² off-caustic term against
    −(5/4)G(5/2)a₄γ⁴M² (reported ratio at γ 3e-2 and 1e-2); x³j(x) of the ring model at x = 3 … 100; the ratio
    J_C5/J_BD in physical units; the laboratory δU/U at 1 m with the same Earth's cap.

## 1. What is computed (geometry of f81b_dev §9: transverse units l_E = √(R_sL), Φ in units of R_s, γ = ℓ_k²/(2l₂LR_s))

- **A1 exact alignment:** A(c, 0) on the axisymmetric grid (one azimuth, 40 000 radial nodes); its amplitude
  a = lim A c^{1/2}; J(γ) = ∫ds g₀(s²A(γs)) against (2/3)a^{−2/3}G(2/3)γ^{1/3}.
- **A2 collapse near alignment:** A(c, Y) on the off-axis annulus (600 × 16 000 nodes, 25 values per decade of c);
  j = J/γ^{1/3} at x = |Y|/γ^{4/3} = 0.3, 1, 3 for γ = 1e-3, 1e-4, 1e-5.
- **A3 ring model and K:** h(z) = (8√2/π)I_sψ(gz) (f81b_dev §19); its axis amplitude and j(x) against A1 and A2; K from
  the large-z series and the moments; K s_l² at s_l = 0.1 … 0.9.
- **A4 order M off the caustic:** the gridless one-ray needle (f81b_d3a) at Y 4, c 0.01 … 4, M = 1e-2, 2e-2, 4e-2.
- **A5 order M² in closed form:** a_k(Y, s_l) of f81b_dev §15 against the gridless needle (Richardson in M); the BD
  integral of the series against −a₃γ³.
- **A6 the pair integral:** the strong part 2πγ³[(4/3)K ln(1/γ) + K ln Y₁ + C_r] from the ring model; the weak tail
  ∝ b⁻¹⁰ (A5).

## 2. Checks of decision 71, mapped

| frozen check | where | instrument |
|---|---|---|
| M = 0 | grid, annulus and gridless needles | A − 1 ≤ 1e-12 gridless, 1e-7 axis grid, 5e-4 annulus (I1) |
| plane wave in the same convention | J and the moments are the F6.8j code (g₀, G); the D7 control at ε 30 reproduces F6.8j | I2 |
| point lens off the axis | A2, A4, A5 | I3, M3–M5 |
| exact alignment (ring and point caustic) | A1, A3 | M1, M2 |
| change of M (linearity off and near the caustic) | A4 (order-M needle change zero), §18 (linear field response) | M4 |
| change of γ (first surviving BD term) | A1 (γ^{1/3}), A2 (collapse), A5 (γ³) | M2, M3, M6 |
| larger region (convergence of the integral) | A6: b⁻¹⁰ tail converges; strong part logarithmic with finite K, C_r | M7 |

## 3. Instruments (INSTRUMENT_FAILED if any fails)

- **I1:** M = 0 gives A = 1 to 1e-12 on the gridless needle (A4, A5), to 1e-7 on the axis grid (A1) and to 5e-4 on
  the annulus (A2).
- **I2:** the D7 control at ε 30 reproduces the F6.8j value (relative 1e-5: the needle window, see the status).
- **I3:** doubling the nodes changes the off-axis needle by ≤ 5e-4 at c ≥ 1e-5, and the gridless needle by ≤ 1e-12.

## 4. Metrics and criterion (proposed)

- **M1:** |a_grid / a_ring − 1| ≤ 1e-4.
- **M2:** J(γ; Y = 0) / [(2/3)a^{−2/3}G(2/3)γ^{1/3}] within 1 ± 1e-3 at γ = 1e-2, 1e-3, 3e-4.
- **M3:** at x = 0.3 and 1, the spread of j over the three γ ≤ 2 %, and the ring model within 2 % of their mean.
- **M4:** (A(2M) − 1)/(A(M) − 1) within 4 ± 0.05 at M = 1e-2 for all c of A4 (a linear part would give 2).
- **M5:** the closed-form order-M² coefficient within 1e-4 (relative) of the Richardson value at c = 0.01, 1, 4.
- **M6:** the BD integral of the order-M² series against −a₃γ³ within 1 ± 0.01 at γ = 3e-3.
- **M7:** x²j(x) of the ring model within 1 % of K at x = 3000; K s_l² symmetric under s_l ↔ 1 − s_l to 1e-6.

**PASSED:** all instruments pass and M1–M7 hold. **FAILED:** an instrument passes and M2, M3, M4 or M6 fails outside
twice its band (a different power of γ or a linear part in M). **UNDECIDED** otherwise. The bands are not widened
after the run.

## 5. Development (decides nothing)

| item | value | f81b_dev |
|---|---|---|
| a (grid) / a (ring model) | 3.04007 / 3.040118 | §11, §19 |
| M2 ratios at γ 1e-2, 1e-3, 3e-4 | 1.000016, 1.000004, 0.999968 | §11 |
| j(0.3): γ 1e-3 / 1e-4 / 1e-5 / ring | 8.286e-3 / 8.336e-3 / 8.301e-3 / 8.312e-3 | §11, §19 |
| j(1) | −2.757e-3 / −2.785e-3 / −2.796e-3 / −2.777e-3 | §11, §19 |
| M4 ratios at c 0.01 … 4 | 3.980, 3.980, 3.979, 3.975 | §14 |
| M5 at c 0.01, 1, 4 | 4.5e-5, 5.1e-5, 8.1e-5 | §15 |
| M6 at γ 3e-3 | 1.0013 | §15 |
| K (s_l 1/2); C_r | −4.870e-4; +1.0668e-3 | §19, §20 |
| x²j at x 3000 | −4.886e-4 (0.3 % from K) | §20 |

B-BD (not chosen, decision 77; development, for reference): outside R_E, δU/U = −458 c₅(ℓ_k/r)²(T/r)⁵ (§18): −4e-46 at R_E ≈ 2900 AU for Planck ℓ_k, −1.7e-14
for 1e-19 m. Laboratory at 1 m with the Earth's cap (§23): ~4e6 for Planck ℓ_k; |δU/U| < 1e-5 needs ℓ_k ≲ 2.5e-41 m.

Part B-C5 (reported; age_T_review §8, record diag/out/kern_c5_lens_20261212.txt): G(2/3) 0.11145 (BD 0.08359),
G(2) 0 to 1e-14, G(5/2) −2.659 (BD 5.317); order M² off the caustic J = −(5/4)G(5/2)a₄γ⁴M², direct integral 1.021 /
1.017 at γ 3e-2 / 1e-2; x³j = 1.30e-3, 8.3e-4, 8.6e-4, 1.06e-3 at x = 3, 10, 30, 100 (no logarithm in the pair
integral); J_C5/J_BD = −1.33(ℓ_k/b)² at s_l = 1/2; laboratory at 1 m ~5e-64 for Planck ℓ_k, harmless for ℓ_k up
to ~1e-8 m.

Both variants: Inside R_E the order-of-magnitude chain gives ~2e-56 (Planck) and ~6e-25 (1e-19 m) at 1 AU (§19). The
orders lim_{M→0}∫ and ∫lim_{M→0} do not commute; the physical lim∫ is finite and ∝ M⁻²[c₁ ln(1/γ) + c₀] for the
global action, dominated by b ~ R_E (§20).

## 6. What this card can and cannot say

- **If PASSED:** the plane-wave cusp enhancement does not apply to a point mass; its age term is γ³ (times at most a
  logarithm with the computed K), analytic in M off the caustic, starting at M²; the red flag of f81b_dev §2 is
  removed for a point mass.
- It does not give the field correction inside R_E as a computation (only the order of magnitude), nor the conformal
  and mixed age terms of a point mass (linear in T, Part II), nor the Sun's interior (excluded: exterior rays never
  cross for an observer inside 548 AU, f81b_dev §12), nor the physical meaning of T.
- The solar-system comparison is F8.7b.
- **Development after draft 0 (f81b_dev §21–23):** outside R_E a point mass is young (ε_pm = R_sT/b²), so the young
  optical kernel applies there with no static cut-off. For an isolated laboratory mass this gives δU/U ~ 1e57 at 1 m
  (Planck ℓ_k, cosmological T); the Earth's background caps the effective age at T_eff = 1.117 D_⊕ ≈ 1.1 light-years
  and lowers it to ~4e6 (B-BD). With C5 it is ~5e-64 (B-C5). The author chose B-C5 (decision 77); part A is the
  same in both.
- **H6 state (16 Dec):** all six parts of F6.13 run. Kernel, lens, conformal, optical and beta PASSED (β₀ 0.99955,
  results/F6_order_dynamics/F6.13/20261216T094616Z_beta_seed0_1954e179); mixed INSTRUMENT_FAILED (decision 76; the
  null at T 320 is rounding noise, diag/out/h6_mixed_null_20261215.txt). By the H6 card the verdict is
  INSTRUMENT_FAILED with every judged metric holding (the author's reading, decision 77).

## 7. Files (to be written after the freeze)

- Development: diag/f81b_d1.py, f81b_d2.py, f81b_d2b.py, f81b_d2c.py, f81b_d3a.py, f81b_d3b.py.
- Development of B-C5: diag/kern_c5_lens.py.
- Test file: phases/F8_data/F8_01b_point_mass_age.py, built from them (A1–A6 as fixed above, and part B-C5),
  with the bands of section 4 written in before the run.

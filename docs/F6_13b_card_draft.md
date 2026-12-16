# Card F6.13b (draft 0, 16 Dec 2026): the mixed sector of H6 with an instrument that resolves the largest age

**Status: draft 0, FROZEN 16 Dec 2026 (decision 79).** Follows F6.13 (decisions 76, 77): the mixed part S2 failed its
instrument I3 because the null of F6.8b2 at T 320 is rounding noise (diag/out/h6_mixed_null_20261215.txt); the source
is the cancellation in the spheroid average near the light cone (age_T_review §11). Development (age_T_review §12)
computes the same rows in long double. Numbers in section 4 decide nothing.

## Question

> With the five-layer kernel C5, does the mixed sector carry the Einstein–Hilbert stiffness, |2K0_ab − 1| ≤ 0.01,
> when the spheroid pieces are computed without the rounding loss?

## 1. What is computed

The frozen run of F6.8b2 (its own layout: k 0.05 … 0.3, three ages T ≥ max(40, 8/k); its fit
K_loc_ab = K0_ab − k²(c₁ ln(1/k) + c₀) over k ≤ 0.14; its nulls at T 40, 160, 320; its level-2 rows), with the kernel
C5 set in every task as in F6.13, and the module function _pair_terms of F6.8b2 replaced in the process by the
long-double version of diag/h6_mixed_ld.py (dt = √(RS² + s/l₂), the spheroid pieces Dm and Qm, AV, β and γ in 80-bit
long double; everything else as frozen). Rows cached per (k, T, level) so that an interrupted run continues. Linux only.

## 2. Instruments (INSTRUMENT_FAILED if any fails)

- **I1:** long double is wider than float64 (numpy finfo(longdouble).eps ≤ 1e-18); otherwise the run stops.
- **I2:** with the BD kernel the row k 0.1, T 80 reproduces K_hat_ab 0.8887727875872902 (F6.8b2 record) to 1e-6.
- **I3:** F6.8b2's own instruments I1–I4 with C5, with their tolerances (I3: the nulls at T 40, 160, 320 within 2e-3
  in K units at k 0.05).
- **I4:** the null at T 320 changes by at most 30 % under T → T(1 + 1e-13) (it is no longer rounding noise).

## 3. Metric and criterion

- **M1:** |2K0_ab − 1| ≤ 0.01.
- **PASSED:** instruments pass and M1 holds. **FAILED:** instruments pass and |2K0_ab − 1| > 0.02. **UNDECIDED**
  otherwise. Reported: the age slopes c_T,ab, K_ab − K_conf per row, the float64 values of the same rows.

## 4. Development (decides nothing; age_T_review §12)

| row | float64 | long double |
|---|---|---|
| C5 null T 320 | −1.271e-5 | +5.88e-8 (perturbed T: +6.32e-8) |
| C5 k 0.05, T 320, K_ab (K_c 0.497501) | 0.500149 | 0.497468 |
| refit 2K0_ab with that row replaced | 0.98675 | 0.99929 |
| BD k 0.1, T 80, K_hat_ab (I2; record 0.8887727875872902) | 0.8887727875872902 | 0.8887728326476201 (rel 5.1e-8) |

## 5. What it can say

If PASSED, H6 holds in all three static sectors with C5 (F6.13 plus this card); the H6 verdict of decision 77 stays
as it was (a verdict is not revised), and this card is the separate result for S2. It says nothing about the number of
layers beyond C5.

## 6. Cost and where it runs

The F6.8b2 run took 3 849 s with 10 processes in float64 (author's PC, ~11 CPU-hours); long double costs 3–5
times as much: about 30–55 CPU-hours, in Linux (the author's VM with 4 cores overnight, or the workspace in 2-hour slices with the cache).

## 7. Files (after the freeze)

phases/F6_order_dynamics/F6_13b_mixed_ld.py, test ID F6.13b, importing diag/h6_mixed_ld.py's long-double pieces (moved
into the test file) and the frozen F6.8b2 run.

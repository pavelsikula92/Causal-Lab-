# Card F8.7b (draft 0, 16 Dec 2026): γ and β of the Sun's field against the solar system

**Status: draft 0, FROZEN 16 Dec 2026 (decision 79).** Form (b) of F8.7 (decision 68), now possible after F8.1b. A bookkeeping
card like F8.7: no code, it reads frozen verdicts and development estimates and records the comparison; status
RECORDED. Proposed by Claude; the freeze is the author's.

## Question

> With the five-layer kernel (decision 77), what values of γ and β does the order give for the Sun's field at the
> scale of the planets, and how do they compare with the Cassini and Mercury bounds?

Bounds as in F8.7 (checked 7 Dec): γ − 1 = (2.1 ± 2.3) × 10⁻⁵ (Cassini); |β − 1| < 8 × 10⁻⁵ (Mercury).

## 1. Inputs

| input | value | status | source |
|---|---|---|---|
| γ in the local limit, BD | 1 (K0 0.99943 / 0.99993 / 0.99995) | PASSED | F6.8g |
| Einstein–Hilbert with C5 | 2K0 0.99955 (conformal), 1.00808 (optical) | INSTRUMENT_FAILED in the mixed part only, judged metrics hold | F6.13 (decision 77) |
| β in the local limit | 1.00006 (BD), 0.99955 (C5); κ₃0 = 0 exactly for Einstein–Hilbert | PASSED (BD); C5 as above; analytic | F6.12, F6.13 S4, f81b_dev §25 |
| age term of a point mass | no fractional power of γ (γ^{1/3} axis, γ³ off the caustic, finite K) | INSTRUMENT_FAILED on the flat check, all metrics hold | F8.1b part A |
| C5 point mass | γ⁴ off the caustic, −1.334 (ℓ_k/b)² times BD; tail x⁻³ | RECORDED | F8.1b part B |
| age corrections at 1 AU | C5: ≲ 1e-50 for ℓ_k ≤ 1e-12 m; BD: ~1e-56 (Planck) … 6e-25 (1e-19 m) | estimate | f81b_dev §16–19, §24 |

## 2. What is recorded

- **γ:** the local limit gives 1 with either kernel (BD measured, C5 measured in the conformal and optical sectors).
  The age corrections at the scale of the planets are far below the Cassini precision (§1, last row).
- **β:** the Einstein–Hilbert density along the exponential metric has no cubic term (f81b_dev §25), so β = 1 in the
  local limit for any kernel with the Einstein–Hilbert continuum limit; the two fits confirm it to 6e-5 and 4.5e-4,
  which is the precision of their extrapolation, not a departure. The finite-kℓ_k form factor at 1 AU is of order (kℓ_k)²: 4e-61 (ℓ_k = 1e-19 m), 4e-47 (1e-12 m).
- **Comparison:** with C5, the order's γ and β of the Sun's field equal those of general relativity to far better than
  the Cassini and Mercury bounds, for every ℓ_k up to 1e-12 m. With BD the same holds for the Sun, but BD contradicts
  the laboratory (F8.1b part B, f81b_dev §21–23).

## 3. What this card cannot say

- The age corrections are an order-of-magnitude chain (f81b_dev §16–19, §24), not a computation; the local conversion
  of the pair term J into a field correction inside R_E is not done.
- The inputs carry the instrument caveats of F6.13 (mixed sector at large ages) and F8.1b (flat check of the annulus).
- η is not computed (F8.7, step 4 of decision 64).
- Old extended (plane-wave) fields are F6.8i; the Sun's planetary field does not depend on it (F8.1b: a point lens has
  no cusp).

## Proposed record (RECORDED)

- γ = 1 and β = 1 for the Sun's field at the scale of the planets, with corrections ≲ 1e-46 (C5, ℓ_k ≤ 1e-12 m:
  the finite-kℓ_k form factor dominates, the age terms ≲ 1e-50; estimate), within the Cassini and Mercury bounds;
  η not computed.

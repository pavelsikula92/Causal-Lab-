# Card H6 (draft 2, FROZEN 13 Dec 2026): a kernel with G(2) = 0 keeps Einstein–Hilbert and removes the τ⁶ age terms

**Status: draft 2, FROZEN by the author 13 Dec 2026 (decision 75).** Draft 0 was frozen the same day (decision 73) and
reopened by the author before any run (decision 74) for: M2 judged only where it is resolved; I3 of S4 at k 0.12 only;
and, to make the test runnable, the layouts and readings of S2, S3, the rows of I2 and the test file name. Draft 1
was reopened by the author after quick runs only (no full run; decision 75) for three instrument corrections: the I2
row of the point lens (draft 1 compared two kernel-independent numbers of 3 and 6 digits to 1e-6); the reading of
F6.8c2's I5 with C5 (it assumes Einstein–Hilbert 1); and the tolerance of the optical I2 row, whose BD value moves by
3–5e-6 under a 1e-13 relative change of the age (rounding noise of the optical row; diag/out/opt_row_sens_20261213.txt).
No criterion, metric or band changed. Proposed by Claude under the author's delegation of 12 Dec ("projeď
všechny znalosti a axiomy … + hypotézy"); the adoption of H6 and every freeze are the author's. All numbers in section
6 come from development (docs/derivations/age_T_review.md §4–9) and decide nothing.

Origin:
- f81b_dev §21–23: with the BD kernel a point mass is young outside its Einstein radius; for a laboratory mass the
  optical age term gives δU/U ≈ 4e6 at 1 m even with the Earth as background (Planck ℓ_k, cosmological T);
- age_T_review §1–3: none of the readings R1–R4 of T removes it; the term is the τ⁶ survivor carried by G(2) = 1 of
  the four-layer BD kernel, the same moment that carries the conformal (0.10 k³ℓ_k²T), mixed and optical ((kT)⁵) age
  terms;
- age_T_review §4–9: the minimal kernel with G(2) = 0 computed in development in all three static sectors, in F6.12 at
  one k and for the point lens.

## Why

The age terms are the theory's most specific predictions and also the source of the laboratory contradiction. Both
come from one number, the moment G(2) of the kernel. BD fixes its kernel by G(1/2) = G(1) = G(3/2) = 0 with four
layers; nothing in the axioms fixes the number of layers. If the next kernel, with G(2) = 0, keeps everything that
F6.8a–c, F6.8g and F6.12 established (Einstein–Hilbert stiffness, γ = 1, β = 1) and removes the τ⁶ terms, the
laboratory problem is an artefact of the four-layer choice, and the age predictions move to the next survivor (G(5/2),
smaller by (kℓ_k)²).

## Question

> Does the minimal five-layer kernel C5 (G(1/2) = G(1) = G(3/2) = G(2) = 0) give the Einstein–Hilbert stiffness in the
> conformal, mixed and optical sectors, β → 1 in F6.12, and no τ⁶ age term in any of them or for a point mass?

Hypothesis tested (H6): **with C5 the order keeps the Einstein–Hilbert limit and has no age term at the order of
G(2).** PASSED supports H6 as a candidate replacement of the BD kernel in the action of the order. FAILED means that
G(2) = 0 costs part of the gravitational limit; the laboratory problem would then stand as recorded.

## 1. The kernel (part K, analytic; INSTRUMENT_FAILED if it fails)

g(w) = e^{−w} Σ_{i=0}^{4} C_i w^i/i!, G(z) = Σ C_i Γ(i+z)/i!. The four conditions G(1/2) = G(1) = G(3/2) = G(2) = 0
fix C up to a factor; the factor is fixed by annihilating a constant field (the null row of F6.8a, J₀ = 0):

**C5 = (−2, 28, −82, 88, −32)**, G(5/2) = −2.659, G(2/3) = 0.11145.

- **K1:** the four moments vanish to 1e-12 and the coefficients are integers to 1e-8.
- **K2:** the null row J₀/J of F6.8a at k 0.1 with C5 is ≤ 1e-5 in magnitude.

Normalisation: in the BD operator normalisation a₄ the Einstein–Hilbert value with C5 is 1/2; with the operator
normalised for C5 (a₄′ = 2a₄) it is 1. Below, "K → 1/2" is in a₄; all ratios (β, age differences) are free of it.

## 2. What is computed

The frozen codes of F6.8a (conformal), F6.8b2 (mixed), F6.8c2 (optical), F6.12 (directional cubic) and F8.1b
development (point lens), with the kernel taken as a parameter. The frozen files are not changed: the test files of
this card import them and replace the kernel table in the process, as diag/kern_c5*.py do.

- **S1 conformal:** K̂(k) at k = 0.2, 0.1, 0.05, 0.025, ages n = kT = 8 and 16 (F6.8a rows).
- **S2 mixed:** the F6.8b2 run with its own layout (k 0.05 … 0.3, three ages T ≥ max(40, 8/k)); reading K0_ab of its
  fit K_loc_ab = K0_ab − k²(c₁ ln(1/k) + c₀) over k ≤ 0.14.
- **S3 optical:** the F6.8c2 run with its own layout (k 0.06 … 0.17 at n = 6, 8, 10); reading K0_bb of its fit at
  n = 8.
- **S4 F6.12:** the five judged rows k = 0.045 … 0.12 at n = 4, β(k) = 1 + D₂₁/(3D₂₀), fit
  β(k) = β₀ − k²(d₁ ln(1/k) + d₀) (the F6.12 fit form).
- **S5 point lens:** F8.1b part A with C5: axis amplitude and G(2/3) term (A1), the tail of j(x) of the ring model
  (A3), and the off-caustic order-M² coefficient J = −(5/4)G(5/2)a₄γ⁴M² (A5).

## 3. Instruments (INSTRUMENT_FAILED if any fails)

- **I1:** K1, K2.
- **I2:** with the kernel set to BD, one row per source reproduces its frozen or development record to 1e-6
  relative (the optical row to 1e-5): F6.8a K̂ at k 0.1 (its frozen record), F6.8b2 K_hat_ab at k 0.1 and its first
  age, F6.8c2 K_hat_bb at k 0.12, n 8 (1e-5: rounding noise of the optical row 3–5e-6, see the status), F6.12 D20 and
  D21 at k 0.12 (main record 20261206T161005Z); for the point lens, the BD ring model j(x) at x = 0.3, 1, 10
  (8.311866e-3, −2.776958e-3, −6.228024e-6) and the BD off-caustic J2 at γ = 3e-3 (−2.04349039e-14), both from the
  kern_c5_lens development record (diag/out/kern_c5_lens_20261212.txt), and F(1/2) against a₃Y¹⁰ = 0.792580284198
  (times 0.5¹⁰).
- **I3:** the instruments of the source tests run with C5 (F6.8b2 I1–I4, F6.8c2 I1–I5, with their tolerances;
  F6.8c2's I5, which assumes Einstein–Hilbert 1, is read as |2K0_conf − 1| ≤ 2e-3 in the a₄ normalisation of
  section 1); for S4 the F6.12 level 2 (mult 2) at k 0.12 only, |Δβ| ≤ 2.5e-4 (F6.12's 2e-3 on κ₃, divided by 8).

## 4. Metrics and criterion

- **M1 (stiffness):** |2K0 − 1| ≤ 0.01 in each sector: S1 the fit K̂ = K0 − k²(c₁ ln(1/k) + c₀) at n = 8 over
  k 0.2 … 0.025; S2 K0_ab; S3 K0_bb at n = 8.
- **M2 (no τ⁶ age term):** the asymptotic age coefficient c_T of S1 at k 0.1 is ≤ 1e-3 (BD 0.10). In S2 and S3 the
  C5 age differences are at the level of the numerical noise of the source codes (development: 1e-5 … 1e-3); they
  are reported (section 5), not judged.
- **M3 (β):** |β₀ − 1| ≤ 0.01 (the F6.12 band).
- **M4 (point lens):** x³j(x) of the ring model bounded (no x⁻² tail: |x²j| at x = 3000 ≤ 1e-2 |K_BD|), and the
  off-caustic BD integral of the series against −(5/4)G(5/2)a₄γ⁴ within 1 ± 0.03 at γ = 1e-2.

**PASSED:** all instruments pass and M1–M4 hold. **FAILED:** an instrument passes and M1 or M3 fails outside twice its
band, or M2 fails by more than a factor 10. **UNDECIDED** otherwise. The bands are not widened after the run.

## 5. Reported, not judged

- The next survivor: c_T of S1 against k² (the τ⁸ term carried by G(5/2)) and its coefficient.
- The plane-wave cusp of F6.8j (γ^{11/7}, carried by G(9/7)) with C5: its coefficient. C5 does not remove it.
- K̂ at finite k against BD (the local correction 1 − 2K̂).
- S2, S3: the age slopes and K(2T) − K(T) against the BD frozen records of F6.8b2 and F6.8c2.

## 6. Development (decides nothing)

| item | BD | C5 | age_T_review |
|---|---|---|---|
| null row J₀/J (k 0.1) | 2.6e-6 | −1.6e-7 | §4 |
| conformal K̂, k 0.2 / 0.1 / 0.05 / 0.025 | 0.673 / 0.891 / 0.966 / 0.990 | 0.4616 / 0.4901 / 0.4975 / 0.4992 | §4 |
| conformal c_T, k 0.1 | 0.1017 | 6.7e-5 (not resolved, §10) | §4 |
| conformal age law (fit k 0.15–0.6) | c_T → 0.1018 | c_T/k² → 7.2e-3 (k⁵ law) | §10 |
| mixed K(T), K(2T), k 0.06 | 0.9524, 0.9527 | 0.496434, 0.496387 | §6 |
| optical K(T), K(2T), k 0.12 | 0.8002, 0.7955 | 0.481317, 0.481303 | §6 |
| optical, k 0.06 | 0.9370, 0.9354 | not resolved at mult 1 (1.5e-3) | §6 |
| F6.12 at k 0.12: K̂_dir, β − 1 | 1.043949, −0.080971 | 0.504158, −0.012249 | §9 |
| point lens: j(0); tail | 0.0266; x²j → K | 0.0354; x³j ≈ 1e-3 | §8 |
| off caustic, J_C5/J_BD | | −1.33 (ℓ_k/b)² | §8 |
| laboratory δU/U at 1 m (Planck ℓ_k) | ~4e6 | ~5e-64 | §8 |

## 7. What this card can and cannot say

- **If PASSED:** C5 is a viable kernel for the action of the order at the level of the gravitational limit, and the
  laboratory problem does not arise with it. It does not prove that C5 is *the* kernel: any kernel with G(2) = 0 and
  more layers would also pass. Choosing it as the theory's kernel is the author's decision, and would need either an
  axiom-level argument for the number of layers or a further test that separates the candidates.
- **Consequences to be drawn after a PASS, not by this card:** the conformal, mixed and optical age predictions of the
  paper (0.10 k³ℓ_k²T, "tens of micrometres", H1 with L* ~ fm, the (kT)⁵ law) are replaced by the G(5/2) survivors;
  F8.1b part B and F8.7b are re-derived with C5. The quantum layer (Q.1–Q.3) uses the chain sum, not the kernel, and is
  not affected.
- It does not treat the plane-wave cusp beyond reporting it, the dynamics (H5 uses its own model), or the meaning of T.

## 8. Cost and where it runs

Estimated (not measured): S1 ~1 CPU-h, S2 and S3 ~10 CPU-h, S5 ~1 CPU-h (workspace). S4 is the F6.12 main run with the kernel replaced, ~70 CPU-h
(author's PC, like the F6.12 main run of 6 Dec), plus its level 2 at k 0.12 and the BD control row at k 0.12.

## 9. Files (to be written after the freeze)

- Development: diag/kern_c5.py, kern_c5_mo.py, kern_c5_lens.py, kern_c5_beta.py.
- Test file: phases/F6_order_dynamics/F6_13_h6_kernel_g2.py, test ID F6.13 (the registry takes F numbers; H6 is the
  hypothesis it tests), parts kernel (K), conformal (S1), mixed (S2), optical (S3), beta (S4), lens (S5); the frozen
  codes imported unchanged, the kernel table set in every worker process; records under
  results/F6_order_dynamics/F6.13/.

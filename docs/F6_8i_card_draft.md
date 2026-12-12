# Card F6.8i (draft 0, 7 Dec 2026): the static response of an old field, ε ≥ 4π²

**Status: draft 0, 7 Dec 2026, with section 8 (12 Dec) toward draft 1. Not frozen.** Step 1 of the sequence of decision 64 (after F6.12 and F8.7). The
numbers in section 5 come from development (docs/derivations/f68i_dev.md §8 and §9) and decide nothing.

Origin:
- planned_tests F6.8i: "does an old field have a finite static response?" (renumbered by decisions 45, 47);
- decision of 26 Nov (f68i_dev §7): the optical age term has a cusp part C Ψ(ε) γ^{11/7}/(2π) beside the smooth part
  Φ(ε) γ³; F6.8j (PASSED, decision 58) fixed the cusp law on π² < ε < 4π²;
- decision 52: F6.8i deferred until after the ε = 20 patch; decision 64: F6.8i is the third test of step 1.

## Why

The Sun's field is old: ε = b(kT)² ≫ 1 at every k that matters (F8.7, section 2). γ and β of the young field are 1
(F6.8g, F6.12). Any departure the solar-system bounds could see must come from the age term of an old field. Its
small-k form is what F8.1b needs for the far field of a point mass.

At fixed k and b, with age n = kT and ε = bn² (f68i_dev §7.1):

    E(b, n) ∝ k⁵ (1/(2√b)) ∫₀^{bn²} ε^{−1/2} [Φ(ε) + (C/(32π)) γ^{−10/7} Ψ(ε)] dε,   γ = k²/(2l₂).

For small γ the cusp part dominates by γ^{−10/7}. So **the static limit n → ∞ of the leading part exists if and only if
∫^∞ ε^{−1/2} Ψ(ε) dε converges**, i.e. if Ψ falls faster than ε^{−1/2}. The same condition holds for M_Ψ (the K_eff
form, f68i_dev §7.1).

This needs two facts beyond 4π²:
1. **Which cusps lie on the first arrival.** New symmetric cusps (5 → 3 at 4π², 7 → 5 at 9π², …) are born at p = 0.
   Only a cusp of the first arrival adds a term.
2. **Ψ(ε) of each such cusp, out to large ε**, and whether the cusp law of F6.8j still holds there.

## Question

> Does the cusp part of the optical age term of an old field have a finite static limit, i.e. does
> ∫^∞ ε^{−1/2} Ψ(ε) dε converge?

Hypothesis tested (H): **finite**. PASSED means Ψ falls faster than ε^{−1/2}; FAILED means it does not, and an old field
has no static limit of its leading age term at fixed small k (section 6 says what that would and would not mean).

## Two parts

- **Part A (judged): the cusp part.** Census, Ψ(ε) and its tail, the cusp law at two ε beyond 4π².
- **Part B (not judged): the smooth part Φ(ε).** Its D3 machinery is not finished (f68i_dev §5). Reported only if it
  becomes available. It is subleading by γ^{10/7} and cannot rescue or spoil part A at small k.

**Order of limits:** γ → 0 first at fixed ε, then the ε-tail. Section 6 states what this leaves open.

## 1. What is computed

**(a) Census of cusps** at each judged ε:
- ray counts on both symmetric lines θ = −p/2 and −p/2 + π, p from 0.02 to 14 (diag/f68i_d2a.nrays);
- each change located by bisection; the sorted actions S of the rays just below it;
- for the first-arrival cusp, the cut loci at p_c/2 over all 128 phases (f68f_1b_cut), counted on and off the
  symmetric line.

**(b) The cusp constants of the first-arrival cusp** (method of F6.8j, fixed before the run):
- σ′ from the two-point fit on Δ = 4D … D/2 (D = min(0.05, p_c/20)), diag/f68i_d2c.sig_fit;
- τ′ extrapolated to the cusp from Δ = D/2, D/4, D/8, in the true distance x = Δ + d (d from the σ fit): the power
  fit τ′ + c x^α (α fitted) and the quadratic in x; τ′ is the power fit;
- p_c* and the needle are taken at p_c + d (the census p_c lies below the cusp by d, 1.6e-4 at ε 140);
- p_c* and N′₀ from the exact needle at five p around p_c + d (diag/f68i_d2d.Needle with guide rays 0, 3, 8, 12,
  16, 24 tried in turn), N′(q) on 14 q down to 6.9e-4; only the q where guides 0, 3, 8, 12 agree within 1e-3 enter
  the fit N′₀ + a q^b (at least 6);
- Ψ = 1/(σ′ τ′ N′₀^{9/7}).

**(c) The cusp law at two ε beyond 4π²:** the exact needle on the (σ, τ) patch as in F6.8j (same code, copied), with
the constants of (b) written into the test file before the run, at ε = 50 and 100, γ = 0.004 … 6.25e-5.

**Judged ε:** 50, 70, 100, 140, 200, 280, 400. **Control:** ε = 30 (constants of F6.8j).

## 2. Metrics

- **Local exponents** a(ε₁ → ε₂) = ln(Ψ₁/Ψ₂)/ln(ε₂/ε₁) on consecutive judged ε.
- **Tail exponent** a_t: the two last steps, 200 → 280 and 280 → 400.
- **R, x** at ε 50 and 100 as in F6.8j (R = Q/Q_nf at γ = 6.25e-5, x the exponent between 0.00025 and 6.25e-5).

## 3. Instruments (INSTRUMENT_FAILED if any fails)

- **I1 control:** at ε 30, p_c*, σ′, τ′, N′₀ and Ψ reproduce F6.8j within 0.5 %.
- **I2 census:** at every judged ε exactly one cusp of the first arrival in p ≥ 0 on the symmetric lines (the 3 → 1
  cusp); every other cusp joins rays at least 1 unit of S above the first arrival; the cut loci at p_c/2 have no branch
  off the symmetric line. If I2 fails at some ε, that ε is reported and part A is UNDECIDED (more cusps need their own
  Ψ; a new card).
- **I3 τ′:** at every judged ε the power-fit and quadratic estimates of τ′ agree within 2 %, and the fitted convergence
  rate lies in [0.5, 1.5]. Otherwise that ε is excluded from the tail; if 280 or 400 is excluded, part A is UNDECIDED.
- **I4 needle:** N′(q) is fitted with residual ≤ 1e-4 and exponent b in [0.8, 1.2]; at least one guide accepted at
  every p.
- **I5 cusp law:** at ε 50 and 100, |R − 1| ≤ 0.005 and |x − 11/7| ≤ 0.005 (the F6.8j "holds" band). If the law fails
  beyond 4π², Ψ is not the coefficient of the leading term there, and the verdict is UNDECIDED with that finding.

## 4. Criterion (proposed)

Given the instruments:
- **PASSED (finite):** a(200 → 280) ≥ 0.6 and a(280 → 400) ≥ 0.6.
- **FAILED (no static limit of the cusp part):** a(200 → 280) ≤ 0.4 and a(280 → 400) ≤ 0.4, and a(280 → 400) does not
  exceed a(200 → 280) by more than 0.05 (no sign of a later approach to 1/2).
- **UNDECIDED** otherwise (sub-label "inconclusive"). The bands are not widened after the run.

The margin of 0.1 around the critical value 1/2 is the basis for both sides: a local exponent at 0.6 or above over two
steps gives a convergent tail unless it falls later; 0.4 or below with no rise gives a divergent one.

## 5. Development (decides nothing)

Ψ of the first-arrival cusp (F6.8j for ε ≤ 30; d2c and d2d at ε 50, 70, 100; f68i_dev §8–§9):

| ε | Ψ | local exponent from the previous ε | source |
|---|---|---|---|
| 11 | 0.1614 | — | F6.8j |
| 16 | 0.0775 | 1.96 | F6.8j |
| 30 | 0.0521 | 0.63 | F6.8j |
| 50 | 0.0437 | 0.34 | d2c + needle, guide 3 |
| 70 | ≈ 0.0398 | 0.28 | d2c; needle not yet accepted |
| 100 | ≈ 0.0364 | 0.25 | d2c + needle, guide 8 |
| 140 | 0.0326 | 0.33 | d5 smoke, needle at p_c + d (f68i_dev §9) |

The trend points towards FAILED (a between 0.25 and 0.34 from ε 30 to 140). It is not a result: τ′ was extrapolated linearly from
Δ ≥ 0.025, which is not converged beyond ε 100, and ε 140–400 are not computed yet. The PC development run of
diag/f68i_d5.py gives the full grid; its numbers will be added here before the freeze.

**Open points from the smoke (f68i_dev §9), to settle before draft 1.**
- At large ε the census p_c lies below the cusp by d (1.6e-4 at ε 140); the constants must be taken at p_c + d.
  diag/f68i_d5.py does this now.
- At ε 140 N′(q) reaches a plateau near 3.36 by q ≈ 0.004, but below q ≈ 0.003 the needle depends on the guide rays
  (spread 4e-3 at q 0.00276, 6 % at 0.00069). N′₀ then rests on q ≥ 0.005, and the γ-window of the cusp law may
  shrink with ε.
- Order of limits. A physical static response is the limit n → ∞ at fixed k, i.e. ε → ∞ at fixed γ. If the γ-window
  of the cusp law shrinks with ε, "γ → 0 first" (form (i), this draft) judges a coefficient that a fixed γ may not
  reach at large ε. Form (ii), the age term at fixed γ integrated over ε, avoids this but needs the full-p needle
  (with the smooth-part machinery D3). Draft 1 chooses after the PC run, which maps the trusted q per ε.

## 6. What this card can and cannot say

- **If PASSED:** the leading age term of an old field has a static limit; F8.1b can use it as a constant.
- **If FAILED:** at fixed small γ, the integral grows with the age until the cusp law itself stops holding. The cusp
  form needs σ ~ γ^{4/7} small against the cusp scale, and that scale shrinks with ε (the τ′ window of section 3 shrinks
  too). The physical static response is then set by that cut-off ε_max(γ): a different power of k, not infinity. The
  card does not compute ε_max(γ); that would be a follow-up card (F6.8i2) before F8.1b.
- Nothing about the smooth part Φ beyond 4π² (part B).
- Nothing about a quantum version of the cusp (Q.4).

## 7. Files (to be written after the development run)

- Development: diag/f68i_d5.py (census, constants, Ψ grid).
- Test file: phases/F6_order_dynamics/F6_08i_old_field.py, built from diag/f68i_d5.py (parts A1: census and Ψ grid;
  A2: the cusp law at ε 50 and 100, from the F6.8j code). Constants of A2 written in before the run.

## 8. Toward draft 1 (12 Dec 2026; choices delegated by the author on 12 Dec, "to už nechám na tobě"; not frozen)

Decision 70 replaced the form of this draft (γ → 0 first) by the fixed-γ form. The D7 runs (f68i_dev §18–21) fix how
the fixed-γ quantity can be measured. Choices for draft 1:

1. **Measured quantity: the core of the patch.** Q_core(ε, γ) over |σ̂| ≤ 6 (the rows above the instrument floor at
   every γ), against the near-field quadrature on the same rows. Core ex/nf at ε 200: 1.0022, 0.9825, 0.9883 at
   γ 1e-3, 2.5e-4, 6.25e-5; at ε 100, γ 1e-3: 1.0003 (whole patch).
2. **Tails reported, not judged.** Beyond |σ̂| ≈ 6 the rows either leave the cusp window (γ 1e-3 at ε 200: the exact
   needle exceeds the cusp form and does not decay, §19) or fall to the floor of about 1e-9 per phase (γ 6.25e-5,
   cross-platform check, §21). A power-law tail fit is used only where its exponent exceeds 1 on both sides and the
   outer phases lie at least 100 times above the floor; otherwise the whole-patch Q is reported as "not determined".
3. **Finite range kept apart from infinity (decision 70, condition 3).** The card judges Q_core on the computed
   range ε ≤ 200 at the frozen γ values; any statement about ε → ∞ is a separate, labelled extrapolation, made only
   with a method verified on the computed range (condition 4), e.g. the kink model checked against these rows.
4. **The role for F8.1b has changed.** F8.1b development (f81b_dev §11–17) shows that a point mass has no analogue of
   the plane-wave cusp enhancement: the near-alignment region of a point lens enters at the integer order γ³ (times at
   most a logarithm), and off the caustic the age term starts at M² with a b⁻¹⁰ tail. F6.8i therefore no longer
   carries the far field of a point mass; it remains the test of the static response of an old, extended wave field.
   Section "Why" is to be rewritten accordingly in draft 1.

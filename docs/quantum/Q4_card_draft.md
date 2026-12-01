# Q.4 — the cusp term under a sum with phases (card, draft 0, 1 Dec 2026)

> **D1 result (1 Dec, after decision 56; development, decides nothing): the plane integral does not converge.
> The card cannot be frozen in this form.**
>
> Records: diag/out/q4_dev_checks_20261201T105125Z and diag/out/q4_dev_scan_20261201T105136Z
> (diag/q4_dev.py).
>
> **The numerics are stable.**
> - Levels: grid ×2 changes them by ≤ 3e-6 absolute. The pure-quartic E_0/ħ^{4/3} is 0.42080491, against
>   0.42080497 known.
> - Weyl: with V_min as the reference, w_ħ → w as ħ → 0 (≤ 5e-5 at ħ 0.01, c ≥ 0.3).
> - J_ħ: nodes ×2 change it by ≤ 7e-9 and the grid ×2 by ≤ 7e-8; τ → −τ holds to ≤ 2e-11.
> - Blur: w_b → w as ℓ → 0.
>
> **The construction does not localise at the cusp.** At γ = 0.1, ħ = 0.03 (scan record):
>
> | point | classical J | J_ħ (R2, reference E_0) | J_blur (N2, ℓ = e₀ħ^{4/3}) |
> |---|---|---|---|
> | σ = 4, τ = 0 | 9.0e-8 | 0.19 | 4.8e-3 |
> | σ = 16, τ = 0 | 9.5e-11 | 0.26 | 3.4e-3 |
>
> - Far from the cusp the classical J falls as σ^{−5}. J_ħ stays of order 0.1 (oscillating in γ with the level
>   kinks), and J_blur stays of order 1e-3. Neither falls with σ or with τ, so ∫dσ dτ diverges for both.
> - At fixed σ = 16, J_blur grows as γ^{−2} as γ falls (2.2e-4, 8.7e-4, 3.4e-3, 1.3e-2, 5.1e-2 for γ = 0.4 … 0.025).
>
> **Reading (unverified explanation).**
> - The age term exists because the BD moments μ₀–μ₂ cancel the needle's short-interval (small-c) structure, and
>   they cancel it only for the exact classical form.
> - Each modification at the scale ħ^{4/3} or ℓ breaks that cancellation at every point of the plane:
>   - a counted ground level, w_ħ ≈ (3πħ/2√2)c below the first gap;
>   - level kinks;
>   - a blurred threshold with w_b(0) > 0.
> - The cusp-specific part is then not separable without a further choice.
>
> Options for the author:
> 1. D1b: subtract a cusp-free reference at the same ħ, with a free choice of the reference.
> 2. Close Q.4 in this form, record D1, continue with F6.12, and return with R3 after Q.2 and Q.3.
> 3. Look for a quantisation that keeps the short-interval cancellation.

**Status: draft 0, NOT frozen.** Requested by the author on 1 Dec, 10:09 ("připrav Q4 už teď"), and fourth in the order
of decision 52.
- Q.4 depends on Q.1 (PASSED, replicated) and on F6.8j, whose three parts are now running on the author's PC.
- Draft 0 sets out the question, a proposed construction, the null model and the development step. The bands come
  after the development (D1); none are fixed here.
- Five decisions for the author are listed at the end.
- Planned as: docs/quantum/planned_tests.csv (Q.4); hypotheses.md H3, "What would decide it", item 3.

## Question in plain words

- **The classical side.** Old fields (π² < ε < 4π²) give the expected BD action an age term γ^{11/7} (f68i_dev §6.2;
  checked directly at ε 12 and 20, §7.4; F6.8j judges it at ε 11, 16, 30).
  - It comes from the cusp of the **first arrival**: at each phase the needle counts what lies within c of the
    *minimum* over the rays.
  - The term grows as ℓ_k → 0 (H3), so the classical expected action has no continuum limit for the static response
    of an old field.
- **The question.** Does the term survive when the minimum over the rays is replaced by a quantum **sum over the
  rays with phases**? Or does it turn into a smooth term below a scale set by the quantum of action, the scale
  L_c of H3?
- **Why it matters.** If a quantum sum regulates the cusp, the quantum level of causal physics is what closes the
  classical age term. That is H3's expectation, and it would give a first candidate scale of matter. If the term
  survives, the regulator has to come from elsewhere: a single order (H3 test 2), or the blur of the light cone
  (H3, Ramos et al.).

## What "a sum with phases" can mean (the main decision)

The planned wording does not yet define an observable. Three readings were considered.

**R1. A wave on the fixed medium.**
- Each ray carries e^{iS/ħ}. The causal relation stays the one the medium defines.
- Known from the theory of hyperbolic equations: a retarded wave has finite speed and vanishes outside the
  first-arrival cone. It smooths the *intensity* near a caustic (Pearcey) but not the causal boundary.
- The BD action counts elements in causal intervals, i.e. the causal relation. So R1 changes nothing that the action
  sees. As a test it would only confirm a textbook fact.
- Not proposed.

**R2. The quantised soft mode (proposed).**
- At a cusp, the needle at each s is a one-dimensional problem in the amplitude a of the soft Jacobi mode, with
  V(a) = a⁴/4 + σa²/2 + τa. The rays are the stationary points of V.
- The classical needle counts the points with V(a) ≤ V_min + c:

      w(c) = ∫ da [c − (V(a) − V_min)]₊^{3/2},   A = N′ w / c².

- **An exact identity (Weyl's law for a Riesz mean of order 1).** For H = −(ħ²/2) d²/da² + V(a) with levels E_n,

      Σ_n (E − E_n)₊  →  (2√2 / (3πħ)) ∫ da (E − V)₊^{3/2}   as ħ → 0.

  So the classical needle is the semiclassical count of the quantum states of the soft mode within c of the bottom.
- **The proposal.** Count the states themselves:

      w_ħ(c) = (3πħ / (2√2)) Σ_n (c − (E_n − E_0))₊.

  - The path sum ∫Da e^{iS/ħ} over the soft mode has the rays as its stationary points, and its spectrum E_n is
    what the count uses. This is the sum over rays with phases in one well-defined form.
  - The minimum over the rays, V_min, becomes the ground level E_0: the quantum first arrival.
  - The double well's degenerate tie at τ = 0, the cut locus, becomes an avoided crossing split by tunnelling.
- **Checked numerically** (scratch probe, 1 Dec; finite differences with 40 000 points on |a| ≤ 4):
  - w_ħ against w with V_min as the reference, at (σ, τ) = (0, 0) and (−2, 0), c = 1 and 3, ħ = 0.1 → 0.02:
    relative difference 9e-4 → 3e-6;
  - no O(ħ) term (the ratio (w_ħ − w)/(ħc) tends to 0);
  - E_0 − V_min = ħω/2 in the wells.
  - This verifies the identity, not the proposal.
- **What the proposal predicts by scaling (to be checked by computation).**
  - At the cusp, a ~ ħ^{1/3} and E_n ~ ħ^{4/3}. Along the age integral, c ~ γ^{8/7}.
  - The quantum regime is c ≲ ħ^{4/3}, i.e. **γ ≲ γ_c ∝ ħ^{7/6}**.
  - Above γ_c the term follows Cγ^{11/7} (the classical limit). Below γ_c the count sees discrete levels, and the
    first arrival E_0(σ, τ) is analytic: no cusp is left.
  - Whether the term then becomes analytic in γ (and how fast), or keeps a non-integer power, is what the test
    measures.
  - With E_0 as the reference, the deep regime gives A ≈ N′(3πħ/2√2)/c. Its leading contribution to J is
    ∝ μ₀ = ∫g₀ = 0.

**R3. A superposition of orders.**
- The order itself, and with it the medium and the first arrival, is in superposition: Sorkin's quantum measure.
- This is H3's "quantum" item in its full form. It needs Q.2 and Q.3 (interference and the Born rule), which
  decision 52 deferred.
- Not possible now. R2 is its single-mode, fixed-medium precursor.

## Construction (R2, proposed)

The setting is the cusp normal form of f68i_dev §6.2: λ = 1, N′ = 1. It carries the whole γ^{11/7} term, and C was
computed in it (diag/f68i_d2b_nf.py). The same plane, nodes and tails are reused.
1. **Levels.** E_n(σ, τ; ħ) of H = −(ħ²/2)∂² + V on a grid in a (finite differences or Chebyshev), all levels up
   to E_0 + c_max.
2. **Quantum needle.** w_ħ(c) as above. A_ħ = w_ħ/c².
3. **Age term.**
   - J_ħ(σ, τ; γ) = ∫₀^∞ ds g₀(s² A_ħ(γs)).
   - I_ħ(γ) = ∫dσ dτ J_ħ.
   - Breaks in s at every kink of w_ħ: s = (E_n − E_0)/γ.
4. **Observables.**
   - The local exponent x(γ) = d ln|I_ħ| / d ln γ over a γ range that crosses γ_c for each ħ.
   - The ratio I_ħ/(Cγ^{11/7}).
   - The crossover γ_c(ħ), where x leaves 11/7 by a fixed amount, and its slope against ħ.
5. **ħ.** A dimensionless parameter of the normal form: at least three values a decade apart.
   - The translation into ℓ_k, T, b (and a mass m for Johnston's chain sum, where the phase per unit proper time is
     m) is not derived.
   - The test judges the dimensionless statement, not a physical length.

## Null model (the quantum-section rule)

The same construction with non-negative weights. Proposed:
- **N1. The classical needle (ħ = 0).** I = Cγ^{11/7}, the law that F6.8j judges.
- **N2. A classical blur of the same width.**
  - Replace [x]₊^{3/2} by its convolution with a non-negative kernel of width ħ^{4/3}·κ₀, κ₀ fixed by the zero-point
    energy at the cusp.
  - Every point is still counted, with no levels and no tunnelling.
  - N2 is also the classical blur test of H3 (Ramos et al.). It separates "any smoothing at that scale" from "the
    quantum level structure".
- A quantum effect counts only where R2 differs from N2 beyond the numerical error.

## Instruments (proposed; tolerances after D1)

- **I1, Weyl.** w_ħ with V_min as the reference tends to w as ħ → 0 at several (σ, τ, c), relative error O(ħ²).
- **I2, levels.**
  - Harmonic: E_n − E_0 = nħ√σ at large σ.
  - The pure quartic ground level at σ = τ = 0 against its known value: E_0 = e₀ħ^{4/3}, with e₀ from the literature
    value for p² + x⁴, rescaled.
  - Grid halving.
- **I3, the classical limit.** For γ ≫ γ_c, I_ħ/(Cγ^{11/7}) → 1, using the same plane quadrature as F6.8j.
- **I4, symmetry.** J_ħ(σ, τ) = J_ħ(σ, −τ).
- **I5, the σ-tail.** The tail of the quantum correction I_ħ − I_0 over |σ| converges, by a power fit as in
  f68i_d2b_nf. This is the main technical risk (below).

## Development D1 (Claude's container; decides nothing)

1. diag/q4_dev.py: levels, w_ħ, J_ħ on the f68i_d2b_nf plane; I1–I4.
2. I_ħ(γ) for ħ = 0.1, 0.03, 0.01 and γ over about three decades around γ_c. N2 at the same points.
3. **The risk.**
   - Discrete levels change the needle everywhere, not only at the cusp. A single harmonic well gives kinks in
     w_ħ(c) at c = nħω.
   - Their contribution to I over the plane must converge at large |σ|. If it does not, the cusp part has to be
     separated, for example against a one-well reference at the same ħ. That would change the construction, and
     the author would decide it.
4. From D1: draft 1 with the γ range, the ħ values, the criteria and the run time.

## Criteria (outline only; numbers after D1)

| Outcome | Condition |
|---|---|
| Survives | At the smallest γ, x within a fixed band of 11/7 and I_ħ/(Cγ^{11/7}) within a fixed band of 1, at every ħ. |
| Regulated | Below γ_c, x leaves 11/7 by more than a fixed amount, and γ_c scales with ħ with exponent 7/6 within a band. |
| Quantum | R2 differs from N2 beyond the numerical error. If it does not, the regulation is "a smoothing at that scale", not specifically quantum. |

Anything between the bands is UNDECIDED. An instrument failure is INSTRUMENT_FAILED.

## Decisions for the author

1. **Construction.** R2, the quantised soft mode (proposed); R1, not proposed; or wait for R3 after Q.2 and Q.3.
2. **Reference level.** The ground level E_0 (proposed: the quantum first arrival), or the classical V_min.
   - With V_min, every needle below the zero-point energy is empty.
   - That gives a term ∝ (E_0 − V_min)/γ at every point of the plane, which grows as γ → 0.
3. **Null.** N1 and N2 (proposed), or N1 only.
4. **ħ.** Kept dimensionless in Q.4 (proposed). The physical identification would be a later derivation.
5. **D1 now.** Run D1 now, in Claude's container, while F6.8j runs on the PC.

## Level

Mechanism: the age term of the expected BD action in the declared model, with the soft mode of the cusp quantised.
It is not yet a statement about a quantum causal set (R3).

# F8.1b development: how large is the old-field age term for the Sun? (10 Dec 2026; Claude; derivation, decides nothing)

**Status: an order-of-magnitude chain from frozen results and documented definitions, not checked by a computation.**
It is written because F8.1b (the far field of a point mass) depends on it, and because the estimate below is a red flag
that has to be resolved before F8.1b is designed.

## 1. The chain

All lengths in units of ℓ_k. Sources: paper Sec. "The static section" and "Finite amplitude" (F6.8e3, F6.8f),
f68f_dev §7 and §9, f68i_dev §7.1, F6.8j.

1. **Normalisation.** K̂ = ∂²_a E[S]/(6k²): the response relative to the Einstein–Hilbert value. The optical age term
   at second order in the amplitude b is 1 − K̂_bb ⊃ c₅ k² (kT)⁵, c₅ = 3.05e-7 (F6.8e3, measured at kℓ_k = 0.13; its
   k-dependence beyond that point is not measured; taken constant here).
2. **Finite amplitude** (f68f_dev §9). K_eff = K₂ R(ε), ε = b(kT)², R = M(ε)/((4/5)C₂ε^{5/2}),
   M(ε) = ∫₀^ε √u Φ′(u) du. If the age integral converges, M → M∞ and
   **K_eff/K_EH → c₅ k² (5M∞/(4C₂)) b^{−5/2}**: the age T drops out (a static limit), and the correction scales as
   b^{−5/2}, growing as the field weakens.
3. **The cusp part** (f68i_dev §7.1, F6.8j). Per direction the smooth part of the age integrand is 16γ³Φ(ε), the cusp
   part C Ψ(ε)(2π)⁻¹ γ^{11/7}, γ = k²/(2l₂), C = −8.83e-3. In the same units Φ → Φ + (C/(32π)) γ^{−10/7} Ψ. The cusp
   part relative to the smooth part carries γ^{−10/7} ∝ k^{−20/7}; relative to Einstein–Hilbert it carries
   k² γ^{−10/7} ∝ **k^{−6/7}**: it grows towards long wavelengths.
4. **Fixed γ** (f68i_dev §13, §17). At fixed γ the cusp law holds up to ε_max(γ) ≈ [(8/7) ln(1/γ)]². For γ ~ 1e-92
   that is ε ~ 6e4, far inside the age range of the Sun's modes (ε ~ 1e21), so the cusp part is on over its whole
   range of validity and its age integral up to ε_max is of order 0.1 … 1 (Ψ ~ 0.03 … 0.16).

## 2. Numbers for the Sun at r ~ 1 AU

b ≈ 2GM/(rc²) ≈ 2e-8; k ≈ 1/AU; age T ≈ 4.6 Gyr, kT ≈ 3e14, ε = b(kT)² ≈ 2e21. With ℓ_k at the Planck length,
kℓ_k ≈ 1e-46, γ ≈ 5e-93 (l₂ of order one); C₂ ≈ −6.4e-10 (f68f_dev §9: Φ(0.5) = −1.61e-10, N = 1.0125).

| part | relative to Newton (order of magnitude) |
|---|---|
| second order extrapolated, c₅k²(kT)⁵ | ~ 7e-27 |
| smooth part, static, c₅k²(5M∞/(4C₂))b^{−5/2} with M∞/C₂ ~ 1 | ~ 5e-80 |
| **cusp part, static, × (C/(32π)) γ^{−10/7} M_Ψ/M_Φ** | **~ 1e57** (M_Ψ ~ 0.1) |

With ℓ_k = 1 μm instead (the largest allowed by short-range gravity), kℓ_k ≈ 7e-18 and the cusp part is still ~ 1e31.

**Reading.** Taken at face value, the cusp part of the old-field age term exceeds the Newtonian stiffness of the Sun's
field by tens of orders of magnitude, for any ℓ_k allowed by experiment. Gravity in the solar system is Newtonian to
1e-5 or better. **Either the chain is wrong, or one of its assumptions does not hold for a point mass, or the theory
fails for old fields.** This is not a result: no step of the chain was computed for this purpose.

## 3. Where the chain may break (to be checked, in this order)

1. **The normalisation of the cusp part against c₅.** Step 3 puts Φ and (C/(32π))γ^{−10/7}Ψ in the same units on
   the strength of f68i_dev §7.1 (both per direction, both multiplied by the same T/(2l₂) and direction measure). The
   factor γ^{−10/7} at γ ~ 1e-92 is 1e132: any error in the γ-power of the cusp term (11/7 is confirmed by F6.8j only on
   γ = 6e-5 … 4e-3) or in what γ means for a real mode changes everything. Check: the cusp part and the smooth part at
   the same (k, T, b) from one computation, at the γ of F6.8j.
2. **The plane wave.** The whole optical sector is computed for one static plane wave of amplitude b. The field of a
   point mass is a superposition; the pendulum ψ'' = −ε sin(ps + θ + ψ) of a single wave does not describe the rays in
   a 1/r field. The b^{−5/2} of step 2 comes from the n → ∞ limit at fixed b of one mode. Whether a point mass has an
   "ε" at all, and which, is the first thing F8.1b must settle.
3. **The age T.** The paper lists the physical meaning of T as open. If the relevant age of the Sun's field is not its
   astronomical age (for example, if the age cut is set by the time since the last change of the source, or by a
   scale of the order), ε may be small, the old-field regime may not be reached, and the second-order form (~1e-27)
   applies.
4. **The sign and the convergence.** C < 0, and the static limit needs the age integral to converge at fixed γ
   (F6.8i). If it does not, there is no static field at all, which is worse.

## 4. What this means for the order of work

- F6.8i stays the next test: it fixes whether and how the cusp part integrates over the age.
- Before F8.1b is designed, items 1 and 2 of section 3 must be settled: a direct computation of the ratio of the cusp
  part to the smooth part at one (k, T, b), and an analysis of the rays in the field of a point mass (not a plane
  wave). Item 3 is a question for the author (the physical meaning of T).
- If the chain survives these checks, the theory as it stands predicts a non-Newtonian far field for every old,
  weak field, and the solar system falsifies it. That would be a result of the first importance and would have to be
  stated as such.

## 5. First checks of section 3 (10 Dec 2026)

**Item 1 (normalisation), checked on the definitions.** Per direction the smooth part is
(T/(2l₂)) 4μ₃ (k²/l₂)³ ⟨ŝ₄A₀⁻²⟩ = (T/(2l₂)) 16γ³ ⟨…⟩ (f68f_dev §7, μ₃ = ½, (k²/l₂)³ = 8γ³), and the cusp part is
(T/(2l₂)) ∫dp ∫dθ/(2π) J = (T/(2l₂)) C Ψ (2π)⁻¹ γ^{11/7} with the same J = ∫ds g₀(s²A(γs)) (F6.8j, f68i_d2d). Both
carry the same prefactor and the same direction measure, so the relative factor (C/(32π)) γ^{−10/7} stands. What is
not checked is the k-dependence of c₅ (measured at one kℓ_k); it does not touch the γ^{−10/7} ratio of the cusp part to
the smooth part, which is what makes the estimate large.

**Item 3 (the age).** The paper takes T as a cosmological age (abstract: "a cosmological age and a non-locality scale
at the level of existing bounds … tens of micrometres"). The estimate of section 2 uses the age of the Sun; a
cosmological T only increases ε.

**Item 2 (plane wave against point mass) is therefore the main open point**, with the convergence (F6.8i). The
statement that sharpens it: for any astrophysical age, a weak static field is old, ε = b(kT)² ≫ 1 (b ~ 1e-8, kT ~
1e14 at 1 AU). The linear (young-field) regime, where γ = β = 1 were derived, does not describe any real static field.
If the old-field response of one mode is E∞ ∝ k^{15/7} b^{−1/2}, it is not analytic at b = 0, and the static field of a
weak source is not linear in its mass. Whether this holds for the field of a point mass (a superposition of modes with
b(k) ~ 2GMk/c², each with its own ε(k)) is the question F8.1b has to answer first.

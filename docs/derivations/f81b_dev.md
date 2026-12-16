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

## 6. Rays in the field of a point mass: a lens, not a pendulum (10 Dec 2026; reasoning, not computed)

**The plane wave.** In the optical sector the first arrival between the ends of a long interval (length ~ T) bends in
the static plane wave f = b cos kz. A ray that stays in phase with the wave (p ≈ 2π) feels the same sign of the force
along its whole length; that resonance gives the pendulum ψ'' = −ε sin(ps + θ + ψ) with ε = b(kT)². The caustics of
F6.8j (cusps of the first arrival, π² < ε < 4π²) and the kink of f68i_dev §13 are those of this periodic lens.

**A point mass is a single lens.** A ray passes the mass once, is deflected by α = 2R_s/r_⊥ (R_s = 2GM/c²; 8.1e-3
arcsec at r_⊥ = 1 AU for the Sun) and then runs straight. The thin-lens Einstein angle is θ_E² = 2R_s D_ls/(D_l D_s);
its radius in the lens plane is R_E² = 2R_s D_eff, D_eff = D_l D_ls/D_s. **Assumption of this estimate:** the interval
of length L has its ends at distance L/2 on either side of the lens, so D_eff = L/4 and R_E = √(R_s L/2). (Corrected
10 Dec: the first version had √(2R_sL), a factor 2 too large.) The ratio (R_E/r)² is used below only as a measure of
how far inside the Einstein radius a line at distance r passes; it is not a bending angle, a magnification or a
deformation of the lens map.

| L | R_E (lens half way) | (R_E/r)² at r = 1 AU | plane-wave ε = (R_s/r)(L/r)² at 1 AU |
|---|---|---|---|
| age of the Sun, 4.35e25 m | 1 690 AU | 2.9e6 | 1.7e21 |
| cosmological, 1.31e26 m | 2 940 AU | 8.6e6 | 1.5e22 |

- **The Sun's field is also old for a point lens** (lines at 1 AU pass deep inside R_E for intervals of astronomical
  length), but the plane wave of wavenumber 1/r adds its deflections coherently over the whole length, a point mass
  deflects once: the two measures differ by ~1e15 and are not the same quantity.
- **The caustics are of another kind.** A point lens has a degenerate caustic: the whole Einstein ring maps onto the
  axis behind the lens (a point caustic of an axially symmetric lens), not the fold and cusp lines of the pendulum.
  A non-spherical source perturbs it into a small astroid with four cusps, of size set by the asphericity. The
  exponent 11/7 belongs to the cusp of the pendulum's normal form; the age term of a point mass will carry the
  exponents of its own caustics.
- **Hence the estimate of section 2 does not transfer.** It applied the plane-wave cusp term, with its γ^{−10/7} and
  b^{−5/2}, to the Sun's field mode by mode. The red flag stands for an old plane wave; for a point mass it has to be
  recomputed with the lens map of a point mass.

**Not yet the BD needle.** The lens map relates source and image positions. It says nothing by itself about the
transverse width of a causal interval, the count of its inner elements, or which BD moments survive; that is the
actual problem of F8.1b. Nor does "the ray bends once and runs straight" show that the age term stops accumulating
(the author, 10 Dec). And the caustic of a point lens has its own degeneracy: its local normal form in the geometry of
F8.1b, with the BD kernel, has to be found; neither 11/7 nor a "safer" exponent may be assumed.

## 7. The plan for F8.1b development (the author, 10 Dec 2026; decision 71)

Three development steps, each with its own checks:
- **D1, geometry of a point source.** Fixed geometry: M, the position and profile of the source (the Sun is not a
  point: for impact parameters below its radius the interior profile, or those lines are excluded explicitly); the
  ends of the interval, T, the impact parameter and the offset from exact alignment; a bundle of neighbouring null
  rays, not one central ray. Output: the ray map, its Jacobi matrix and determinant (where the bundle focuses, where
  caustics form). Exact alignment is a degenerate special case and is kept apart. The rays come from the effective
  geometry of the causal theory (the static section of the order), not from general relativity put in; the
  thin-lens equation serves only as a check of the algorithm.
- **D2, the BD interval and the survival of the moments.** For several impact parameters and offsets: the transverse
  structure of the intervals, the BD layers and their contributions, whether μ₀, μ₁, μ₂ still cancel, the first
  non-vanishing term and its exponent in the discreteness scale. No exponent is assumed.
- **D3, mass scaling and the integral.** First, at non-zero impact parameter and away from the caustic, whether
  ΔΦ(M, b) ∝ M for weak sources; then the limit towards the axis and the caustic part separately; lim_{M→0} ∫ db K
  and ∫ db lim_{M→0} K need not agree. Only then the integral over all relevant intervals and the comparison with the
  Newtonian response at 1 AU.

**Checks, frozen before the computation:**

| check | what it must show |
|---|---|
| M = 0 | the flat order and a zero contribution |
| plane wave | the known F6.8j result in the same convention |
| point lens off the axis | the right weak bending and a finite Jacobi map |
| exact alignment | the ring critical curve and the point caustic of the lensing benchmark |
| change of M | linearity in the mass away from the caustic and near it |
| change of γ | the first surviving BD term, without the exponent of the plane wave |
| larger region | convergence of the integral, not only stability of the local contribution |

**Earlier proposal (superseded by section 7).** The age term of the expected action for the field of a static point mass
directly, not by Fourier modes: the expected action of the intervals of length up to T, with the first arrivals given
by the lens map of the mass (in the weak-field optical metric), as a function of M and T. Its non-analytic part comes
from the intervals whose straight line passes within R_E. Steps:
1. the needle (the volume of nearly maximal intervals) for one interval as a function of the impact parameter, with
   the point lens (two images inside R_E, one outside; the ring on the axis);
2. the BD moments: which orders in the needle variable survive (as for the plane wave, μ₀ = μ₁ = μ₂ = 0);
3. the integral over the intervals (impact parameter, position of the lens along the interval, length up to T);
4. the dependence on M: is the age term analytic in M (a correction to the Newtonian field that is linear in M), or
   not; and its size relative to the Newtonian action at r ~ 1 AU.
Step 1 is a classical lensing problem and may have a closed form; the axial caustic gives its own power of the needle
variable.

## 8. D1: the geometry of a point source (10 Dec 2026; diag/f81b_d1.py; record diag/out/f81b_d1_20261210.txt)

**Geometry from the order.** The static section ds² = −e^{2L}dt² + e^{−2L}dx², L = −R_s/(2r) (young field, F6.8g),
has the null rays of the optical index n = e^{R_s/r}. Its excess optical length along a straight path at impact
parameter b is 2R_s ln(1/b) + const: checked by quadrature of ∫(e^{R_s/r} − 1)dz between b = 1e3 and 1e4 R_s (ends
at ±1e6 R_s): 4.60653 R_s against 2 ln 10 = 4.60517 (3e-4, the size of the O(R_s/b) and O(b²/z²) corrections).
Hence, for b ≫ R_s and an interval long against b, a path from x to y through the point X of the plane of the mass
has the excess optical length R_s F(X), with (lengths along the interval in units of L, transverse in units of
l_E = √(R_sL), the mass at s = s_l, y at transverse offset Y)

    F(X) = |X|²/(2s_l) + |Y − X|²/(2(1 − s_l)) − 2 ln|X|.

This is the thin-lens Fermat potential; here it is derived from the static section of the order (with γ = 1 of
F6.8g), not put in. Corrections O(R_s/b), O(b/L): below 1e-8 for the Sun at 1 AU.

**Checks of decision 71 (all passed):**
- M = 0: one ray X = s_l Y, det A = 1 (A = s_l(1 − s_l)H, H the Hessian of F).
- Off the axis (|Y| = 3 … 1e-4, s_l = 0.5 and 0.2): two rays, on the line of Y, at
  X = [s_l|Y| ± √(s_l²|Y|² + 4X_E²)]/2, X_E² = 2s_l(1 − s_l) (R_E = X_E l_E); |∇F| ≤ 1e-15; the magnification of the
  bundle 1/det A equals the thin-lens 1/(1 − (X_E/|X|)⁴) to 1e-11 (a check of the algebra, the same formula).
- Exact alignment (Y = 0): the ring |X| = X_E is stationary (|∇F| ≤ 1e-15), det A = 0 on it (the critical curve),
  F constant on it: a one-parameter family of rays with equal optical length, the point caustic at Y = 0.

**What D1 does not do.** It gives the rays at the plane of the mass and their bundle there. The BD needle needs the
excess optical length through any interior point z = (s, X) of the interval, not only through the plane of the mass
(D2).

**D2, the needle of a point lens: the formulation to be derived and checked.** For the plane wave (f68f_dev §6) the
nearly maximal points z of an interval are those with Φ(z) = T(x → z) + T(z → y) − T(x → y) small; one transverse
direction was flat and integrated in closed form, which gave (c − Φ)^{3/2} in A(c). For a point lens both transverse
directions carry the lens, so the generalisation is expected to be
A(c) ∝ c^{−2} ∫ds w(s) ∫d²X [c − Φ(s, X)]₊ with Φ built from two thin-lens Fermat potentials (x → z and z → y, the
mass on one of the two segments). This form is not yet derived from the BD volume; D2 starts by deriving it and by
checking it against the plane-wave case (one transverse direction flat must give back (c − Φ)^{3/2}).

## 9. D2, first part: the needle of a point lens (10 Dec 2026; derivation; the numbers are a sketch)

**The volume.** f68f_dev §6: in Brinkmann coordinates (u, v, X) around the ray from x to y, a point w is after x iff
v ≥ G₁(u, X) and before y iff v ≤ V − G₂(u, X); the volume of the interval is ∫du ∫d²X [V − Φ(u, X)]₊ with
Φ = G₁ + G₂. For the plane wave one transverse direction is flat (a quadratic a X_⊥²/2 with a = 1/s + 1/(1 − s)),
and ∫dX_⊥ [c − Φ − aX_⊥²/2]₊ = (4√2/3)(c − Φ)^{3/2}/√a gives the (c − Φ)^{3/2} and the weight √(s(1 − s)) of
f68i_d2d. For a point lens both transverse directions carry the lens, so

    A(c) = (6/π) c^{−2} ∫₀¹ ds ∫d²X [c − Φ(s, X)]₊,     flat: Φ = |X|²/(2s(1 − s)) → A = 1,

with Φ(s, X) = T(x → z) + T(z → y) − T(x → y) in units of R_s (z = (s, X); T the excess optical length; the segment
that contains the mass is lensed, its first arrival is the global minimum over the point W where it crosses the plane
of the mass; F of §8 is the case z in that plane). The check of decision 71 "plane wave": with one direction flat this
reduces to the (c − Φ)^{3/2} form.

**The point caustic gives a ring needle (sketch).** At exact alignment (Y = 0) the minimum of Φ is not a point but the
whole family of ring rays: at each s a circle of radius ρ_r(s) (ρ_r = X_E s/s_l before the mass, X_E (1 − s)/(1 − s_l)
after it), with Φ quadratic only across the circle. Then ∫d²X[c − Φ]₊ ≈ 2πρ_r (4/3)c^{3/2}/√a_ρ, and
**A(c) ∝ c^{−1/2} at exact alignment** (for the plane-wave cusp: c^{−1/4}). Off the axis (|Y| > 0) the two images
differ in Φ by about 2√2 X_E |Y| (D1: ΔF = 0.0283 at |Y| = 0.01, s_l = 0.5), so the ring needle holds for c ≫ |Y| and
two separate images for c ≪ |Y|. Integrating over the pairs (d²Y) then gives a non-analytic part of order
c^{−1/2} · c² = c^{3/2} in the pair-integrated needle.

**Why this matters (sketch, not checked).** In physical units Φ is measured in R_s and the pair offsets in
l_E² = R_s L, so a c^{3/2} term carries R_s L (c_phys/R_s)^{3/2} ∝ M^{−1/2}: not analytic in the mass, as the plane wave
gave b^{−1/2}. It holds where c_phys ≪ R_s (the needle narrower than the lens structure), which for any real mass and
ℓ_k near the Planck length is always the case. Whether the BD moments remove it is exactly the question of D2; a
half-integer power is not removed by μ₀ = μ₁ = μ₂ = 0 in general.

**Next (D2, numerical, cheap).** Φ(s, X) for the point lens has closed forms: for a segment with ends P (distance d₁
before the mass) and Q (d₂ after), the stationary crossing points lie on the line of u = P/d₁ + Q/d₂ at
|W| = (|u| ± √(|u|² + 8D))/(2D), D = 1/d₁ + 1/d₂ (both signs; the first arrival is the smaller excess). So A(c, Y)
can be computed on (s, X) grids directly: first the c^{−1/2} at Y = 0 and the crossover at c ~ |Y|, then the
pair-integrated needle and its small-c powers, before any statement about M.

## 10. D2a: the needle of a point lens, computed (10 Dec 2026; diag/f81b_d2.py; record diag/out/f81b_d2a_20261210.txt)

A(c, Y) for s_l = 0.5 (24 Gauss points in s, polar grid 3000 × 720 about the axis):

| \|Y\| | c = 0.1 | 0.03 | 0.01 | 0.003 | 0.001 | d ln A/d ln c, last three |
|---|---|---|---|---|---|---|
| M = 0 | 1.00000 | 1.00000 | 1.00000 | 1.00000 | 1.00008 | (flat check) |
| 0 (aligned) | 9.633 | 17.56 | 30.41 | 55.51 | 96.13 | −0.500, −0.500, −0.500 |
| 1e-3 | 9.430 | 16.34 | 24.32 | 24.68 | 22.16 | −0.36, −0.01, +0.10 |
| 1e-2 | 7.708 | 7.840 | 7.053 | 6.895 | 6.854 | +0.10, +0.02, +0.005 |
| 1e-1 | 2.370 | 2.326 | 2.315 | 2.311 | 2.310 | ≈ 0 |
| 1 | 1.108 | 1.107 | 1.107 | 1.107 | 1.107 | 0 |

- **At exact alignment A ∝ c^{−1/2}** (local exponent −0.500 over two decades): the ring needle of §9, confirmed. The
  plane-wave cusp has c^{−1/4}.
- **Off the axis** A tends to a finite value as c → 0, reached once c is well below |Y|: the crossover at c ~ |Y| of
  §9. The limit grows towards the axis roughly as |Y|^{−1/2} (6.85 at 1e-2, 2.31 at 1e-1: exponent −0.47).
- So A(c, Y) ≈ c^{−1/2} h(|Y|/c) with h(0) finite and h(x) ~ x^{−1/2} for large x. Integrated over the pairs (d²Y),
  the part of h beyond its large-x tail gives a term **∝ c^{3/2}**, not analytic in c (the tail itself gives terms
  analytic in c with coefficients that become non-integrable at small |Y|).
- Not yet done: other s_l; the s-structure (which slices carry the c^{−1/2}); the map from c to the BD variable and the
  survival of this c^{3/2} under the BD moments; and the units, where §9 suggests M^{−1/2}. These decide whether the
  point lens adds a non-analytic age term, and how large it is.

## 11. D2b: the BD moments acting on the point-lens needle (12 Dec 2026; diag/f81b_d2b.py; development, decides nothing)

The age term of one pair is taken in the form of the plane wave (f68i_dev §5): J = ∫₀^∞ds g₀(s² A(γs)), with the
point-lens needle A(c, Y) of §9–10 in place of the plane-wave one. The map from γ to physical units (D3) is not made
here; the question is only which powers of γ survive the moments.

**Part 1: exact alignment (computed; record diag/out/f81b_d2b_20261212.txt).** At Y = 0 the field is axisymmetric, so
A(c, 0) is computed with one azimuth and 40000 radial nodes (flat check A = 1.000000).
- A c^{1/2} = 3.04007 for 1e-7 ≤ c ≤ 1e-4 (local slope −0.5000 ± 0.0002), 3.0462 at c = 0.1.
- If A = a c^{−1/2}, J = (2/3) a^{−2/3} G(2/3) γ^{1/3}, with G(z) = ∫v^{z−1}g₀(v)dv. The moments remove G(1/2), G(1),
  G(3/2) (all 0 to 1e-15), but G(2/3) = 0.0835875.
- Computed J / prediction: 1.000016, 1.000008, 1.000004, 0.999968, 1.0005, 0.9996, 1.0020 for γ = 1e-2 … 1e-5 (the
  last three limited by the noise of the needle table at c ≤ 1e-6).
- So **on the axis the moments do not remove the ring needle: J ∝ γ^{1/3}**, far above the smooth γ³ (the plane-wave
  cusp gives γ^{11/7} only after the integral over its unfolding plane).

**Part 2: off the axis, the scaling (derivation; numerical check running).** With A(c, Y) = c^{−1/2} h(|Y|/c) for
c, |Y| ≪ 1 (§10), substituting s = γ^{1/3} t:

    J(Y, γ) = γ^{1/3} j(x),   j(x) = ∫dt g₀(t^{3/2} h(x/t)),   x = |Y| / γ^{4/3}.

The pair integral over the transverse offset then scales as ∫d²Y J = 2π γ^{1/3} γ^{8/3} ∫x dx j(x) = **2π γ³ ∫x dx
j(x)**: the near-alignment region contributes at the integer power γ³, the order of the smooth term, not at a
fractional one. For large x the two images are separate and A is analytic in c/|Y| (a line minimum with a
two-dimensional transverse section gives integer powers of c); h = b z^{−1/2}(1 + e₁/z + e₂/z² + e₃/z³ + …). The
moments remove the orders z^0 … z^{−2} (G(1/2), G(1), G(3/2)), and the first survivor, G(2) = 1, gives j ≈ K x^{−2}.
If K ≠ 0 the integral is logarithmic, and

    ∫d²Y J ≈ 2π γ³ [ (4/3) K ln(1/γ) + finite ],

with the finite part from |Y| ~ γ^{4/3} up to the edge of the strong-lens region. So the point lens would add
**γ³ ln(1/γ)**, enhanced over the smooth γ³ by a logarithm only.

**Part 2, the collapse (computed; record diag/out/f81b_d2b_part2c_20261212.txt).** A(c, Y) off the axis on a polar
annulus that holds both image rays (600 × 16000 nodes per slice, one annulus per decade of c, 25 values per decade;
against the axis grid at Y = 0: 2.5e-4 at c = 1e-5, 1e-5 at 1e-3; doubling both node counts at Y = 1e-4 changes A by
2e-4 at c = 1e-5).

| x = \|Y\|/γ^{4/3} | j at γ = 1e-3 | 1e-4 | 1e-5 |
|---|---|---|---|
| 0 (part 1) | 2.6554e-2 | 2.6554e-2 | 2.6554e-2 |
| 0.3 | 8.286e-3 | 8.336e-3 | 8.301e-3 |
| 1 | −2.757e-3 | −2.785e-3 | −2.796e-3 |
| 3 | −1.31e-4 | −1.19e-4 | −0.90e-4 |
| 10 | 1e-6 | 1.7e-5 | −3.4e-5 |

- The scaling J = γ^{1/3} j(|Y|/γ^{4/3}) holds over two decades of γ to 0.6 % at x = 0.3 and 1.5 % at x = 1: the
  near-alignment region is confirmed, and with it the γ³ of its pair integral.
- j falls fast and changes sign near x ≈ 0.6. The noise floor of j is about 3e-5 (x = 10 scatters around zero), so
  the tail K x^{−2}, and K itself, are below what this grid resolves; j(3) ≈ −1e-4 is compatible with |K| of order
  1e-3. K is not determined.
- Instrument history (kept): the first part-2 run cut the s-integral where the on-axis power law put it (a bug of
  J_of, record f81b_d2b_part2_20261212.txt, superseded); the second used 5 needle values per decade, too few at the
  threshold where the second image enters (kink of A at c ≈ ΔΦ), and scattered by 1e-3 (part2b, superseded).

Not yet checked:
- K: it needs the off-axis needle to relative order (c/|Y|)³, beyond what a grid gives; a semi-analytic expansion of
  ∫d²X[c − Φ]₊ about the two image rays is needed, including the end layers s ≲ c where the expansion is not uniform;
- other s_l; the map γ ↔ (ℓ_k, L, R_s) and with it the M-dependence (D3).

Reading (not a verdict): the red-flag chain of §1–4 transferred the plane-wave cusp exponent 11/7 to the Sun; decision
71 forbade that, and the sketch here gives the point lens a different and much weaker non-analytic term after the
pair integral. Whether K ≠ 0, and its size, decide whether anything beyond the smooth γ³ remains.

## 12. D3 groundwork: γ in physical units, the Sun's radius, and what the γ³ ln(1/γ) means (12 Dec 2026; derivation and arithmetic, nothing new computed)

**The map.** The BD variable is s = l₂σ², l₂ = √(π/24) (so s² = ρV of the flat interval), σ the Lorentzian distance of the
pair (f68f_dev §3). For a long pair σ² ≈ 2L·(lag), and the lag is c R_s (Φ in units of R_s, §9). Hence c = s/(2l₂LR_s)
and, lengths in units of ℓ_k,

    γ = ℓ_k² / (2 l₂ L R_s)   (point lens; the plane wave has γ = k²/(2l₂)).

The dimensionless point-lens problem depends on M only through γ ∝ 1/M (and on geometry: s_l, Y in units l_E).

| L | ℓ_k | γ | ln(1/γ) |
|---|---|---|---|
| Sun's age (4.6 Gyr) | Planck | 2.8e-99 | 227 |
| Sun's age | 1e-19 m | 1.1e-67 | 154 |
| Sun's age | 1 μm | 1.1e-41 | 94 |
| 13.8 Gyr | Planck | 9.4e-100 | 228 |

**The Sun's radius hides the ring from the solar system.** For a point lens the two images satisfy b₊b₋ = R_E²,
R_E² = 2R_s L s_l(1 − s_l) = 2R_s r_x r_y/L (from w₊w₋ = −2/D in the closed form of §9). Two images outside the Sun
need R_E > R_☉, i.e. 2R_s r_x r_y/L > R_☉²; with one end far away (r_y ≈ L) this is r_x > R_☉²/(2R_s) = **548 AU**
(the known start of the solar gravitational focal line). So:
- no pair with an end inside 548 AU of the Sun has two exterior rays; its needle near the Sun is the one-ray, analytic
  needle (plus rays through the interior, which decision 71 says to exclude or model; their focal distance needs a
  solar model, not done);
- ring needles belong to pairs with both ends beyond 548 AU. They pass the Sun at impact ~R_E: at 1 AU for
  r_x ≈ AU²/(2R_s) ≈ 400 ly. Because the expected action sums over all pairs, these pairs do act on the field at 1 AU;
  the statement above is about pairs ending at the observer, not about the action.

**What γ³ ln(1/γ) means for the red-flag chain of §1–2 (power counting, conditional).** The chain's 1e57 came from the
plane-wave cusp: cusp/smooth ∝ γ^{−10/7} ≈ 1e132 at γ ~ 1e-92. For a point lens §11 gives the near-alignment region at
the integer order γ³, the order of the smooth term, enhanced by (4/3)K ln(1/γ) with (4/3)ln(1/γ) ≈ 300 at most. If that
holds, the point mass has no analogue of the γ^{−10/7} enhancement, and its non-analytic part is at most a few hundred
times its smooth age part, not 1e132 times. The 1e57 is then not a property of a point mass but of transferring the
plane-wave exponent, which decision 71 forbade. Conditions, none yet checked:
1. K is finite (§11: not resolved; |K| ≲ 1e-3 from j(3));
2. the large-|Y| end of the pair integral (weak lensing, |Y| up to √(L/R_s) in units l_E) and the end layers s ≲ c add
   no fractional power of γ;
3. the smooth age part of a point mass is itself small: the plane-wave value (~5e-80 of Newton for the Sun, §2) uses
   the b^{−5/2} of one old plane-wave mode and does not transfer; for the point lens it is the γ³ coefficient of the
   analytic needle, integrated over pairs, normalised against the local Einstein–Hilbert term (D3 proper);
4. the age T: the paper's cosmological T (§5, item 3) is used here.

**D3 next (per decision 71).** (a) The analytic needle of one exterior ray: A = 1 + a₁c + a₂c² + a₃c³ + … at large |Y|,
and with it ΔΦ ∝ M off the caustic (the first frozen D3 check); (b) the pair measure in physical units and the order of
limits lim_{M→0}∫ against ∫lim_{M→0} (γ → ∞ as M → 0 leaves the regime γ ≪ 1); (c) only then the integral and the
1 AU comparison.

## 13. D3(a), first attempt: the one-ray needle without a grid (12 Dec 2026; diag/f81b_d3a.py; development, decides nothing)

Method: for |Y| outside the core only the outer image ray is within reach of small c; V_s(c) = ∫d²X[c − Φ]₊ in polar
coordinates about the ray point (edge by bisection, Gauss radially, trapezoid in angle), s by Gauss on [0, s_l] and
[s_l, 1]. Record diag/out/f81b_d3a_20261212.txt.

Checks: M = 0 gives A − 1 = 3e-15; doubling the nodes at Y 1, c 1e-3 changes A by 8e-15; against the D2 grid (both
images) 1.107188 vs 1.106657 (the grid's own error, §10, is of that order).

| Y | A₀ − 1 | J/γ³ at γ 3e-3 | 1e-3 | 3e-4 |
|---|---|---|---|---|
| 1 | 1.07e-1 | −6.1e-5 | −5.5e-5 | −2.0e-5 |
| 2 | 2.60e-2 | −1.0e-6 | 1.2e-4 | 3.0e-4 |
| 4 | 3.51e-3 | 1.8e-5 | 7.5e-5 | 1.2e-4 |
| 8 | 2.96e-4 | −1.0e-5 | −2.5e-5 | −4.3e-5 |
| 16 | 2.02e-5 | −1.6e-4 | −4.0e-4 | −5.5e-4 |

**Instrument failure, not a result.** J/γ³ does not converge as γ falls, and grows with Y where the lens weakens. The
cause is the precision of Φ: it is a difference of first-arrival times of size ~Y²/2, so its absolute error is
~1e-16·Y², and A carries a relative error ~1e-16 Y²/c (seen directly: A(c) at Y 16 drifts by 5e-12 between c 1e-3 and
1.5e-4, where its true change is ~1e-11·c). The γ³ coefficient is a cancellation of the O(1) needle to relative
order γ³; at Y 16 the weak-field value is expected to be far below 1e-10. No floating-point quadrature of Φ reaches
it. The Taylor coefficients a₃ of the table are also noise (a₃ grows with Y).

**Consequence for D3(a).** The off-caustic needle must be expanded analytically in M (weak field, Born order by
order): Φ = M Φ₁ + M² Φ₂ + … about the straight line, A = 1 + M A₁(c) + M² A₂(c) + …, each A_n a closed integral of the
Shapiro-type delay along the unperturbed needle. That answers the first frozen D3 check directly (the term linear in M,
and whether it survives the moments at γ³), and it gives the large-|Y| end of the pair integral that §12 (condition 2)
needs. The numerical needle remains usable near the core, where A − 1 is of order one.

## 14. D3(a): the term linear in M vanishes off the caustic (12 Dec 2026; derivation, checked numerically; development, decides nothing)

**Derivation.** To first order in M about the straight pair, Φ = Φ₀ + MΦ₁ with Φ₀ = |X − X̄(s)|²/(2s(1 − s)) and,
from the closed form of §9 (Fermat stationarity: the path change is second order),

    Φ₁(s, X) = −ln|W(s, X)|² + ln|W₀|²,   W = W₀ + α(s)(X − X̄(s)),   W₀ = s_l Y,

W the crossing of the lens plane by the segment of x → z → y that crosses it, α = (1 − s_l)/(1 − s) for s < s_l and
s_l/s for s > s_l. The needle changes by A₁(c) = −(6/π)c⁻² ∫ds ∫_{Φ₀<c} Φ₁ d²X. The region Φ₀ < c of a slice is a disc
about X̄(s); its image in W is a disc about W₀ of radius α√(2cs(1 − s)). **ln|W|² is harmonic in two dimensions**, so
its mean over a disc that does not contain W = 0 is its value at the centre, and the slice integral of Φ₁ vanishes.
The largest image disc (s → s_l) reaches the mass when c > s_l|Y|²/(2(1 − s_l)), i.e. when the needle encloses the
mass. Hence

    A₁(c) = 0  exactly for c < c₁(Y) = s_l|Y|²/(2(1 − s_l))  (|Y|²/2 at s_l = 1/2).

In the BD integral c = γs, so the term linear in M needs s > c₁/γ, where g₀(s²) is exponentially small (g₀ = 2.8e-2,
1.6e-5, 3.1e-13, 1.1e-29 at w = 10, 20, 40, 80). It survives only for |Y| ≲ √γ, i.e. for pairs whose needle passes within
b ~ √γ l_E = ℓ_k/√(2l₂) of the mass: in physical terms, within about one non-locality length of the source.

**Check** (diag/f81b_d3a.py --born, record diag/out/f81b_d3a_born_20261212.txt; gridless needle at Y 4, s_l 1/2,
c₁ = 8): A − 1 at M = 1e-2, 2e-2, 4e-2 grows by factors 3.980, 3.961 at c = 0.01, and 3.975, 3.950 at c = 4: quadratic,
with the O(M) correction of the next order; no linear part at any c < c₁.

**Reading (not a verdict).**
- The first frozen D3 check, "ΔΦ ∝ M off the caustic", comes out as: the age term has **no part linear in M** off the
  caustic; the needle of a weak point lens changes first at order M², as the plane wave does at order b². The
  Newtonian (linear) response is the local Einstein–Hilbert term (Part II); the age term does not modify it at first
  order in the far field.
- The linear age term is confined to intervals whose needle encloses the mass. For an extended source the same
  argument holds wherever the projected potential is harmonic, i.e. outside the projected matter: a first-order age
  term can come only from needles that cross the source's matter. Paraxial (thin-needle) limit; corrections in the
  transverse size over L are not estimated here.
- Next: the M² term (path bending and the non-harmonic Φ₂), its γ³ coefficient analytically, and with it the
  weak-field end of the pair integral (§12, condition 2).

## 15. D3(b): the weak point lens at order M² in closed form (12 Dec 2026; diag/f81b_d3b.py; development, decides nothing)

**Derivation.** One crossing of the lens plane, D = 1/d₁ + 1/d₂ of the segment that crosses it:
T = T_free − M ln|W_f|² − 2M²/(D|W_f|²) + O(M³) (the path shift is (2M/D)W_f/|W_f|²). Hence
Φ₂ = −2/(D_seg|W|²) + 2/(D_xy w₀²). To second order the slice volume is V₀ − M²∫_disc Φ₂ + (M²/2)∮δ(c − Φ₀)Φ₁²,
with two closed forms for a disc of radius ρ about W₀, q = ρ/w₀ < 1:
- mean of 1/|W|² over the disc: −ln(1 − q²)/ρ²;
- circle mean of ln²(|W|²/w₀²): 2 Li₂(q²).

The order-c⁻¹ part cancels slice by slice: 2(D_xy⁻¹ − D_seg⁻¹)/w₀² = κ(s) is the statement that Φ = 0 on the
displaced ray. With κ(s) = 2α²s(1 − s)/w₀² and λ = 2s_l(1 − s_l)/w₀²,

    A = 1 + M² Σ_k a_k c^k,   a_k = 12 ∫ds s(1 − s) [ λκ^{k+1}/(k + 2) − (k + 1)κ^{k+2}/(k + 2)² ],

for c < c₁ (§14). The moments G(1/2) = G(1) = G(3/2) = 0 remove k = 0, 1, 2, and G(2) = 1 leaves

    J = −M² a₃ γ³ + O(M³).

κ and λ scale as w₀⁻², so a₃ = F(s_l) w₀⁻¹⁰ exactly, with w₀ the impact parameter in units of l_E. At s_l = 1/2:
a₃|Y|¹⁰ = 24∫₀^{1/2}[(32/5)s⁵/(1 − s)³ − (128/25)s⁶/(1 − s)⁴]ds = 0.792580284198, i.e. F(1/2) = 7.740e-4.

**Checks** (record diag/out/f81b_d3b_20261212.txt):
- The closed-form O(M²) coefficient of A against the gridless needle of §13 (Richardson in M from 1e-2 and 2e-2) at
  Y 4: 5.3321033e-3 vs 5.3318608e-3 (c 0.01), 5.5574775e-3 vs 5.5571949e-3 (c 1), 6.4461227e-3 vs 6.4456020e-3
  (c 4): agreement to 5e-5, the size of the M⁴ remainder.
- The series a₀ … a₅ reproduces the closed form to 7e-8 at c = 1 and 4e-4 at c = 4 (truncation).
- The BD integral of the series against −a₃γ³: 1.0048, 1.0013, 0.9965 at γ 1e-2, 3e-3, 1e-3 (the γ⁴ term at large γ,
  the quadrature floor at 1e-16 at small γ).
- a₃|Y|¹⁰ is the same to 12 digits at Y 2, 4, 8; in terms of the impact parameter, F(s_l) = a₃|Y|¹⁰ s_l¹⁰ is symmetric
  under s_l ↔ 1 − s_l (8.0e-7, 1.1e-4, 7.7e-4, 1.1e-4, 8.0e-7 at s_l 0.1, 0.25, 0.5, 0.75, 0.9), as exchanging the ends
  requires.

**In physical units** (γ = ℓ_k²/(2l₂LR_s), w₀ = b/√(R_sL), b the impact parameter of the pair):

    J = −F(s_l) ℓ_k⁶ R_s² L² / (8 l₂³ b¹⁰).

**Reading (not a verdict).**
- Off the caustic the age term of a point mass starts at **order M²** and is analytic in M there; its γ³ coefficient
  is negative and falls as **b⁻¹⁰**.
- The pair integral over the impact parameter converges at large b and is dominated by b ~ R_E, the strong-lens
  region of §11–12. The weak-field end adds no fractional power of γ and no logarithm at this order (§12,
  condition 2, holds at O(M²)).
- What remains for the far field: (i) K (the strong-region logarithm); (ii) the normalisation of the age term against
  the local Einstein–Hilbert term in the pair language, so that the size relative to Newton at a given r can be stated;
  (iii) the order of limits (decision 71, D3).

## 16. Order of magnitude for the far field of a point mass, replacing the chain of §2 (12 Dec 2026; estimate, nothing computed; development, decides nothing)

The chain of §2 used the plane-wave cusp. With §11–15 the point mass has three regions of the pair integral, by the
impact parameter b of a pair whose ends are both far (L ≈ T, s_l ~ 1/2; R_E = √(R_sL/2) ≈ 2900 AU for the Sun at
T = 13.8 Gyr):
1. b ≳ R_E (weak lens): the age term starts at M² and is analytic there (§14–15). At order M² the expected action is
   a quadratic form in the field, so it is the plane-wave second-order kernel applied to the point mass: per mode
   k ~ 1/b, 1 − K̂ ⊃ c₅(kℓ_k)²(kT)⁵ (optical; c₅ = 3.05e-7 measured at kℓ_k = 0.13 and taken constant, as in §2).
2. γ^{4/3} ≪ b/l_E ≪ 1 (strong lens, two separate images): J ≈ γ³K(l_E/b)², the tail of j (§11); K unknown.
3. b/l_E ≲ γ^{4/3} (the ring): contributes the (4/3)K ln(1/γ) ≲ 300 K enhancement of the pair integral (§11–12).

Estimate (assumptions in the list above; K of order one or less):

| ℓ_k | relative correction at b ~ R_E (region 1/2 boundary) | at 1 AU, × (1 AU/R_E)² × 300 K |
|---|---|---|
| Planck | 1e-48 | 3e-53 K |
| 1e-19 m | 4e-17 | 1e-21 K |
| 1e-12 m | 4e-3 | 1e-7 K |
| 1 μm | 4e9 (perturbation theory fails) | — |

The factor (1 AU/R_E)² comes from region 2: J grows as b⁻² inward while the Newtonian action density grows as b⁻⁴,
so the relative correction falls inward as (b/R_E)².

**Reading (not a verdict).**
- For any ℓ_k up to ~1e-12 m, and K not large, the age term of a point mass is far below the 1e-5 to which the solar
  system is Newtonian. The 1e57 of §2 does not survive for a point mass: it came from transferring the plane-wave cusp
  exponent and its γ^{−10/7} enhancement, which a point lens does not have.
- The paper's existing bound is unaffected: the conformal age term already requires ℓ_k ≲ 1e-19 m for a cosmological
  T (abstract: breakdown at tens of micrometres), and at ℓ_k = 1e-19 m the optical estimate here is ~1e-21 K at 1 AU.
- This is an order-of-magnitude chain, not a computation. What would make it one: K (region 2/3); the calibration of
  the pair-language J against K̂ (so that region 1 is computed with the point-mass J of §15 instead of the plane-wave
  c₅); the k-dependence of c₅ beyond kℓ_k = 0.13; the order of limits (decision 71). These are the remaining D3 items.

## 17. Calibration, first part: the weak region is the plane-wave kernel, and the powers agree (12 Dec 2026; derivation; development, decides nothing)

**Exactness of region 1 at order M².** The expected action of a static field, expanded to second order in the field,
is a translation-invariant quadratic form: E₂[U] = ∫d³k Π(k, T)|Ũ(k)|². A plane wave measures Π(k, T) mode by mode;
F6.8e3 and the q² series of f68f_dev §7 give its optical age part, 1 − K̂ ⊃ c₅k²(kT)⁵, i.e. Π_age ∝ |k|⁷T⁵ (in units
of the Einstein–Hilbert Π_EH ∝ k², times k² × k⁵), the series and the brute force agreeing to 1e-3 with no free
constant. For a point mass the same Π applies at order M² without further assumption. So region 1 of §16 is not a
heuristic transfer: at order M² it is the plane-wave kernel, valid where the order-M² truncation holds (pairs off the
caustic, b ≳ R_E, §14–15).

**Cross-check of powers (passes).** |k|⁷ is odd in |k|, hence non-analytic in k², and its Fourier transform in three
dimensions falls as r^{−3−7} = r^{−10}. The point-lens needle of §15, derived independently in position space, gives
J ∝ b^{−10}. The two calculations agree on the power. This also supports taking c₅ independent of k in the scaling
limit: a k-dependent c₅ would change the tail exponent.

**What the quantitative calibration still needs** (not done):
1. The coefficient: Fourier transform of c₅k²(kT)⁵ Π_EH applied to Ũ = −4πGM/k², against the pair sum of
   J = −F(s_l)ℓ_k⁶R_s²L²/(8l₂³b¹⁰) over the pairs of the age layer. This needs Π_EH in the normalisation of E[S]
   (K̂ = ∂²E/(6k²) of Part II) written in the pair language.
2. The age power: the pair sum must reproduce T⁵. Per pair J ∝ L² (L ≈ T); the remaining T³ must come from the
   measure of the age layer (T/(2l₂) per direction) and from the dependence of F on s_l (F ∝ s_l⁷ for s_l → 0, from the
   integrals of §15). Not yet assembled.
3. The k-dependence of c₅ at kℓ_k ≪ 0.13 beyond the argument above (the series is the scaling limit; its O(k²)
   corrections were seen at the 1e-3 level in f68f_dev §7).

Reading (not a verdict): the estimate of §16 for region 1 stands on a computed kernel, not on an analogy; its
remaining uncertainty is the coefficient check (1–2) and K for the regions inside R_E.

## 18. Calibration, second part: the far field outside R_E as a linear response (12 Dec 2026; derivation and arithmetic; development, decides nothing)

The static field equation with the age term is, mode by mode, K̂(k) k² Ũ = −4πGρ̃, with 1 − K̂ ⊃ c₅(kℓ_k)²(kT)⁵ in the
optical sector (F6.8e3; §17). This is the action at order U², hence the field equation at order U: the response to a
point mass is linear in M, as it must be, and the absence of an O(M) needle change (§14) is the absence of a tadpole,
not of a linear response. To first order in 1 − K̂:

    Ũ = −(4πGM/k²)[1 + c₅ℓ_k²T⁵k⁷],   δU(r) = −4πGM c₅ℓ_k²T⁵ ∫d³k/(2π)³ e^{ik·r} k⁵ .

With ∫d³k/(2π)³ e^{ik·r}k^ν = 2^ν Γ((3 + ν)/2)/(π^{3/2}Γ(−ν/2)) r^{−3−ν} (check: ν = −2 gives 1/(4πr)), ν = 5 gives
−36.476 r⁻⁸, so, against U = −GM/r,

    δU/U = −458.4 c₅ (ℓ_k/r)² (T/r)⁵   (optical age term, r ≳ R_E).

The r⁻⁸ of δU is the field-equation side of the b⁻¹⁰ needle of §15 (one inverse Laplacian, r² apart).

| ℓ_k | r = R_E ≈ 2900 AU | 1e4 AU | 1e5 AU |
|---|---|---|---|
| Planck | −4.4e-46 | −8.3e-50 | −8.3e-57 |
| 1e-19 m | −1.7e-14 | −3.2e-18 | −3.2e-25 |

Validity: the order-U kernel holds where the pairs that carry the field at r are off the caustic, i.e. r ≳ R_E
(§14–15). Inside R_E, including the planetary system, region 2 of §16 applies (J ∝ b⁻², coefficient K) and the
relative correction falls further inward (§16). The global pair sum of the order-M² action is dominated by its inner
boundary b ~ R_E (∫b⁻⁹db), so its T-dependence is not a test of the kernel; the local check is the pair of powers
r⁻⁸ ↔ b⁻¹⁰ (item 2 of §17 is withdrawn in this form).

Reading (not a verdict): outside the Einstein radius the age term of a point mass is a linear-response correction of
relative size 458 c₅(ℓ_k/r)²(T/r)⁵, negative (it weakens the field), and for ℓ_k ≤ 1e-19 m at most ~1e-14 at
r ≈ R_E, falling as r⁻⁷. The coefficient rests on c₅ (one measured constant, scaling-limit series confirmed to
1e-3) and on the age T = 13.8 Gyr; the conformal and mixed age terms (linear in T, Part II) are not included here.
Open: K (inside R_E) and the order of limits (decision 71).

## 19. K from the ring model (12 Dec 2026; diag/f81b_d2c.py; development, decides nothing)

**Model.** For c, |Y| ≪ 1 the set {Φ < c} hugs the Einstein ring. Radially Φ is harmonic about the ring with curvature
H_r(s) (closed form from the min over W; e.g. H_r = 1/s + G″/(1 + (s_l − s)G″), G″ = 1/(1 − s_l) + 2/X_E² for s < s_l).
Along the ring the source offset adds, to first order in Y, **Y g(1 − cos φ) with g = X_E/(1 − s_l) at every slice**
(φ = 0 at the outer image; φ = π is the inner image, where the set closes around the ring at c = 2Yg). Radial
couplings and the shift of the ring are O(Y²), subleading. The radial integral gives (4√2/3)(c − u)^{3/2}H_r^{−1/2},
and the s- and φ-integrals separate:

    A(c, Y) = c^{−1/2} h(Y/c),  h(z) = (8√2/π) I_s ψ(gz),  I_s = ∫ds ρ_r(s)/√H_r(s),
    ψ(r) = ∫dφ (1 − r(1 − cos φ))₊^{3/2} = √(2/r) Σ_n C_n (2r)^{−n}  (r > 1/2),  C_n = binom(2n, n) 4^{−n} B(n + ½, 5/2).

**Checks** (record diag/out/f81b_d2c_20261212.txt):
- H_r closed form against finite differences of the exact Φ of D2: agreement to ≤ 5e-8 at five slices.
- Axis amplitude a = 16√2 I_s = 3.040118 against the computed 3.04007 (D2b part 1): 1.6e-5.
- j(x) of the model against the collapse of D2b (γ 1e-3 / 1e-4 / 1e-5):

| x | ring model | computed |
|---|---|---|
| 0 | 2.65536e-2 | 2.6554e-2 |
| 0.3 | 8.3119e-3 | 8.286e-3 / 8.336e-3 / 8.301e-3 |
| 1 | −2.7770e-3 | −2.757e-3 / −2.785e-3 / −2.796e-3 |
| 3 | −1.085e-4 | −1.31e-4 / −1.19e-4 / −0.90e-4 |

**K.** From the large-z series and the moment formula (only the c³ order survives):
**K = −4.870e-4 at s_l = 1/2.** The direct x²j(x) of the model runs −6.23e-4, −5.40e-4, −5.07e-4, −4.96e-4 at
x = 10, 30, 100, 300, approaching it as 1/x. In the impact variable w₀ = s_lY the coefficient K s_l² is symmetric under
s_l ↔ 1 − s_l, as it must be: −1.174e-4, −1.202e-4, −1.218e-4, −1.202e-4, −1.174e-4 at s_l 0.1, 0.25, 0.5, 0.75, 0.9.

**Consequences.**
- K ≠ 0: the pair integral of the near-alignment region is 2πγ³[(4/3)K ln(1/γ) + finite], a genuine γ³ ln(1/γ)
  term, **negative**, with (4/3)|K| ln(1/γ) ≈ 0.15 at γ ~ 1e-99 (Planck ℓ_k, cosmological T).
- The sign agrees with the weak region (J = −a₃γ³ < 0, §15): the age term of a point mass has one sign over all
  impact parameters.
- §16, region 2/3, with K now computed: the enhancement factor "≲ 300 K" is 0.15; at 1 AU the estimate of §16 becomes
  ~2e-56 (Planck ℓ_k) and ~6e-25 (1e-19 m) (§16 table × 0.15/(300 K) with K = −4.9e-4). Still an order-of-magnitude chain inside R_E (the local conversion of J
  to a field correction inside R_E is not done), but no unknown constant is left in it.

## 20. The order of limits (decision 71, D3) (12 Dec 2026; derivation, with the strong part computed; development, decides nothing)

At fixed ℓ_k and T the point-lens problem depends on M through γ = ℓ_k²/(2l₂LR_s) ∝ 1/M and through the lens units
(l_E = √(R_sL), R_E ∝ √M). Two orders:

**∫ lim_{M→0} (expand each pair first, then integrate).** At fixed physical impact b every pair becomes weak as
M → 0 (R_E → 0), so its age term tends to the order-M² term of §15, J₂ = −F(s_l)ℓ_k⁶R_s²L²/(8l₂³b¹⁰). Its pair
integral ∫2πb db J₂ diverges at small b as b⁻⁸. **The M² coefficient of the integrated age action does not exist.**
(In k-space: Π_age ∝ |k|⁷ against |Ũ|² ∝ k⁻⁴ gives ∫k⁵dk, divergent at large k; §17.)

**lim_{M→0} ∫ (integrate at finite M, then look at small M).** At finite M the integral is cut off where the weak
expansion fails, at b ~ R_E (§14–15), and the region inside is the strong one of §11 and §19. In lens units
(Y = b/l_E at s_l = 1/2) the strong part up to Y₁ ≪ 1 is computed (diag/f81b_d2c.py --strong, record
diag/out/f81b_d2c_strong_20261212.txt):

    ∫_{|Y|<Y₁} d²Y J = 2πγ³ [ (4/3) K ln(1/γ) + K ln Y₁ + C_r ],  K = −4.870e-4,  C_r = +1.0668e-3,

with C_r = lim_X [∫₀^X x j(x)dx − K ln X] of the ring model (x²j reaches K to 1.6e-6 at x = 3000; the remaining tail
changes C_r by < 1e-6). The weak part Y > Y₁ is ∫ of −a₃γ³ for Y ≫ 1 plus a crossover near Y ~ 1 that neither
expansion covers (its value needs the full needle to relative order γ³, out of reach of floating point, §13). In
physical units the whole is l_E²γ³ × [(4/3)K ln(1/γ) + O(1)] ∝ M⁻² [c₁ ln(1/γ) + c₀]: **finite at every M, and
non-analytic in M** for γ ≪ 1, i.e. for every mass with R_s ≫ ℓ_k²/L (all but ~1e-69 kg and below for Planck ℓ_k);
for γ ≫ 1 the needle is thicker than the lens and the integral becomes analytic, ∝ M².

**So the two orders do not commute**, as decision 71 anticipated. The physical one is lim ∫ (the expected action of a
given mass), and it is finite. What this means for the observable:
- The far field at r ≳ R_E is a local linear response (§18), δU/U = −458 c₅(ℓ_k/r)²(T/r)⁵: it is linear in M and does
  not see the non-commutation, because the pairs that carry the field at r have b ~ r ≫ R_E.
- The non-analytic M⁻² ln(1/γ) belongs to the global action and is dominated by b ~ R_E; it is not a far-field
  correction at 1 AU. Inside R_E (planetary system) the field correction is the order-of-magnitude chain of §16/§19
  (~2e-56 at 1 AU for Planck ℓ_k, ~6e-25 for 1e-19 m), with no unknown constant left.

Open (for the card, not for development): the local conversion of the strong-region J into a field correction inside
R_E (a functional derivative of the pair sum), and the conformal and mixed age terms (linear in T) for a point mass.

## 21. Red flag moved, not removed: point masses are young outside R_E, and laboratory masses are small (12 Dec 2026; estimate from §14–18; development, decides nothing)

**The old-field parameter of a point mass.** The paper escapes the (kT)⁵ growth of the optical age term by the
statement that every long-lived field is old, ε = b(kT)² ≫ 1, with b the amplitude of one plane-wave mode. For a
point mass the modes are not independent: a pair at impact b is bent once, by ~R_s/b, and its rays refocus after
~b²/R_s. The pair is old (caustic within its length L ≈ T) only if L > b²/R_s, i.e. b < R_E (§12, §14). The
point-mass analogue of ε is

    ε_pm = R_sT/b² = 2(R_E/b)²,   not b_k(kT)² = (R_sT/b²)(T/b).

Outside R_E the pairs are young, the order-M² truncation holds (§14–15), and the field correction is the young-field
linear response of §18, δU/U = −458 c₅(ℓ_k/r)²(T/r)⁵, with no static cut-off from the old-field mechanism.

**Where that is large.** δU/U is independent of M and reaches one at r_crit = (458c₅ℓ_k²T⁵)^{1/7}: 1.5e8 m for Planck
ℓ_k, 4.7e12 m for 1e-19 m (T = 13.8 Gyr). For astrophysical bodies R_E ≫ r_crit (Sun 2900 AU, Earth ~5 AU) and the
region r ≳ R_E is safe (§18). For laboratory masses R_E = √(R_sT/2) is small (0.31 m for 1 kg, 3.1 m for 100 kg), so
gravity at r ≳ R_E is in the young region:

| mass, r | R_E | ε_pm | δU/U, Planck ℓ_k | δU/U, ℓ_k = 1e-19 m |
|---|---|---|---|---|
| 1 kg, 1 m | 0.31 m | 0.19 | 1e57 | 5e88 |

Inside R_E the order-of-magnitude chain of §16/§19 starts from the value at R_E, which for a laboratory mass is of the
same enormous size. Taken at face value, **the optical age term with a cosmological T contradicts laboratory gravity
by ~57 orders of magnitude for any ℓ_k ≥ ℓ_Planck.** For δU/U < 1e-5 at r = 1 m one needs T ≲ 5e13 m (about two
light-days) for Planck ℓ_k, T ≲ 2e7 m (0.08 light-seconds) for 1e-19 m.

**What this rests on, and what could change it** (none checked):
1. The kernel c₅k²(kT)⁵ (F6.8e3, series confirmed to 1e-3, scaling limit) and its use at order M² (exact as a
   quadratic form, §17). Solid within the theory as computed.
2. **The isolated point mass.** A laboratory mass sits in the fields of the Earth, the Sun and the Galaxy. Long pairs
   through the laboratory are inside the Einstein radii of the Earth (~5 AU) and the Sun (2900 AU): with respect to the
   background they are old, with caustics. The age term of the laboratory mass is then a perturbation of strongly
   lensed needles, and the moments act on a needle that is not the flat one. Whether the background makes the
   laboratory mass old (as the plane-wave ε suggests) or leaves the young kernel in place is not computed. This is the
   first thing to settle.
3. **The meaning of T** (open in the paper, §3 item 3): if the age of a static field is the time since its source last
   changed, laboratory fields are young in T as well, and the bound on T above is a statement about that meaning.
4. **The sign and the normalisation of c₅ relative to the conformal and mixed terms**; the conformal term alone gives
   the paper's "tens of micrometres" for 1e-19 m.

Reading (not a verdict): F8.1b removes the 1e57 for the Sun's far field (§16–20) but moves the problem to laboratory
masses, whose Einstein radius is below a metre and whose pairs outside it are young. The old-field escape that the
paper invokes ("every long-lived field is old") does not hold for an isolated point mass outside its Einstein radius.
Item 2 decides whether it holds for a laboratory mass in the real background. This is a question for the author before
any card on the laboratory or the solar system is frozen.

## 22. The background, first estimate: the Earth caps the effective age of laboratory needles at about one light-year (12 Dec 2026; estimate; development, decides nothing)

**A geometric fact.** For a point lens the first-arrival (outer) image of every pair passes at b₊ ≥ R_E(pair)
(b₊b₋ = R_E², b₊ ≥ b₋). The needle at small c follows the first-arrival ray (the inner image enters only at c above
its delay). So **no needle of a pair with R_E(pair) > d passes within d of the lens.**

**Applied to a laboratory on the Earth.** The young-kernel growth ∝ T⁵ comes from long pairs with the laboratory mass
near their middle (s_l ~ 1/2; for s_l → 0 the needle carries F ∝ s_l⁷, §15). Such a pair of length D passes the Earth
at about the same s_l, with R_E(Earth, pair) = √(R_{s,⊕}D/2). Its needle can pass through a laboratory at the Earth's
surface only if R_E < R_⊕, i.e.

    D < D_⊕ = 2R_⊕²/R_{s,⊕} = 9.2e15 m ≈ 1 light-year   (the Sun alone: 2 AU²/R_{s,☉} ≈ 1600 ly).

Longer symmetric pairs are lensed by the Earth around the laboratory, not through it. In the young kernel T is then
replaced by an effective age of order D_⊕ for laboratory gravity (asymmetric pairs reach further but carry F ∝ s_l⁷;
the factor is O(1), not computed).

| ℓ_k | δU/U at 1 m, T_eff = D_⊕ | ℓ_k needed for 1e-5 |
|---|---|---|
| Planck | 2e6 | 3e-41 m |
| 1e-19 m | 9e37 | |

Reading (not a verdict):
- The background matters enormously: it lowers the laboratory estimate of §21 from ~1e57 to ~1e6 (Planck ℓ_k). It
  does not remove the red flag: with T_eff ~ 1 ly the optical young kernel still exceeds Newton by about six orders of
  magnitude at 1 m, unless ℓ_k ≲ 3e-41 m (sub-Planckian) or the physical age of a laboratory field is far shorter than
  a year (the open meaning of T).
- Not included, each able to change the estimate by orders of magnitude: rays through the Earth's interior (the order
  is transparent to gravity; an extended lens has first-arrival rays inside, which weakens the cap); the asymmetric
  pairs (O(1)); the conformal and mixed age terms; any nonlinearity of the laboratory mass inside the background's
  strong region (pairs with D > D_⊕ whose rays hug the Earth's ring do not pass the laboratory, so they do not see the
  laboratory mass at all at this order).
- This is the most important open point of F8.1b: the far field of the Sun is safe (§16–20), but laboratory gravity is
  a test the optical age term, as it stands, fails by a wide margin unless the meaning of T or the interior lensing
  changes the effective age. A decision of the author is needed on how to proceed (the meaning of T; whether to compute
  the interior-lensing cap; whether the laboratory is in scope of F8.1b or a new card).

## 23. The background, refined: the Earth's interior and asymmetric pairs (12 Dec 2026; derivation and quadrature; development, decides nothing)

**The weight of a pair in the young kernel.** In the age layer (y at distance T from x, s_l = r_x/T, dΩ = 2πb db/r_x²,
d³x = 4πT³s_l²ds_l) the order-M² needle of §15 gives

    dE/dT ∝ T⁴ ∫ds_l F(s_l) × ∫2πb⁻⁹db,

so the T⁵ of the kernel is recovered (the T-power check of §17, item 2, now done in this form), and the weight of a
pair along its length is F(s_l) (F ≈ 20 s_l⁷ at small s_l, F(1/2) = 7.74e-4; quadrature of §15).

**Asymmetric pairs.** The Earth's cap is R_E(Earth, pair) < R_⊕, i.e. L < L_max(s_l) = D_⊕/(4s_l(1 − s_l)). With the
weight F,

    E_eff ∝ ∫ds_l F(s_l) min(T, L_max(s_l))⁵  →  T_eff⁵ = D_⊕⁵ ⟨(4s_l(1 − s_l))⁻⁵⟩_F  for T ≫ D_⊕,

and the quadrature gives ⟨(4s_l(1 − s_l))⁻⁵⟩_F = 1.738, **T_eff = 1.117 D_⊕ ≈ 1.1 light-years**.

**The interior.** The order is transparent to gravity, so rays through the Earth exist; the Earth is an extended lens
with deflection 2R_s m_cyl(b)/b. For such an axisymmetric lens the first-arrival image is the minimum of the Fermat
potential, which lies outside the tangential critical curve, b₊ ≥ b_t(D), b_t² = 2R_sD m_cyl(b_t). A needle through a
surface laboratory needs some first-arrival ray with b ≤ R_⊕ (every ray through a surface point has b ≤ R_⊕), hence
b_t(D) < R_⊕; since m_cyl(R_⊕) = 1, this is again D < R_⊕²/(2R_s): **the cap D_⊕ is unchanged by the interior.** For
D < D_⊕ the interior only removes some directions (b < b_t), which lowers the estimate further.

**Result (estimate).** δU/U at 1 m ≈ 458 c₅ ℓ_k² (1.12 D_⊕)⁵/r⁷ ≈ 4e6 for Planck ℓ_k; |δU/U| < 1e-5 at 1 m requires
ℓ_k ≲ 2.5e-41 m, or a physical age of laboratory fields well below a year. The Sun (cap 1600 ly), the Moon and the
Galaxy give weaker caps than the Earth for a surface laboratory.

Reading (not a verdict): refining the background does not change the conclusion of §22. With the age T read as the
age of the static field in the paper's sense, the young optical kernel of a laboratory mass exceeds Newton by about
six orders of magnitude at 1 m for Planck ℓ_k. What remains to decide is not a computation but a reading: the meaning
of T for a laboratory field (the time since its source was assembled or last changed), or a revision of the optical
age term. Both are the author's.

## 24. The Sun's field with the five-layer kernel: an order-of-magnitude chain (16 Dec 2026; estimate from §16–19, F6.13, F8.1b; development, decides nothing)

After F6.13 (decision 77: verdict INSTRUMENT_FAILED with every judged metric holding) and F8.1b (part A: every metric
holds; part B-C5 recorded), the chain of §16–19 can be repeated with C5. Sun, R_s = 2953 m, T = 1.3e26 m (cosmological
reading), R_E = √(R_sT/2) = 4.38e14 m = 2929 AU.

**Region 1, r ≳ R_E (weak lens, linear response).** BD: δU/U = −458.4 c₅(ℓ_k/r)²(T/r)⁵ (§18). With C5 the order-M²
off-caustic term is −(5/4)G(5/2)a₄γ⁴M² instead of −a₃γ³M² (F8.1b part B: ratio 1.017 at γ 1e-2), i.e. the BD value
times −1.334(ℓ_k/b)² at s_l = 1/2. The factor is independent of L (γ(l_E/b)² = ℓ_k²/(2l₂b²)), so the T⁵ stays; the
sign flips (C5 strengthens the field where BD weakens it). Taken at b = r (order of magnitude):

| ℓ_k | BD at R_E | C5 at R_E | C5 at 1 AU |
|---|---|---|---|
| Planck | 4.4e-46 | 7.9e-145 | 2.7e-148 |
| 1e-19 m | 1.7e-14 | 1.2e-81 | 4.0e-85 |
| 1e-12 m | 1.7 (BD perturbation fails) | 1.2e-53 | 4.0e-57 |

**Regions 2–3, inside R_E.** BD: the tail x²j → K makes the relative correction fall inward as (b/R_E)², with the ring
enhancement (4/3)|K| ln(1/γ) ≈ 0.15 (§19). With C5 the tail is x³j ≈ 1e-3 (F8.1b part B, x 3 … 100): J ∝ b⁻³
against the Newtonian b⁻⁴, so the relative correction falls inward as b/R_E, and there is no logarithm (§20 with a
convergent ∫x j dx). The 1 AU column uses the factor 1 AU/R_E = 3.4e-4 with an O(1) coefficient (not computed).

**The conformal and mixed age terms** (not in §16–19): BD conformal 0.1035 k³ℓ_k²T at k = 1/(1 AU): 1e-78 (Planck),
4e-47 (1e-19 m), 4e-33 (1e-12 m). C5 conformal 0.0145 k⁵ℓ_k⁴T (age_T_review §10): 2e-171, 2e-108, 2e-80. The mixed
sector with C5 is not resolved at large ages (F6.13); with BD it is 1.78 times the conformal term.

**Reading (not a verdict).**
- With C5 the age terms of the Sun's field at 1 AU are below 1e-50 for every ℓ_k up to 1e-12 m. The solar-system
  values of γ and β are then those of the local limit: γ = 1 (F6.8g; with C5 the conformal and optical stiffnesses
  carry Einstein–Hilbert, F6.13) and β₀ = 1.00006 (BD, F6.12) or 0.99955 (C5, F6.13 S4).
- The binding number is now β₀ itself, not the age term. Mercury requires |β − 1| < 8e-5; the two fits differ by
  5e-4 and their intercepts carry the extrapolation from k ℓ_k ≥ 0.045 (F6.12: 1.00006, or 0.99993 without the
  smallest k). At this precision the numerics do not decide β = 1 to the Mercury level for either kernel. What would:
  (i) the analytic statement that the cubic static part of an action whose local limit is Einstein–Hilbert vanishes
  along the exponential metric (then β = 1 exactly in the local limit, for any kernel with the moment conditions),
  checked against both fits; or (ii) rows at smaller k ℓ_k (cost grows as 1/k⁴ per row).
- This is an order-of-magnitude chain, as §16–19 were. A card F8.7b would record it in bookkeeping form (like F8.7),
  with the comparison table against Cassini, Mercury and MICROSCOPE, after the author's choice of how β is settled.

## 25. β = 1 in the local limit for any kernel: the Einstein–Hilbert density along the exponential metric is quadratic (16 Dec 2026; symbolic, diag/eh_expmetric.py, record diag/out/eh_expmetric_20261216.txt; development, decides nothing)

Along the static exponential metric ds² = −e^{2L}dt² + e^{−2L}dx² (the metric of F6.12, `sec:static` of the paper),

    √−g R = 2∇²L − 2|∇L|²   (exactly, sympy),

so the Einstein–Hilbert action of this family is −2∫|∇L|² d³x plus a boundary term: it has **no cubic or higher static
term at all**. F6.12 reads β₀ = 1 − κ₃₀/8 from the cubic static part κ₃ of the expected action along this metric. For
any kernel whose continuum limit is Einstein–Hilbert (the moment conditions; BD and C5 alike), κ₃₀ = 0 and β₀ = 1
exactly in the local limit. What remains at finite kℓ_k is the collinear form factor of the cubic vertex (F6.12:
β(k) − 1 from −0.002 to −0.012 with C5, k ℓ_k 0.045 … 0.12), which at k = 1/(1 AU) is of order (kℓ_k)² (the fit coefficients are of order one):
4e-61 for ℓ_k = 1e-19 m, 4e-47 for 1e-12 m.

Consequences (not a verdict):
- The fitted intercepts 1.00006 (BD) and 0.99955 (C5) measure the precision of the extrapolation from kℓ_k ≥ 0.045,
  not a departure: they confirm the continuum limit numerically to 6e-5 and 4.5e-4. Mercury's |β − 1| < 8e-5 is met in
  the local limit by the analytic statement, not by the fit.
- Together with §24, the Sun's field with C5 departs from γ = β = 1 at 1 AU by the finite-kℓ_k form factors (≲ 1e-46 for ℓ_k ≤ 1e-12 m)
  and the age terms (≲ 1e-50 for ℓ_k ≤ 1e-12 m). F8.7b can record this in bookkeeping form.
- Caveat: the continuum limit of the expected action is the known BD result (Einstein–Hilbert up to boundary terms)
  and was confirmed by the laboratory at second order in three sectors (F6.8a–c2, F6.13) and at third order along this
  metric (F6.12, F6.13 S4); it is not re-proved here.

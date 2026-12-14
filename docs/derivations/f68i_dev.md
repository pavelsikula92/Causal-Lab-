# F6.8i-dev: the static response of an old field (22 Nov 2026; development, decides nothing)

The author chose this test as the next one (22 Nov, 09:16). F6.8i is the paper's planned test "the optical age term of
old fields, ε = b(kT)² ≫ π²: intervals with several rays; does an old field have a finite static response?"
(decisions 45, 47). It continues F6.8f (FAILED, reading B: no saturation up to ε = 4) and uses its machinery
(docs/derivations/f68f_dev.md).

## 1. The question in one formula

In the scaling limit (κ = kT → ∞ at fixed ε = bκ² and p = k∥T), the optical age term of the expected BD action is
(f68f_dev §7, §9):

    dE/dn ∝ k⁵ Φ(bn²),     Φ(ε) = ∫ dp ⟨ŝ₄ A₀⁻²⟩_θ,
    E(b, n) ∝ (1/(2√b)) ∫₀^{bn²} ε^{−1/2} Φ(ε) dε.

- **The static limit of an old field exists if and only if ∫^∞ ε^{−1/2} Φ(ε) dε converges**, i.e. if Φ falls faster
  than ε^{−1/2} at large ε.
- Equivalently for the stiffness: K_eff = K₂ R(ε) with R(ε) = M(ε)/((4/5)C₂ε^{5/2}), M(ε) = ∫₀^ε √u Φ′(u) du; a static
  limit needs M(ε) → const.
- F6.8f measured R = 1.003, 1.056, 1.248, 2.518 at ε = 0.25, 1, 2, 4: Φ grows faster than ε².

**F6.8i asks what Φ does beyond the first caustic (ε > π² at p = 0), where an interval contains several rays.**

## 2. What exists and what is missing

**Exists (f68f_dev §6–§9; K.18 PASSED):**
- the stationary rays of the driven pendulum ψ″ = −ε sin(ps + θ + ψ), all branches, the first arrival as the global
  minimum of S (caustics included exactly);
- the needle volume A(ε, p, θ; q) as a q² series around the first-arrival ray (diag/f68f_1c.py), checked against the
  exact needle and against brute force at finite κ (≤ 3.7e-6 after extrapolation);
- the plane-wave volume beyond the caustic up to ε = 40 (f68f_1b: Ā falls to 0.64 at p = 0, ε = 40; up to 5 rays);
- the cut loci at p = 0 and their O(q²) window term dA = (A_a + A_b)c/(6πα), c = q²/2.

**Missing:**
1. **The cut loci at the q⁶ order.** At a cut locus θ_c two rays tie; for finite q both needles count in a window
   |θ − θ_c| ≲ c/α. The BD moments remove every term below s³ for each phase, and they also remove the leading window
   term: integrated over θ the window gives (c/α)·∫dz[g₀(s²(A_a + (1 − z)²A_b)) − g₀(s²A_a)] with c ∝ s, and
   ∫ds s g₀(λs²) = λ⁻¹μ₁ = 0 for every λ. The window therefore contributes first at s³ (q⁶), the same order as the
   smooth part, through the q-dependence of A_a, A_b and the curvature of S_b − S_a in θ. These terms have to be derived
   (a series in c around each cut locus) and checked against the exact needle (f68f_1b_exact) at finite q.
2. **Near conjugate points** (K → 0 on the first-arrival ray) the series in q² is not valid. At p ≥ 1 the folds are
   generic and the first arrival avoids them (f68f_1b); at p = 0 the pitchfork at ε = π² is a cusp. The window around
   each such point needs a bound or a separate treatment.
3. **The p-integral at large ε.** The directions p ≫ √ε have one ray (p = 8: one ray up to ε = 40) and carry the
   tail of Φ; their weight has to be resolved.

## 3. Exploration E1: the smooth part beyond the caustic

The first-arrival ray per phase, without the cut-locus windows (diag/f68f_1c.py point, 16 phases), at
ε = 2–40 and p = 0.5, 2, 4, 8, 16 (Claude's container; scratch run, not a record). Results in §3.1 when it has run.
This is an indication of the trend of the smooth part only; the cut-locus terms are not included, and 16 phases do not
resolve ε ≳ 3 at the 1e-3 level (f68f_dev §9).

### 3.1 Results (22 Nov, 09:3x; Claude's container, 2 processes, ~20 s per point; scratch, not a record)

⟨ŝ₄A₀⁻²⟩_θ on 16 phases (the "smooth part": the first-arrival ray at every phase, no cut-locus windows). In brackets
the number of stationary rays at the worst phase, and min K on the first-arrival ray (K → 0 at a conjugate point,
where the q² series fails).

| ε | p = 0.5 | p = 2 | p = 4 | p = 8 | p = 16 |
|---|---|---|---|---|---|
| 2 | −6.5e-10 | −5.6e-10 | −3.6e-10 | −8.5e-11 | −2.1e-14 |
| 4 | −9.5e-9 | −5.9e-9 | −2.2e-9 | −3.4e-10 | −8.4e-14 |
| 8 | +3.0e-6 (±2.2e-6) | −4.1e-7 | +4.4e-8 | −1.4e-9 | −3.7e-13 |
| 12 | −2.0e-6 | −2.6e-6 | +2.5e-6 (min K 0.99) | −3.5e-9 | −9.6e-13 |
| 16 | −1.7e-7 [3 rays] | −5.3e-7 | **+8.2e-4 (min K 0.46)** | −6.7e-9 | −2.0e-12 |
| 24 | −1.2e-8 [3] | −4.2e-8 [3] | −1.4e-5 [3] | −1.8e-8 | −6.6e-12 |
| 40 | −1.9e-9 [3] | −6.5e-9 [3] | −4.0e-7 [3] | −7.7e-8 (min K 1.0) | −3.8e-11 |

Readings, with their limits (24 Nov: superseded as a trend by §5.2, the cut-locus windows are of the same order as
the smooth part):
- **Where the interval has several rays, the smooth part falls steeply with ε:** p = 0.5 from −1.7e-7 (ε 16) to
  −1.9e-9 (ε 40), p = 2 from −5.3e-7 to −6.5e-9, roughly ε^(−5). Up to the first caustic it grew faster than ε².
- **Where there is still one ray, it keeps growing,** roughly as ε^(2.3–2.5) (p = 8 and 16), until its own caustic.
  The single-ray range moves to larger p as ε grows (onset p = 1: 10.7, p = 2: 12.1, p = 4: 18.7, p = 8: none below 40),
  while the second-order weight C₂(p) falls very fast with p (p = 8 → 16: factor ~4 000 at ε = 2).
- So Φ(ε) could turn over once the directions that carry the weight have passed their caustic. **This is an
  indication, not a result:**
  - near conjugate points the series diverges (ε = 16, p = 4: +8.2e-4 from one phase with K = 0.46, four orders above
    its neighbours); these windows need D2 before any number of Φ can be trusted;
  - the cut-locus terms (D1) are missing, and they enter at the same order;
  - 16 phases: the phase spread is larger than the mean in several cells (e.g. ε = 8, p = 0.5: mean +3.0e-6, standard
    error 2.2e-6);
  - five directions only; no p-integral.

## 4. Plan

| Step | What | Check |
|---|---|---|
| E1 | the smooth part of ⟨ŝ₄A₀⁻²⟩ beyond the caustic, coarse grid | trend only |
| D1 | the cut-locus window at q⁶: series in c around each cut locus (envelope theorem for S_b − S_a; q-series of A_a, A_b); checks 1–3 done (§5.1, §5.2) | against the exact needle (f68f_1b_exact) at q = 1/2, 1/4, 1/8 on cut-locus phases |
| D2 | conjugate points: the window bound or the uniform (Airy/cusp) form | against the exact needle near the folds |
| D3 | Φ(ε) on ε up to ~40 (or until a trend is decided), p panels to p ~ 3√ε + 12 | phases 64 against 128, p panels, the b → 0 limit against F6.8f |
| Card | F6.8i: the reading of ∫ε^{−1/2}Φ (convergent: a static limit exists; divergent: none), with criteria fixed before the run | as K.18 / F6.8f |

**What F6.8i can decide.** Whether the optical static response of an old field converges with age (a static limit)
or keeps growing. If it converges, the old-field stiffness is finite and the far-field law and the short-range
prediction (tens of micrometres) can be computed. If it diverges, the static response of an old field is not a
property of the bare expected action, and the age has to be fixed by something else (decision 41: the balance of
action and entropy; the meaning of the age, F8.8).

## 5. D1: the cut-locus window at the q⁶ order (derivation, 22 Nov; not yet implemented)

**Setting.** Write the needle volume through the well function W(c) = ∫₀¹ds √(s(1−s)) ∫dψ [c − Φ(s, ψ)]₊^{3/2},
c = q²/2, Φ = G₁ + G₂ − S_min, so that A(q) = (8√2/π) W(c)/c² (f68f_dev §6). Near one ray, W(c) = Σ_j w_j c^{j+2} and
A = (8√2/π) Σ_j w_j c^j; the coefficients A_j of f68f_1c are these w_j up to the factor 2^j.

**Two wells.** At a cut locus θ_c the rays a and b tie; let d(θ) = |S_b(θ) − S_a(θ)| and let a be the first arrival.
At every s, Φ has a well of depth 0 around ψ_a(s) and a well of depth d around ψ_b(s), provided the half-segments of
ray b are themselves first arrivals from x and to y (to be checked on every cut locus; otherwise the second well is
shallower than d over part of s). For c > d both wells count:

    A(θ; q) = (8√2/π) [ Σ_j w_j^a c^j + Σ_j w_j^b (c − d)^{j+2} / c² ],

the second sum only for c > d. Away from the window (d > c) A is the one-ray series.

**The window integral.** With d(θ) = α|θ − θ_c| + β(θ − θ_c)² + γ₃|θ − θ_c|³ + … on each side (α, β, γ₃ one-sided),
the θ-integral over the window is, per side, an integral over d ∈ [0, c] with dθ = (1/α − 2βd/α³ + …) dd. Put d = cz:

    Δ(s) = Σ_sides ∫₀¹ c dz (1/α − 2βcz/α³ + …) [g₀(s²(A_a + X)) − g₀(s²A_a)],
    X = (8√2/π) Σ_j w_j^b c^j (1 − z)^{j+2},

with A_a, w^b and their θ-derivatives evaluated at θ_c + (side) cz/α + … (the variation of A_a and w^b across the
window enters at the next orders in c).

**Moment selection.** In the age term c = γs with γ = k²/(2l₂). A term of order γ^m in Δ has the form
∫ds s^m G(λs²) with G a combination of g₀, g₁ = w g₀′, g₂ = w² g₀″, … at scales λ that depend on z but not on s. The
BD moments of g₀, g₁, g₂ vanish for j ≤ 2 (f68f_dev §3), so **every window term of order γ¹ and γ² vanishes exactly**
(the leading one by μ₁[g₀] = 0, for every z), and the first survivor is γ³, the order of the smooth part.

**What the γ³ window term needs, per cut locus:** α, β, γ₃ on both sides; A_a and w^b up to second order in c (w₀, w₁,
w₂ of both rays); the first and second θ-derivatives of w₀^a, w₀^b, w₁^a, w₁^b at θ_c. All come from the existing
series code at θ_c and two or three neighbouring phases (the envelope theorem gives dS/dθ along each ray, f68f_dev §6).

**The smooth part with the jump.** ⟨ŝ₄A₀⁻²⟩_θ of the first-arrival ray jumps at θ_c (the first arrival changes
branch). Equally spaced phases converge only as 1/N_θ across a jump; the smooth part must be integrated piecewise
between the cut loci (Gauss–Legendre on each piece), with θ_c located by bisection on S_b − S_a.

**Checks for the implementation.**
1. On a cut-locus phase at finite q, the two-well A(θ; q) against the exact needle (f68f_1b_exact) at q = 1/2, 1/4, 1/8.
2. The window integral of A over θ at O(c) against dA = (A_a + A_b)c/(6πα) of f68f_dev §6 (the leading term).
3. The total ∫dθ (smooth + windows) of a quantity whose answer is known: at small ε (one ray, no cut loci) it must
   equal the present code; the γ¹ and γ² window terms must vanish numerically (exact moments).

### 5.1 Check 1 done (22 Nov, 11:3x; diag/f68i_d1.py, diag/out/f68i_d1_check1_20261122.txt)

ε = 12, p = 1, cut locus θ_c = 5.783185 (three stationary rays): the two-well series against the exact needle at five
phases across the window (d = 1.4e-1, 2.9e-2, 4.4e-6, 2.9e-2, 1.4e-1).

| d | q = 1/2 | q = 1/4 | q = 1/8 | one ray only (q = 1/4) |
|---|---|---|---|---|
| 0.144 (outside every window) | −8.9e-5 | −2.9e-7 | −8.3e-9 | the same |
| 0.029 (inside for q = 1/2, 1/4) | −1.8e-4 | −6.6e-7 | +1.0e-7 | −9.7e-3 |
| 4.4e-6 (the tie) | −3.6e-4 | +1.3e-5 | +2.6e-7 | −1.5 |

- **The two-well formula reproduces the exact needle** everywhere: the residual is the truncation of the series at
  q⁶ (it falls by ~300 from q = 1/2 to 1/4, as q⁸), largest at the tie.
- One ray alone misses the volume by up to 1.5 (a factor two) inside the window: the second needle is real and its
  weight (1 − d/c)² as derived.
- The windows are symmetric (θ_c ± 0.002 agree to 7e-7), as expected for a crossing.

### 5.2 Checks 2 and 3 (24 Nov; diag/f68i_d1_checks.py, diag/out/f68i_d1_checks_20261124T173517Z)

**Method.** Three cut loci, all symmetric ties θ_c = −p/2 (mod 2π), where the two lowest rays are mirror images:
(ε, p) = (12, 1), (16, 1), (12, 0). On each side of θ_c the rays, the gap d = S_second − S_first and the series
A₀…A₃ of both rays are computed at 9 Chebyshev nodes in δ = |θ − θ_c| ∈ (0, 1.25 c_max/α] (c_max = 1/8, q = 1/2) and
fitted by polynomials of degree 5 (d without a constant). Model checks, at every point: fit residual ≤ 3e-10 (d) and
≤ 7e-7 (A); a held-out node ≤ 4e-10 and ≤ 4e-7; continuity across θ_c (first on one side = second on the other)
≤ 5e-7; the third ray stays above c_max (gap ≥ 0.27).

**Check 2: the window integral over θ at finite q, with the exact needle.** (1/2π)∫dθ [A_exact − A_first-series] at
6 Gauss–Legendre nodes per side inside the window d < c, against the leading term dA = (A_a + A_b)c/(6πα) and against
the two-well model:

| (ε, p) | α | exact/dA − 1 at q = 1/2, 1/4, 1/8 | ratio per halving of q | exact − two-well (q = 1/2 … 1/8) |
|---|---|---|---|---|
| (12, 1) | 14.376 | 2.8e-2, 6.2e-3, 1.5e-3 | 4.49, 4.09 | 4.4e-7 … 1.0e-11 |
| (16, 1) | 24.426 | 2.2e-3, 5.4e-4, 1.3e-4 | 4.00, 4.04 | −1.5e-8 … −3.9e-11 |
| (12, 0) | 15.927 | 1.7e-2, 3.9e-3, 9.7e-4 | 4.29, 4.06 | 1.7e-8 … −3.6e-11 |

The leading window term of f68f_dev §6 holds, with corrections O(c) (factor 4 per halving of q); the two-well model
equals the exact needle to the truncation of the series. **Passed.**

**Check 3: the window in the age term.** With c = γs (γ = k²/(2l₂)):
- 3a, the moment selection of one ray with this file's quadrature: F(γ) = ∫ds g₀(s²A(γs))/(4μ₃(2γ)³) tends to
  ŝ₄A₀⁻² to 8e-6, 9e-5, 3e-6 (the second limited by rounding: ŝ₄A₀⁻² is 1.4e-5 there).
- 3b, the window part W(γ) = (1/2π)Σ_sides∫ds∫dδ [g₀(s²A_two-well) − g₀(s²A_first)] at γ = 0.0008 … 0.009, fitted by
  powers γ¹ … γ⁶. N is the same integral of |·|, the size of the γ¹ piece the moments remove.

| (ε, p) | W₁/N₁ | W₂/N₁ | W₃ (fit m 1–6; m 3–6 agrees to) | window term in ⟨ŝ₄A₀⁻²⟩_θ, W₃/(4μ₃·8) | smooth part, 64 equal phases (scale only) |
|---|---|---|---|---|---|
| (12, 1) | 1e-13 | −3e-10 | 1.8387e-4 (1e-5) | **+1.149e-5** | −4.93e-5 |
| (16, 1) | −7e-17 | 1e-13 | 1.9019e-6 (4e-7) | **+1.189e-7** | −4.18e-7 |
| (12, 0) | 2e-14 | −4e-11 | 8.3295e-5 (3e-6) | **+5.206e-6** | −3.16e-5 |

Doubling the s and z nodes changes W by ≤ 1.4e-6 (relative). **Replicated** on the author's PC (Windows, 6 workers,
994 s, diag/out/f68i_d1_checks_20261124T185616Z): check 2 identical in every printed digit, W(γ) to 7 digits, W₃ to
≤ 6e-6, the window terms identical in all five printed digits; only check 3a at (16, 1), the rounding-limited one,
moved (−4.4e-4 against −9.4e-5). **Passed:** the γ¹ and γ² window terms vanish (to 1e-13
and 3e-10 of the γ¹ size), and the first survivor is γ³, as derived.

**Readings (development, decides nothing).**
- **The window term is not negligible.** Per cut locus it is +1e-5 … +1e-7 in ⟨ŝ₄A₀⁻²⟩_θ, positive at all three points,
  against a negative smooth part; it is 16–28 % of the 64-phase smooth value. The size ratio is not yet known: the
  smooth part on equal phases does not converge across the jump at θ_c ((12, 1): −4.8e-6 on 16 phases (first run of
  this file), −4.9e-5 on 64).
- **E1 (§3) does not hold even as a trend in the multi-ray range:** it has no windows and 16 equal phases. Between
  ε = 12 and 16 at p = 1 both the smooth part and the window fall by about two orders of magnitude, which is consistent
  with a steep fall, but nothing is decided before the piecewise integration.
- **Limits:** symmetric ties only (mirror rays, the same α on both sides). Non-symmetric cut loci (expected at larger ε
  with more rays) are not tested; the model needs only "first" and "second" per side, so it applies to them unchanged,
  but the continuity check then compares different rays and has to be read per locus. The conjugate-point windows (D2)
  are untouched.

**Next.** The smooth part integrated piecewise between the cut loci (θ_c located by the tie, Gauss–Legendre on each
piece), plus W₃/(4μ₃·8) per cut locus: Φ-contributions at fixed (ε, p) with both parts. Then D2.

### 5.3 D3a: ⟨ŝ₄A₀⁻²⟩_θ at fixed (ε, p) with the cut loci (24 Nov; diag/f68i_d3a.py, diag/out/f68i_d3a_20261124T224000Z)

    ⟨ŝ₄A₀⁻²⟩_θ = (1/2π) Σ_pieces ∫_piece dθ ŝ₄A₀⁻² (first arrival)  +  Σ_loci W₃/(4μ₃·8)

The cut loci are those of diag/f68f_1b_cut (128-phase grid and bisection). Between neighbouring loci the first arrival
is one smooth branch.

**A finding about the integrand.** ŝ₄A₀⁻² of the first arrival peaks sharply at the cut loci and stays finite there.
At (12, 1) it is ≈ −1e-5 at |θ − θ_c| ≈ 0.2, −6e-4 at 0.04 and −3e-3 at 0.01 (A₀ rises from 1.05 to 1.51). Most of
⟨ŝ₄A₀⁻²⟩_θ comes from within ~0.1 rad of the cut locus: the same place where the windows act.
- One Gauss–Legendre rule per piece does not resolve this: 12 and 24 nodes differ by a factor 2 at (12, 1) (first run of
  this file, not kept).
- Each piece is therefore cut into 18 subintervals graded geometrically towards both cut loci (first 0.002 from θ_c,
  ratio 2.5), with Gauss–Legendre at 6 and 12 nodes on each.

| (ε, p) | smooth part (6 / 12 nodes differ by) | windows | **total** | 64 equal phases (E1 method) | min K |
|---|---|---|---|---|---|
| (4, 1), no cut locus | −6.378459e-9 (8e-17) | 0 | **−6.378459e-9** | −6.378459e-9 | 2.60 |
| (12, 1) | −3.176167e-5 (8e-13) | +1.149e-5 | **−2.0270e-5** | −4.93e-5 | 1.52 |
| (16, 1) | −3.916375e-7 (1e-14) | +1.189e-7 | **−2.7277e-7** | −4.18e-7 | 3.84 |
| (12, 0) | −1.461195e-5 (4e-13) | +5.206e-6 | **−9.406e-6** | −3.16e-5 | 1.88 |

**Readings (development, decides nothing).**
- **The method converges.**
  - The graded smooth part is stable to ≤ 3e-8 (relative) between 6 and 12 nodes.
  - The control without a cut locus agrees with equal phases to all digits.
  - No piece approaches a conjugate point: min K ≥ 1.5 against the flag at 0.5.
- **The windows remove 30–36 % of the smooth part**, with the opposite sign.
- **The E1 method is off by a factor 1.5–3.4** in the multi-ray range: equal phases across the jump and no windows.
- **At p = 1, ⟨ŝ₄A₀⁻²⟩_θ falls by a factor 74 between ε = 12 and 16** (a local exponent ≈ −15).
  - This is one direction p only.
  - Φ(ε) = ∫dp⟨ŝ₄A₀⁻²⟩_θ needs the whole p range, and E1 indicates that the single-ray directions at large p still grow.
  - The p-scan at fixed ε is the next run.
- **Limits:**
  - Cut loci closer than one grid step (0.049) can be missed; a missed pair would show as a large 6/12 difference on
    its piece.
  - The window model assumes a crossing with nonzero α. Near a cusp of the cut locus (where α → 0 and conjugate points
    appear) it does not apply. That is D2.

### 5.4 D3a p-scan at ε = 12 and 16 (25 Nov; run on the author's PC, 8 workers, 3684 s; diag/out/f68i_d3a_20261125T002324Z)

⟨ŝ₄A₀⁻²⟩_θ (smooth part + windows) over p at fixed ε. [n] = number of cut loci found on the 128-phase grid.

| p | ε = 12 | ε = 16 |
|---|---|---|
| 0 | −9.406e-6 [1] | −1.796e-7 [1] |
| 0.5 | −1.128e-5 [1] | −1.991e-7 [1] |
| 1 | −2.027e-5 [1] | −2.728e-7 [1] |
| 2 | −3.27e-4 [0], 6/12 differ 2.7e-4: **not converged** | −1.055e-6 [1] |
| 3 | +2.7e-4 [0], min K 0.37: **flagged (D2)** | −2.248e-5 [1] |
| 4 | −8.87e-7 [0], 6/12 differ 3e-7 | +2.8e-4 [0], min K 0.40: **flagged (D2)** |
| 6 | −2.060e-8 | −6.646e-8 |
| 8 | −3.467e-9 | −6.725e-9 |
| 12 | −1.703e-10 | −3.048e-10 |
| 16 | – | −2.012e-12 |

Readings (development, decides nothing):
- **Three regions in p.** Small p (a cut locus, three rays at the symmetric phase): small values, falling by a factor
  50–70 from ε = 12 to 16. Around p_c (where the symmetric 3-ray region ends): values of order ±3e-4, unconverged or
  flagged. Large p (one ray): converged, falling steeply with p, growing slowly with ε.
- **Φ(ε) = ∫dp⟨ŝ₄A₀⁻²⟩_θ is dominated by the region around p_c.** Its values are 10–1000 times larger than anything
  else in the scan.
- **ε = 12, p = 2 missed a cut locus.** The symmetric 3-ray region there is only |δ| < 0.02 wide, narrower than the
  128-phase grid step (0.049); D2a (§6.1) bisects for p_c directly. p_c = 2.44905 (ε 12), 3.72510 (ε 16), 4.38092 (ε 20).

## 6. D2: conjugate points

Near a phase where K → 0 on the first-arrival ray, the series coefficients grow like powers of 1/K and the radius of
convergence in c shrinks (E1: ε = 16, p = 4, K = 0.46 gave a value four orders above its neighbours). The window in θ
where the series fails shrinks too. Two options, to be decided after D1:
- **a bound:** show that the true θ-averaged contribution of the window (computed with the exact needle at finite q)
  is small against the rest, and exclude it;
- **a uniform form:** expand around the fold (the cubic normal form of Φ in ψ, an Airy-type needle) and integrate the
  window analytically.

### 6.1 D2a: the map of the cusp at p_c (25 Nov; diag/f68i_d2a.py; test run diag/out/f68i_d2a_20261125T082628Z)

p_c by bisection on the ray count at the symmetric phase θ_c = −p/2 (mod 2π). At p = p_c ∓ Δ: the 3-ray half-width w,
the window slope α, min K, and the smooth part on a mesh graded towards θ_c (first step 1e-4, ratio 2, 32 subintervals,
Gauss–Legendre 6 and 12). The window term only where the window fits inside the 3-ray region.

Test run, ε = 12 (Claude's container, 2 workers, 4356 s):

| | Δ = 0.2 | Δ = 0.05 | slope (2 points) |
|---|---|---|---|
| smooth part, below p_c (6/12 differ) | −1.786e-2 (2e-11) | −2.2046 (2e-9) | Δ^−3.47 |
| smooth part, above p_c | −3.808e-3 (9e-11) | −0.5762 (3e-9) | Δ^−3.62 |
| min K, below / above | 0.261 / 0.134 | 0.067 / 0.033 | Δ^0.99 / Δ^1.00 |
| w (below) | 4.556e-3 | 5.945e-4 | Δ^1.47 |
| α (below) | 5.950 | 2.997 | Δ^0.49 |
| third-ray gap (below) | 8.806e-3 | 5.789e-4 | Δ^1.96 |
| window term (below) | +8.56e-3 | not uniform (skipped) | |

The full run (ε = 12, 16, 20; Δ = 0.4, 0.2, 0.1, 0.05, 0.025) is on the author's PC.

Readings: the graded mesh converges at the cusp (6/12 to ≤ 3e-9). **The q⁶ coefficient is not integrable over p at
p_c**: ∫dp |p − p_c|^−3.5 diverges. The series in q² is not uniform near the cusp, and Φ(ε) as defined in §1 does not
exist. The exponents are those of the cusp catastrophe (§6.2).

### 6.2 The cusp normal form (25 Nov; diag/f68i_d2b_nf.py)

**The form.** At a cusp of the first arrival three rays merge (pitchfork at the symmetric phase). Let a be the
amplitude of the soft Jacobi mode. If the path through (s, ψ) is the ray plus aJ(s), then Φ(s, ψ) = V(ψ/J(s)), with

    V(a) = λa⁴/4 + σa²/2 + τa,   σ ∝ (p − p_c),   τ ∝ (θ − θ_c).

With λ = 1 (this fixes the unit of a), the needle factorises:

    W(c) = [∫ds √(s(1−s)) J(s)] · w(c; σ, τ),   w = ∫da [c − (V − V_min)]₊^{3/2},   A = N′ w/c².

Predictions of the form, all against D2a:
- min K ∝ σ ∝ Δ;
- third-ray gap σ²/4 ∝ Δ²;
- tie-gap slope α = 2τ′√|σ| ∝ Δ^½;
- 3-ray half-width w = 2(|σ|/3)^{3/2}/τ′ ∝ Δ^{3/2};
- q⁶ coefficient: A₃A₀⁻³ ∝ σ^{−5} per phase, over a θ-width ∝ σ^{3/2}, so ∝ Δ^{−3.5}.

**Quantitative check against the D2a geometry (ε = 12).** σ comes from the third-ray gap: −0.1877 (Δ 0.2) and
−0.04812 (Δ 0.05), i.e. σ′ = 0.94 and 0.96 per unit p. Then τ′ = α/(2√|σ|) = 6.867 and 6.830 rad⁻¹. The predicted
half-width w = 2(|σ|/3)^{3/2}/τ′ is 4.559e-3 and 5.95e-4 against the measured 4.556e-3 and 5.945e-4.

**Check against the exact needle (ε = 12, θ = θ_c; diag/f68f_1b_exact, scratch probe, 25 Nov).**
- At p = p_c the local slope d ln A/d ln q is −0.478, −0.483, …, −0.498 for q from 0.5 down to 0.031. The form
  predicts A = N′ 4^{1/4} B c^{−1/4} ∝ q^{−1/2}, with B = ∫(1 − x⁴)^{3/2}dx; this gives N′ ≈ 1.194.
- With N′ from the cusp and σ from the ray gaps (no fit to these curves), the form gives A(q) at Δ = −0.05, +0.05,
  +0.2 to ≤ 0.3 % for q ≤ 0.09, and to 2–3 % at q = 0.5. This includes the non-monotone A(q) of the double well below
  p_c. (σ above p_c is taken as σ′Δ with σ′ from below.)

**The age term.** A = c^{−1/4} F(σc^{−1/2}, τc^{−3/4}) holds exactly for the form. So the age term over the unfolding
plane,

    I(γ) = ∫dσ dτ J(σ, τ; γ),   J = ∫₀^∞ds g₀(s² A(γs; σ, τ)),

is homogeneous: I(γ) = C γ^{11/7} (s ~ γ^{1/7}, c ~ γ^{8/7}, σ ~ c^{1/2}, τ ~ c^{3/4}).
- Convergence: at large σ, J ∝ γ³σ^{−5}; over τ this gives σ^{−3.5}.
- The BD moments μ₀..μ₂ remove integer powers below γ³, not γ^{11/7}. In the exchanged order,
  C = (4/7) G(9/7) FP∫F^{−9/7}, with G(z) = ∫v^{z−1}g₀(v)dv and G(9/7) = −0.05771 (G(½) = G(1) = G(3/2) = 0, G(2) = 1).
- **If C ≠ 0, every cusp of the first arrival adds a term of order γ^{11/7} to the age term, which dominates the smooth
  γ³ for γ = k²/(2l₂) → 0.** Per unit p and θ the term is C (2π σ′τ′)⁻¹ N′^{−1/2} (γ/√N′)^{11/7}. Counted like §1
  (T = κ/k, dΩ = 2π dp/κ), it gives dE/dn ∝ k^{15/7} at fixed ε, instead of k⁵.
- The singularity index 1/4 of A is Berry's index of the cusp in catastrophe optics. The first arrival is a global
  minimum, so it cannot sit on a fold: the cusps (the end points of the cut-locus segments) are its only generic
  degenerations in the (p, θ) plane.

**C (diag/out/f68i_d2b_nf_20261125T101212Z; Claude's container, 2 workers, 435 s).**
- Checks of the form:
  - w against the closed form at the cusp: 1.4e-15;
  - paraxial limit: 1e-9;
  - adaptive quadrature of tilted double wells: 1.5e-11;
  - J at 48 against 96 s-nodes: ≤ 5e-6.
- I(γ = 1) = −8.82941e-3. The σ-nodes 12 → 20 and τ-nodes 20 → 32 change it by 2e-6 relative.
- Tails:
  - the σ-tails beyond |σ| = 16 (power fits p = 3.65 and 3.38, against the predicted 3.5) add −1.9e-5;
  - the τ-range beyond t = τ/|σ|^{3/2} = 10 is bounded by 1.1e-5 (1.2e-3 relative).
- I(γ = 1/4) = −9.99968e-4 gives C = −8.8324e-3. The exponent from the two γ is 1.57118 (11/7 = 1.57143); the grids
  are fixed while the structures move, so this checks the quadrature.

    **C = −8.83e-3 (±0.1 %): the cusp term does not vanish.**

- J changes sign over the plane and its window part cancels to 1e-5 of its amplitude, so C is a small net number.
  It is still 10⁻²-sized against a γ³ smooth part.
- An earlier run of this file integrated τ up to 50|σ|^{3/2}. There J is at its rounding floor (~1e-11) and the
  rows for |σ| > 15 were noise; that run was discarded, not kept.

**What this means (development, decides nothing).**
- In the age term of an old field (ε > π²), each cusp of the first arrival contributes
  C (2πσ′τ′)⁻¹ N′^{−1/2} (γ/√N′)^{11/7} per (p, θ).
  - This is the leading term for small γ = k²/(2l₂), ahead of the smooth γ³ (q⁶) term of §1.
  - At fixed ε it gives dE/dn ∝ k^{15/7} instead of k⁵.
- The quantity F6.8i asks about (Φ(ε) and ∫ε^{−1/2}Φ dε) must therefore be redefined around the cusp amplitude
  Ψ(ε) = Σ_cusps (σ′τ′)⁻¹ N′^{−1/2−11/14}. **This is the author's decision.**
- Open before any reading:
  1. D2a full run: the exponents over five Δ at ε 12, 16, 20.
  2. σ′, τ′, N′ along ε, and the number of cusps per ε (the end points of every cut-locus segment).
  3. The direct check: the age term from the exact needle on a (p, θ) patch around p_c at several γ, against
     C γ^{11/7} plus the smooth part.
  4. The young-field side: below the first caustic there is no cusp, and F6.8f stands.

### 6.3 D2a full run and the cusp constants (25 Nov; author's PC, 6 workers, 18520 s; diag/out/f68i_d2a_20261125T145244Z)

ε = 12, 16, 20; Δ = 0.4, 0.2, 0.1, 0.05, 0.025 on both sides of p_c. The smooth part converges at every point (6/12
differ ≤ 8e-8 relative). p_c = 2.449046 (ε 12), 3.725109 (ε 16), 4.380924 (ε 20).

**Local slopes between neighbouring Δ (from 0.4 down to 0.025).** The cusp predicts −3.5 for the smooth part and 1.5
for w.

| ε | smooth part, below | smooth part, above | w (below) |
|---|---|---|---|
| 12 | −3.415, −3.464, −3.484, −3.492 | −3.811, −3.661, −3.581, −3.540 | 1.414, 1.459, 1.480, 1.490 |
| 16 | −3.536, −3.515, −3.502, −3.489 | −3.729, −3.627, −3.572, −3.548 | 1.446, 1.472, 1.483, 1.487 |
| 20 | −3.553, −3.516, −3.492, −3.466 | −3.663, −3.601, −3.569, −3.566 | 1.448, 1.470, 1.478, 1.476 |

Both sides approach −3.5, from opposite directions. min K ∝ Δ^{0.98–1.00} and α ∝ Δ^{0.49–0.51} on every ε.

**The normal form against the geometry, all 14 points with a window.** σ = −2√(third gap) and τ′ = α/(2√|σ|). The
predicted half-width 2(|σ|/3)^{3/2}/τ′ agrees with the measured w to 1.5e-4 relative or better (to 1e-3 at
Δ = 0.025, where w is 2e-4).

**Cusp constants** (λ = 1). σ′ and τ′ are extrapolated linearly to Δ → 0 from the two smallest Δ. N′ is from the
exact needle at p_c and θ_c (scratch probe, 25 Nov), taken at q = 0.0625. N′ still drifts by ≤ 0.6 % down to q = 0.031,
and at ε 16 and 20 the local slope overshoots −0.5 slightly (−0.503, −0.511). That is the resolution of the exact needle
at the smallest q, and is open.

| ε | σ′ | τ′ | N′ | Ψ = (σ′τ′)⁻¹ N′^{−9/7} | per cusp C Ψ/(2π) |
|---|---|---|---|---|---|
| 12 | 0.970 | 6.815 | 1.196 | 0.1202 | −1.69e-4 |
| 16 | 1.513 | 6.383 | 1.267 | 0.0764 | −1.07e-4 |
| 20 | 1.811 | 6.026 | 1.337 | 0.0631 | −8.9e-5 |

So per cusp, per unit p and θ/2π, the age term is C Ψ (2π)⁻¹ γ^{11/7}. Over ε 12–20, Ψ ∝ ε^{−1.26}.

Open for the static question:
- Ψ near ε → π⁺², where the cut locus is born at p = 0 and its two cusps (±p_c) merge.
- The number of cusps at larger ε (new cut loci after the next caustics).
- The direct check of γ^{11/7} from the exact needle.

### 6.4 D2c: the cusp constants along ε (25 Nov; diag/f68i_d2c.py; Claude's container, 2 workers)

Records (three batches; one run of the whole grid exceeds the container's 2 h limit):
diag/out/f68i_d2c_20261125T211315Z (ε 9.9–12, 2879 s), f68i_d2c_20261125T214143Z (ε 14–25, 1702 s),
f68i_d2c_20261125T225751Z (ε 30–39, 4563 s). Test record f68i_d2c_20261125T175202Z.

For each ε, ray counts on both symmetric lines over p ∈ [0.02, 12]; p_c by bisection; σ′, τ′ from the geometry at
p_c − Δ (Δ = D, D/2, D = min(0.05, p_c/20)), extrapolated to Δ → 0; N′ from the exact needle at q = 0.0625 (§6.3).

**Number of cusps.** On every ε in 9.9–39 the line θ = −p/2 has 3 rays for p < p_c and 1 above; the line −p/2 + π
has 1 ray everywhere. So there is one cut locus, ending in one cusp pair ±p_c, up to ε = 39. The cut-locus search at
p_c/2 (f68f_1b_cut, 128 phases) reports extra loci off the symmetric line at ε 35 (18) and ε 39 (39). They are not
real: all but one have α = 0, zero gap and equal A on both sides (one ray counted twice at a grid point), the remaining
one at ε 39 has a gap of 48.8 (no tie), and a direct ray count at five of the phases (ε 39) gives 1 ray. They sit on
the 1-ray side, θ − θ_c ∈ [1.8, 3.1] in absolute value, and appear only as ε approaches 4π²; the search code is shared
with F6.8f and is left unchanged.

**The normal form.** The predicted half-width 2(|σ|/3)^{3/2}/τ′ agrees with the measured w to ≤ 2e-4 at every ε from
10 to 39; at ε 9.9 (w ≈ 2–5e-6) to 0.4 % and 0.9 %, the resolution of the bisection there.

| ε | ε − π² | p_c | σ′ | τ′ | N′ | slopes ln A / ln q | Ψ |
|---|---|---|---|---|---|---|---|
| 9.9 | 0.030 | 0.31332 | 0.1293 | 7.0857 | 1.1581 | −0.497, −0.498 | 0.9036 |
| 10 | 0.130 | 0.64718 | 0.2547 | 7.0724 | 1.1597 | −0.497, −0.498 | 0.4589 |
| 10.25 | 0.380 | 1.09567 | 0.4325 | 7.0393 | 1.1647 | −0.497, −0.498 | 0.2700 |
| 10.5 | 0.630 | 1.39846 | 0.5507 | 7.0068 | 1.1690 | −0.496, −0.497 | 0.2120 |
| 11 | 1.130 | 1.84139 | 0.7326 | 6.9433 | 1.1796 | −0.498, −0.499 | 0.1590 |
| 12 | 2.130 | 2.44905 | 0.9703 | 6.8218 | 1.1963 | −0.497, −0.498 | 0.1200 |
| 14 | 4.130 | 3.21902 | 1.2863 | 6.5979 | 1.2310 | −0.497, −0.498 | 0.0902 |
| 16 | 6.130 | 3.72511 | 1.5134 | 6.3943 | 1.2670 | −0.501, −0.503 | 0.0762 |
| 20 | 10.13 | 4.38092 | 1.8328 | 6.0321 | 1.3365 | −0.507, −0.511 | 0.0623 |
| 25 | 15.13 | 4.87923 | 2.1011 | 5.6401 | 1.4186 | −0.514, −0.520 | 0.0538 |
| 30 | 20.13 | 5.20186 | 2.2662 | 5.2961 | 1.4899 | −0.513, −0.518 | 0.0499 |
| 35 | 25.13 | 5.42694 | 2.3666 | 4.9884 | 1.5527 | −0.507, −0.509 | 0.0481 |
| 39 | 29.13 | 5.56039 | 2.7047 | 4.7664 | 1.6772 | −0.551, −0.566 | 0.0399 |

At ε 12 and 16 this agrees with §6.3 to 0.3 %; at ε 20 σ′ is 1.2 % larger (1.833 against 1.811), Ψ 1.3 % smaller.

**The birth of the cusp (ε → π²⁺).** p_c²/(ε − π²) = 3.23, 3.21, 3.16, 3.10, 3.00 at ε 9.9–11 (fit p_c² = 3.234 e
− 0.207 e², e = ε − π², on e < 1.2): the cut locus and its cusps are born as a pitchfork at p = 0. σ′/p_c stays at
0.394–0.398 (0.413 at ε 9.9), τ′ → 7.09 and N′ → 1.156 are finite. So Ψ ∝ 1/σ′ ∝ (ε − π²)^{−1/2}:

Ψ √(ε − π²) = 0.1657, 0.1665, 0.1683, 0.1690, 0.1751 at ε 10–12 (0.1575 at ε 9.9),

and Ψ ≈ 0.165 (ε − π²)^{−1/2} at the birth. This singularity is integrable in ε. The ε 9.9 point is 5 % lower; it is
the point with the smallest window (above) and is not used for the limit. Whether the limit is exactly the ε 10–11
value is not checked below ε 9.9.

**Large ε.** Ψ falls from 0.120 (ε 12) to 0.048 (ε 35); Ψ √(ε − π²) rises slowly (0.175 → 0.241), so Ψ falls more
slowly than (ε − π²)^{−1/2} there. The local slope of ln A against ln q at the cusp drifts away from −1/2 with ε
(−0.51 to −0.52 at ε 20–30), so N′ at q = 0.0625 is uncertain by 1–2 % there. At ε 39 the drift is large (−0.55,
−0.57; N′ 1.677 → 1.748 from q 0.0625 to 0.031) and σ/Δ changes by 3.7 % between the two Δ: near the next caustic
(4π² = 39.48) the cusp regime is narrower than q = 0.03, and Ψ(39) = 0.040 is not a cusp constant. It is not used.

**What this gives for the static question.** Per cusp the age term is C Ψ(ε) (2π)⁻¹ γ^{11/7} per unit p and θ/2π,
with one cusp pair for π² < ε < 4π² (up to ε 35 checked; ε 39 is not resolved at these q), and Ψ finite on
(π², 4π²) with an integrable (ε − π²)^{−1/2} singularity at the birth. Open:
- the direct check of γ^{11/7} from the exact needle on a (p, θ) patch around a cusp;
- ε ≥ 4π² (new caustics, new cut loci);
- how F6.8i is reformulated with this term (the author's decision).

### 6.5 Correction: p_c was too low in §6.3 and §6.4 (26 Nov; diag/f68i_d2c.py revisions 2–2.2)

Records: test diag/out/f68i_d2c_20261126T074303Z (ε 9.9, 20; reproduced on the author's PC,
f68i_d2c_20261126T092239Z, identical in every printed digit), f68i_d2c_20261126T085437Z (ε 10–14),
f68i_d2c_20261126T111759Z (ε 16, 25, 30), f68i_d2c_20261126T103445Z (ε 35, 39; reproduced on the author's PC,
f68i_d2c_20261126T122048Z, identical in every printed digit); window check
f68i_d2c_bracket_20261126T100536Z.

**The error.** The ray count of f68f_1b_cut.rays uses a grid of B.N_V = 400 slopes v. Just below the cusp the three
rays are closer than one grid cell, so the count falls from 3 to 1 before p_c, and the bisection placed p_c too low.
σ, τ′ and the needle were then measured at points shifted from the cusp. The shift is the reason for
- the drift of σ/Δ with Δ in the D2a run (§6.3);
- the 1–2 % spread between σ′ of §6.3 and §6.4 at ε 20;
- the overshoot of the needle slopes past −1/2 (−0.51 to −0.57 at ε ≥ 16), which §6.3 put down to the needle's
  resolution and §6.4 to a narrowing cusp regime;
- the 5 % low Ψ √(ε − π²) at ε 9.9.

The evidence, before revision 2: a fit σ = σ′(Δ + d) + b(Δ + d)² with a free origin d to the D2a rows below the cusp
gives d = 7.9e-7 (ε 12), 1.58e-4 (ε 16), 4.0e-4 (ε 20). With the origin moved by d, the local slopes of the smooth part
(scratch, from the D2a record) approach −3.5 cleanly. At ε 20 they are −3.558, −3.526, −3.513, −3.506 below the cusp
and −3.658, −3.590, −3.548, −3.525 above it; at ε 16, −3.538, −3.519, −3.510, −3.505 below and −3.726, −3.623, −3.563,
−3.532 above. min K approaches 1 on both sides. So the D2a conclusion of §6.3 (the cusp normal form, the −3.5
exponent) stands, and its p_c values and constants are replaced by the table below.

**Revision 2.** B.N_V = 6400 in every job. σ is measured at p_c − Δ for Δ = 4D, 2D, D, D/2. The same fit with a free
origin is recorded alongside the two-point extrapolation; its d is now ≤ 6.2e-6 on every ε (it was up to 4e-4). The
predicted half-width agrees with the measured w to ≤ 1.4e-3 at every point with ε ≥ 10, and to 0.5 % at ε 9.9 (w ≈ 2e-6).

**Revision 2.2.** At ε 35 and 39 the exact envelope (f68f_1b_exact.phase_A, shared with F6.8f, unchanged) refuses
the needle window at the true p_c. The cause is not another valley. In the middle nodes (s ≈ 0.5) the valley of Φ at the
cusp is flat, with Φ < q²/2 over |ψ − ψ_ray| < 0.57, while the window can be widened only to 4W = 0.575, where W is the
paraxial width. A refused needle is retried with guide rays ψ_ray ± 3W(s), which only move the window edges outward.
Where both windows work (ε 20, 30) they agree to 2e-9 in N′.

**Corrected constants** (σ′ two-point; free-origin fit and its d in brackets; N′ at q = 0.0625):

| ε | ε − π² | p_c | σ′ [fit, d] | τ′ | N′ | slopes ln A / ln q | Ψ |
|---|---|---|---|---|---|---|---|
| 9.9 | 0.030 | 0.3135853 | 0.1232 [0.1232, +9.5e-7] | 7.0857 | 1.1577 | −0.496, −0.497 | 0.94902 |
| 10 | 0.130 | 0.647195 | 0.2543 [0.2543, −1.8e-6] | 7.0724 | 1.1596 | | 0.45963 |
| 10.25 | 0.380 | 1.095731 | 0.4310 [0.4311, −6.2e-6] | 7.0393 | 1.1644 | | 0.27104 |
| 10.5 | 0.630 | 1.398455 | 0.5507 [0.5508, −4.6e-6] | 7.0068 | 1.1691 | | 0.21201 |
| 11 | 1.130 | 1.841530 | 0.7266 [0.7268, −4.9e-6] | 6.9432 | 1.1783 | −0.496, −0.497 | 0.16051 |
| 12 | 2.130 | 2.449046 | 0.9703 [0.9705, −4.2e-6] | 6.8218 | 1.1963 | | 0.11998 |
| 14 | 4.130 | 3.219028 | 1.2856 [1.2858, −2.9e-6] | 6.5979 | 1.2308 | | 0.09027 |
| 16 | 6.130 | 3.7252667 | 1.4993 [1.4995, −2.5e-6] | 6.3942 | 1.2638 | −0.498, −0.498 | 0.07720 |
| 20 | 10.13 | 4.3813227 | 1.7901 [1.7901, −2.5e-7] | 6.0318 | 1.3264 | −0.498, −0.499 | 0.06441 |
| 25 | 15.13 | 4.8798131 | 2.0299 [2.0299, −9.0e-7] | 5.6396 | 1.4008 | −0.499, −0.499 | 0.05663 |
| 30 | 20.13 | 5.2023443 | 2.2021 [2.2020, +4.1e-7] | 5.2956 | 1.4731 | −0.500, −0.500 | 0.05211 |
| 35 | 25.13 | 5.4271580 | 2.3364 [2.3360, +2.9e-6] | 4.9881 | 1.5444 | −0.501, −0.500 | 0.04907 |
| 39 | 29.13 | 5.5623074 | 2.4262 [2.4255, +4.6e-6] | 4.7633 | 1.6012 | −0.501, −0.501 | 0.04724 |

(Slopes not listed are in the records; they lie in −0.496 to −0.498.) Compared with §6.4: p_c is higher by up to
6e-4. The largest changes are σ′ −10 % and Ψ +18 % at ε 39, and σ′ −2.4 % and Ψ +3.4 % at ε 20. At ε 12 the change
is below 0.1 %. N′ no longer drifts with q at any ε: the slopes are −1/2 within 0.004.

Per cusp, C Ψ/(2π) = −1.69e-4 (ε 12), −1.08e-4 (ε 16), −9.05e-5 (ε 20). Over ε 12–20, Ψ ∝ ε^{−1.22}.

**The birth (ε → π²⁺), corrected.** On e = ε − π² < 1.2:
- p_c²/e = 3.240 − 0.214 e;
- σ′/p_c = 0.3928 + 0.0016 e;
- τ′ = 7.089 − 0.130 e;
- N′ = 1.157 + 0.019 e;
- Ψ √e = 0.1653 + 0.0047 e.

ε 9.9 now lies on the same line (Ψ √e = 0.1655). So Ψ ≈ 0.165 (ε − π²)^{−1/2} at the birth, as §6.4 said, and the
ε 9.9 anomaly of §6.4 was the p_c error.

**Large ε, corrected.** Ψ √(ε − π²) rises smoothly: 0.191 (ε 16), 0.205, 0.220, 0.234, 0.246, 0.255 (ε 39). The cusp
regime holds at q ≥ 0.031 up to ε 39. The statement in §6.4 that Ψ(39) is not a cusp constant is withdrawn: its slopes
are −0.501, and σ/Δ changes by 0.04 % between Δ = D and D/2 (3.7 % in §6.4) and by 0.3 % from 4D to D/2.

**Superseded:**
- §6.3: the values of p_c at ε 16 and 20, and the constants table. Its slope tables of the smooth part and of w,
  and the normal-form check, are not affected.
- §6.3: the reading of the N′ drift as needle resolution.
- §6.4: the constants table.
- §6.4: the ε 9.9 remark.
- §6.4: the ε ≥ 20 drift paragraph and the exclusion of ε 39.
- §6.4: the parenthesis "ε 39 is not resolved at these q".

The cusp count and the artefact loci of §6.4 are not affected.

**What this gives for the static question.** Per cusp, the age term is C Ψ(ε)(2π)⁻¹ γ^{11/7} per unit p and θ/2π.
There is one cusp pair on π² < ε < 4π², checked at 13 values of ε from 9.9 to 39. Ψ is finite on (π², 4π²), with an
integrable (ε − π²)^{−1/2} singularity at the birth, and Ψ √(ε − π²) rises from 0.165 to 0.255. Open:
- the direct check of γ^{11/7} from the exact needle on a (p, θ) patch;
- ε ≥ 4π²;
- the reformulation of F6.8i (the author's decision).

## 7. The author's decision on the cusp term (26 Nov, 13:47)

- **F6.8i stays as it is (option C).** It keeps its definition of Φ(ε) (the γ³ coefficient), its criteria and its
  weight ε^{−1/2}. It measures the smooth part. Because the cusp term may dominate the asymptotics, a result of F6.8i
  alone is not a verdict on whether an old field has a finite static response.
- **A new card with two parts (option B), frozen only after the direct check below:**
  E(γ, ε) = C Ψ(ε)(2π)⁻¹ γ^{11/7} + Φ(ε) γ³ + …, where the first term is the cusp term and the second the smooth part.
  - The card reports Ψ(ε), Φ(ε) and the sum separately.
  - It allows further terms if the direct computation finds them.
  - The ε-weight of the γ^{11/7} term must be derived from the definition of the total response. It must not be taken
    over from ε^{−1/2} by substituting Ψ for Φ.
- **The direct check comes first (development, approved):**
  1. The exact needle around a real cusp, without the normal form as a substitute.
  2. The scaling in γ, against γ^{11/7} and against γ³. C is not fitted; the exponent and the predicted coefficient
     must both agree.
  3. A control without a cusp: the same computation must give γ³.
  4. The birth of the cusp: points closer to ε = π², so that the integrable singularity of Ψ does not rest on one
     numerical point.
  5. The cusp count: the cusp pair is counted exactly once, with its multiplicity in the convention of Φ.
- **Not decided:** whether the static response of an old field converges. π² < ε < 4π² covers only the first cusp
  pair. A verdict needs:
  - the correct weight of the cusp term;
  - Ψ(ε) on this interval;
  - the same computation beyond the next caustics;
  - a check of whether the number of cusps or their contributions change with ε in a way that affects convergence.

  No extrapolation is made to ε ≥ 4π².

### 7.1 The ε-weight of the cusp term, derived from the definition of the response (26 Nov; derivation, unchecked by computation)

The definitions are those of f68f_dev §7 and §9; nothing below is taken over from the form of Φ.

1. **Per direction** (f68f_dev §7):
   ρ(p) = (T/(2l₂)) ∫₀^∞ ds ⟨g₀(s²A(ε, p, θ; c))⟩_θ, with c = q²/2 = γs and γ = k²/(2l₂).
2. **Integrated over p ≥ 0**, the needle gives two parts:
   - the smooth part: 4μ₃(2γ)³ Φ(ε) = 16γ³Φ(ε);
   - the cusp part (§6.2): C Ψ(ε)(2π)⁻¹ γ^{11/7}, per cusp in p ≥ 0.

   Both are functions of ε and γ alone. γ does not contain T, and the cusp scales (σ ~ γ^{4/7}, τ ~ γ^{6/7},
   p_c(ε)) do not contain T either.
3. **The directions.** dΩ = 2π dp/κ with κ = kT, so dE/dT ∝ (2π/κ)(T/(2l₂)) ∫dp ρ… = (π/(k l₂)) ∫dp ⟨…⟩. The factor
   T/κ = 1/k is the same for both parts. The mirror symmetry (p, θ) → (−p, −θ) of the pendulum (ψ → −ψ) gives the
   same factor 2 for p < 0 to both parts.
4. **Hence, at fixed k and b**, with the age n = kT and ε = bn²:

       dE/dn ∝ k⁵ [Φ(bn²) + (C/(32π)) γ^{−10/7} Ψ(bn²)]      (16γ³ against C(2π)⁻¹γ^{11/7}; γ^{−10/7} ∝ k^{−20/7}),

   and E(b, n) ∝ k⁵ (1/(2√b)) ∫₀^{bn²} ε^{−1/2} [Φ(ε) + (C/(32π)) γ^{−10/7} Ψ(ε)] dε.

**Result.**
- The weight ε^{−1/2} follows for the cusp term from the same definition, because the age enters both parts only
  through ε. It is not substituted.
- The convergence criteria have the same form for Ψ as for Φ: ∫^∞ ε^{−1/2}Ψ dε for E, and M_Ψ(ε) = ∫√u Ψ′ du → const
  for K_eff. Because of the singularity at the birth, M_Ψ is to be read as E_opt = ∂E/∂b of the expression above, not
  through Ψ′ under the integral.
- What changes is the power of k: the cusp part carries γ^{−10/7} relative to Φ. At fixed ε it dominates for small
  γ, and the two parts cannot be added into one Φ independent of k.

**Limits that do not commute (flag for the card).**
- Ψ ≈ 0.165(ε − π²)^{−1/2} is the γ → 0 limit at fixed ε. The cusp form needs the cusp scale σ ~ γ^{4/7} to be small
  against the distance of the two cusps, σ′·2p_c ≈ 2.5(ε − π²).
- For ε − π² ≲ γ^{4/7}, the two cusps and the birth point form one structure, and the term saturates.
- In the ε-integral this region contributes ~ γ^{11/7}·γ^{2/7}. It does not change integrability, but a card must
  state the order of the limits: γ → 0 first, then ε.

### 7.2 D2d: the direct check (26–27 Nov; diag/f68i_d2d.py revision 2, md5 3c560ac1; development, decides nothing)

The age term J(γ) = ∫ds g₀(s²A(c = γs)) is computed per phase from the exact needle (f68f_1b_exact envelopes).
A(c) uses per-decade windows in ψ and a per-node zero of Φ. The normal form is used only to place the quadrature nodes
and to state the prediction. Numbers are copied from the records named.

**Needle check (records 134755Z, 194127Z).** With one window, the needle reproduces EX.phase_A exactly. With per-decade
windows it agrees to ≤ 1.9e-8 relative.

**Check 3, control without a cusp (ε < π², one ray, p = θ = 0; records 134755Z and 194127Z, identical).**

| ε | ratio to the series 16γ³ŝ₄A₀⁻² (f68f_1c), γ = 0.008 → 0.00025 | local exponents |
|---|---|---|
| 8 | 0.963, 0.930, then noise | 3.05, then noise |
| 9 | 0.839, 0.915, 0.972, 1.07, then noise | 2.88, 2.91, 2.86, then noise |
| 9.5 | 0.494, 0.680, 0.816, 0.899, 0.935, then noise | 2.54 → 2.94, then noise |

- The noise floor of J is ~1e-10 absolute. J ~ γ³ drops into it at small γ.
- The approach to the series is slower as ε → π², where the needle's quartic term grows (min K 0.89, 0.43, 0.18).
- The exact needle gives γ³ without a cusp, with the series coefficient as the limit.

**Check 4, birth of the cusp (d2c record 20261126T133110Z).**
- Ψ√(ε − π²) = 0.1654 at ε − π² = 0.01 and 0.1652 at 0.003.
- The fit of §6.5 gives 0.1653 + 0.0047(ε − π²).
- So Ψ ≈ 0.165(ε − π²)^{−1/2} holds down to ε − π² = 0.003, three points below the previous smallest.

**Check 5, the cusp count (record 20261126T151430Z).** The scan was 720 phases in θ at ε = 12, 20 and 35, for p/p_c ∈
{0.25, 0.5, 0.9, 0.98, 1.02, 1.1, 1.5, 2.5} and p = −p_c/2. Each jump of the first-arrival ray was refined by
bisection.
- **p < p_c:** exactly one tie per θ-circle, at θ = −p/2 (|θ + p/2| ≤ 4e-12). The action gap of the two lowest rays
  there is ≤ 2e-10, so the tie is between two rays (multiplicity 1, not a triple point).
- **p > p_c:** no tie. The entries marked "gap inf" (ε 12 at p/p_c 0.98–1.10, ε 20 at 1.02) have one ray at the refined
  point, so they cannot be ties. They are steep but continuous changes of the slope of that ray, caught by the jump
  threshold. At ε 12, p/p_c = 0.98, the three-ray window is narrower than the scan step, and the refinement still
  finds the tie at θ = −p/2.
- **Mirror:** S_min(−p, −θ) − S_min(p, θ) ≤ 1.4e-12.
- **Result:** the cut locus in p ≥ 0 is the segment θ = −p/2, 0 ≤ p < p_c, ending in one cusp at p_c. The cusp at −p_c
  is its mirror image. Φ integrates over p ≥ 0, so it counts one cusp with multiplicity 1. The §7.1 factor 2 for
  p < 0 covers the mirror.

**Checks 1–2, the exact needle on the patch around the cusp at ε = 12.**
- Patch: the layout of f68i_d2b_nf (30 rows, ns 3, nt 6, τ ≥ 0 doubled), mapped to the physical plane with the §6.5
  constants (p_c 2.449046, σ′ 0.9703, τ′ 6.8218, N′ 1.1963, Ψ 0.11998).
- Prediction: Q = CΨ(2π)⁻¹γ^{11/7} with C = −8.8324e-3, not fitted. The normal form on the same nodes gives 0.9935 of
  the prediction at every γ (the quadrature).
- Symmetry: J(θ_c + t) = J(θ_c − t) to 1e-8 relative.
- None of the phases needed guide rays.
- The rows are reproducible between the author's PC and Claude's container to ≤ 1e-9.

*Revision 1 (record 20261126T171747Z), superseded.*
- Exponents: 1.587 and 1.563.
- Q/prediction scattered (0.977, 0.955, 0.966) without a trend in γ.
- Cause: in the three-ray region, A(c) gains a (c − gap)₊² term when c reaches the action gap of a later ray. The
  Gauss nodes in s ignored that point, which gave J a ripple in θ of ~1.5 % (a dense profile of 240 phases at
  σ̂ = −13, γ = 2.5e-4).
- Effect: in the far rows (σ̂ ≤ −5), the τ-integral of J is ~1e-4 of its absolute mass. The ripple therefore moved
  single rows by up to ±0.04 of the prediction and changed sign between nt 6 and nt 12.
- Ruled out first: the s range (s²A at the end 61–105 against 45; s_end ≪ 16), NV_FAM × 2 (7e-10), NPSI × 2 (5e-8).
- Fix in revision 2: a panel edge at every s = gap/γ, graded on both sides.
  - N_GL 10 and 20 then agree to 1e-9.
  - The far rows converge in nt: row σ̂ = −13 gives exact − nf = +0.00003 / +0.00004 of the prediction at nt 6 / 12;
    row σ̂ = −9.4 gives +0.00007 / +0.00007.
  - Single-ray phases are unchanged, so the check and the control are identical.

*Revision 2 (record 20261127T005045Z; author's PC, 6 workers, 8955 s).*

| γ | Q exact | Q / prediction | Q / normal form on the same nodes | ∫\|J\| |
|---|---|---|---|---|
| 0.004 | −2.834099e-08 | 0.98537 | 0.99177 | 2.80e-06 |
| 0.001 | −3.235572e-09 | 0.99364 | 1.00016 | 3.23e-07 |
| 0.00025 | −3.678059e-10 | 0.99768 | 1.00420 | 3.68e-08 |

- The σ tails beyond |σ̂| = 16 are ≤ 1.5e-3 of Q.
- Local exponents: 1.5654 (0.004 → 0.001) and 1.5685 (0.001 → 0.00025). Over the whole range: 1.5670. Against 11/7 =
  1.5714; the smooth part would give 3.
- **Exponent:** 11/7 within 0.3 %, approached from below. γ³ is excluded.
- **Coefficient:** with C not fitted, Q/prediction rises monotonically 0.985 → 0.994 → 0.998.
- **The limit is not yet settled.**
  - The steps in γ shrink by a factor 0.49 per factor 4 (a correction ~γ^{0.52}, close to the σ-scale γ^{4/7}). A
    single-power extrapolation gives 1.0015 for Q/prediction and 1.008 for Q/normal form.
  - These two cannot both be the limit: pointwise convergence to the normal form would give Q/normal form → 1 and
    Q/prediction → 0.9935.
  - So the corrections are not one power, and three γ do not fix the limit better than ~±0.8 %.
  - A fourth γ (6.25e-5, ~50 min on the PC) or a refined quadrature of the patch would settle it.

**Status of the direct check (for the author's decision; nothing here freezes a card):**
1. Exact needle around a real cusp: done.
2. Scaling: exponent 11/7 to 0.3 %. Coefficient, not fitted: within 0.25 % at the smallest γ, with the limit open to
   ~±0.8 % (see above).
3. Control: done.
4. Birth: done.
5. Count: done.

- Only ε = 12 has a patch. A second patch (ε = 20) would test the ε-dependence of Ψ directly.
- The order of limits of §7.1 (γ → 0 first) holds for every number here: ε − π² = 2.13 ≫ γ^{4/7}.

### 7.3 D2d: the fourth γ and the constant N′ (27 Nov; f68i_d2d revision 3, md5 675f517c)

**Revision 3.**
- At γ = 6.25e-5, rows 14 and 15 of the ε 12 patch (the cusp rows) refused the ψ window. The quartic valley is ~c^{1/4}
  wide against the c^{1/2} of W, about 90 W.
- MAX_WIDEN went from 5 to 12. A failing row (or symmetry phase) is now reported in the record and is not cached; the
  other rows finish.
- Smoke-tested before the author's run (commit message of revision 3):
  - the two rows pass;
  - ε 12, γ 2.5e-4, row 15 equals the revision 2 record to 9e-9;
  - ε 20 rows 0, 14, 15, 29 at 2.5e-4 and rows 14, 15 at 0.004 pass;
  - a forced failure reports and saves.

**The fourth γ (record 20261127T133839Z; author's PC).**
- γ = 2.5e-4 reproduces revision 2 exactly (Q −3.678059e-10).
- γ = 6.25e-5: Q −4.168484e-11, Q/prediction 0.99872, Q/normal form on the same nodes 1.00525.
- Local exponent 2.5e-4 → 6.25e-5: **1.5707** (11/7 = 1.5714).

**Q/normal form on the same nodes did not tend to 1.** Over the four γ: 0.99177, 1.00016, 1.00420, 1.00525.
- The far rows converge row by row, roughly as γ^{1/2}.
- The cusp rows (σ̂ = −0.9 … +0.5) and row σ̂ = −2.8 approach a positive offset of 0.3–0.6 % of each row.
- At γ = 6.25e-5 the offset does not move with:
  - NPSI × 2 or N_GL × 2 (row 13: +0.00310 → +0.00310 / +0.00309 of the prediction);
  - NV_FAM × 2;
  - nt 6 → 12 (rows 8, 12, 13, 14: +0.00221/+0.00337/+0.00310/+0.00126 → +0.00222/+0.00337/+0.00311/+0.00126);
  - a shift of p_c by ±1e-6 (Q/nf ±4e-5).

**Cause: N′ was taken at finite q.** §6.5 takes N′ from the exact needle at the cusp at q = 0.0625. With the
per-decade needle of f68i_d2d, at (p_c, θ_c):

| q | 0.0625 | 0.044 | 0.031 | 0.0221 | 0.0156 | 0.011 | 0.0078 | 0.0055 | 0.0039 | 0.00276 |
|---|---|---|---|---|---|---|---|---|---|---|
| N′, ε 12 | 1.196329 | 1.194934 | 1.193948 | 1.193273 | 1.192787 | 1.192454 | 1.192239 | 1.192109 | 1.192055 | 1.192065 |
| N′, ε 20 | 1.326381 | 1.325594 | 1.325053 | 1.324701 | 1.324474 | 1.324359 | 1.324343 | 1.324423 | 1.324606 | 1.324917 |

- N′(q) = N′₀ + a q^b with b ≈ 1–1.5, a correction linear in q, i.e. ∝ c^{1/2}. This is the same order as the
  convergence of the far rows.
- At the smallest q, N′ turns up. The phase sits on the three-ray side of p_c (nray 3), so a residual σ ~ σ′ δp_c
  shows once c ~ σ². The fit therefore uses q ≥ 0.011 or q ≥ 0.0055.
- Extrapolated values:
  - ε 12: N′₀ = 1.19164–1.19172, so Ψ is higher by (N′(0.0625)/N′₀)^{9/7} = 1.0050 ± 0.0002, giving **Ψ(12) = 0.1206**.
  - ε 20: N′₀ = 1.32406–1.32426, factor 1.0022 ± 0.0002, giving **Ψ(20) = 0.06455**.
- The normal form on the nodes scales with Ψ (homogeneity: node layout and J_nf move together). So the corrected
  Q/normal form is the recorded one divided by 1.0050:

| γ | 0.004 | 0.001 | 0.00025 | 0.0000625 |
|---|---|---|---|---|
| Q / normal form (N′₀) | 0.9868 | 0.9952 | 0.9992 | **1.0003** |

- The step from one γ to the next shrinks by about half per factor 4 in γ. The coefficient C Ψ, with C not fitted and
  N′ taken in its limit, is reproduced to 0.03 % at the smallest γ.
- Q/prediction on these nodes (0.99872) is the product of the coarse-node quadrature of the patch (0.9935, the same for
  the exact needle and the normal form) and this ratio. Its closeness to 1 in §7.2 was partly that product.

**Consequences.**
- The Ψ column of §6.5 carries the same finite-q bias wherever the slopes of ln A / ln q differ from −1/2: +0.5 % at
  ε 12, +0.2 % at ε 20, smaller at ε ≥ 30 (slopes −0.500 to −0.501).
- The card takes N′ as the q → 0 extrapolation (q from 0.0625 to 0.0055, fit N′₀ + a q^b), with p_c refined enough that
  the upturn stays below the fitted range.
- The status of §7.2 item 2 becomes: exponent 11/7 to 0.04 % (1.5707), coefficient to 0.03 % at γ = 6.25e-5 (with N′₀),
  approached monotonically.

### 7.4 D2d revision 4: both ε at four γ, and p_c refined (28–30 Nov; f68i_d2d revision 4, md5 32ccc4d4)

**Runs (author's PC, 6 workers, the 30-row patch, γ = 0.004, 0.001, 0.00025, 6.25e-5):**
- ε 12: record diag/out/f68i_d2d_20261128T132843Z (21 120 s);
- ε 20: record diag/out/f68i_d2d_20261130T131208Z (19 443 s).
- Symmetry phases agree to 4e-8 relative at both ε.

| ε | γ | 0.004 | 0.001 | 0.00025 | 0.0000625 |
|---|---|---|---|---|---|
| 12 | Q / normal form, recorded | 0.99322 | 1.00065 | 1.00357 | 1.00464 |
| 12 | local exponent (to the next γ) | 1.5661 | 1.5693 | 1.5707 | |
| 20 | Q / normal form, recorded | 1.00235 | 1.00309 | 1.00317 | 1.00322 |
| 20 | local exponent (to the next γ) | 1.5709 | 1.5713 | 1.5714 | |

- The exponent tends to 11/7 = 1.57143 at both ε. At ε 20 it is reached to 4 digits at the last step.
- With the N′₀ factors of §7.3 (1.0050 / 1.0022), Q/nf would tend to about 1.0003 at ε 12 and 1.0010 at ε 20. The
  0.1 % at ε 20 is constant in γ, so it sits in Ψ(20), not in the γ law.

**p_c refined together with N′₀ (diag/f68i_d2d_pc.py, record diag/out/f68i_d2d_pc_20261130T135209Z; Claude's
container, 291 s).** The upturn of N′(q) at small q (§7.3) is the offset of p_c:
- On a grid p = p_c + dp, N′ is linear in dp at each q (to 2e-6 at ε 12, 1.5e-5 at ε 20 over dp −2e-6 … +4e-6).
- The point dp* at which N′(q) is regular down to q = 6.9e-4 (fit N′₀ + a q^b over the whole grid, residual ≤ 3e-6):

| ε | p_c (CUSPS) | p_c* | N′₀ | b | N′ of the records | Ψ factor (N′_code/N′₀)^{9/7} |
|---|---|---|---|---|---|---|
| 12 | 2.449046 | 2.449047219 (+1.22e-6) | 1.191493 ± 1e-6 | 0.982 | 1.1963 | 1.00519 |
| 20 | 4.3813227 | 4.381324837 (+2.14e-6) | 1.323544 ± 1e-6 | 0.983 | 1.3264 | 1.00278 |

- The fit on q ≥ 0.0055 or q ≥ 0.0011 gives the same N′₀ within 5e-6.
- The correction is linear in q (b ≈ 0.98), i.e. ∝ c^{1/2}.
- §7.3 extrapolated at the old p_c, through the onset of the upturn, and overestimated N′₀ (by 1.6e-4 at ε 12, 6e-4
  at ε 20).
- Ψ(12) = 0.12060, Ψ(20) = 0.06459.

**Corrected ratios** (Q/nf divided by the factor):

| ε | 0.004 | 0.001 | 0.00025 | 0.0000625 | limit (geometric steps) |
|---|---|---|---|---|---|
| 12 | 0.98809 | 0.99548 | 0.99839 | 0.99945 | ≈ 1.0001 |
| 20 | 0.99957 | 1.00031 | 1.00039 | 1.00044 | ≈ 1.0005 |

**Status of the cusp term after D2d.**
- Exponent: 11/7 at both ε (1.5707 and 1.5714 at the last step).
- Coefficient: C Ψ, with C not fitted and Ψ from the refined cusp constants, is reproduced to about 0.01 % at ε 12
  and 0.05 % at ε 20.
- The remaining 0.05 % at ε 20 is not attributed. Candidates:
  - σ′ and τ′ of §6.5, taken at finite q and not re-examined;
  - the patch, centred on the old p_c (a shift of 1e-6 moved Q/nf by 4e-5 at ε 12, §7.3).
- For the card: the cusp constants are taken at p_c* with N′ in the limit q → 0 (this section). The tolerance of the
  coefficient must cover the 0.05 % and the γ-convergence at the smallest γ used.

## 8. Beyond 4π²: which cusps lie on the first arrival (7 Dec 2026; Claude's workspace; development, decides nothing)

The sequence of decision 64 puts F6.8i after F8.7 (decision 68). F6.8j fixed the cusp term on π² < ε < 4π². The
question for an old field is what happens beyond 4π², where new caustics are born at p = 0.

**Ray counts on the symmetric line θ = −p/2** (diag/f68i_d2a.nrays, p = 0 … 10 in steps of 0.25):
- ε 11: 3 rays up to p ≈ 1.9, then 1;
- ε 30: 3 rays up to p ≈ 5.1, then 1;
- ε 45 (> 4π²): **5 rays at p = 0**, 3 from p = 0.25 to ≈ 5.6, then 1.

So a second symmetric cusp (5 → 3) is born at p = 0 at ε = 4π², as the first (3 → 1) was born at π².

**Which rays meet at each cusp** (f68f_1b_cut.rays at θ = −p/2; rays sorted by the action S, the first arrival is the
lowest S):

| ε, p | rays | S (sorted) |
|---|---|---|
| 45, 0 | 5 | 8.400, 8.400, 44.301, 44.301, 45.000 |
| 45, 0.1 | 5 | 8.395, 8.395, 43.617, 44.904, 45.075 |
| 45, 0.2 | 3 | 8.380, 8.380, 42.874 |
| 45, 5.4 | 3 | −6.180, −6.180, −6.020 |
| 60, 0.5 | 5 | 1.735, 1.735, 46.055, 57.822, 60.431 |
| 90, 0 | 7 | −14.128, −14.128, 56.157, 56.157, 89.985, 89.985, 90.000 |
| 90, 3 | 3 | −18.628, −18.628, 3.221 |
| 90, 6 | 3 | −32.128, −32.128, −32.080 |
| 90, 7 | 1 | −36.895 |

- **The new cusps (5 → 3, 7 → 5) join rays of high action.** The first arrival there is the outer mirror pair, 36 to
  70 units of S below them. The needle (first arrival) does not see these cusps, so they add no cusp term to the age
  term.
- **The first cusp (3 → 1 at p_c1) stays on the first arrival** at ε 45 and 90: just below p_c1 the mirror pair and
  the middle ray are within 0.05–0.16 of S of each other and merge.
- **Reading (development):** beyond 4π² the leading small-γ part of the optical age term is still one cusp pair per
  ε, at p_c1(ε) on the symmetric line, with the cusp law of F6.8j. Then the cusp part of the static response of an
  old field converges if and only if ∫^∞ ε^{−1/2} Ψ(ε) dε converges, i.e. if Ψ falls faster than ε^{−1/2}.
  F6.8j gave Ψ = 0.1614, 0.0775, 0.0521 at ε 11, 16, 30.
- **Limits:** only the symmetric line was searched. A cusp of the first arrival off the symmetric line, or on the line
  −p/2 + π, would add a term; D2c scans both symmetric lines, and the off-line phases need the cut-locus count
  (f68f_1b_cut over 128 phases). The cusp law beyond 4π² is not yet checked by the exact needle.

**Next (D5).** Ψ(ε) of the first cusp from π² to large ε (D2c and D2d_pc), its tail exponent, and the exact-needle
check of the cusp law at two ε beyond 4π². This is the core of a card F6.8i.

## 9. D5: Ψ(ε) of the first-arrival cusp, smoke (7 Dec 2026; diag/f68i_d5.py; Claude's workspace; development, decides nothing)

diag/f68i_d5.py does, per ε: the census on both symmetric lines (with the sorted actions below each change); for the
3 → 1 cusp the D2c geometry at Δ = 4D … D/8 (D = min(0.05, p_c/20)); σ′ by the two-point fit; τ′ extrapolated from
D/2, D/4, D/8 (Aitken with a fitted rate, the quadratic estimate reported); the exact needle N′(q) on 14 q down to
6.9e-4 at five p around p_c, p_c* and N′₀ by the fit N′₀ + a q^b; Ψ = 1/(σ′ τ′ N′₀^{9/7}); the cut loci at p_c/2 last.

**Control ε = 30** (record diag/out/f68i_d5_20261207T035155Z, smoke grid p 4 … 7, before the Aitken revision): against
F6.8j p_c* −6.5e-10, σ′ −3.5e-5, τ′ −4.8e-5, N′₀ +3.6e-7, Ψ +8.8e-5 (relative). τ′(Δ) converges linearly (rate 0.995);
the Aitken estimate 5.29529 (−5.4e-5 against F6.8j). Four guides (0, 3, 8, 12) agree on N′(q) within 7e-8 at every q.

**ε = 140: the census p_c is off the cusp by 1.6e-4, and the first smoke put the needle on the wrong side.**
- σ/Δ drifts at small Δ (−3.441 at Δ 0.2 to −3.528 at Δ 0.00625): σ = σ′(Δ + d) with d = +1.6e-4 (sig_fit). The
  bisection of the ray count (B.N_V = 6400) stops 1.6e-4 below the cusp at ε 140 (2e-5 at ε 70, 3e-5 at ε 100,
  4e-7 at ε 30). The cusp lies at p_c + d.
- The first revision of d5 centred the needle at p_c − d (sign error), 3.2e-4 from the cusp. There, and at the
  census p_c, N′(q) rises without a plateau and depends on the guide rays below q ≈ 0.01 (scratch runs). These
  tables are off the cusp and are withdrawn.
- **At p_c + d = 6.2400453** (scratch run, guides 0, 3, 8, 12):

  | q | 0.0625 | 0.0221 | 0.0078 | 0.0055 | 0.0039 | 0.00276 | 0.00138 | 0.00069 |
  |---|---|---|---|---|---|---|---|---|
  | guide 0 | 3.2596 | 3.3266 | 3.3524 | 3.3565 | 3.3589 | 3.3595 | 3.3504 | 3.2998 |
  | guide 12 | 3.2590 | 3.3262 | 3.3521 | 3.3560 | 3.3575 | 3.3558 | 3.3395 | 3.3156 |
  | spread (0, 3, 8, 12) | 2e-4 | 1e-4 | 6e-4 | 1.0e-3 | 2.0e-3 | 4.2e-3 | 1.7e-2 | 6.1e-2 |

  N′ approaches a plateau near 3.36 by q ≈ 0.004. Below q ≈ 0.003 the needle depends on the guide rays (a quadrature
  limit at large ε, not seen at ε 30, where the guides agree within 7e-8).
- τ′ extrapolated in the true distance x = Δ + d with τ′(x) = τ′ + c x^α through the three smallest Δ: τ′ = 1.8697,
  α = 0.93 (nominal Δ: 1.8715). The earlier "unconverged τ′" at ε 140 was in part the offset d.
- Final smoke of the revised script (census and geometry live, needle with the corrected centre; scratch): p_c* =
  6.240043070, σ′ 3.43935, τ′ 1.86967 (quadratic 1.87429), N′₀ 3.37291 ± 1.1e-4 (7 trusted q, down to 0.0078;
  b 0.874), **Ψ(140) = 0.03258**. Local exponent from Ψ(100) ≈ 0.0364 (d2c level): ≈ 0.33. Not a result; the PC
  run recomputes every ε with the same code.
- The control ε 30 with the final code: p_c* −3.3e-9, σ′ −3.5e-5, τ′ −5.4e-5, N′₀ +2.0e-6, Ψ +9.2e-5 against F6.8j.

**Revision of diag/f68i_d5.py after the smoke:**
- the needle is centred at p_c + d (sign corrected);
- τ′ is extrapolated in x = Δ + d by the power fit (linear and quadratic in x reported);
- N′(q) at the centre with guides 0, 3, 8, 12; only the q where they agree within 1e-3 (from the largest q down)
  enter the fit; with fewer than 6 such q no Ψ is given; the tail slope d ln N′/d ln q on the trusted q is reported;
- the cut-locus count is done last (> 80 min at ε 140 without finishing) and can be skipped (--no-loci).

## 10. D5 on the author's PC: Ψ(ε) on 30 … 140, and where the tool stops (8 Dec 2026; development, decides nothing)

Run: `python -m diag.f68i_d5 --eps 30,50,70,100,140,200,280,400 --no-loci --workers 8`, code md5 fc66b4e5, 11 546 s;
record diag/out/f68i_d5_20261208T093536Z.txt (.json). An earlier run with the cut loci was stopped after 15 h (the
loci at ε 50 alone took about 11 h; ε 30: 1 locus at p_c/2, on the symmetric line).

**Ψ of the first-arrival cusp, where the instruments of the script hold:**

| ε | p_c* | σ′ | τ′ (rate) | N′₀ (trusted q) | Ψ | a from the previous ε |
|---|---|---|---|---|---|---|
| 30 | 5.202346195 | 2.20198 | 5.29529 (0.995) | 1.472559 (14/14) | 0.052144 | — |
| 50 | 5.811681318 | 2.62198 | 4.22102 (0.992) | 1.762848 (14/14) | 0.043590 | 0.351 |
| 70 | 6.038334303 | 2.87998 | 3.44553 (0.986) | 2.067275 (14/14) | 0.039613 | 0.284 |
| 100 | 6.175286540 | 3.15929 | 2.61194 (0.970) | 2.573616 (14/14) | 0.035942 | 0.273 |
| 140 | 6.240043070 | 3.43935 | 1.86967 (0.932) | 3.372912 (7/14) | 0.032576 | 0.292 |

- Control ε 30 against F6.8j: p_c* −3.3e-9, σ′ −3.5e-5, τ′ −5.4e-5, N′₀ +1.9e-6, Ψ +9.2e-5.
- The quadratic τ′ changes Ψ by at most 2.5e-3 (ε 140).
- The local exponent settles near 0.28–0.29 from ε 50 to 140, with no sign of a rise towards 1/2. Within this range
  Ψ ∝ ε^(−0.29) and ∫^E ε^(−1/2) Ψ dε grows like E^(0.21). This is the order ∫ dε lim_{γ→0} (decision 70, point 5)
  and holds only on ε ≤ 140.

**Where the tool stops (decision 70, point 4: nothing beyond is extrapolated).**
- ε 200: the census p_c is good (σ/Δ flat at −3.760), but τ′(Δ) is still falling fast at Δ 0.006 (3.47 → 1.33 over
  Δ 0.2 … 0.006) and the third gap meets the normal form only at the smallest Δ (w/pred 1.14 → 1.004). The guides
  disagree by 40–80 % at every q, from q = 0.0625 down. No Ψ.
- ε 280: σ/Δ runs from −4.19 to −7.28: the census p_c is off by about 5e-3. The guides disagree by 120–230 %. No Ψ.
- ε 400: the ray counts on the symmetric line jump between 9, 11 and 13 at p < 3.3 (the census itself is not
  resolved there); σ/Δ −4.52 → −5.89; guides 30–160 %. No Ψ.
- **Reading:** the normal-form window of the cusp shrinks with ε: at ε 30 τ′(Δ) is linear from Δ 0.2; at ε 200 the
  third gap reaches its normal-form value only at Δ ≈ 0.006. With σ ~ γ^{4/7}, a fixed γ stays inside the window only
  up to some ε_max(γ). This is the mechanism by which the two orders of limits can differ.
- **The needle at ε ≥ 200 fails at every q**, not only at small q. The cause is not identified (candidates: the rays
  of the 7 → 3 and 9 → 7 cusps, the guide brackets, the window c). Any use of ε ≥ 200 needs a separately verified
  method.

**Consequence for card F6.8i (decision 70).**
- The judged quantity is lim_{γ→0} ∫ dε at fixed γ, of the whole contribution (the needle integrated over the plane).
- The reachable range is set by an instrument check per (γ, ε), not assumed. On the present tools it ends below
  ε 200.
- The Ψ tail above (ε ≤ 140) is reported beside it as the other order of limits.

## 11. D6: why the needle failed at ε ≥ 200, and the repair (8 Dec 2026; diag/f68i_d6.py; Claude's workspace; development, decides nothing)

**Cause 1: too few rays per family.** At ε 200 (census p_c 6.2695942, θ = −p/2) the lower envelope of the action from
families of NV_FAM = 8001 rays has errors of 2.5e-5 (guide 0) and 1.8e-3 (guide 8): min Φ < 0, comparable with
c = q²/2. That is why the guides disagreed at every q. With 32001 rays the error is ~1e-9; with 64001 and 128001 it is
0 and N′ converges (q 0.00098: 10.3406, 10.3415, 10.3424 for 64001 guide 0 / 64001 guide 8 / 128001; raw units, see
below). f68f_1b_exact.family keeps the whole RK trajectory ((N_RK + 1) × 7 × N_V; 3.6 GB at 32001), so
diag/f68i_d6.family keeps only the RK steps used by the interpolation at the 24 nodes; it is bitwise identical to
f68f_1b_exact.family (checked at ε 50, forward and backward). f68f_1b_exact and f68i_d2d are not changed.

**Cause 2 (ε 400): no coverage near the ray.** The backward family is exponentially sensitive at large ε
(dψ/dv ≈ −2e3 at mid nodes at ε 400). On a uniform grid of slopes the branch through the ray is cut into pieces shorter
than two rays, and the envelope has a hole at the ray itself ("window outside the families" at 32001, 64001 and 128001
rays). d6 adds around the slope of each stationary ray (ψ′(0) forward, ψ′(1) backward) a cluster of 2 × 4000 slopes at
offsets 1e-12 … 1 (dense=True). With it, Φ ≥ 0 within ±4W of the ray at every node at ε 400. The far window still has
envelope errors (min Φ −4.8e-5), and the census p_c at ε 280 and 400 is off (§10). ε ≥ 280 is not usable yet.

**Units.** d6.nprime returns A c^{1/4}; D5 and F6.8j divide it by 4^{1/4} B_Q = 2.1190. In the units of D5:

| ε | p | q 0.0625 | 0.0099 | 0.0016 | 0.001 | nv 64001 against D5 (nv 8001) |
|---|---|---|---|---|---|---|
| 50 | 5.811681318 | 1.75780 | 1.76203 | 1.76271 | 1.76277 | equal to 1e-5 at q ≥ 1e-3 |
| 100 | 6.175286540 | 2.53624 | 2.56724 | 2.57256 | 2.57304 | equal to 1e-5 at q ≥ 1e-3 |
| 140 | 6.240043070 | 3.25984 | 3.35064 | 3.37968 | 3.39016 | equal where D5 trusted q (≥ 0.0078) |
| 200 | 6.2695959 | 4.48325 | 4.79442 | 4.85505 | 4.85867 | D5: no q trusted |

- **D5 stands on ε ≤ 140.** Its families were fine there; the guide check was a valid instrument on that range.
- At ε 200, the guides 0 and 8 agree to 1e-4 at q ≥ 1e-3. N′ reaches about 4.86 near q 6e-4 and then drifts (p offset
  or accuracy; the guides part below q 1e-3).
- **Rough Ψ(200)** (not a result): σ′ 3.7606 (σ/Δ flat, d ≈ +1.7e-6), τ′ ≈ 1.18 (three-point power fit of the D5 rows,
  rate ≈ 0.8, not converged), N′₀ ≈ 4.86: Ψ ≈ 0.030, local exponent 140 → 200 ≈ 0.28. The trend of §10 continues.
- The approach of N′(q) to its plateau slows with ε: the variation over q 0.0625 → 0.001 is 0.3 % at ε 50, 1.5 % at
  100, 4 % at 140, 8 % at 200. The q below which the cusp normal form holds shrinks with ε, but gradually.

**Next.** A revision of D5 with d6 needles (nv by ε, dense clusters), the census at higher resolution and p_c refined
from the σ fit, to reach ε 280 and 400; and the fixed-γ patch integral Q(γ, ε) (decision 70) with the d6 needle.

## 12. The cusp constants along ε: two scaling relations (8 Dec 2026; from the D5 record and §11; development, decides nothing)

From the D5 record (diag/out/f68i_d5_20261208T093536Z, ε 30 … 140) and the rough ε 200 values of §11 (σ′ 3.7606,
τ′ 1.1817 from the three-point power fit, N′₀ ≈ 4.86):

| ε | σ′ | σ′/ε^{1/4} − 1 | τ′ | N′₀ | τ′N′₀^{5/4} | Ψ | Ψσ′ |
|---|---|---|---|---|---|---|---|
| 30 | 2.20198 | −5.9e-2 | 5.29529 | 1.472559 | 8.590 | 0.052144 | 0.1148 |
| 50 | 2.62198 | −1.4e-2 | 4.22102 | 1.762848 | 8.574 | 0.043590 | 0.1143 |
| 70 | 2.87998 | −4.3e-3 | 3.44553 | 2.067275 | 8.541 | 0.039613 | 0.1141 |
| 100 | 3.15929 | −9.4e-4 | 2.61194 | 2.573616 | 8.514 | 0.035942 | 0.1136 |
| 140 | 3.43935 | −1.3e-4 | 1.86967 | 3.372912 | 8.546 | 0.032576 | 0.1120 |
| 200 | 3.7606 | −8e-7 | 1.1817 | ≈ 4.86 | ≈ 8.53 | ≈ 0.0295 | ≈ 0.111 |

1. **σ′ → ε^{1/4}, with coefficient 1.** The deviation falls roughly as e^{−0.9√ε} (local slope of ln|σ′/ε^{1/4} − 1|
   against √ε: −0.90, −0.90, −0.93, −1.09). The local exponent d ln σ′/d ln ε is 0.342, 0.279, 0.260, 0.252, 0.250 on
   30 … 200, and 0.250, 0.250 on 200 → 280 → 400 (σ′ is read from the σ fit, which stays usable there). An exact
   coefficient 1 and exponentially small corrections suggest an analytic origin in the deep-well limit of the
   pendulum (frequency √ε). Not derived.
2. **τ′ N′₀^{5/4} ≈ 8.55, constant within ±0.5 %** while τ′ falls by a factor 4.5 and N′₀ grows by 3.3 (local
   d ln N′/d ln τ′: −0.794, −0.785, −0.791, −0.809, −0.796). τ′ and N′₀ are then not independent constants of the
   cusp; the needle compensates the fall of τ′. Probably an identity of the normal-form parametrisation (how D2c
   defines τ′ and how the needle measures the quartic coefficient), not checked.
3. **Hence Ψ = 1/(σ′τ′N′₀^{9/7}) ≈ 1/(8.55 σ′ N′₀^{1/28})**: the ε-dependence of Ψ is carried by σ′, with a weak
   factor N′₀^{−1/28}. Asymptotically Ψ ≈ 0.117 ε^{−1/4} N′₀^{−1/28}, and the local exponent is
   1/4 + (1/28) d ln N′₀/d ln ε (≈ 0.25 + 0.03 at ε 140, as measured: 0.29).
4. **[Withdrawn in §13: τ′ = 4√2 ε^{3/8} e^{−√ε/4} > 0 for all ε; there is no degeneration near ε 300.]**
   **τ′ falls by about 2.2 per e-fold of ε** (dτ′/d ln ε = −2.1, −2.3, −2.3, −2.2, −1.9). The normal-form window of
   τ′ (the Δ where τ′(Δ) is within 1 % of τ′) shrinks fast: 0.046, 0.019, 0.0095, 0.0038, 0.0012, 0.00017 on
   30 … 200, roughly ∝ τ′^{3.7}. **If τ′ kept this trend it would vanish near ε ≈ 300**: a degeneration of the cusp
   (the linear unfolding term along θ vanishing). This is a trend, not a result (decision 70, point 4): the census
   and the needle are not usable at ε ≥ 280 yet, and the D5 rows there (τ′ 0.60, 0.20) are not trusted.

**What it means for F6.8i (development reading).**
- With γ → 0 first, the tail is Ψ ∝ ε^{−1/4} up to the weak N′ factor, so ∫ ε^{−1/2}Ψ dε grows like ε^{1/4}: no
  static limit in this order, **as long as the cusp keeps its form**.
- The cusp may not keep its form: the window shrinks like τ′^{3.7}, and τ′ may vanish at a finite ε*. At fixed γ
  the cusp law then stops at ε_max(γ) < ε*, and near ε* a higher singularity takes over. Which order of limits
  describes the physical response is what D7 (fixed γ, running on the author's PC from 8 Dec 12:26) measures.
- Two analytic targets follow: σ′ = ε^{1/4} (the deep-well limit) and the relation τ′N′^{5/4} = const. If both are
  derived, Ψ(ε) is known analytically for all ε below the degeneration, and the γ → 0 tail needs no extrapolation.

## 13. The cusp at large ε is a kink: an analytic model, checked against the exact rays (8 Dec 2026; development, decides nothing)

**Setting.** With φ = ps + θ + ψ the ray equation is the pendulum φ″ = −ε sin φ, φ(0) = θ, φ(1) = p + θ, and the
action of the families is S = ∫ (½ψ′² + ε cos φ) ds. (½ψ′² = ½φ′² − pφ′ + p²/2; the middle term integrates to a
constant at fixed ends.) cos φ is lowest at φ = ±π, the unstable points of the pendulum. Near p = 2π on the symmetric
line θ = −p/2 the ends sit at φ(0) = −π + δ, φ(1) = π − δ with δ = π − p/2 small, and the first-arrival ray stays near
−π, crosses once, and stays near +π: a sine-Gordon kink φ_k = −π + 4 arctan e^{√ε(s − s₀)}, rate √ε.

**Collective coordinate.** Near each end the ray is linear, u″ = εu (u = φ ± π), with u = δ at the end and the kink
tail 4e^{−√ε|s − s₀|} inside. Matching to first order (the boundary term ½uu′ at the end, plus the first variation of
the kink action under the decaying mode, −u′δu at the matching point) gives per end −8√ε δ e^{−√ε d} + 16√ε e^{−2√ε d},
with d the distance from the kink to that end. With x = s₀ − ½ and θ = −p/2 + t (ends δ ± t):

    S(x) = S₀ − 16√ε e^{−√ε/2} [δ cosh(√ε x) − t sinh(√ε x)] + 32√ε e^{−√ε} cosh(2√ε x).

**Consequences** (expansion in x; normal form a⁴/4 + σa²/2 + τa):
- the symmetric ray loses stability at δ_c = 8 e^{−√ε/2}: **p_c = 2π − 16 e^{−√ε/2}**;
- a₄ = 16 ε^{5/2} e^{−√ε}, a₂ = −2 ε^{3/2} e^{−√ε/2} Δ (Δ = p_c − p), a₁ = 16 ε e^{−√ε/2} t;
- **σ′ = ε^{1/4}** and **τ′ = 4√2 ε^{3/8} e^{−√ε/4}** (σ from gap = σ²/4, τ = a₁(4a₄)^{−1/4}, as D2c defines them).

**Check against the exact rays** (D5 record; p_c* = census p_c + d):

| ε | p_c* | model p_c | σ′ | model ε^{1/4} | τ′ (D5) | model τ′ | third gap, model/exact over Δ 0.2 … 0.006 |
|---|---|---|---|---|---|---|---|
| 30 | 5.2023447 | 5.2486256 | 2.20198 | 2.34035 | 5.2953 | 5.1501 | 1.140 … 1.130 |
| 50 | 5.8116802 | 5.8168942 | 2.62198 | 2.65915 | 4.2210 | 4.1875 | 1.032 … 1.028 |
| 70 | 6.0383333 | 6.0392156 | 2.87998 | 2.89251 | 3.4455 | 3.4363 | 1.011 … 1.009 |
| 100 | 6.1752856 | 6.1753782 | 3.15929 | 3.16228 | 2.6119 | 2.6112 | 1.0029 … 1.0017 |
| 140 | 6.2400453 | 6.2400533 | 3.43935 | 3.43979 | 1.8697 | 1.8738 | 1.0008 … 1.0001 |
| 200 | 6.2695948 | 6.2695961 | 3.76074 | 3.76060 | 1.1817* | 1.2023 | 1.0001 … 0.9997 (Δ ≤ 0.1) |
| 280 | 6.2794639 | 6.2794652 | 4.09088 | 4.09062 | 0.60* | 0.7136 | 0.9999 … 0.9998 (Δ ≤ 0.025) |
| 400 | 6.2824575 | 6.2824589 | 4.47246 | 4.47214 | 0.20* | 0.3605 | 0.96 at Δ 0.006 |

(* τ′ from the power fit of D5 rows that are not converged; the model is the better value there.)
- The corrections fall from 13 % at ε 30 to 1e-4 at ε 140 and 200. p_c is right to 1.4e-6 even at ε 280 and 400,
  where the census was unusable: there the census p_c was wrong, not the cusp.
- The model is not limited to the normal form: the full cosh form gives the third gap over Δ 0.006 … 0.2 to 1e-4 at
  ε 140 and 200, where the normal form is off by up to 14 %. At ε 280 and 400 the larger Δ meet other rays (the
  7 → 3 and 9 → 7 cusps), outside the one-kink model.

**What follows.**
- **The window.** The normal form needs εx² ≪ 1 at the minima, i.e. **Δ ≪ 2π − p_c = 16 e^{−√ε/2}**. The window of
  the cusp law shrinks exponentially in √ε. At fixed γ the patch scale is σ ~ γ^{4/7}, Δ ~ γ^{4/7} ε^{−1/4}; the cusp
  law at fixed γ then ends near √ε_max ≈ 2 ln 16 + (8/7) ln(1/γ) − ½ ln ε, i.e. ε_max ≈ 125 at γ 1e-3 and ≈ 200 at
  6.25e-5 (order of magnitude: "≪" read as equality). D7 on the PC measures this directly.
- **§12 point 4 is withdrawn:** τ′ decays as e^{−√ε/4} and never vanishes.
- **Ψ in the γ → 0 order.** σ′ = ε^{1/4} is now derived. With the empirical τ′N′₀^{5/4} ≈ 8.55 (not derived),
  Ψ ≈ τ′^{1/35}/(9.09 σ′) ∝ ε^{−1/4 + 3/280} e^{−√ε/140}. That integral would converge, but only over ε ~ 10⁴ … 10⁵,
  and it rests on a relation that is not derived. Not a result.
- **A route beyond the tools.** For ε ≳ 100 the cusp region is one kink with an exponentially weak interaction with
  the ends. The age term at fixed γ can be computed in this model (the kink coordinate with the full cosh form, and
  the transverse modes Gaussian) for any ε, and checked against the exact needle where both work (D7, ε 100 … 200).
  That is the "separately verified method" that decision 70 (point 4) asks for before anything is said beyond ε 200.
  Next step D8.

**D7 control (8 Dec, Claude's workspace, 6454 s, record diag/out/f68i_d7_20261208T124804Z):** ε 30, γ 0.001 with the
frozen F6.8j constants: Q = −1.406012e-9 against −1.4060198e-9 of the F6.8j record (−5.6e-6 relative), Q/Q_nf 1.000110
against 1.000115, Q_nf identical. The small difference comes from the needle window: F6.8j builds one needle for its
four γ (c_max = 0.004 × 16), D7 one per γ. The D7 machinery reproduces F6.8j.

## 14. N′₀ from the kink, and the γ → 0 tail of Ψ (8 Dec 2026; development, decides nothing)

**N′₀.** At the cusp (a₂ = a₁ = 0) the soft direction of the needle is the kink position x, with V(x) ≈ a₄x⁴; the
transverse modes are stiff (rate √ε), so for c → 0 the needle is the quartic valley carried along the path family:
Φ(s, ψ) ≈ a₄ [(ψ − ψ₀(s))/κ(s)]⁴ with κ = ∂ψ/∂x = φ_k′(s). With A(c) = 32√2/(4πc²) ∫ds √(s(1−s)) ∫dψ (c − Φ)^{3/2}
(f68i_d2d.Needle.A):

    A = 8√2 B_Q c^{−1/4} a₄^{−1/4} ∫ds √(s(1−s)) |φ_k′|/π,   ∫ |φ_k′| ds = 2π at s ≈ ½,

so in the units of D5 (A c^{1/4}/(4^{1/4} B_Q)) **N′₀ = 8 a₄^{−1/4} = 4 ε^{−5/8} e^{√ε/4}**.

| ε | N′₀ (exact) | model | model/exact − 1 | × ε |
|---|---|---|---|---|
| 30 | 1.472559 | 1.8773 | 0.275 | 8.2 |
| 50 | 1.762848 | 2.0321 | 0.153 | 7.6 |
| 70 | 2.067275 | 2.2765 | 0.101 | 7.1 |
| 100 | 2.573616 | 2.7403 | 0.065 | 6.5 |
| 140 | 3.372912 | 3.5107 | 0.041 | 5.7 |
| 200 | ≈ 4.86 | 5.0047 | 0.030 | 6.0 |

The leading form holds with a correction of about 6/ε (not derived). The empirical τ′N′₀^{5/4} ≈ 8.55 of §12 is a
coincidence: in the model τ′N′₀^{5/4} = 32 ε^{−13/32} e^{√ε/16}, which has its minimum at √ε = 13 (ε ≈ 170), flat over
the range of D5.

**Ψ at large ε.** With σ′ = ε^{1/4}, τ′ = 4√2 ε^{3/8} e^{−√ε/4} and N′₀ = 4 ε^{−5/8} e^{√ε/4}:

    Ψ = 1/(σ′ τ′ N′₀^{9/7}) → 0.0297 ε^{5/28} e^{−√ε/14}   (leading order; −8 %, −5 %, −5 % at ε 100, 140, 200).

- The local exponent of this form is 0.21 (100 → 140), 0.28 (140 → 200), 0.37 (200 → 280), 0.48 (280 → 400) and
  0.73 (400 → 1000). Measured: 0.27 and ≈ 0.28. **The exponent rises**: the plateau near 0.28 seen in D5 is a
  stretch of a curve that goes through 1/2 near ε ≈ 450.
- Then ∫ ε^{−1/2} Ψ dε **converges** in the order γ → 0 first: the factor e^{−√ε/14} wins. In the leading form 57 % of
  the integral lies above ε 200, 20 % above 1000, 0.2 % above 10⁴.
- **This reverses the development reading of §10–§12** ("no static limit in this order"). It rests on the kink model,
  checked against the exact rays to 1e-4 (p_c, σ′, τ′, third gap) and against the exact needle to 6/ε (N′₀), on
  ε ≤ 200. Above 200 it is the model's prediction, not a measurement; decision 70 (point 4) requires the model's own
  check before it is used there. Not a result.

**For card F6.8i.** The two orders of limits (decision 70, point 5) now have concrete forms:
- γ → 0 first: ∫ ε^{−1/2} Ψ dε, Ψ from the kink model above ε ~ 200 — converges, most weight on 100 … 1000;
- fixed γ: the cusp law holds up to ε_max(γ) ~ 125 … 200 for γ 1e-3 … 6.25e-5 (§13 estimate; D7 on the PC measures
  it), and beyond it the age term is the kink model at finite γ (D8).
If the fixed-γ response also converges, the static response of an old field exists, but its weight comes from ages
where the cusp is a kink, i.e. from ε ≫ the range of the exact tools. The model is then the instrument, and the card
must check it against the exact needle on ε 100 … 200 before using it.

## 15. D7 at ε 200: why every guide refused, and the repair (8 Dec 2026; development, decides nothing)

**The PC run** (`--eps 50,70,100,140,200`, started 8 Dec 12:26) refused the first eight rows at ε 200, γ 1e-3
("every guide refused", rows 0 … 7, p 6.2195 … 6.2573, about one hour each). It was stopped at 17:00 and restarted
with `--eps 50,70,100,140`.

**Diagnosis** (ε 200, p 6.2271126, θ 3.1712805, γ 1e-3; Δ = p_c − p = 0.043, three rays with gaps 0.0025 and 0.0077):
- uniform families (64001 rays): the envelope error min Φ is −3e-5 … −7e-5, and the window cannot close
  ("Φ ≤ c at the edge after widening 12 times");
- with the dense slope clusters (§11) min Φ = 0 and A(c) agrees between the guides to 1e-6 down to c ~ 1e-5, but
  J still differs by 6 % between guides 0, 3 and 8 (−1.856e-7, −1.975e-7, −1.880e-7): below c ~ 1e-6, A differs by
  1e-4 … 1e-3. One ψ window spans all three rays, which lie several W apart. At small c that leaves too few of the
  16001 points across each needle.
- **Repair:** f68i_d6.Needle(split=True) uses one ψ window per ray (and per guide ray), merged where they overlap,
  each widened on its own. With dense + split, A(c) agrees between the three guides to 2e-7 at every c from 0.016
  down to 1.6e-7. f68i_d7 uses dense + split from ε 200 on (f68i_d7.repaired).

**ε 140 with the old needle (the running PC run).** Row 0 at γ 1e-3 (Δ 0.061, three rays): J −9.53995e-3 (guide 0)
and −9.53863e-3 (guide 3) against −9.54038e-3 with dense + split (both guides within 4e-8 of each other). The old
needle errs by 5e-5 relative at guide 0. That is small against the 1e-3 the development map needs, but it is a
systematic error: ε 140 of the PC run is accepted with this caveat.

**Check of the repaired D7 at ε 200** (row 0, γ 1e-3, p 6.2195185, Δ 0.050, three τ nodes of 60, nv 64001):
J −9.92403751e-3 / −9.92403765e-3 (guide 0 / 3; three rays), −5.16585e-9 / −5.16909e-9 (one ray; difference 3e-12,
below the floor of J), −1.996748e-9 / −1.996842e-9 (one ray). No refusal. 55 … 110 s per phase, about 1.3 h per row:
ε 200 at three γ is about 15 h on 8 workers.

## 16. The first PC run of D7 is contaminated; D7 v2 (9 Dec 2026; development, decides nothing)

**What was seen.** The PC run of 8 Dec (ε 50, 70, 100, 140; started 17:00, restarted with 10 workers) had 122 rows
cached on 9 Dec 15:15 (ε 140 complete, ε 100 at γ 1e-3 complete). Summed on the cache: Q/Q_nf = −25085, 41.1 and 1.172
at ε 140 for γ 1e-3, 2.5e-4, 6.25e-5, and 39.3 at ε 100, γ 1e-3, while R_nf = 0.9935 throughout. The large values come
from the rows at the edges of the patch (Δ = ±0.04 … 0.06) at phases far from the symmetric line (τ ≈ 0.5 … 0.9 in
normal-form units, one ray), where J_nf ~ 1e-13 but the exact J was 1e-3 … 0.14, and min Φ reached −3e-3.

**Diagnosis.** ε 140, row 1 (p 6.1884819, θ 3.5804573, γ 1e-3, one ray): J = +7.88e-2 (guide 0) and −3.87e-10
(guide 3) with the uniform families of 32001 rays, against −1.913e-10 for both guides with the dense clusters (and
the same with 64001). The uniform families miss the branch through the ray at these phases, and guide 0 can give a
needle that is wrong even where min Φ = 0. §15 had checked only the phase on the symmetric line (row 0, τ[0]).

**D7 v2.** Dense clusters and one window per ray at every ε (f68i_d7.repaired); 8001 rays to ε 70, 32001 to 140,
64001 at 200; per row, the phase with the largest |J| is computed again with a second guide and the relative
difference is reported ("guide check"). Checks at the patch edge (row 1, first and last τ, γ 1e-3):
ε 50: −1.0721099e-2 for 8001 and 32001 rays, both guides; +7.856e-11 … +7.861e-11 at the far phase.
ε 100: −9.3412781e-3 for 32001 and 128001, both guides; +4.066e-11 … +4.076e-11 at the far phase (spread 1e-14,
the floor of J).

**Consequence.** The cached rows of the first run are discarded (their code key differs from v2, so they are not
reused). The ε 30 control of §14 was made with the old needle; whether v2 reproduces it is checked on two rows.

**v2 against the ε 30 control** (rows 15 and 0 of the F6.8j layout, γ 1e-3): row sums −2.25950324e-2 / −1.81287962e-2
against −2.25950325e-2 / −1.81287944e-2 of the old needle (largest |ΔJ| 6e-11 and 7e-10); guide checks 2.4e-10 and
1.2e-9. v2 reproduces the control.

**Layout.** f68i_d7 takes --ns and --nt (Gauss points per σ and τ segment; F6.8j: 3 and 6, 1470 phases at
ε 140). For the development map ns 2, nt 3 (489 phases) was chosen on the claim that Q/Q_nf on the same nodes is
insensitive to the layout. **That claim was wrong (§17)**. Smoke ε 50, row 0: 30 phases, 834 s on one core.

## 17. The coarse layout cannot give Q; the window seen phase by phase (10 Dec 2026; development, decides nothing)

**The layout.** Q is small mostly through the area element (the Jacobian of the patch ~ γ^{10/7}), not through a
cancellation of the J values; but J changes sign across the patch (along the fold line and between the rows on either
side of the cusp), and coarse Gauss nodes misplace these structures. The normal form alone, summed on the layouts, gives Q_nf/prediction = 6.909 (ns 2, nt 3), 1.127 (2, 4) and 0.991 (3, 6, the F6.8j
layout) at ε 200, the same at ε 140 and 50. The exact Q and Q_nf leave different residues of the cancellation, so
Q/Q_nf on a coarse layout means nothing: at ε 200, γ 1e-3 it came out −20.1. Only the F6.8j layout (3, 6) gives Q.
The claim of §16 that the ratio is insensitive to the layout is withdrawn; it had not been checked.

**What the run does give: J against J_nf phase by phase.** The second PC run (v2, ns 2, nt 3, started 9 Dec ~17:00)
had ε 200 complete at γ 1e-3 and 13 of 20 rows at 2.5e-4 on 10 Dec 06:50 (6000–9000 s per row). Median of
J/J_nf over the phases of each row (phases with |J_nf| below 1e-6 of the row maximum left out):

| Δ = p_c − p | +0.048 | +0.029 | +0.015 | +0.0071 | +0.0026 | +0.0007 | −0.0007 | −0.0026 | −0.0071 | −0.015 | −0.029 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| γ 1e-3 | 2.59 | 1.69 | 1.22 | 1.029 | 1.034 | 1.065 | 1.090 | 1.140 | 1.33 | 1.85 | 1.01 |
| Δ (γ 2.5e-4 rows) | +0.022 | +0.013 | +0.0066 | +0.0032 | +0.0012 | +0.0003 | −0.0003 | −0.0012 | −0.0020 | | |
| γ 2.5e-4 | 1.57 | 1.26 | 1.063 | 0.963 | 0.981 | 1.018 | 1.039 | 1.052 | 1.093 | | |

(Single phases spread much more, up to factors of 10 … 6000 at the edge of the patch, where J_nf is tiny.)
- At ε 200 the normal form misses the exact J by 3 … 9 % even at the centre of the patch for γ 1e-3, and by
  2 … 4 % for 2.5e-4; at the edges of the patch by tens of per cent. **The cusp law at fixed γ does not hold at
  ε 200 for γ ≥ 2.5e-4**, as §13 estimated (ε_max ≈ 125 at γ 1e-3).
- The guide checks of v2 stayed at ≤ 1.7e-4 and min Φ = 0: the exact J is trustworthy; the disagreement is physical
  (the kink beyond its normal form), not numerical.

**Plan.**
- The run continues to give the same phase-by-phase map at ε 140, 100, 70, 50 and γ 6.25e-5 at ε 200: where, for
  each γ, J/J_nf → 1. That is the window, measured.
- Q at fixed γ beyond the window needs the F6.8j layout, and the exact needle at ε ≥ 140 costs 100 … 300 s per
  phase: about 1.3e6 s for one (ε 200, γ) with 1470 phases. Not feasible on that scale.
- **D8**: J from the kink model, Eq. (S(x)) of §13 with Gaussian transverse modes, for every phase of the full
  layout; checked phase by phase against these exact J values (about 800 at ε 200 alone); then Q(γ, ε) from the
  model on the F6.8j layout.

**Cost, and a cheaper family that does not work.** On Claude's workspace one exact phase at ε 200 (dense, split) costs
52 … 72 s; on the author's PC the v2 run took 230 … 345 s per phase with 10 workers, five times more. A likely cause
is that every worker's numpy uses several BLAS threads (oversubscription); the next run sets OMP_NUM_THREADS,
MKL_NUM_THREADS and OPENBLAS_NUM_THREADS to 1. Fewer uniform rays (1001 or 4001 plus the dense clusters) are not
safe: at ε 200, row 0, τ 3.15e-2 they give a refusal or J = −1.04e-4 against −5.53e-9 with 64001. At 60 s per
phase, the F6.8j layout (1470 phases) costs about 2.5 h per (ε, γ) on 10 workers: Q at fixed γ with the exact
needle is feasible on ε ≤ 200 after all. D8 (the kink model) is then needed only beyond ε 200, for the tail.

## 18. First full-layout D7 value: ε 100, γ 1e-3 (10 Dec 2026; development, decides nothing)

Run on Claude's workspace, D7 v2 (dense + split needle everywhere), F6.8j layout ns 3, nt 6 (30 rows), 2 workers,
BLAS threads 1, nv 32001, resumed from the cache over four 2 h slots. Record diag/out/f68i_d7_20261210T174813Z.txt.

| ε | γ | Q (exact) | Q_nf | pred (cusp law, D5 Ψ) | Q/Q_nf | R = Q/pred |
|---|---|---|---|---|---|---|
| 100 | 1e-3 | −9.693605e-10 | −9.6911e-10 | −9.754733e-10 | 1.000259 | 0.99373 |

Instrument: guide 0 everywhere, at most 3 rays per phase, guide cross-check 2.0e-4 on the max-|J| phase of every row.

Reading (not a verdict): at ε 100 and γ 1e-3 the exact Q agrees with the near-field (cusp) quadrature on the same
layout to 2.6e-4, and with the cusp law using the D5 constants to 0.6 %. The 0.6 % is mostly the layout's own NF
quadrature error (R_nf 0.99348), not a departure of the needle. So ε 100 is inside the window at γ 1e-3, consistent
with the phase-by-phase map of §17. The values needed for the F6.8i form (decision 70) at ε 140 and 200 are on the
author's PC run; nothing is concluded before those and the author's review.

## 19. ε 200, γ 1e-3 on the full layout: the core agrees, the σ tails do not decay (11 Dec 2026; development, decides nothing)

Source: the author's PC run (D7 v2, code md5 fe969fa1, layout ns 3, nt 6, nv 64001), its 30 cached rows for
(ε 200, γ 1e-3), copied read-only on 11 Dec and summed here with `summarise` / `patch_sum` unchanged. The run continues.

| quantity | exact needle | near-field (cusp) | ratio |
|---|---|---|---|
| core, \|σ̂\| ≤ 16 | −7.9633e-10 | −7.9459e-10 | 1.0022 |
| tail fit σ̂ < 0 | p = 0.33, "tail" +3.27e-10 | p = 4.18, −4.5e-12 | — |
| tail fit σ̂ > 0 | p = 1.73, −9.4e-11 | p = 3.39, −3.4e-12 | — |
| printed total | −7.5930e-10 | −7.9584e-10 | 0.9541 |

Instrument: guide 0 everywhere, at most 3 rays, guide cross-check ≤ 1.0e-4; pred (cusp law, rough ε 200 constants)
−8.0335e-10.

Row integrals, exact / near-field: 1.02 … 1.08 for |σ̂| ≤ 0.9 except the rows near the sign change of the row
integral (σ̂ −2.3, −1.2); then rising steadily with |σ̂| on both sides: 1.5 at |σ̂| ≈ 3, 1.9 at 3.75 … 7.5,
2.9 … 3.8 at 9.4 … 10.7, 5.9 / 5.2 at 13 and 14.8 / 8.8 at 15.3. On σ̂ < 0 the exact row integral is nearly flat
(−3.4e-6 … −4.1e-6) over 10.7 ≤ |σ̂| ≤ 15.3.

Reading (not a verdict):
- The core of the patch reproduces the cusp quadrature to 0.2 %; the cusp form holds near the cusp at ε 200 and
  γ 1e-3.
- Away from it the exact needle carries more than the cusp form, by a factor growing with |σ̂|, and on σ̂ < 0 it does
  not decay within the patch. A power fit with p = 0.33 < 1 has no finite tail: the printed total 0.954 is an artefact
  of `patch_sum` applied outside its assumption (p > 1), not a measured Q.
- So at (ε 200, γ 1e-3) the whole contribution (decision 70, condition 2) is not contained in the cusp patch. Q at this
  γ is not determined by D7 as it stands. This is the window of §13 (ε_max(1e-3) ≈ 125) seen in the integral.
- What would determine it: a layout reaching beyond |σ̂| = 16 until the exact row integrals decay (cost: more rows at
  about 5 h each on the PC), or the kink model D8 checked on these rows. The smaller γ values of the same run are the
  direct test whether the departure moves outward as γ falls, as the window predicts.

## 20. ε 200 at γ 2.5e-4 (complete) and 6.25e-5 (20 of 30 rows): the departure moves outward (12 Dec 2026; development, decides nothing)

Same source and method as §19 (author's PC cache, read-only copy on 12 Dec; `summarise` / `patch_sum` unchanged).

| γ | Q (exact) | Q_nf | Q/Q_nf | core ex/nf | tail fit p (σ̂ < 0 / > 0) | guide check max |
|---|---|---|---|---|---|---|
| 1e-3 | not determined (§19) | −7.9584e-10 | — | 1.0022 | 0.33 / 1.73 | 1.0e-4 |
| 2.5e-4 | −8.8869e-11 | −9.0100e-11 | 0.9863 | 0.9825 | 3.37 / 2.71 | 3.0e-3 |
| 6.25e-5 | (rows 20–29 pending) | | | | | |

At γ 2.5e-4 the exact tail beyond |σ̂| = 16 is 0.5 % of Q (power fit with p > 1), so Q is defined on this layout;
R = Q/pred = 0.977 against the rough ε 200 constants, R_nf = 0.991.

Row integrals exact / near-field at the same σ̂:

| σ̂ | γ 1e-3 | γ 2.5e-4 | γ 6.25e-5 |
|---|---|---|---|
| −15.3 | 14.8 | 2.09 | 3.84 |
| −13.0 | 5.87 | 1.80 | 2.03 |
| −9.4 | 2.30 | 1.43 | 1.26 |
| −5.6 | 1.63 | 1.27 | 1.12 |
| −3.75 | 1.53 | 1.23 | 1.09 |
| −0.5 | 1.016 | 0.997 | 0.988 |
| +0.5 | 1.145 | 1.054 | 1.013 |
| +1.75 | 1.375 | 1.146 | 1.052 |
| +5.6 | 2.44 | 1.51 | pending |
| +15.3 | 8.83 | 2.76 | pending |

Reading (not a verdict):
- As γ falls the region where the exact needle follows the cusp form widens in σ̂, as the window of §13 predicts; at
  γ 2.5e-4 the whole contribution is contained in the patch to about 1 %, and differs from the cusp quadrature by
  −1.4 %.
- Open: the two outermost rows on σ̂ < 0 at γ 6.25e-5 (ratio 3.84 and 2.03) do not continue the trend (2.09, 1.80 at
  2.5e-4). The guide check there is 1e-7, so it is not the instrument. Whether the σ̂ < 0 tail stays integrable at
  6.25e-5 is decided when the run finishes; not interpreted before.
- The guide check rises to 3e-3 on the outer σ̂ > 0 rows at γ 2.5e-4 (single-ray phases); it bounds those rows, not Q.

## 21. ε 200, γ 6.25e-5 complete: the core agrees to 1.2 %; the outer rows reach the instrument's floor (12 Dec 2026; development, decides nothing)

Source as §19–20 (author's PC cache; the run had been restarted, rows complete, none corrupt).

| γ | core ex/nf | tail fit p (σ̂ < 0 / > 0) | printed Q/Q_nf | guide check max |
|---|---|---|---|---|
| 6.25e-5 | 0.9883 | 1.87 / 0.19 | 0.9818 (invalid: p < 1) | 1.7e-2 |

Row ratios exact/NF on σ̂ > 0: 1.034, 1.052, 1.071, 1.089, 1.128, 1.186, 1.259 (σ̂ 1.2 … 5.6, smaller than at 2.5e-4, as
the window predicts), then 1.52, 1.73, 1.96, 5.5, 6.9 at σ̂ 7.5 … 15.3; σ̂ < 0 outer rows 3.84, 2.03 (§20).

**Cross-platform check on Claude's workspace** (same code md5, same ray continuation along the row, nv 64001), the
max-|J| phase of a row against the PC's cached value:

| row (σ̂) | PC | workspace | difference |
|---|---|---|---|
| 16 (0.5) | −8.107039e-4 | −8.107044e-4 | 6e-7 relative |
| 25 (7.5) | 3.42680e-7 | 3.41703e-7 | 1.0e-9 absolute (0.3 %) |
| 29 (15.3) | −1.31489e-8 | −1.07800e-8 | 2.4e-9 absolute (22 %) |

Doubling nv to 128001 on the workspace changes row 29 by 2.6e-12: the family is resolved; the difference is in the
conditioning of J = ∫ds g₀(s²A), whose O(1) pieces cancel to the J of the phase. Two platforms (numpy, BLAS, compiler)
give the same A to ~1e-9 and therefore J to ~1e-9 absolute.

Reading (not a verdict):
- D7 has an absolute floor of about 1e-9 per phase at ε 200. At γ 1e-3 the outer phases carry J ~ 1e-6 to 1e-7, far
  above it, so the non-decay of §19 is the needle; at γ 6.25e-5 the outer phases (J ~ 1e-8) are at the floor, so the
  outer rows of this γ, and the σ̂ > 0 tail fit, do not measure the needle. The trend of §20 that looked
  non-monotonic is at least partly this floor.
- The core (|σ̂| ≲ 6) is above the floor at every γ: ex/nf 1.0022, 0.9825, 0.9883 at γ 1e-3, 2.5e-4, 6.25e-5.
- For the card (decision 70, condition 3: finite range kept separate from the claim to infinity): the measurable
  quantity at ε 200 is the core of the patch; its tails need either a floor-free J (extended precision in the needle
  and the moment cancellation) or an analytic tail. Not to be decided without the author.

## 22. ε 140, γ 1e-3 complete: Q is defined and agrees with the cusp form to 0.3 % (13 Dec 2026; development, decides nothing)

Source: the author's PC cache (D7 v2, layout ns 3, nt 6, nv 32001), the 30 rows of (ε 140, γ 1e-3), copied read-only
on 13 Dec and summed with `summarise` / `patch_sum` unchanged (diag/f68i_d7_read.py, record
diag/out/f68i_d7_eps140_g1e-3_from_pc_20261213.txt).

| quantity | exact needle | near-field (cusp) | ratio |
|---|---|---|---|
| core \|σ̂\| ≤ 6 | −8.5369e-10 | −8.6025e-10 | 0.9924 |
| core \|σ̂\| ≤ 16 | −8.7834e-10 | −8.7699e-10 | 1.0015 |
| tail fit σ̂ < 0 / > 0 | p 4.84 / 2.96, tails −4.3e-12 / −1.1e-11 | p 4.18 / 3.39 | — |
| Q (printed total) | −8.8079e-10 | −8.7836e-10 | 1.0028 |

R = Q/pred = 0.996 (R_nf 0.993). Instrument: guide 0 everywhere, at most 3 rays, guide check ≤ 4.5e-4 (outer σ̂ > 0
rows; ≤ 1e-7 for |σ̂| ≤ 3); the outer phases carry |J| ≥ 5e-8, above the ~1e-9 floor of §21.

Row integrals exact / near-field: 1.02 … 1.07 for |σ̂| ≤ 0.9 (apart from the sign change of the row integral at
σ̂ −2.3 and −1.2); rising to 1.2 … 1.4 on σ̂ < 0 and to 2.1 … 2.4 at σ̂ ≥ 10.7 on σ̂ > 0, but the exact rows decay
(p > 1 on both sides), so the tail beyond |σ̂| = 16 is 1.7 % of Q.

Fixed γ = 1e-3 across ε (same layout):

| ε | Q/Q_nf | tails p (σ̂ < 0 / > 0) | outer row ratio (σ̂ +15.3) | source |
|---|---|---|---|---|
| 100 | 1.00026 | (§18) | (§18) | §18 |
| 140 | 1.0028 | 4.84 / 2.96 | 2.31 | this section |
| 200 | not determined | 0.33 / 1.73 | 8.83 | §19 |

Reading (not a verdict):
- At ε 140 the departure of the exact needle from the cusp form has started in the outer rows, but it stays
  integrable and changes Q by 0.3 %. The window estimate of §13 (ε_max(1e-3) ≈ 125) is an order-of-magnitude edge: the
  departure grows between ε 100 and 200 and makes Q undefined on this layout only at 200.
- ε 140 at γ 2.5e-4 and 6.25e-5 and ε 100 at the two smaller γ are still running on the PC (140/270 tasks at 07:56).

## 23. ε 140, γ 2.5e-4 complete (13 Dec 2026; development, decides nothing)

Same source and reader as §22 (record diag/out/f68i_d7_eps140_g2.5e-4_from_pc_20261213.txt).

| quantity | exact needle | near-field (cusp) | ratio |
|---|---|---|---|
| core \|σ̂\| ≤ 6 | −9.7054e-11 | −9.7392e-11 | 0.9965 |
| core \|σ̂\| ≤ 16 | −9.9303e-11 | −9.9287e-11 | 1.0002 |
| tail fit σ̂ < 0 / > 0 | p 4.81 / 3.02 | p 4.18 / 3.39 | — |
| Q (printed total) | −9.9495e-11 | −9.9443e-11 | 1.0005 |

R = Q/pred = 0.994 (R_nf 0.993). Guide check: ≤ 1e-7 for |σ̂| ≤ 2.8; 1e-5 … 2e-4 for 3.7 ≤ σ̂ ≤ 9.4; 3.5e-3 … 9.5e-3 for
σ̂ ≥ 10.7, where |J| ≤ 1e-7 (above the 1e-9 floor of §21). Row ratios exact/nf: 1.00 … 1.04 for |σ̂| ≤ 1, rising to
1.1 … 1.2 on σ̂ < 0 and to 1.4 … 1.65 at σ̂ ≥ 10.7.

Fixed ε = 140 across γ: Q/Q_nf 1.0028 (γ 1e-3), 1.0005 (γ 2.5e-4); the outer row ratio at σ̂ +15.3 falls from 2.31 to
1.65. Reading (not a verdict): at fixed ε the exact needle approaches the cusp form as γ decreases, as the window
estimate expects (ε_max grows as γ decreases). γ 6.25e-5 at ε 140 and ε 100 at the two smaller γ are still running.

## 24. ε 140, γ 6.25e-5 complete: the core converges, the σ̂ > 0 tail sits at the instrument's floor (14 Dec 2026; development, decides nothing)

Same source and reader as §22 (record diag/out/f68i_d7_eps140_g6.25e-5_from_pc_20261214.txt).

| quantity | exact needle | near-field (cusp) | ratio |
|---|---|---|---|
| core \|σ̂\| ≤ 6 | −1.10099e-11 | −1.10261e-11 | 0.9985 |
| core \|σ̂\| ≤ 16 | −1.12576e-11 | −1.12407e-11 | 1.0015 |
| tail fit σ̂ < 0 / > 0 | p 4.91 / 2.18 | p 4.18 / 3.39 | — |
| Q (printed total) | −1.12977e-11 | −1.12584e-11 | 1.0035 |

R = Q/pred = 0.997 (R_nf 0.993). Guide check: ≤ 1.5e-6 for |σ̂| ≤ 2.8; 4.5e-6 … 1.2e-4 for 3.7 ≤ σ̂ ≤ 7.5;
2.1e-3 … 1.5e-2 for σ̂ ≥ 9.4, where |J| ≤ 1.4e-7. Row ratios exact/nf: 0.995 … 1.025 for |σ̂| ≤ 1 (0.88 and 1.08 at
the two rows next to the sign change of J near σ̂ −1.2 and −2.3); 1.04 … 1.16 on σ̂ < 0 out to −10.7, then 1.49 and 0.68
at −13.0 and −15.3; 1.03 … 1.20 on σ̂ > 0 to +10.7, then 1.96 and 1.91 at +13.0 and +15.3.

Fixed ε = 140 across γ = 1e-3, 2.5e-4, 6.25e-5:

| | γ 1e-3 | γ 2.5e-4 | γ 6.25e-5 |
|---|---|---|---|
| core \|σ̂\| ≤ 6 ratio | 0.9924 | 0.9965 | 0.9985 |
| Q/Q_nf | 1.0028 | 1.0005 | 1.0035 |
| tail p (σ̂ < 0 / > 0) | 4.84 / 2.96 | 4.81 / 3.02 | 4.91 / 2.18 |
| row ratio at σ̂ +15.3 | 2.31 | 1.65 | 1.91 |

Reading (not a verdict): the core ratio approaches 1 monotonically as γ decreases (gaps 7.6e-3, 3.5e-3, 1.5e-3: halving
per factor 4 in γ). The total and the σ̂ > 0 tail do not follow: at γ 6.25e-5 the two outermost σ̂ > 0 rows carry
guide-check errors of 1e-2 (as at ε 200, γ 6.25e-5, §21), and the tail fit p 2.18 is set by them. The total is
therefore resolved to ~0.3 % only; the core |σ̂| ≤ 6 is the quantity the instrument measures at all three γ. This
supports the plan for F6.8i card draft 1 (measured core |σ̂| ≤ 6; tails reported). ε 100 at γ 2.5e-4 and 6.25e-5 are
still running on the author's PC.

## 25. D7 complete; ε 100 at three γ (14 Dec 2026; development, decides nothing)

The PC run of diag/f68i_d7.py finished (199 832 s; summary diag/out/f68i_d7_20261214T213752Z.txt). ε 100 read with the
reader of §22 (records diag/out/f68i_d7_eps100_g{0.001, 0.00025, 6.25e-05}_from_pc_20261214.txt).

| ε 100 | γ 1e-3 | γ 2.5e-4 | γ 6.25e-5 |
|---|---|---|---|
| core \|σ̂\| ≤ 6 ratio ex/nf | 0.9957 | 0.9978 | 0.9989 |
| Q/Q_nf (printed total) | 1.000144 | 1.000005 | 0.998937 |
| tail p (σ̂ < 0 / > 0) | 4.42 / 2.89 | 4.16 / 3.03 | 4.76 / 8.05 |
| guide check, max | 5.9e-4 | 8.5e-4 | 8.7e-3 |

At γ 2.5e-4 the guide check is ≤ 3e-6 for |σ̂| ≤ 5.6 and ≤ 1.1e-4 out to σ̂ 7.5; at γ 6.25e-5 it is ≤ 6e-5 for
|σ̂| ≤ 5.6, and the two outermost σ̂ > 0 rows (check 3.6e-3, 8.7e-3) give row ratios 1.20 and 0.09, which set the tail
fit p 8.05.

Core |σ̂| ≤ 6 ratio across the D7 grid:

| ε | γ 1e-3 | γ 2.5e-4 | γ 6.25e-5 |
|---|---|---|---|
| 100 | 0.9957 | 0.9978 | 0.9989 |
| 140 | 0.9924 | 0.9965 | 0.9985 |
| 200 (rough constants, §19–21; F6.8i card §8) | 1.0022 | 0.9825 | 0.9883 |

Reading (not a verdict): at ε 100 and 140 the gap 1 − ratio of the core halves for every factor 4 in γ (ε 100:
4.3e-3, 2.2e-3, 1.1e-3; ε 140: 7.6e-3, 3.5e-3, 1.5e-3), i.e. it falls as γ^{1/2}, and is larger at larger ε. The
printed totals are within 0.35 % of the near-field quadrature but do not converge in γ; their differences sit in the
outer σ̂ > 0 rows, where the guide check reaches 1e-3 … 1e-2. The core is the quantity the instrument resolves at every
γ; F6.8i card draft 1 measures it and reports the tails (§8 of the card). At ε 200 the core ratios, with the rough
constants of that run, do not follow the γ^{1/2} pattern; ε 200 needs its constants refined before it enters the card.

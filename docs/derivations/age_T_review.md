# The age T and the laboratory red flag: what the axioms allow, and a minimal kernel (development)

**Status: development, 12 Dec 2026. Decides nothing.** Written on the author's instruction of 12 Dec ("Nechám to na
tobě, projeď všechny znalosti a axiomy kauzální fyziky + hypotézy"), after f81b_dev §21–23 found that the optical age
term, read with a cosmological age, contradicts laboratory gravity. Nothing here is frozen; every choice below is a
proposal for the author.

## 1. Where T enters

- Paper, Sec. "The conformal sector", Method: the expected action "in the bulk of a region of age T (the past of
  every event cut at time T)". T is an infrared cut of the causal past used in the computation of a static field.
- The age terms of all three static sectors come from long, nearly null intervals ("needles"). The BD moments
  G(z) = ∫w^{z−1}g(w)dw vanish at z = 1/2, 1, 3/2 (orders τ⁰, τ², τ⁴), and the first survivor, τ⁶, carries
  G(2) = 1 (paper Sec. "The age term"; f68f_dev §7). Conformal: 1 − K̂ ⊃ 0.10 k³ℓ_k²T. Optical (second order):
  c₅k²(kT)⁵. Mixed: 1.78 × conformal.
- The paper lists the physical meaning of T as open (f81b_dev §3, item 3).

## 2. The readings of T, against the axioms

**R1. The depth of the causal past of the needles that cross the source.** For a point source a pair is affected only
where its needle crosses the source; the source must exist at the crossing, nothing more. Its earlier motion does not
enter (the crossing lasts ~b/c; a moving lens is a boosted lens, and the substrate has no preferred frame,
Axiom "Lorentz-invariant substrate"). With the past of the order as deep as the universe, T is cosmological for every
real source, capped only by geometry: the Einstein radius of a background lens (the Earth, ~1 ly for a surface
laboratory, f81b_dev §22–23). This is the reading the computations use. Consequence: f81b_dev §23, δU/U ≈ (8.8 m/r)⁷
at a laboratory for Planck ℓ_k: excluded by laboratory tests by ~6 orders of magnitude at 1 m.

**R2. The time since the source was assembled or last changed.** Not supported by the structure: by R1 the needle
does not see the source's history, only its presence at the crossing. A laboratory mass has existed as matter for
gigayears; its assembly as an object changes where it is, not whether needles crossing it see it.

**R3. A growth (retarded) reading.** Axiom "Primacy of events" (an event is an act of realisation) and Axiom "Causal
order" (time is the order) suggest that the response is fixed as the order grows, by the past. The BD operator is
itself retarded (each element's term sums over its past). But a retarded split of the quadratic form keeps the long
pairs that link the field point and the source through their interior, so the T⁵ growth is not removed; it is at most
redistributed between past and future halves. Not a resolution as it stands; the growth law is open (status of
Axiom "The order responds to matter").

**R4. Stationarity to the needle's tolerance.** The needles carrying the age term tolerate a delay change of only
c ~ ℓ_k²/L (~1e-86 m for L ~ 1 ly). But a point lens acts on a pair only at its crossing, so the source's own motion
does not enter (R1); background fluctuations distort the needle without removing the lens's second-order effect on
it (a smooth background changes the coefficient by O(1), §15 of f81b_dev used the flat needle). Not a resolution
without a computation that is not in sight.

**Conclusion of section 2.** No reading of T compatible with the axioms removes the laboratory problem. It is not a
question of T; it is a property of the action as computed.

## 3. Where the problem sits

- The age terms are the τ⁶ survivor of the BD kernel, i.e. G(2) ≠ 0. The kernel is not an axiom: Axiom "The order
  responds to matter" names the BD action as **the candidate action**, and the 3+1 BD coefficients (−1, 9, −16, 8) are
  the unique four-layer kernel with G(1/2) = G(1) = G(3/2) = 0 (checked: G = 0 to 2e-15).
- The local part (the Einstein–Hilbert stiffness of all three sectors, γ = 1, β = 1) does not come from needles.
- Hypothesis H3 of the paper already anticipates that something beyond the expected BD action may have to regulate
  the age term; the laboratory now says it must, at the τ⁶ order.

## 4. A minimal kernel with G(2) = 0 (computed, conformal sector)

Five layers, G(1/2) = G(1) = G(3/2) = G(2) = 0, the scale fixed by annihilating a constant field (the null row of
F6.8a, J₀ = 0): **C5 = (−2, 28, −82, 88, −32)** (integers to 1e-8), G(5/2) = −2.659. Computed with the frozen F6.8a
code, only the kernel table replaced in the process (diag/kern_c5.py, record diag/out/kern_c5_20261212.txt):

| | BD | C5 |
|---|---|---|
| null row J₀/J (k 0.1) | 2.6e-6 | −1.6e-7 |
| K̂ at k 0.2, 0.1, 0.05, 0.025 (age 8/k) | 0.673, 0.891, 0.966, 0.990 | 0.4616, 0.4901, 0.4975, 0.4992 |
| K̂(2T) − K̂(T) at k 0.2, 0.1 | −3.5e-2, −8.8e-3 | −8.7e-5, −1.7e-6 |
| asymptotic c_T at k 0.1, 0.2 | 0.1017, 0.1012 | 6.7e-5, 2.9e-4 |

- The conformal stiffness of C5 tends to a constant, 1/2 in the BD normalisation a₄; with the operator normalised for
  C5 (a₄′ = 2a₄) it is the Einstein–Hilbert value, and its local correction is smaller than BD's (1 − 2K̂ = 0.020 at
  k 0.1 against 0.10).
- **The conformal age term is gone at the leading order**: c_T drops from 0.10 to ~7e-5 at k 0.1 (not resolved there, see §10) and grows as k², the
  τ⁸ survivor (G(5/2)), i.e. suppressed by a further (kℓ_k)².
- Mixed and optical sectors: running (section 6 will be filled).

## 5. What C5 would change (derivation from the moment structure; not computed beyond section 4)

- **Point mass, off the caustic:** the order-M² needle (f81b_dev §15) survives first at k = 4:
  J = −(5/4)G(5/2) a₄ γ⁴ M², an extra factor ~γ(l_E/b)² ~ (ℓ_k/b)² against BD. The laboratory estimate falls from
  ~4e6 (§23) by (ℓ_k/1 m)² to ~1e-64 (Planck ℓ_k). The red flag disappears.
- **Point mass, near alignment:** the axis term γ^{1/3} carries G(2/3), unchanged in kind by C5; the tail of j(x)
  (K x⁻², from G(2)) falls faster, so the pair integral of the core becomes 2πγ³ C_r′ with no logarithm.
- **Plane-wave cusp (F6.8j, γ^{11/7}):** carries G(9/7), not removed by C5; its coefficient changes.
- **Predictions of the paper that would go:** the conformal age term 0.10 k³ℓ_k²T (and with it the "tens of
  micrometres" estimate and hypothesis H1, L* ~ fm), the mixed age term, the optical (kT)⁵ law at leading order. Each
  would be replaced by the next survivor, smaller by (kℓ_k)².
- **What stays:** the Einstein–Hilbert stiffness (to be confirmed for mixed and optical), γ = 1, β = 1 (F6.12 to be
  re-run), the quantum layer (Q.1–Q.3 use the chain sum, not the BD kernel).

## 6. Mixed and optical sectors with C5 (computed; diag/kern_c5_mo.py, record diag/out/kern_c5_mixed_optical_20261212.txt)

Rows of the frozen F6.8b2 (mixed) and F6.8c (optical) codes, kernel table replaced in the process, BD normalisation
a₄ (so the Einstein–Hilbert value is 1 for BD and 1/2 for C5); ages n = kT = 4 and 8:

| sector, k | BD: K(T), K(2T) | C5: K(T), K(2T) | C5 × 2 |
|---|---|---|---|
| mixed, 0.12 | 0.8490, 0.8501 | 0.485890, 0.485875 | 0.9718 |
| mixed, 0.06 | 0.9524, 0.9527 | 0.496434, 0.496387 | 0.9929 |
| optical, 0.12 | 0.8002, 0.7955 | 0.481317, 0.481303 | 0.9626 |
| optical, 0.06 | 0.9370, 0.9354 | 0.49519, 0.49460 (mult 1); 0.495207, 0.496094 (mult 1.5) | 0.9904 |

- **Stiffness:** with C5 every sector tends to 1/2 in the BD normalisation, i.e. to the Einstein–Hilbert value with the
  C5 operator normalised (a₄′ = 2a₄), and closer to it than BD at the same k (mixed 0.993 against 0.952, optical 0.990
  against 0.937 at k 0.06). The mixed row equals the conformal row to 1e-5 (as for BD, Kab ≈ Kc).
- **Age dependence:** optical at k 0.12, K(2T) − K(T) = −1.4e-5 with C5 against −4.7e-3 with BD (330 times smaller);
  mixed at k 0.12, −1.5e-5 against +1.1e-3. At k 0.06 the optical row at T = 133 is not resolved at the default
  quadrature (mult 1.5 moves it by 1.5e-3), so the two-age difference there (and BD's) is below the resolution; a
  pre-registered card would use the fits and resolution levels of F6.8b2/F6.8c2.
- Reading: the minimal G(2) = 0 kernel keeps the Einstein–Hilbert stiffness in all three static sectors and removes
  the leading age terms where they are resolved. This is development, not a test.

## 7. Proposal (for the author)

1. Record the laboratory problem of f81b_dev §21–23 as a finding of development: with the BD kernel and any reading
   of T allowed by the axioms, the optical age term contradicts laboratory gravity.
2. Adopt as a hypothesis (H6): the action of the order has a kernel with G(2) = 0, the minimal one being C5; the τ⁶
   age terms are an artefact of the four-layer kernel.
3. Test it by pre-registered cards: the three sectors' stiffness with C5 (re-running F6.8a, F6.8b2, F6.8c2 with the
   kernel as a parameter), F6.12 (β) with C5, and the point-lens age term with C5 (F8.1b part A with G(2) = 0).
4. Revise the predictions chapter only after those cards.

## 8. The point-lens age term with C5 (computed; diag/kern_c5_lens.py, record diag/out/kern_c5_lens_20261212.txt)

The F8.1b tools run with the kernel table replaced in the process.

| | BD | C5 |
|---|---|---|
| G(2/3) (axis term γ^{1/3}) | 0.08359 | 0.11145 |
| G(2) | 1 | 0 (to 1e-14) |
| G(5/2) | 5.317 | −2.659 |

- **Near alignment** (ring model, f81b_dev §19): with C5 the axis term stays (j(0) = 0.0354 against 0.0266), but the
  tail of j(x) falls as x⁻³ instead of x⁻² (x³j = 1.30e-3, 8.3e-4, 8.6e-4, 1.06e-3 at x = 3, 10, 30, 100; BD: x²j → K).
  So ∫x j dx converges: the pair integral of the core is 2πγ³C_r′ with **no logarithm**.
- **Off the caustic, order M²:** the moments now remove k = 0 … 3, and J = −(5/4)G(5/2)a₄γ⁴M². The direct BD integral
  of the series agrees with it (1.021, 1.017 at γ 3e-2, 1e-2, the γ⁵ term and the quadrature floor ~2e-17 at smaller γ).
  Against BD, in physical units:

      J_C5 / J_BD = (5/4) G_C5(5/2) (F₄/F₃) ℓ_k²/(2l₂b²) = −1.33 (ℓ_k/b)²   (s_l = 1/2).

  The C5 term has the opposite sign and is smaller by (ℓ_k/b)². The laboratory estimate of f81b_dev §23 (~4e6 at 1 m,
  Planck ℓ_k) becomes ~5e-64. With C5 the young region outside R_E is harmless for any ℓ_k up to ~1e-8 m at 1 m.

Reading (not a verdict): with the minimal G(2) = 0 kernel the point mass has no problematic age term anywhere: off the
caustic it is (ℓ_k/b)² smaller than with BD, and near alignment it is a pure γ³ with a finite coefficient.

## 9. F6.12 anisotropy check with C5 at one k (development; diag/kern_c5_beta.py, record diag/out/kern_c5_beta_20261212.txt)

The F6.12 directional instrument (16 directions, n = 4, T = 4/k) runs at k = 0.12 with the kernel table replaced in the
process; frozen code is untouched. Run time 6017 s on 2 processes.

| k = 0.12 | BD (F6.12 main record 20261206T161005Z) | C5 |
|---|---|---|
| D20 | −1.879107e-03 | −9.074842e-04 |
| D21 | +4.564577e-04 | +3.334843e-05 |
| K̂_dir = −8 D20/k² | 1.043949 (EH = 1) | 0.504158 (EH = 1/2) |
| β − 1 = D21/(3 D20) | −0.080971 | −0.012249 |

- K̂_dir sits 0.8 % above the C5 continuum value 1/2 (BD: 4.4 % above 1).
- The finite-k anisotropy β − 1 is 6.6× smaller with C5.
- Limit: one k only. For BD, β → 1 came from a five-k fit (β0 = 1.00006). The same fit with C5 needs the full F6.12 set
  (~70 CPU-h), which is a job for the author's PC. This table does not replace that fit.

Reading (not a verdict): the C5 kernel keeps the Einstein–Hilbert structure that F6.12 tests (correct stiffness, small
anisotropy) and reduces the finite-k deviation. Whether the reduction comes from the missing τ⁶ term is not shown here.

## 10. The next conformal age term with C5 (development; diag/kern_c5_ct.py, record diag/out/kern_c5_ct_20261213.txt)

The F6.8a asymptotic instrument c_T(k) = −(dK̂/dT)/k³ (ℓ_k = 1), at the default and a finer quadrature; rows that
differ by more than 1e-3 are left out.

| k | 0.8 | 0.6 | 0.4 | 0.3 | 0.2 | 0.15 | 0.1 |
|---|---|---|---|---|---|---|---|
| BD c_T | 0.09296 | 0.09673 | 0.09951 | 0.10051 | 0.10122 | 0.10147 | 0.10165 |
| C5 c_T/k² | 6.604e-3 | 6.864e-3 | 7.055e-3 | 7.123e-3 | 7.175e-3 | 7.220e-3 | unresolved (5 %) |

- Fit c + k²(d₁ ln(1/k) + d₀) over the resolved rows k ≤ 0.6: BD c = 0.10180; C5 c = 7.248e-3 (the two-parameter
  form c + d k² gives 7.215e-3, so c ≈ 7.2e-3 to about 0.5 %).
- **With C5 the conformal age term is a k⁵ law:** dK̂/dT = −7.2e-3 k⁵ℓ_k⁴ in the a₄ normalisation, i.e. relative to
  the Einstein–Hilbert value (1/2) δK/K = −0.0145 k⁵ℓ_k⁴T, against BD's −0.102 k³ℓ_k²T. The ratio is 0.14 (kℓ_k)².
- Below k ≈ 0.15 the asymptotic instrument does not resolve the C5 value (the BD-size integrands cancel to 1e-3);
  the fit rests on k = 0.15 … 0.6.
- Consequence (arithmetic, not a verdict): for any physical k the conformal age prediction drops by (kℓ_k)²; for
  k ~ 1/(10 μm) and Planck ℓ_k that is ~1e-60. With C5 the theory keeps no observable age term in this sector.

## 11. The source of the mixed-sector noise: cancellation in the spheroid average near the light cone (16 Dec 2026; diag/h6_dm_cancel.py, record diag/out/h6_dm_cancel_20261216.txt; development, decides nothing)

F6.13 mixed failed its I3 null at T 320 (decision 76); diag/out/h6_mixed_null_20261215.txt showed the null to be
rounding noise. The mechanism: F6.8b2 forms β = 3M + AV·Dm with AV = 4dt/τ² (large near the light cone) and
Dm = mean[(L/dt)D_xy − broken(z)] over the prolate spheroid, a difference of two O(L) numbers whose result is O(Lτ²/dt²).
At k = 0 Dm has a closed form, L²/dt − L⟨σ⟩ with ⟨σ⟩ = (S⁴/2 − S²/3 − 1/6)/(2S³/3 − 2S/3), S = dt/L. Against it the
float64 code loses relative precision as **1e-16 (dt/τ)²**: 6e-4 at L 300, s 1e-8; 4e-5 at L 100; 2e-7 at L 10 (the
table of the record follows 1e-16 (dt/τ)² to a factor 2). The product AV·Dm is O(1), so its absolute error is of the
same size, and the s panels of F6.8b2 reach down to s = 1e-14. The error grows as L² ≤ T², which is why the null grows
steeply with the age for both kernels; C5's larger coefficients multiply it.

What a precise instrument (F6.13b) needs: the spheroid pieces Dm and Qm computed without the cancellation, i.e. as a
series in the thinness δ = S − 1 of the spheroid near the light cone (at k = 0 the closed form above; at k > 0 the
phase averages E0 − W along the straight and broken paths expanded in the transverse displacement), switched in below
a threshold in δ where the float64 error exceeds, say, 1e-12. Extended precision alone does not suffice at s = 1e-14
(80-bit long double still loses 1e-19 (dt/τ)² ~ 0.3 at L 300).

## 12. The mixed sector with C5 in long double (16 Dec 2026; diag/h6_mixed_ld.py, record diag/out/h6_mixed_ld_20261216.txt; development, decides nothing)

The F6.8b2 mixed row with the spheroid pieces (and dt, AV, β, γ) in 80-bit long double, the frozen file unchanged:

| row | float64 (frozen code) | long double |
|---|---|---|
| C5 null k = 0, T 320 | −1.271e-5 (T(1+1e-13): −1.645e-5) | +5.88e-8 (T(1+1e-13): +6.32e-8) |
| BD null k = 0, T 320 | −7.99e-7 | +6.00e-8 |
| C5 k 0.05, T 320: K_ab / K_c | 0.500149 / 0.497501 | 0.497468 / 0.497501 |
| C5 k 0.1, T 80: K_ab | 0.490149 | 0.490149 |

- The null drops by a factor 200 and no longer moves with a 1e-13 change of T beyond 7 %; the remaining ~6e-8 is
  the same for both kernels (2e-5 in K units at k 0.05, against the tolerance 2e-3 of F6.8b2's I3).
- The k 0.05, T 320 row falls in line with T 160 and 240 (0.49743, 0.49726) and agrees with the conformal row to 3e-5.
- Refitting the F6.13 mixed record with this one row replaced: K_loc_ab(0.05) 0.49733 and **2K0_ab = 0.99929**
  (as run 0.98675; band 0.01). With an instrument that resolves T 320, the mixed sector with C5 carries Einstein–Hilbert
  like the other two. This is development; the test is F6.13b (card draft 0).
- Long double is 80-bit on x86-64 Linux only (on Windows numpy's long double is float64): the run belongs in Linux
  (the workspace or the author's Linux VM). Cost: 3–5 times float64.

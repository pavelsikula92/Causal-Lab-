# F8.1b and F8.7: what the solar-system and far-field predictions can use now (plan, draft 0, 4 Dec 2026)

**Status: a plan for the author's decisions, not a card.** It lists what each prediction needs, what the lab has
established, and what is still missing. Nothing here is a result.

## The two items

- **F8.1 (P1)** asks what far-field law of a point mass the action of the order gives, and what torsion-balance
  tests of power-law potentials then say about ℓ_k. Its run of 29 Oct is RECORDED but not read: its input F6.8c FAILED
  (the linear age model of the optical sector does not hold). A revision F8.1b was planned "after F6.8e".
- **F8.7** asks about the solar system: γ (Cassini), β (perihelion of Mercury), η (MICROSCOPE). It was renumbered
  from F8.1 on 29 Oct; "F6 is not a prerequisite".

## What the lab has now (frozen verdicts and their limits)

| quantity | young field (age T = n/k, n fixed), kℓ_k → 0 | at finite kℓ_k | old field (ε = b(kT)² ≫ 1, the Sun) |
|---|---|---|---|
| γ (linear, static) | 1: K0 = 0.99943 / 0.99993 / 0.99995 (F6.8g PASSED) | γ(k) = 1.033 / 1.122 at kℓ_k 0.06 / 0.12 (OV3-lin-a, derived consequence) | not computed |
| β (second order) | F6.12: the code is fixed and the development run is on the author's PC (cl84) | κ₃(k) reported | not computed |
| η (passive WEP) | walls fall alike in 2+1 (B2), 3+1 at 4 % (C2 development run, card not frozen), the field follows the exact mean (C1) | — | — |
| age term of an old field | — | — | on π² < ε < 4π²: the cusp term C Ψ(ε) γ^{11/7}/(2π), k^{15/7} at fixed ε (F6.8j PASSED); ε ≥ 4π² not known (F6.8i deferred) |

## F8.7: what it could say, and when

- **γ and β of a young field.** These are the local continuum limit, γ = 1 (F6.8g) and β = 1 if F6.12 passes. That
  says the order reproduces GR's post-Newtonian parameters where its field is young. It is not the solar system: the
  Sun's field is old.
- **The solar system needs the old-field age term.** A deviation of γ or β in the solar system would come from the age
  term of the old field, the only place where F6.8j found a non-analytic contribution. Its size scales with powers of
  ℓ_k (through γ = k²/(2l₂) in units of ℓ_k), so F8.7 becomes a bound on ℓ_k, like F8.1.
- **η.** MICROSCOPE bounds the composition dependence of free fall. The lab's WEP tests are passive tests of field
  defects in prescribed orders. They show no composition dependence at the 4 % level (C2), far from 1e-15, and they are
  not about bodies of different composition. Proposal: F8.7 records η as "no mechanism for a violation found", without
  a number.

**Proposal:** F8.7 waits for F6.12 (β of the young field). It is then written as a short card of the
post-Newtonian parameters in the young-field limit (a check of what the lab has, not a new computation), plus the
statement that the solar-system values need the old-field response (F8.1b).

## F8.1b: what the far field needs

1. **The response of an old field over all ε.** The static far field of a point mass is the response integrated over
   the ages of its Fourier modes: T fixed (the age of the source), ε = b(kT)² over all k. F6.8j gives the cusp part on
   (π², 4π²) only: ∫ε^{−1/2}Ψ(ε)dε over that interval is finite (the F6.8j card lists it as reported, not judged). ε ≥ 4π² (the next caustics) is not
   computed (F6.8i, deferred by decision 52).
2. **The young-field side.** Below the first caustic (ε < π²) there is no cusp, and F6.8f stands (the smooth age term).
3. **The Fourier inversion.** A non-analytic power of k in the response gives a power-law correction to the
   potential. Its exponent must be derived with the ε-integration of item 1 (at fixed source age T, ε runs with k), not
   read off one ε. Not derived yet.

**So F8.1b cannot be written before F6.8i's question (ε ≥ 4π²) is answered, or before a decision to bound only the
part from (π², 4π²) as a partial prediction.** That is the author's decision:
- (a) reopen F6.8i (the next caustics), then F8.1b in full;
- (b) F8.1b as a partial prediction from π² < ε < 4π² only, clearly labelled as a lower bound on the size of the
  old-field correction (if the other ranges do not cancel it, which is not known);
- (c) defer F8.1b and write F8.7 as above.

## Proposed order (for the author)

1. F6.12 (running), then F8.7 as a short card (young-field γ, β; old field pending).
2. The decision (a)/(b)/(c) for F8.1b.
3. F3.14a revision and replication (decision 52, item 7).

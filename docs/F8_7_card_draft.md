# Card F8.7 (draft 0, 7 Dec 2026, NOT frozen): γ, β and η of the order against the solar system

**Status: draft 0, for the author's decisions.** Step 1 of the sequence of decision 64. No code yet.

## Question

The solar-system bounds on general relativity:
- γ from the Cassini time delay: |γ − 1| ≤ 2.3e-5 (Bertotti, Iess, Tortora 2003);
- β from the perihelion of Mercury and lunar laser ranging: |β − 1| of order 1e-4 (to be taken from the current
  literature before the freeze);
- η from MICROSCOPE: |η| ≤ 1e-15 (Touboul et al. 2022, to be checked).

> What values of γ, β and η does the order give, and where can they be set against these bounds?

## 1. What the lab has (frozen verdicts)

| quantity | lab value | where it holds | source |
|---|---|---|---|
| γ | 1 (K0 = 0.99943 / 0.99993 / 0.99995) | young field (age n = kT fixed), kℓ_k → 0 | F6.8g PASSED |
| β | 1.00006 (κ₃0 = −0.00048) | young field, n = 4, kℓ_k → 0 | F6.12 PASSED (6 Dec) |
| η | no difference found at 2–4 % of the fall | passive walls of a field in a prescribed order | B2, C1, C2 (F5.8) PASSED |
| old-field age term | C Ψ(ε) γ^{11/7}/(2π) on π² < ε < 4π² | old field, one ε range | F6.8j PASSED |

## 2. The problem this card must state first

**The solar system is an old field.** The Sun's field has an age T with ε = b(kT)² ≫ 1 at every k that matters.
The verdicts of γ and β above hold for a young field (n = kT fixed as k → 0). In the young-field limit γ = β = 1 is what the BD continuum
theorem plus covariance predict, and F6.8g and F6.12 confirm it; comparing these values with Cassini and Mercury adds
no test of the order: any departure the bounds could see must come from the old-field age term, which is known on
one ε range only (F6.8j) and whose far-field form (F8.1b) is deferred.

So F8.7 has two possible forms:
- **(a) Bookkeeping card now.** It records γ = β = 1 in the young-field limit (F6.8g, F6.12) and η from the passive
  tests, and states that the solar-system comparison needs F8.1b. No new computation, no verdict against data; status
  RECORDED.
- **(b) Wait for F8.1b.** After F6.8i (ε ≥ 4π²) and F8.1b, compute γ and β of an old field and set them against the
  bounds as a bound on ℓ_k, as F8.1 does for torsion balances.

**Proposal:** (a) now, short, so step 1 of the sequence is closed for the young field; (b) becomes F8.7b after F8.1b.

## 3. η

MICROSCOPE bounds the composition dependence of free fall. The lab's WEP tests are passive: field defects in a
prescribed order, without composition. They show no dependence at 2–4 % of the fall (C2) and give no mechanism for a
violation. A number for η needs bodies of different composition, which needs the particle (step 4 of the sequence).
Proposal: F8.7 records "no mechanism for a violation found; η not computed".

## 4. What this card cannot say

- Nothing about the Sun's field (old) until F8.1b.
- Nothing about η of bodies of different composition until step 4.
- The bounds quoted in the question are to be verified against the literature before the freeze.

## Decisions for the author

1. Form (a) now (bookkeeping, RECORDED) and F8.7b after F8.1b; or wait (b).
2. η recorded as "not computed" until step 4.

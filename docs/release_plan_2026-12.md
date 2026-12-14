# Release plan: next version before Christmas 2026 (proposed 14 Dec; the release decision is the author's)

The working draft of 9–12 Dec (paper/main_draft_2026-12-12.pdf) was held back with "release after F8.1b". The
laboratory red flag (f81b_dev §21) then led to H6 (the kernel with G(2) = 0). The critical path is therefore
H6 → F8.1b → paper.

## Critical path

| # | step | where | cost | earliest |
|---|---|---|---|---|
| 1 | F6.13 optical, mixed (H6 S2, S3) | author's PC | ~2–3 h | 14 Dec evening |
| 2 | F6.13 beta (H6 S4) | author's PC | ~80 CPU-h, overnight | 15–16 Dec |
| 3 | H6 verdict assembled from the six parts; findings entry; author decides whether C5 replaces BD | here + author | 1 h | 16 Dec |
| 4 | F8.1b card draft 1: part A (structure, BD as frozen in development) unchanged; part B (far field, laboratory) with the kernel the author chooses in step 3 | here, author freezes | ½ day | 16 Dec |
| 5 | F8.1b test file from diag/f81b_d*.py; run (lens tools, minutes) | here | ½ day | 17 Dec |
| 6 | Paper: abstract, predictions, discussion, A_lab, B_changes, figures; draft PDF | here | 1–2 days | 18–19 Dec |
| 7 | Author's read; corrections; release (tag, PDF, Zenodo/arXiv as the author chooses) | author | — | 20–23 Dec |

Prepared now, before the verdict (step 6 in two variants):
- **H6 PASSED and C5 adopted:** the age predictions move from G(2) (τ⁶; conformal 0.10 k³ℓ_k²T) to G(5/2)
  (conformal −0.0145 k⁵ℓ_k⁴T, age_T_review §10); the laboratory contradiction is removed (δU/U ~ 5e-64 at 1 m,
  age_T_review §8); P-predictions that quote the BD age coefficients are rewritten; the kernel choice is stated as an
  open axiom-level question (H6 card §7).
- **H6 FAILED or not adopted:** the laboratory contradiction stays and is stated in the discussion as an open problem
  of the BD action (f81b_dev §21–23); the age predictions keep their BD form with that caveat.

## Not on the critical path (reported as in progress in the release)

- F6.8i (old plane-wave field): D7 finishes after F6.13; card draft 1 (core |σ̂| ≤ 6 measured, tails reported,
  f68i_dev §22–24) is written in parallel; the paper keeps the development numbers labelled as such.
- Q.4, H5 and the remaining planned tests.

## Rules kept

Cards are frozen and verdicts accepted only by the author; nothing unverified is stated as a result; every number in
the paper points to a record.

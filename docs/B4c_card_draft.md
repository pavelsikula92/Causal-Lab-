# Card B4c (draft 0, 22 Dec 2026): a free test body falls toward a localised load in a growing 3+1 order

**Status: draft 0, FROZEN 22 Dec 2026 (decision 83).** Test F5.2g (phases/F5_gravity/F5_02g_chain_fall_3p1.py). Roadmap step 2 (decision 64):
the passive side in the same order whose active side F5.2f (B4b, decision 82) established. Numbers in section 5 decide
nothing. F5.4 (the Newtonian limit from structures, without an inserted source) stays reserved for the version in which
the source is a structure (F5.5).

## Question

> In the 3+1 order grown around a localised inserted load (the B4 growth), does a free body (the longest chain between
> two events at the same place) rise against the field and fall back as in the theory's geometry of that source, i.e.
> does a free body fall toward the source with the strength of the field the order made for itself?

## 1. Why a chain, not a wall

The walls of the C0 field are not the test body for the Newtonian fall in 3+1: their passive weight is E − 2σ, so a kink
(σ = E) is pushed away from the source, as a domain wall in general relativity (docs/derivations/walls_in_curved_order.md
§3; F5.8 confirmed the wall follows the mean field of a prescribed order). A body without tension maximises its proper
time; in a causal set the free worldline between two events is the longest chain (the discrete geodesic). Between two
events p, w at the same place a time Δt apart, the maximal path in the static weak field Φ = L satisfies ẍ = −∇L and
rises against the field: δ(t) = (g/2)(t − t_p)(t_w − t), g = dL/dr, a bulge gΔt²/8 (the thrown body that falls back).

## 2. Model

The B4 growth unchanged (diag/b4_growth.py, as F5.2e and F5.2f): ρ 30, R 5.5, T 7, Lmin −0.4, ball load a 1, Q 1,
switched on over t 0.25–1.25, cone mode 2 (optical length), density ρΠ⁻². Loads κQ 0 and 0.5 on common candidates and
marks.

## 3. Readout (diag/b4c_chainfall.py)

- Pairs: p realised in r ∈ [1.25, 1.75), t ∈ [2.5, 3) (600 probes per order), w realised a time Δt ∈ [3.5, 4) later
  within |x_w − x_p| < 0.3 (about 400 pairs per order).
- For each pair the interval members, the longest chains f from p and b to w (dynamic programming on the order's own
  relation), the events on any maximal chain (f + b − 1 = L_max), their radial offset δ from the straight line p → w.
- Per order g_hat = Σ δφ / Σ φ², φ = (t − t_p)(t_w − t)/2, over all its pairs.
- Per sprinkling G = g_hat(κQ 0.5) − g_hat(0) (paired, same candidates).
- Reference G_ref: the same readout on sprinklings of the field box_g + κ dg(r) (the F5.2f clock reference: the
  continuum with the C0 kernel's interior response; diag/b4_sprinkref rule, no growth), paired with flat sprinklings.

The readout has a discreteness bias of its own (the longest chain follows the geodesic only on average): on the
reference geometry G_ref is 0.93 of the continuum dL/dr (development, section 5). It is the same on both sides of G/G_ref
and is reported, not judged.

## 4. Criteria

**INSTRUMENT_FAILED** if any of: no candidate with L < Lmin; |density − 1| + 3 SE < 0.003 at both loads; the realised
events of every run match the regenerated sprinkling; the flat arms carry no fall: |g_hat(0)| ≤ 3 SE for the grown and
the sprinkled flat orders; SE of G_ref ≤ 0.0006.

Otherwise **PASSED** if |G/G_ref − 1| ≤ 0.20, **FAILED** if not (point estimate over 256 sprinklings, seed 0, and 1000
reference sprinklings).

Tolerance: development offset −0.035 (F5.2g's own task/evaluate on 56 orders) + 3 SE of the decisive run (per-order sd
0.0120 grown and 0.0116 reference: SE of the ratio 0.050), 0.186, rounded up to 0.05: 0.20. If the fall is as the
development shows, the condition misses by noise with probability about 0.1 %.

What it separates: no fall (G = 0, ratio −1), repulsion (a wall-like passive weight), and a factor two in the coupling of
slow bodies (as between the light bending and the Newtonian fall). It does not resolve effects below 20 %.

## 5. Development numbers (decide nothing)

F5.2g's own task/evaluate on 56 cached orders (16 'B4dev', the 32 F5.2e runs, 8 smoke orders of F5.2f base 7) and 400
development references (base 43000); all instruments OK, the condition holds
(diag/out/b4c_f52g_devcheck_20261222.txt):

| quantity | value |
|---|---|
| grown g_hat, κQ 0.5 / 0 | 0.0188 ± 0.0023 / 0.0023 ± 0.0025 |
| G (paired) | 0.0165 ± 0.0016 |
| reference g_hat, field / flat | 0.0176 ± 0.0009 / 0.0005 ± 0.0009 |
| G_ref | 0.0171 ± 0.0006 |
| G/G_ref − 1 | −0.035 ± 0.100 |
| continuum dL/dr of the reference field at r 1.527, t 4.62 | 0.0184 (G_ref/it 0.928) |
| the grown order's own dL/dr (fit over r 1–2, t 3–7) | 0.0208 ± 0.0002 |
| Newton κm/(4πr²)·k(r) with the realised active mass 1.209 | 0.0202 |

Earlier development with box_g alone as the reference field (300 sprinklings, diag/out/b4c_chainfall_sprinkled_300.txt):
G_ref 0.0184 ± 0.0008 against the continuum 0.0208 (0.88). Probe density (16 sprinklings each): 2000 probes with
|x_w − x_p| < 0.4 lower the per-order sd by 19 % at about four times the cost; the band r [1.1, 1.5) raises the signal by
about 20 %. Neither is used: the card keeps the geometry of the development rows.

Reported limitation: the reference field adds the kernel's interior response linearly (as F5.2f); the second-order rise
of the active mass that it implies outside the ball (about 4 % in g) is not in it. It is within the tolerance and is the
same as in F5.2f's clock reference.

Smoke run (22 Dec, `--quick --seed 7`, after the tolerance was committed; 2 sprinklings, 4 references; decides
nothing): every part runs end to end; INSTRUMENT_FAILED only by the SE of so few sprinklings (density at κQ 0.5,
reference SE); 352 s per growth.

## 6. What the outcome says

**PASSED:** in the order that a localised source grew around itself, a free body falls toward the source as in the
theory's geometry of that source, to 20 %. With F5.2f (the active side: 1/r, active mass, clocks) this closes in one 3+1
order the chain source → order → free fall, with an inserted source (mechanism level). The equality of the active and
passive masses of one structure (F5.7) and a structure as the source (F5.5) remain.

**FAILED:** a free body in the grown order does not fall as in the geometry; the sign and size of G say how.

## 7. Files

Test phases/F5_gravity/F5_02g_chain_fall_3p1.py (ID F5.2g). It imports diag/b4_growth.py, b4_continuum.py, b4_dev.py,
b4b_metrics.py (unchanged since decisions 80 and 82), diag/b4c_chainfall.py (new) and the frozen F5.2f test (for the
interior response dg); their sha256 is recorded at the freeze. Seeds "F5.2g", "F5.2g-ref"; seed 0 decides. The smoke
run used `--quick --seed 7`; no decisive sprinkling is seen before the run. Cost about 50 core-hours (about 5–6 h with
10 workers, overnight).

sha256 at the freeze (22 Dec, LF):

| file | sha256 |
|---|---|
| phases/F5_gravity/F5_02g_chain_fall_3p1.py | bda092cfe6254cd857b0f89324bdfd46d1684498b1bed42a173d8c3f3ae6802e |
| diag/b4c_chainfall.py | 1693b4acd239dfe4c52004733d6b2f0518b62725c8c34b78c020256e4cf84954 |
| diag/b4_growth.py | 60a298ff5f230aedaa921226eb82c3a63fc8a77fd15d1482a12db90cc1f9d560 |
| diag/b4_continuum.py | 950e34358447bdc97c727e41a140710da95a995ed0e9c025a71edca604b5e1e5 |
| diag/b4_dev.py | b805e87b4047451f45f629707014f3d575f356e56195e105ea8f4d1854091ddf |
| diag/b4b_metrics.py | 71863a25262c05f980d1e74984c7d23c83d9b55acae0a88bb3e7014bd771ccd1 |
| phases/F5_gravity/F5_02f_growth_localised_3p1_b.py | 00d7f9caa24b8c1b2615e4a4c49347f6f818c8bfcb742e62ca092a8e6d237278 |

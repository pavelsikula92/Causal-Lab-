# Branch R: a recursive field rule on causal diamonds (plan, 25 Dec 2026; NOT a card, decides nothing)

**Why.** The C0 rule (card C0, not frozen; decision 25-26) writes the field as a retarded Green sum over the whole past
cone, φ(v) − δJ(v) = φ0(v) − c Σ_{u≺v} w(n(u,v)) J(u). Its noise grows as t^(0.85-1.2), so in 3+1 the substrate reaches
T ≈ 6-8 at ρ 30, while a sine-Gordon oscillon needs t ≈ 50-100 to form and lives ≈ 700 (diag/osc/README_osc_20261224.md).
Branch R looks for a rule in which the past enters only through data near a recent boundary.

**Ground rules (the author, 25 Dec; decision 84).** A separate experimental branch: C0 and its implementation are not
changed or extended. The question is not the source term but the discrete equivalent of Cauchy data: which set of
events carries enough information to determine the next step. A slice privileges a time layer; the causal diamond
D(w, v) = {u : w ≺ u ≺ v} is defined by the order alone. Its boundary is not automatically sufficient data; that is to
be shown. The tangential/derivative term may destroy the gain and is not assumed. Diffusive noise growth (√N) is a
testable prediction, not an expected result: in general ε_{k+1} = A_k ε_k + η_k, and the transfer A_k may amplify or
correlate. Huygens (no tail inside the cone) holds for the continuum massless equation; the discrete propagator may
have an effective tail (the layer kernels already show an apex deficit and a 1/r² tail of the links removed by
Σ w = 0), so it is to be checked, not assumed.

**Three mechanisms kept apart (the author, 25 Dec, 15:02).** Branch R is not the five-layer kernel and does not
address the cusp:
- the five-layer kernel C5 (H6, F6.13/F6.13b) is a kernel of the gravitational *action*; it removes specific linear
  age terms of the static response;
- branch R concerns the *propagation rule* of the source field (C0, whose Green weight MV8 is also a layer kernel,
  but a different object with a different job): it is meant to limit the accumulation of randomness;
- neither of them, by itself, settles the persisting cusp tail of old fields (F6.8i, the age term at the first
  arrival of light, γ^(11/7)).
They may be related, but no result is carried from one to another without its own test. In this branch "kernel" means
the C0 Green weight only.

**R0, the continuum identity (done; diag/rbranch/r0_diamond_identity.py).** For a free massless field and any w ≺ v,
in the frame of the axis w → v (proper time τ), with F(s) = s·M_s and M_s the mean of φ over the 2-sphere of radius s
on the future light cone of w (at time t_w + s):

    φ(v) = dF/ds at s = τ/2,

so φ(v) needs φ only on the null boundary of the diamond, near its equator sphere S(w, v) = ∂J⁺(w) ∩ ∂J⁻(v), and the
derivative runs along the null generators, inside the data surface: no transverse time derivative ∂_t φ. (Proof: F
solves the 1+1 wave equation in (s, t) with F(0, t) = 0, so F = f(t + s) − f(t − s) and φ(axis, t) = 2 f′(t); on the
cone of w, F(s, t_w + s) = f(t_w + 2s) − f(t_w).) Checked on an exact off-centre spherical pulse with w and v off its
centre: |dF/ds − φ(v)| ≤ 2.4e-7 (quadrature). With a source J: φ(v) = dF/ds|_{τ/2} − ∫_{D(w,v)} G_ret(v, u) J(u), since
the retarded field of sources inside J⁺(w) vanishes on ∂J⁺(w); the source enters only from inside the diamond.

Discrete reading to be built: the equator events E(w, v) = {u ∈ D(w, v) : n(w, u) ≤ m, n(u, v) ≤ m}; s along a generator
from the interval counts; the source sum = the C0 sum restricted to u ≻ w. Open already here: any w ≺ v works in the
continuum, but the set of w at a given n(w, v) is a hyperboloid (non-compact), so an order-defined choice of w (or a
bounded average) is part of R3.

**Tests (the author's table, 25 Dec).**

| test | must show |
|---|---|
| R1, reconstruction without a source | the field is rebuilt from discrete boundary data without summing the whole past |
| R2, local source | sources older than the depth of the diamond do not enter the step by an explicit sum |
| R3, invariance | the result depends on the order, not on coordinates or a chosen slice (validated on sprinklings with Lorentz-boosted readout coordinates; the algorithm itself uses none) |
| R4, the derivative term | the order-defined replacement of the generator derivative adds less noise than it saves |
| R5, noise scaling | the growth of the sd with the number of steps, measured; the transfer A_k measured, not assumed |

First step after R0: R1 on a Poisson sprinkling of flat 3+1 with a known free field given on the events (the exact
pulse), φ(v) rebuilt from E(w, v) alone; the scatter of one step against m, τ and ρ (the per-step noise η, which sets
whether √N would suffice for an oscillon of 4-5 rad at t ≈ 100).

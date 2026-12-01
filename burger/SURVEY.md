# Survey: how could the Carleman / quantum-Carleman programme be improved?

This note collects the weaknesses we actually observe in the reproduction and
maps them to concrete ideas in the literature, ordered by how much they would
change the conclusions of Gonzalez-Conde *et al.* (PRR **7**, 023254 (2025)).

---

## 0. What our numbers say the bottlenecks are

1. **Truncation is not the binding error at small `N`.**
   `Re = 3.3, N = 8` (`R = 4.6`): the truncation error falls from `4.8e-3`
   (`C = 1`) to `2.1e-7` (`C = 5`), but the error against the *exact* PDE stays
   at `2.8e-1` because a second-order finite-difference grid with `N = 8`
   cannot represent the boundary layers.  Refining the grid, not raising `C`,
   is what buys accuracy there.
2. **Truncation collapses onto `R` alone** (`s4_truncation.png`): at fixed `C`
   the error is a monotone function of `R`, independent of whether the change
   in `R` came from `N` or from `Re`.  So any improvement that lowers `R` for
   fixed physics directly buys truncation accuracy.
3. **Breakdown for `R >> 1`** (`Re = 80, N = 32`, `R = 769`): the error
   *increases* with `C` (`0.79 -> 1.23 -> 1.92`), i.e. the truncated series
   is outside its convergence radius.
4. **Region III is real but fragile**: with forcing narrower than the
   Kolmogorov scale, refining until `Δx < σ` gives `4e-3` error at `R = 44`,
   while the coarse `R = 1.9` grid is off by `91%`.  `R` alone is not a
   sufficient efficiency criterion.
5. **The quantum part is asymptotically dominated by state preparation and
   block encoding**, not by the ODE solver: in our `N=4, C=2` run the circuit
   reproduces `e^{At}y0` to `1e-14`, while post-selection succeeds with
   probability `≈ 0.49` per step.

---

## 1. Lowering `R` for the same physics

`R = (||u0|| ||F2|| + ||F0||/||u0||) / |Re λ1|` contains three knobs that are
*not* physical: the norm in which `u0` and `F2` are measured, the scaling of
the state, and the choice of `λ1`.

* **Rescaling / preconditioning of the Carleman tower.**
  Costa, Berry *et al.*, *Further improving quantum algorithms for nonlinear
  differential equations via higher-order methods and rescaling*
  (arXiv:2312.09518) rescale the lifted state so that the effective
  subnormalisation — and hence `R` — shrinks, at the cost of a different
  block-encoding constant.  This is the cheapest single improvement to try:
  it is a pure change of variables in `src/burgers.py`.
* **Weighted / energy norms.**  `R` is norm-dependent; using an
  `H¹`/energy norm, or the norm induced by the symmetric part of `F1`, can
  lower `||F2||` by an `N`-dependent factor for smooth flows.
* **Higher-order and adaptive truncation.**  Instead of a fixed `C`, increase
  `C` only while the last retained order is above a tolerance
  (`t*`-aware stepping).  Our data (`s4`) show a factor `~3` gain per order at
  `R ≈ 96`, so adaptive `C` mostly saves circuit depth, not accuracy.
* **Time-dependent `R`.**  `R` is defined at `t = 0`; the nonlinear weight
  decays as the flow dissipates.  A time-local `R(t)` would let one start with
  a large `C` and reduce it, which is what a time-marching solver
  (Fang *et al.*, *Time-marching based quantum solvers for time-dependent
  linear differential equations*, Quantum **7**, 955 (2023)) naturally does.

## 2. Beyond global Carleman: local / piecewise linearisation

* **Carleman–Grad / moment closures.**  Sanavio, Mauri, Succi,
  *Carleman–Grad approach to the quantum simulation of fluids*
  (arXiv:2406.01118) keep only a physically motivated finite set of moments
  instead of the full tensor tower — the same idea as Grad's moment closure in
  kinetic theory.  For Burgers this reduces `dim = Σ N^k` to `O(N)`.
* **Three Carleman routes** (Succi, Sanavio *et al.*, arXiv:2402.16686)
  compare (i) direct Carleman, (ii) Carleman on the Liouville/PDF level, and
  (iii) Carleman–Grad; route (ii) is attractive for flows with noise.
* **Koopman / linear-representation approaches** (Lin *et al.*,
  arXiv:2202.02188) show that finite-dimensional linear embeddings of
  nonlinear dynamics are generically *not* closed — a useful sanity check on
  how much of the Carleman tower is really needed.
* **No-dissipation Carleman** (Wu *et al.*, arXiv:2405.12714) revisits the
  convergence conditions when `Re λ1 ≥ 0`; relevant if one wants to drop the
  diffusion term (inviscid limit), where our `R` diverges.

## 3. Better quantum linear-ODE solvers

Our implementation is the 2017 Taylor-series LCU algorithm.  Improvements:

* **QSVT / quantum singular-value transformation** for `e^{At}` gives optimal
  `polylog(1/ε)` precision and removes the explicit `K`-term sum
  (Low & Chuang, PRL **118**, 010501 (2017); Berry *et al.*, *Quantum
  algorithm for linear differential equations with exponentially improved
  dependence on precision*, CMP **356**, 1057 (2017)).
* **Time-marching with `O(1)` block-encoding queries per step**
  (Fang *et al.*, Quantum **7**, 955 (2023)) avoids the `K`-fold increase in
  circuit depth we pay for large `||A||T`.
* **Improved linear/nonlinear solvers** (Krovi, Quantum **7**, 913 (2023))
  reduce the dependence on the subnormalisation and on `C`.
* **Childs & Liu, quantum spectral methods** (Quantum **5**, 587 (2021)) and
  **Montanaro, finite-element quantum algorithms** (PRA **93**, 032324 (2016))
  offer spectral-accuracy discretisations, which attack bottleneck (1)
  directly: with a spectral basis, `N = 8` already resolves what our
  finite-difference grid needs `N ≈ 100` for, and the discrete `R` drops
  accordingly.
* **Schrödingerisation** (Jin, Liu, Yu, arXiv:2212.13969; Jin & Liu,
  arXiv:2312.08025) maps the PDE to a Hamiltonian simulation problem and
  avoids the Carleman truncation altogether — the most radical alternative,
  at the cost of an extra "warped phase" dimension.

## 4. Block encoding and state preparation

* Our exact unitary dilation is `O(4^m)` — fine for `m = 5`, impossible in
  practice.  Sparse-access or Pauli-LCU block encodings of `F1` and of the
  Kronecker-structured `F2` are the realistic route; the tensor structure of
  `F2 = -I ⊗ D1` (up to index ordering) makes a **structured** block encoding
  possible with `O(log N)` gates, which is the natural next step here.
* **Amplitude amplification of the post-selection.**  We discard `≈ 50%` per
  step.  Oblivious amplitude amplification recovers a quadratic
  (`1/p` instead of `1/p²` overall) improvement, and is required for any
  end-to-end complexity claim.
* **State preparation of `y0 = u0^{⊗k}`** is itself a `C`-fold tensor power;
  it can be prepared with `O(C log N)` gates from a single `u0` preparation,
  which our current `initialize` does not exploit.

## 5. Error metrics and the efficiency frontier

* The paper's `R` is a *sufficient* condition.  Our data show convergence at
  `R = 44` (Region III) and at `R = 4.6` far beyond the model radius
  `t* = -log(1-1/R) ≈ 0.25`, so `R` is conservative.
* A sharper criterion would combine `R` with the **discretisation error**
  `~ Δx² ||u_xx||` and the **Kolmogorov-scale criterion** `Δx ≲ η`.  The
  three-regime picture (truncation-limited / discretisation-limited /
  scale-limited) is exactly what our `s3`, `s4`, `s6` figures show, and would
  make a better "efficiency map" than `R = 1` alone.
* For the frontier itself, note that our numerical `R ≈ 0.6 Re (N/4)^1.25`
  is grid-dependent: the `N`-scaling is an artefact of the finite-difference
  `||F2|| ∝ Δx^{-3/2}`.  Reporting `R^KS` (the paper's continuum version,
  Eq. 547) removes this and is the right quantity for comparing with DNS
  practice.

## 6. Physics extensions worth trying next

* **2-D / 3-D Navier–Stokes** with the same machinery: `F2` becomes a sum of
  two quadratic terms, the Carleman tower grows as `N^{2k}` in 2-D, so the
  moment-closure ideas of §2 become essential.
* **Forcing at a scale below `η`** (Region III) with *time-dependent* forcing:
  the paper only treats constant `F0`; a periodic forcing would test whether
  the Region III conclusion survives when the forcing itself is nonlinear.
* **Vector fields / coupled systems** (the paper's Section 2 extension):
  our scalar code generalises by block-structuring `F2`.

## 7. Concrete next steps for this repository

| priority | change | expected effect |
|---|---|---|
| 1 | Chebyshev/spectral discretisation instead of FD | removes bottleneck (1); `N` drops by ~10x at the same accuracy |
| 2 | rescaling of the Carleman tower (arXiv:2312.09518) | lowers `R`, extends Region II |
| 3 | structured block encoding of `F2` + amplitude amplification | makes the quantum cost meaningful |
| 4 | time-marching QSVT solver instead of Taylor LCU | removes the `K`-fold depth |
| 5 | Carleman–Grad truncation | `O(N)` instead of `O(N^C)` dimensions |
| 6 | adaptive `C` with `R(t)` | circuit-depth savings at fixed accuracy |

## References (all present in the paper's bibliography)

* Liu *et al.*, PNAS **118**, e2022386118 (2021) — Carleman linearisation and `R`.
* Berry, Childs, Ostrander, Wang, CMP **356**, 1057 (2017) — Taylor LCU.
* Low & Chuang, PRL **118**, 010501 (2017) — QSVT.
* Xin *et al.*, PRA **101**, 032307 (2020) — experimental linear-ODE solver.
* Childs & Liu, Quantum **5**, 587 (2021) — quantum spectral methods for PDEs.
* Montanaro, PRA **93**, 032324 (2016) — finite-element quantum algorithms.
* Fang *et al.*, Quantum **7**, 955 (2023) — time-marching solvers.
* Krovi, Quantum **7**, 913 (2023) — improved linear/nonlinear solvers.
* Costa *et al.*, arXiv:2312.09518 — higher-order methods and rescaling.
* Sanavio, Mauri, Succi, arXiv:2406.01118 — Carleman–Grad.
* Succi, Sanavio *et al.*, arXiv:2402.16686 — three Carleman routes.
* Lin *et al.*, arXiv:2202.02188 — limits of linear representations.
* Wu *et al.*, arXiv:2405.12714 — Carleman without dissipativity.
* Jin, Liu, Yu, arXiv:2212.13969 — Schrödingerisation.
* Budinski, QIP **20**, 219 (2021); Itani *et al.*, arXiv:2304.05915 —
  lattice-Boltzmann quantum fluid solvers.
* Tennie, Laizet, *et al.*, arXiv:2406.04826 — review of quantum computing
  for nonlinear PDEs and turbulence.

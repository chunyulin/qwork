# Quantum Carleman linearisation for the 1-D Burgers equation

Reproduction and extension of

> J. Gonzalez-Conde, S. S. Bharadwaj, D. Limbu, A. Peralta, A. Garcia-Lopez,
> J. M. Lorenz, E. Solano, D. L. Campbell, *Quantum Carleman linearisation
> efficiency in nonlinear fluid dynamics*, Phys. Rev. Research **7**, 023254
> (2025) — arXiv:2410.23057.

The goal is (i) to reproduce the paper's classical Carleman-truncation
numerics for a 1-D viscous Burgers flow, (ii) to understand the efficiency
parameter `R` and the `N`–`Re` efficiency map, and (iii) to add a genuine
(if small-scale) quantum simulation of the same linearised system.

---

## 1. The model

We solve

```
u_t + u u_x = nu u_xx + f(x),      x in [-1/2, 1/2],   u(±1/2) = 0
```

with `nu = 1/Re`.  A second-order central finite-difference discretisation on
`N` interior points gives the quadratic ODE

```
dU/dt = F1 U + F2 (U ⊗ U) + F0,        U in R^N .
```

`src/burgers.py` builds `F1`, `F2` and provides:

| function | purpose |
|---|---|
| `burgers_operators` | `F1`, `F2`, grid |
| `carleman_matrix` | truncated Carleman matrix for orders `1..C` |
| `carleman_trajectory`, `carleman_endpoint` | Carleman evolution (`expm_multiply`) |
| `nonlinear_reference` | high-accuracy nonlinear ODE = "infinite `C`" limit |
| `cole_hopf_exact` | **exact** PDE solution (Cole–Hopf + Neumann eigenfunctions) |
| `carleman_R` | efficiency parameter `R` |

### Exact solution

For `u0 = sin(2πx)` with homogeneous Dirichlet data, Cole–Hopf gives
`u = -2ν φ_x/φ` with `φ_t = ν φ_xx`, `φ_x(±1/2)=0` and

```
φ0(x) = exp(-(1-cos(2πx))/(4πν)) .
```

Expanding `φ0` in the Neumann modes `cos(nπ(x+1/2))` gives a closed-form
solution, used as the ground truth for every comparison.

### Carleman linearisation

With `y_k = u^{⊗k}` the system is lifted to

```
d/dt [y_1; y_2; ...; y_C] = A [y_1; ...; y_C] ,
```

where the `C -> C+1` coupling is dropped.  The error of this truncation is
controlled by Liu et al.'s parameter (paper Eq. 346)

```
R = ( ||u0|| ||F2|| + ||F0||/||u0|| ) / |Re λ1| ,       R < 1  =>  efficient
```

and the convergence radius for `R > 1` is `t* = -log(1 - 1/R)`.

---

## 2. Scripts and figures

Everything is in `scripts/`, outputs in `plot/` (PNG) and `results/` (JSON).

| script | figure | content |
|---|---|---|
| `s1_shock_width.py` | `s1_shock_width.png` | steady viscous shock `tanh(x/2ν)`, shock width `δ ≈ ν`, formation from `u0=-x` |
| `s2_resolution.py` | `s2_resolution.png` | Re=80, `N=30/40/80/160` vs exact, energy spectrum, 2nd-order convergence in `Δx` |
| `s3_carleman_evolution.py` | `s3a_*`, `s3b_*` | time evolution for several `C` vs exact: convergent (`Re=3.3, N=8, R=4.6`) and breakdown (`Re=80, N=32, R=769`) |
| `s4_truncation_error.py` | `s4_truncation.png` | truncation error vs `C` and the collapse onto `R` |
| `s5_frontier.py` | `s5_frontier.png` | numerical `R(N,Re)` map with the `R=1` and `Re=N` frontiers; analytic five-region diagram |
| `s6_forcing.py` | `s6_forcing.png` | Region III: Gaussian forcing with `σ=0.03` below the Kolmogorov scale |
| `s7_quantum_taylor.py` | `s7_quantum.png` | **quantum** Taylor-series LCU solution of `dy/dt = A y` (Qiskit/Aer) |

Run everything with

```bash
bash run_all.sh
```

(uses `/raid/lincy/ENV/qcfd/bin/python`).

---

## 3. Results

### 3.1 Shock structure (Fig. 4 of the paper)

Steady shock `u = tanh(x/2ν)` has width `δ ≈ ν`; for `ν = 0.05` the numerical
steady state of `u0 = -x` matches `tanh(x/0.1)` to plotting accuracy
(`s1_shock_width.png`).

### 3.2 Resolution (Fig. 5)

Re = 80, `u0 = sin 2πx`, `t = 1`, relative error vs the exact solution:

| N | 30 | 40 | 80 | 160 |
|---|---|---|---|---|
| rel. error | 4.9e-2 | 2.5e-2 | 6.1e-3 | 1.5e-3 |

Clean second-order convergence `~ Δx²`, and the error is flat once
`Δx < 0.015` (the Kolmogorov scale quoted in the paper).

### 3.3 Time evolution and truncation (Figs. 4, 7)

`Re = 3.3`, `N = 8`, `R = 4.56` — the truncation error (against the same-grid
nonlinear solution) drops as

| C | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| trunc. err. | 4.8e-3 | 4.8e-3 | 3.4e-5 | 3.3e-5 | 2.1e-7 |

while the error against the exact PDE saturates at `2.8e-1`: at this grid the
**discretisation error dominates**, not the Carleman truncation.  For
`Re = 80, N = 32` (`R = 769`) the truncation error *increases* with `C`
(`0.79 -> 1.23 -> 1.92`), the classic breakdown of the method.

`s4_truncation.png` shows the same message across ten `(N,Re)` pairs: at fixed
order `C`, the error is a monotone function of `R` only, so `R` — not `N` or
`Re` separately — controls the truncation.

### 3.4 Efficiency map (Fig. 6)

For this normalisation (`u0 = sin 2πx`, unit amplitude, `L = 1`) the numerical
`R(N,Re)` is well fitted by `R ≈ 0.6 Re (N/4)^1.25`, so `R < 1` only for
`Re ≲ 2`.  `s5_frontier.png` shows the `R = 1` contour together with the
Kolmogorov line `Re = N`, plus the analytic five-region diagram of the paper
(regions I–V) for their illustrative parameters.

### 3.5 Forcing below the Kolmogorov scale (Fig. 7, Region III)

`Re = 3.3`, `u0 = -sin 2πx`, `f = exp(-x²/2σ²)`, `σ = 0.03`, `t = 1/(3U0)`.
Error of the discrete solution against a fine (`N = 800`) reference:

| N | 4 | 6 | 8 | 10 | 20 | 40 |
|---|---|---|---|---|---|---|
| R | 1.9 | 3.2 | 4.6 | 6.2 | 16.2 | 44.0 |
| error | 9.1e-1 | 7.0e-1 | 4.2e-1 | 2.1e-1 | 1.6e-2 | 4.2e-3 |

The coarse grid (`R < 1`) is *physically wrong*, while refining until
`Δx < σ` gives an accurate solution **even though `R > 1`** — the paper's
Region III conclusion.  The Carleman `C = 2` solution tracks the nonlinear
solution at every `N`, confirming that the discretisation, not the
truncation, is the limiting error.

### 3.6 Quantum simulation (extension)

The paper itself contains no quantum circuits, so we add a genuine one.
Using the Berry–Childs–Ostrander–Wang Taylor-series LCU algorithm,

```
y(T) ≈ Σ_{j=0}^{K} (AT)^j/j! y0 ,
```

with `A/||A||` block-encoded by an exact unitary dilation and
`c_j = (||A||T)^j/j!` prepared on a `j` register, we run the circuit on the
Qiskit statevector simulator and post-select the block-encoding ancilla.

Case: `N = 4`, `Re = 3.3`, `C = 2`, `dim A = 20`, `||A|| = 54.83`,
`dt = 0.005`, 10 steps, `K = 10`, **10 qubits**, 47 gates per step,
post-selection probability ≈ 0.49.

* overlap of the quantum state with `e^{At}y0`: `1.0000000` at every step;
* shape error vs the classical Carleman solution: `< 1e-14`;
* shape error vs the exact PDE: `2.6e-3 … 1.3e-2`;
* shape error vs the discrete nonlinear solution: `1.0e-4 … 3.7e-3`.

So the quantum algorithm reproduces the linear Carleman dynamics to machine
precision, and the entire physical error is the Carleman truncation — exactly
the error budget analysed in the rest of the project.

---

## 4. Layout

```
src/burgers.py              core discretisation / Carleman / exact solvers
scripts/s1..s7*.py          one script per figure group
plot/                       figures
results/                    JSON data behind every figure
SURVEY.md                   survey: possible improvements / further work
JOBS.md                     run ledger
job_list.json               machine-readable run ledger
run_all.sh                  regenerate everything
```

## 5. Environment

```bash
source /raid/lincy/ENV/qcfd/bin/activate
# numpy scipy matplotlib qiskit qiskit-aer pymupdf
```

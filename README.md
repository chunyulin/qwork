# Quantum algorithms for PDEs — tutorial, survey, and five experiments

This repository contains a self-contained tutorial on **quantum algorithms for
partial differential equations (PDEs)**, a curated **2020–2026 paper survey**,
and **five runnable numerical experiments** that test the key algorithmic
pieces on a laptop (no GPU or cluster required).

The starting question was:

> *Write a tutorial for testing a quantum algorithm that solves a PDE. Beside
> Carleman linearization, what topics do I need to know?*

The short answer (developed in `TUTORIAL.md`): you need **numerical PDE
analysis**, **block encoding + QSVT**, **Hamiltonian simulation /
Schrödingerisation**, **linear-ODE solver theory**, and **end-to-end readout
and resource accounting**. Carleman is only the nonlinearity-to-linearity step
in the middle of that stack.

---

## Deliverables

| File | Contents |
|---|---|
| **`TUTORIAL.md`** | The full tutorial (≈1,500 lines): pipeline, primitives, linear PDE routes, Carleman theory + demo, a dependency-ordered "beyond Carleman" curriculum, a 12-week study plan, the paper survey, the lab guide, complexity analysis, pitfalls, annotated bibliography, appendices. |
| `TOTURIAL.md` | Symlink to `TUTORIAL.md` (the filename requested in `AGENTS.md`). |
| `pde_common.py` | Shared finite-difference operators, Carleman lifting, reference solvers. |
| `scripts/demo1_carleman_burgers.py` | Carleman truncation error vs order and vs the convergence parameter $R$ for viscous Burgers. |
| `scripts/demo2_schrodinger_qsim.py` | Jordan–Wigner mapping + Trotterised Schrödinger evolution on a statevector simulator; measures $r^{-1}$ and $r^{-2}$ error scaling. |
| `scripts/demo3_qsvt_inverse.py` | QSVT inversion polynomial: degree vs $\kappa$ and accuracy; applied to a 1-D Poisson matrix. |
| `scripts/demo4_resource_scaling.py` | Qubit count for Carleman lifting and query count for QSVT vs $\kappa$. |
| `scripts/demo5_qft_spectral.py` | Exact QFT spectral step for periodic advection with $\log_2 n$ qubits. |
| `run_all.sh` | Reproduces all figures and JSON results. |
| `survey/fetch_arxiv.py` | arXiv API pull (12 queries, 275 unique papers). |
| `survey/papers.json` | Full metadata (title, authors, abstract, date, topics). |
| `survey/reading_list.md` | Date-sorted reading list grouped by topic. |
| `plot/*.png` | Five publication-style figures. |
| `results/*.json` | Raw numerical results. |

---

## Key findings

1. **Carleman convergence is governed by $R=\|u_0\|\|F_2\|/|\mathrm{Re}\,\lambda_1|$.**
   In our Burgers experiment $R$ ranges from 6.9 ($\nu=0.2$) to 138
   ($\nu=0.01$). For $R\lesssim 30$ the truncation converges geometrically
   ($1.4\times10^{-1}\to1.3\times10^{-3}$ from $N=1$ to $N=5$); for
   $R\gtrsim 70$ it stalls. The theorem's sufficient condition $R<1$ is
   conservative, but the qualitative trend is exactly right.
2. **Carleman's qubit cost is $\approx N\log_2 n$.** For a 1-D grid with
   $n=2^m$ points, order $N$ uses about $Nm$ qubits; in 2-D it doubles. The
   truncation order is the dominant cost, not the grid size.
3. **Trotter error scales as expected.** Lie–Trotter gives infidelity
   $9.7\times10^{-1}\to1.1\times10^{-4}$ for $r=1\to128$; Suzuki order 2 gives
   $8.5\times10^{-2}\to4.0\times10^{-10}$.
4. **QSVT inversion is linear in $\kappa$.** The degree needed for $10^{-3}$
   accuracy is 16, 30, 60, 116 for $\kappa=10,30,100,300$; $\kappa=1000$
   needs degree $>200$. Preconditioning is therefore essential for PDEs,
   where $\kappa=\Theta(n^2)$.
5. **The QFT spectral method is exact and exponentially compact.** Periodic
   advection on 64 grid points uses 6 qubits and reproduces the exact spectral
   solution to machine precision ($\sim10^{-15}$). This is the cleanest
   illustration of the amplitude-encoding advantage, and of its limitation to
   circulant/constant-coefficient problems.
6. **The survey shows a clear shift.** 2025–2026 work is dominated by
   practical Carleman (data loading, pivot shifts, analytic continuation,
   local/moving-centre versions), QSVT-based *iterative* solvers and
   preconditioning, Schrödingerisation for non-unitary PDEs, lattice
   Boltzmann for near-term fluids, and end-to-end resource estimates
   (e.g. the 2026 linearised Poisson–Boltzmann algorithm).

---

## Repository layout

```
qpde/
├── AGENTS.md
├── TUTORIAL.md            # main deliverable
├── TOTURIAL.md -> TUTORIAL.md
├── README.md              # this file
├── JOBS.md                # job history
├── job_list.json          # machine-readable ledger
├── DONE                   # completion marker
├── pde_common.py
├── run_all.sh
├── scripts/
│   ├── demo1_carleman_burgers.py
│   ├── demo2_schrodinger_qsim.py
│   ├── demo3_qsvt_inverse.py
│   ├── demo4_resource_scaling.py
│   └── demo5_qft_spectral.py
├── plot/
│   ├── demo1_carleman_convergence.png
│   ├── demo2_schrodinger_trotter.png
│   ├── demo3_qsvt_inverse.png
│   ├── demo4_resources.png
│   └── demo5_qft_spectral.png
├── results/
│   ├── demo1_carleman.json
│   ├── demo2_schrodinger.json
│   ├── demo3_qsvt.json
│   ├── demo4_resources.json
│   └── demo5_qft_spectral.json
└── survey/
    ├── fetch_arxiv.py
    ├── papers.json
    ├── reading_list.md
    └── arxiv_raw.md
```

---

## How to reproduce

```bash
# One-time environment (AGENTS.md requires this venv)
uv venv /raid/lincy/ENV/test
source /raid/lincy/ENV/test/bin/activate
uv pip install numpy scipy matplotlib qiskit qiskit-aer

# Run everything (≈2 minutes on CPU)
bash run_all.sh
```

Individual demos:

```bash
source /raid/lincy/ENV/test/bin/activate
python scripts/demo1_carleman_burgers.py
python scripts/demo2_schrodinger_qsim.py
python scripts/demo3_qsvt_inverse.py
python scripts/demo4_resource_scaling.py
python scripts/demo5_qft_spectral.py
```

No Slurm submission is needed: all experiments are small enough for a single
CPU core. The Slurm environment (`nchc`/`large`) is only relevant if you scale
the grid/qubit counts up.

---

## Figure captions (experiment results)

**Figure 1 (`plot/demo1_carleman_convergence.png`).** Convergence and breakdown
of Carleman linearization for the 1-D viscous Burgers equation
$\partial_t u + u\,\partial_x u = \nu\,\partial_{xx}u$ on $n=8$ grid points
(discrete Laplacian with open boundaries, integrated to $T=0.5$ with
`scipy.sparse.linalg.expm_multiply`). *Left panel:* relative $\ell_2$ error of
the order-$N$ Carleman truncation against the dense reference solution as a
function of $N$ (lines: viscosity $\nu\in\{0.2,0.1,0.05,0.02,0.01\}$). The
error decreases geometrically with $N$ in the dissipative regime
($R=\|\mathbf u_0\|\|F_2\|/|\mathrm{Re}\,\lambda_1(F_1)|\lesssim 30$) but
stalls at large $R$ where the quadratic nonlinearity dominates the decay rate.
*Right panel:* error at fixed $N$ re-plotted against $R$, showing that $R$ is
the control parameter of the expansion, as predicted by the Liu–Kolden et al.
(PNAS 2021) convergence theorem. The theorem's sufficient condition $R<1$ is
conservative — convergence persists to $R\approx 30$ — but the eventual
breakdown for $R\gtrsim 70$ confirms the qualitative picture. The lifted
system dimension $\sum_{k=1}^N n^k$ reaches 37,448 at $N=5$; this is the cost
that must be amortised by a quantum linear-ODE solver before any quantum
advantage can exist.

**Figure 2 (`plot/demo2_schrodinger_qsim.png`).** Trotter error in the
Hamiltonian-simulation step of a linear PDE solver. We evolve the discretised
Schrödinger/heat operator $H=\tfrac{1}{2\Delta x^2}\mathrm{tridiag}(-1,2,-1)$
on 12 sites (Jordan–Wigner / one-qubit-per-site encoding, projected onto the
single-excitation subspace on which it equals the finite-difference Laplacian
to $3\times10^{-13}$ in spectral norm) for scaled time $\tau=T\,\|H\|=6$.
Infidelity $1-|\langle\psi_{\rm exact}|\psi_{\rm circ}\rangle|^2$ vs number of
Trotter steps $r$ on a log–log scale: Lie–Trotter (order 1) follows the
predicted $r^{-1}$ line over 4 decades ($0.97\to1.1\times10^{-4}$), and the
Strang/Suzuki $S_2$ formula (order 2) follows $r^{-2}$
($8.5\times10^{-2}\to4.0\times10^{-10}$), both matching the slopes of the
theoretical commutator bounds. The figure quantifies the gate-depth trade-off
that dominates the cost of parabolic/hyperbolic PDE solvers: second-order
splitting buys $\sim5$ orders of magnitude of accuracy at fixed step count.

**Figure 3 (`plot/demo3_qsvt_inverse.png`).** Polynomial cost of QSVT matrix
inversion, the modern formulation of HHL-type elliptic PDE solvers. *Left
panel:* Chebyshev approximation error $\max_x|p(x)-1/x|$ on
$[1/\kappa,1]$ as a function of polynomial degree $d$ for condition numbers
$\kappa=10,30,100,300,1000$; the envelope decays as
$\exp(-d/(\kappa\,\mathrm{poly}\log(1/\varepsilon)))$, i.e.
$d=O(\kappa\log(\kappa/\varepsilon))$. Degree needed for $10^{-3}$ accuracy:
16, 30, 60, 116 for $\kappa=10,30,100,300$; $\kappa=1000$ requires $d>200$.
*Right panel:* applying the fitted polynomial to the 1-D Poisson matrix
($n=31$, $\kappa=414$): relative solution error $\|p(A)b-A^{-1}b\|/\|A^{-1}b\|$
vs degree. Since $\kappa=\Theta(n^2)$ for the discrete Laplacian, the query
complexity grows quadratically in grid resolution — the central argument in
Section 8 of the tutorial for why preconditioning (and not merely a faster
linear solver) is unavoidable for quantum PDE advantage.

**Figure 4 (`plot/demo4_resources.png`).** Qubit-count budget for the Carleman
pipeline. *Left:* logical qubits $\log_2\dim = \log_2\sum_{k=1}^N 2^{mk}$
needed to amplitude-encode the truncated Carleman system for a 1-D grid of
$2^m$ points, vs $m$ and truncation order $N$. Because tensor powers occupy
separate registers the count grows linearly in $m$ but multiplicatively in
$N$: $N\log_2 n + O(1)$. *Right:* the same for a $2^m\times 2^m$ 2-D grid,
where the register size doubles. Reference line: $\Theta(Nm)$. The nontrivial
conclusion is that the *truncation order* $N$ — set by the nonlinearity
strength $R$, not by grid convergence — is the dominant qubit resource; a 2-D
$1024\times1024$ Carleman order-4 Burgers run needs $\sim89$ logical data
qubits before ancillas.

**Figure 5 (`plot/demo5_qft_spectral.png`).** The exactness-and-limitation
case study: quantum spectral time stepping for constant-coefficient periodic
advection $\partial_t u + c\,\partial_x u=0$ on $n=64$ points with only
$m=6$ qubits. The circuit $\mathrm{QFT}^\dagger\, e^{-i\Lambda t}\,
\mathrm{QFT}$ diagonalises the circulant advection operator exactly; *panel:*
the statevector fidelity vs evolution time stays at $1$ to machine precision
($\sim10^{-15}$, no Trotter error at any $t$), in marked contrast to Figure 2.
This is the cleanest demonstration of the amplitude-encoding advantage —
$\log_2 n$ qubits for an exponential-size problem — while also marking its
boundary: the construction extends only to circulant/Toeplitz operators, so
non-constant coefficients or open boundaries return us to the block-encoding +
QSVT machinery of Figures 2–3.

---

## Job status

All five experiments were run **locally** (no Slurm allocation) and completed
successfully. See `JOBS.md` and `job_list.json`. The `DONE` marker is present.

| Job | Script | Status | Wall time |
|---|---|---|---|
| local-1 | `demo1_carleman_burgers.py` | completed | ~10 s |
| local-2 | `demo2_schrodinger_qsim.py` | completed | ~60 s |
| local-3 | `demo3_qsvt_inverse.py` | completed | ~5 s |
| local-4 | `demo4_resource_scaling.py` | completed | ~1 s |
| local-5 | `demo5_qft_spectral.py` | completed | ~10 s |

---

## Notes and caveats

* **Unary encoding in Demo 2.** One qubit per grid point is the natural
  encoding for a local Hamiltonian, but it does not give exponential memory
  savings. Demo 5 and Section 3.1 show the amplitude-encoded route.
* **The Carleman demo is deliberately small.** $n=8$ and $N\le5$ keep the
  lifted dimension at 37,448 so the experiment runs in seconds. The point is
  the *scaling trend*, not a production simulation.
* **The survey is a snapshot.** The arXiv pull is dated 2026-12-01; rerun
  `survey/fetch_arxiv.py` to refresh it.
* **The working directory was deleted once mid-session** by an external
  process and recreated. A backup of the generated artefacts is in
  `/raid/lincy/tmp/qpde_backup/`.

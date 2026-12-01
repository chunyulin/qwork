# Quantum Algorithms for Partial Differential Equations

### A hands-on tutorial, with a 2020–2026 paper survey and five runnable experiments

> **Scope.** This tutorial is for someone who already knows basic quantum
> computing (qubits, gates, amplitude encoding) and wants to understand how
> quantum algorithms are actually built for PDEs, what the real bottlenecks
> are, and what to learn *besides* Carleman linearization.
>
> **Companion code.** `scripts/demo1…demo5`, results in `results/`, figures in
> `plot/`, bibliography in `survey/`.
>
> **A note on the filename.** `AGENTS.md` asks for `TOTURIAL.md`; the real file
> is `TUTORIAL.md` and `TOTURIAL.md` is a symlink to it.

---

## Table of contents

0. [TL;DR: the ten things you need beyond Carleman](#0-tldr)
1. [The pipeline: PDE → ODE → quantum linear algebra](#1-pipeline)
2. [Primer: the quantum primitives that every PDE algorithm uses](#2-primer)
3. [Linear PDEs: two complementary routes](#3-linear)
4. [Nonlinear PDEs: Carleman linearization in detail](#4-carleman)
5. [Beyond Carleman: the full curriculum](#5-beyond)
6. [Paper survey 2020–2026](#6-survey)
7. [Hands-on lab: the five experiments in this repo](#7-lab)
8. [End-to-end complexity: when does quantum actually help?](#8-complexity)
9. [Pitfalls checklist](#9-pitfalls)
10. [Annotated bibliography](#10-bibliography)
- [Appendix A: deriving the Carleman matrix](#appendix-a)
- [Appendix B: block-encoding a finite-difference operator](#appendix-b)
- [Appendix C: glossary](#appendix-c)

---

<a name="0-tldr"></a>
## 0. TL;DR: the ten things you need beyond Carleman

Carleman linearization is only the *nonlinearity-to-linearity* step. A working
quantum PDE algorithm is a stack. From bottom to top:

| # | Topic | Why it is unavoidable | Where it bites |
|---|-------|----------------------|----------------|
| 1 | **Numerical PDE analysis** | The PDE must become a finite-dimensional, stable, well-conditioned problem *before* any qubit exists | Discretisation error, CFL, stiffness, boundary conditions, conditioning |
| 2 | **Block encoding** | Quantum computers cannot "apply a matrix"; they apply unitaries. A block encoding embeds $A/\alpha$ in a unitary | Normalisation $\alpha$, ancilla cost, oracle assumptions |
| 3 | **QSVT / qubitization / LCU** | The universal toolbox for turning a block-encoded $A$ into $p(A)$: inversion, exponentiation, filtering | Polynomial degree, condition number $\kappa$, parity constraints |
| 4 | **Hamiltonian simulation** | Parabolic/hyperbolic PDEs are naturally evolution problems; Trotter, Taylor, and qubitization are the workhorses | Commutator error, gate depth, $T\cdot\|H\|$ |
| 5 | **Linear ODE theory** | Even after Carleman you must solve a *linear ODE*, not a linear system. Time marching, high-order schemes, inhomogeneous terms | Number of time steps, stability, decay $q=\|u_0\|/\|u(T)\|$ |
| 6 | **Schrödingerisation** | Converts *non-unitary* (dissipative) and *nonlinear* PDEs into unitary Schrödinger equations in one extra dimension | Extra variable, normalisation, readout |
| 7 | **Koopman / Koopman–von Neumann** | Handles non-polynomial nonlinearities (e.g. $e^{iu}$, $\sin u$) that Carleman cannot | Infinite-dimensional, truncation, spectral pollution |
| 8 | **Alternative nonlinear routes** | Newton/Picard, variational (DQC/QPINN/VQLS), lattice Boltzmann, Monte Carlo | NISQ feasibility vs fault-tolerant scaling |
| 9 | **State preparation & readout** | The exponential advantage is in the *state*, but applications need a classical number | QRAM assumptions, tomography, amplitude estimation, observable cost |
| 10 | **End-to-end resource accounting** | Every "exponential speedup" claim is conditional; you must count qubits, gates, queries, and classical I/O | Dequantisation, condition number, precision, success probability |

**The one-sentence answer to "what else do I need?"**

> You need **numerical analysis** to make the PDE finite and stable,
> **block encoding + QSVT** to make the operator unitary,
> **Hamiltonian simulation / Schrödingerisation** to make the time evolution
> unitary, and **readout + resource analysis** to make the result classical.
> Carleman is just one of several ways to deal with the nonlinear term in the
> middle of that stack.

---

<a name="1-pipeline"></a>
## 1. The pipeline: PDE → ODE → quantum linear algebra

### 1.1 Method of lines

Almost every quantum PDE algorithm starts the same way. Take a PDE such as the
viscous Burgers equation

$$
\partial_t u + u\,\partial_x u = \nu\,\partial_{xx} u,
\qquad x\in(0,L),\ t>0,
$$

with initial condition $u(x,0)=u_0(x)$ and boundary conditions (Dirichlet,
Neumann, periodic, …). Discretise space on $n$ grid points
$x_1<\dots<x_n$ and replace derivatives by finite differences, finite
elements, or a spectral expansion. The result is a system of ODEs

$$
\frac{d\mathbf{u}}{dt} = F_1\mathbf{u} + F_2(\mathbf{u}\otimes\mathbf{u})
+ F_0(t),
\qquad \mathbf{u}(0)=\mathbf{u}_0\in\mathbb{R}^n,
\tag{1.1}
$$

where:

* $F_1\in\mathbb{R}^{n\times n}$ contains the **linear** part (diffusion,
  advection, reaction, boundary terms);
* $F_2\in\mathbb{R}^{n\times n^2}$ contains the **quadratic** nonlinearity
  (after discretisation, $u\,\partial_x u$ becomes a bilinear form);
* $F_0$ is a **source/forcing** term (inhomogeneous boundary conditions are
  usually moved here by lifting).

For a linear PDE, $F_2=0$ and (1.1) is a linear ODE. For a cubic
nonlinearity, $F_3\in\mathbb{R}^{n\times n^3}$ appears, and so on.

> **Key point.** The dimension $n$ is the number of *grid points* (or modes),
> not the number of physical dimensions. A 3-D $256^3$ simulation has
> $n\approx1.7\times10^7$.

### 1.2 What numerical analysis contributes

The quantum algorithm inherits every pathology of the discretisation. Before
touching qubits, you must decide:

* **Consistency and order.** How fast does the discrete solution converge to
  the PDE solution as $n\to\infty$? A second-order scheme needs $n\sim
  \varepsilon^{-1/2}$ in 1-D to reach error $\varepsilon$; a spectral method
  needs $n\sim\log(1/\varepsilon)$ for analytic data.
* **Stability.** Explicit time stepping is stable only if
  $\Delta t \lesssim \Delta x^2/\nu$ (diffusion) or $\Delta x/|c|$
  (advection). Stiff diffusion forces implicit schemes and hence **linear
  systems** at every step.
* **Conditioning.** The discrete operator's condition number $\kappa$ controls
  the cost of every quantum linear solver. For the 1-D Dirichlet Laplacian,
  $\kappa=\Theta(n^2)$; in $d$ dimensions, $\kappa=\Theta(n^{2/d})$ for a
  fixed total number of points. Preconditioning (multigrid, wavelet, spectral)
  is therefore not optional.
* **Boundary conditions.** Dirichlet/Neumann/Robin conditions change the
  operator's spectrum and the block encoding. Periodic conditions are the
  easiest (circulant → QFT); open boundaries are harder.
* **Conservation and dissipation.** A stable scheme has a logarithmic norm
  $\mu(F_1)<0$. This is exactly the quantity that appears in the Carleman
  convergence condition (Section 4).

### 1.3 The three quantum sub-problems

Every fault-tolerant PDE algorithm decomposes into:

1. **State preparation.** Load $\mathbf{u}_0$ (or $F_0$) into amplitudes.
   Cost: $\mathrm{polylog}(n)$ with QRAM, but $\Theta(n)$ in the worst case
   without it.
2. **Operator embedding + transformation.** Block-encode $A$ (or $H$) and
   apply a function of it: $A^{-1}$ (elliptic), $e^{-iHt}$ (hyperbolic), or a
   time-stepping polynomial (parabolic).
3. **Readout.** Extract a scalar (an observable, a norm, a point value) with
   amplitude estimation / Hadamard tests. Full tomography is exponentially
   expensive and is *not* what the speedup claims refer to.

### 1.4 Why linearity is the central difficulty

Quantum mechanics is linear. A PDE with a nonlinear term cannot be simulated
by a unitary whose generator depends on the state. There are only a few
strategies:

* **Lift** the nonlinear system to a linear one in a larger space (Carleman,
  Koopman, Liouville/level-set).
* **Linearise iteratively** (Newton, Picard) and solve a sequence of linear
  problems.
* **Optimise a variational ansatz** whose cost function contains the
  nonlinear residual (DQC, QPINN, VQLS).
* **Change the model** to a linear kinetic one (lattice Boltzmann / lattice
  gas) where the nonlinearity is a local collision rule.

Carleman is strategy 1. The rest of this tutorial is about the other
strategies and about the machinery that all of them need.

---

<a name="2-primer"></a>
## 2. Primer: the quantum primitives that every PDE algorithm uses

### 2.1 Amplitude encoding

A vector $\mathbf{u}\in\mathbb{C}^n$ with $\|\mathbf{u}\|_2=1$ is stored as

$$
|\mathbf{u}\rangle = \sum_{j=0}^{n-1} u_j\,|j\rangle,
\qquad n=2^m,
$$

using $m=\log_2 n$ qubits. This is the source of the exponential memory
advantage. Two caveats:

* **Normalisation.** Quantum states have unit norm. If $\|\mathbf{u}\|\ne1$,
  you either rescale (and lose the norm) or encode the norm in an ancilla.
* **Preparation.** Preparing an arbitrary $|\mathbf{u}\rangle$ takes
  $\Theta(n)$ gates in general. The speedup claims assume an efficient
  preparation oracle (QRAM, or a structured initial condition such as a
  Gaussian or a Fourier mode).

### 2.2 Block encoding

A block encoding of $A\in\mathbb{C}^{n\times n}$ with normalisation
$\alpha\ge\|A\|$ is a unitary $U_A$ on $n\cdot 2^a$ dimensions such that

$$
U_A =
\begin{pmatrix}
A/\alpha & *\\
* & *
\end{pmatrix},
\qquad
(\langle 0|^{\otimes a}\otimes I)\,U_A\,(|0\rangle^{\otimes a}\otimes I)
= A/\alpha .
\tag{2.1}
$$

The ancilla register flags success. Standard constructions:

* **Sparse access oracle** + **quantum walk** (Childs–Kothari–Somma):
  $O(\log n)$ ancillas, $O(\mathrm{nnz})$ queries.
* **LCU / PREP–SELECT:** $A=\sum_j \alpha_j U_j$, with
  $\mathrm{PREP}|0\rangle=\sum_j\sqrt{\alpha_j/\alpha}|j\rangle$ and
  $\mathrm{SELECT}=\sum_j|j\rangle\langle j|\otimes U_j$.
* **Pauli decomposition:** $A=\sum_j c_j P_j$; each $P_j$ is a Clifford.
* **QFT / circulant:** banded Toeplitz matrices are diagonalised by the QFT,
  giving a very efficient block encoding for constant-coefficient PDEs.

> **What "block encoding a finite-difference operator" means in practice.**
> The 1-D Laplacian is tridiagonal. Its Pauli decomposition has $O(n)$ terms
> (hopping terms $X_iX_{i+1}+Y_iY_{i+1}$ in the unary encoding), or
> $O(\log n)$-depth circuits with a sparse oracle in the binary encoding.
> See Appendix B.

### 2.3 QSVT, qubitization, and LCU

**Quantum singular value transformation (QSVT)** is the master primitive
(Gilyén–Su–Low–Wiebe, 2019). Given a block encoding of $A$ and a degree-$d$
polynomial $p$ with $|p(x)|\le1$ on the relevant interval, QSVT produces a
block encoding of $p(A)$ using $d$ applications of $U_A$ and $U_A^\dagger$,
plus $d$ single-qubit rotations (the *phase factors*). Consequences:

* **Matrix inversion:** choose $p(x)\approx 1/x$ on $[\kappa^{-1},1]$;
  degree $d=O(\kappa\log(\kappa/\varepsilon))$. This is the modern replacement
  for HHL.
* **Hamiltonian simulation:** choose $p(x)\approx e^{-ixt}$; this is
  qubitization / Taylorisation.
* **Filtering / ground states:** choose $p$ as a projector-like polynomial.

**Qubitization** (Low–Chuang) is the special case where the block encoding is
built from a *Hermitian* $A$ and a reflection, giving optimal query complexity
$O(\|A\|t+\log(1/\varepsilon))$ for time evolution.

**LCU** (linear combination of unitaries) is the workhorse for building block
encodings from a sum of simple unitaries. It is probabilistic (postselection),
which is why success-probability analysis matters.

### 2.4 HHL and its caveats

The Harrow–Hassidim–Lloyd algorithm (2009) solves $A\mathbf{x}=\mathbf{b}$ in
time $\tilde O(\kappa^2 s/\varepsilon)$ and was the first QLS. It is now
mostly of historical and pedagogical value:

* it needs a well-conditioned, sparse $A$ and an efficient $|b\rangle$;
* it needs $\kappa$ to be small (or preconditioning);
* it outputs $|x\rangle$, not the classical vector;
* the $\kappa^2$ (and sometimes $\kappa^3$) scaling is worse than QSVT's
  linear-in-$\kappa$ query complexity.

Modern papers say "QLSA" or "QSVT-based solver" and use the block-encoding
framework.

### 2.5 Hamiltonian simulation

For $\partial_t\psi=-iH\psi$ (Schrödinger) or $\partial_t u = -iH u$ after a
Wick rotation, the task is to implement $e^{-iHt}$. Standard methods:

| Method | Query/gate cost | Comment |
|--------|-----------------|---------|
| Product formulas (Trotter, Suzuki) | $O(t^{1+1/p}\|H\|^{1+1/p}/\varepsilon^{1/p})$ | Simple, good constants, used in NISQ demos |
| Taylor / Dyson series | $O(t\|H\|\,\mathrm{polylog}(1/\varepsilon))$ | Optimal in $t$ and $\log(1/\varepsilon)$ |
| Qubitization / QSVT | $O(\|H\|t+\log(1/\varepsilon))$ | Optimal, needs block encoding |
| Quantum walk | $O(\|H\|t)$ | Sparse Hamiltonians |

Demo 2 measures the Trotter error scaling: first order $\propto r^{-1}$,
second order $\propto r^{-2}$.

### 2.6 Linear ODE solvers

For $\dot{\mathbf{u}}=A\mathbf{u}+\mathbf{b}$, there are two families:

**(a) Time marching.** Discretise time with a stable scheme (forward/backward
Euler, Crank–Nicolson, Runge–Kutta) and solve a linear system at each step.
Forward Euler gives $(I+\Delta t A)\mathbf{u}_{k+1}=\mathbf{u}_k$; backward
Euler gives $(I-\Delta t A)\mathbf{u}_{k+1}=\mathbf{u}_k$. The number of steps
is $T/\Delta t$, and the condition number of the step matrix grows with
$\Delta t$.

**(b) Direct exponentiation / high-order methods.** Use a block encoding of
$A$ and a polynomial approximation of $e^{At}$ (Berry–Childs–Ostrander–Wang,
Childs–Liu). This avoids time discretisation error but requires
$\|A\|t$ to be under control. For inhomogeneous problems, the Dyson series or
an augmented state $(u,1)$ is used.

> **The decay problem.** Quantum ODE algorithms produce a *normalised* state.
> If the solution decays by a factor $q=\|u_0\|/\|u(T)\|$, the algorithm needs
> $\tilde O(q)$ repetitions (or amplitude amplification), which can erase the
> exponential advantage. This is a fundamental limitation, not an
> implementation detail.

### 2.7 Readout

You almost never want the full solution vector. Typical targets:

* an expectation $\langle\psi|O|\psi\rangle$ (Hadamard test, swap test);
* a norm or inner product (amplitude estimation, $O(1/\varepsilon)$ queries);
* a point value or a low-dimensional projection (block encoding of a
  projector + amplitude estimation);
* a linear functional of the solution (adjoint methods, observable
  back-propagation).

Tomography of $n$ amplitudes costs $\Theta(n/\varepsilon^2)$ and destroys the
advantage. Design the algorithm around the observable from the start.

---

<a name="3-linear"></a>
## 3. Linear PDEs: two complementary routes

For linear PDEs, $F_2=0$ and no lifting is needed. There are still two very
different algorithm designs, and knowing which one applies is a large part of
the art.

### 3.1 Route A — elliptic problems: discretise, then invert

Poisson, Helmholtz, steady diffusion, and the pressure equation in
incompressible flow all become

$$
A\mathbf{u}=\mathbf{b},
\qquad A\in\mathbb{R}^{n\times n}\ \text{sparse, SPD (or nearly)}.
\tag{3.1}
$$

The quantum algorithm is:

1. block-encode $A/\alpha$ (sparse oracle, or QFT for Toeplitz/circulant);
2. apply a QSVT polynomial $p\approx 1/x$ on $[\kappa^{-1},1]$;
3. measure an observable of $A^{-1}\mathbf{b}$.

**Cost.** $O(\kappa\log(\kappa/\varepsilon))$ queries, with
$\kappa=\lambda_{\max}/\lambda_{\min}$. For the 1-D Dirichlet Laplacian,
$\kappa=\Theta(n^2)$; a naive QSVT solver therefore scales as
$O(n^2\,\mathrm{polylog}\,n)$, which is *worse* than a classical multigrid
solver's $O(n)$. **This is the single most important caveat in the whole
field**: the exponential speedup in $n$ is real only when $\kappa$ is
$O(\mathrm{polylog}\,n)$, which requires **preconditioning**.

The modern fixes are:

* **Preconditioning.** Replace $A$ by $P^{-1}A$ with $\kappa(P^{-1}A)=O(1)$.
  Wavelet and multigrid preconditioners can be block-encoded; see the
  end-to-end LPB algorithm of Bagherimehrab et al. (2026, arXiv:2611.26582),
  which achieves polylogarithmic cost in both $n$ and $1/\varepsilon$ using
  optimal wavelet preconditioning.
* **Iterative quantum solvers.** Instead of inverting, implement a classical
  iteration (Jacobi, Richardson, Chebyshev) as a QSVT polynomial. Piskol et
  al. (2026, arXiv:2609.24266) do exactly this for the 1-D/2-D Poisson
  equation and the pressure Poisson equation in a lid-driven cavity, with
  constant ancilla overhead. This is the quantum analogue of a multigrid
  smoother and is a promising route to $\kappa$-independent cost.
* **Spectral methods.** For constant-coefficient operators on periodic
  domains, the inverse is diagonal in the Fourier basis; no $\kappa$ problem
  at all (Demo 5).

**Demo 3** quantifies the polynomial degree needed for
$\max|p_d(x)-1/x|<\varepsilon$ on $[\kappa^{-1},1]$:

| $\kappa$ | degree for $10^{-3}$ |
|---|---|
| 10 | 16 |
| 30 | 30 |
| 100 | 60 |
| 300 | 116 |
| 1000 | > 200 |

The empirical scaling is **linear in the condition number** (with a
logarithmic correction), i.e. $d=O(\kappa\log(\kappa/\varepsilon))$. On the $31\times31$ Poisson matrix
($\kappa\approx414$), the relative solution error falls below $10^{-6}$ only
for degree $\gtrsim150$.

### 3.2 Route B — parabolic/hyperbolic problems: simulate the evolution

For

$$
\partial_t u = L u
$$

with $L$ a (possibly non-Hermitian) spatial operator, the natural quantum
primitive is Hamiltonian simulation. There are three cases:

**(i) Unitary evolution.** If $L=-iH$ with $H$ Hermitian (Schrödinger, wave
equation in first-order form, advection with periodic BCs), then
$u(t)=e^{-iHt}u(0)$ and the problem is *exactly* a Hamiltonian-simulation
problem. **Demo 2** does this for the 1-D Schrödinger equation: the
finite-difference operator is mapped to qubits with Jordan–Wigner, and
Trotterised evolution is compared with the exact matrix exponential. The
measured infidelity follows $r^{-1}$ (Lie–Trotter) and $r^{-2}$ (Suzuki)
cleanly.

**Demo 5** does the same for periodic advection, but with a *spectral*
method: $U(t)=\mathrm{QFT}^\dagger\,\mathrm{diag}(e^{-2\pi i kct})\,\mathrm{QFT}$.
This uses $m=\log_2 n$ qubits for $n$ grid points and is exact for the
semi-discrete problem (measured infidelity $\sim10^{-15}$). It is the
cleanest illustration of the exponential memory advantage, and of why
periodic/constant-coefficient problems are the easy case.

**(ii) Dissipative evolution.** If $L$ has a negative Hermitian part
(diffusion, viscosity), $e^{Lt}$ is not unitary. Options:

* **Implicit time marching**: each step solves a linear system (Route A).
* **Block encoding of the propagator**: approximate $e^{Lt}$ by a polynomial
  / LCU and postselect. The success probability decays with $t$; this is the
  "non-unitary block encoding" problem.
* **Schrödingerisation** (Jin–Liu–Yu, 2022): add one auxiliary variable $p$
  and a warped phase $e^{-p}$ so that the *non-unitary* PDE becomes a
  *unitary* Schrödinger equation in $(x,p)$. The price is one extra
  dimension and a more expensive readout, but no postselection bottleneck.
  This has become the standard tool for dissipative and variable-coefficient
  PDEs; see arXiv:2212.13969 and the 2026 papers on Stokes flow
  (2607.00281), elastic waves (2610.37247), Vlasov dynamics (2610.23405),
  and scalar conservation laws (2608.09675).

**(iii) Inhomogeneous / boundary-driven problems.** Move the boundary data
into $F_0(t)$ and either (a) augment the state with a constant component,
$\tilde u=(u,1)$, so that $\dot{\tilde u}=\tilde A\tilde u$ is homogeneous,
or (b) use a Dyson-series/Duhamel formula. This is a small but essential
trick; forgetting it is a common source of "the algorithm does not apply to
my problem".

### 3.3 Which route should I use?

| PDE type | Natural route | Key primitive | Main cost driver |
|---|---|---|---|
| Poisson / Helmholtz (steady) | A: linear system | Block encoding + QSVT inverse | $\kappa$, preconditioner |
| Heat / diffusion | A (implicit) or B (Schrödingerisation) | QSVT inverse or Hamiltonian sim | Time steps, $\kappa$, success prob. |
| Advection (periodic) | B: spectral | QFT + phase oracle | Discretisation only |
| Wave equation | B: Hamiltonian sim | Qubitization / Trotter | $\|H\|t$, CFL |
| Navier–Stokes (linearised) | A + B | QSVT + Carleman/LBM | Reynolds number |
| Nonlinear (Burgers, reaction–diffusion) | Carleman + A/B, or variational/LBM | See Section 4–5 | $R$, truncation order |

---

<a name="4-carleman"></a>
## 4. Nonlinear PDEs: Carleman linearization in detail

### 4.1 The lifting

Start from the quadratic ODE (1.1) with $F_0=0$ for simplicity:

$$
\dot{\mathbf{u}} = F_1\mathbf{u} + F_2(\mathbf{u}\otimes\mathbf{u}).
\tag{4.1}
$$

Define the **Carleman variables**

$$
\mathbf{y}_k = \mathbf{u}^{\otimes k}\in\mathbb{R}^{n^k},
\qquad k=1,2,\dots
\tag{4.2}
$$

and stack them into an infinite vector
$\mathbf{y}=(\mathbf{y}_1,\mathbf{y}_2,\dots)$. Differentiating and using
(4.1),

$$
\frac{d}{dt}\mathbf{u}^{\otimes k}
= \sum_{j=0}^{k-1}
\mathbf{u}^{\otimes j}\otimes\dot{\mathbf{u}}\otimes\mathbf{u}^{\otimes(k-1-j)}
= A_{k,k}\,\mathbf{y}_k + A_{k,k+1}\,\mathbf{y}_{k+1},
$$

where

$$
A_{k,k}=\sum_{j=0}^{k-1} I^{\otimes j}\otimes F_1\otimes I^{\otimes(k-1-j)},
\qquad
A_{k,k+1}=\sum_{j=0}^{k-1} I^{\otimes j}\otimes F_2\otimes I^{\otimes(k-1-j)}.
\tag{4.3}
$$

The infinite system is **linear** and **block upper-bidiagonal**:

$$
\frac{d}{dt}
\begin{pmatrix}\mathbf{y}_1\\ \mathbf{y}_2\\ \mathbf{y}_3\\ \vdots\end{pmatrix}
=
\begin{pmatrix}
A_{1,1} & A_{1,2} & 0 & \cdots\\
0 & A_{2,2} & A_{2,3} & \cdots\\
0 & 0 & A_{3,3} & \cdots\\
\vdots & & & \ddots
\end{pmatrix}
\begin{pmatrix}\mathbf{y}_1\\ \mathbf{y}_2\\ \mathbf{y}_3\\ \vdots\end{pmatrix}.
\tag{4.4}
$$

**Truncating at order $N$** means keeping $\mathbf{y}_1,\dots,\mathbf{y}_N$ and
dropping $A_{N,N+1}$. The truncated system has dimension

$$
D_N=\sum_{k=1}^{N} n^k = n\,\frac{n^N-1}{n-1}=\Theta(n^N),
\tag{4.5}
$$

so it uses $\lceil\log_2 D_N\rceil\approx N\log_2 n$ qubits. This is the
central resource cost: **the truncation order multiplies the number of
qubits**.

For a cubic nonlinearity $F_3$, the same construction produces a block
banded matrix with $A_{k,k+1}$ and $A_{k,k+2}$; the dimension is still
$\Theta(n^N)$.

### 4.2 Convergence: the parameter $R$

The fundamental result (Liu, Kolden, Krylov, Kopf, Klco, Wiebe, PNAS 2021,
arXiv:2011.03185) is:

> **Theorem (informal).** For (4.1) with $\mathrm{Re}(\lambda_1)<0$ (linear
> dissipation), define
> $$
> R=\frac{\|\mathbf{u}_{\mathrm{in}}\|\,\|F_2\|}{|\mathrm{Re}(\lambda_1)|},
> \tag{4.6}
> $$
> where $\lambda_1$ is the eigenvalue of $F_1$ with the largest real part.
> If $R<1$, the Carleman truncation converges exponentially in $N$, uniformly
> in time, and the quantum algorithm has query complexity
> $\tilde O\!\left(sT^2q\,\mathrm{poly}(1/\varepsilon)\right)$ with
> $q=\|\mathbf{u}_{\mathrm{in}}\|/\|\mathbf{u}(T)\|$.

$R$ is the discrete analogue of the **Reynolds number**: nonlinearity
$\|F_2\|$ over dissipation $|\mathrm{Re}\,\lambda_1|$. There is also a
matching hardness result: for $R\ge\sqrt2$, the general quadratic ODE problem
requires time exponential in $T$. So $R<1$ is not a technical artefact; it is
the boundary of tractability.

The truncation error bound (their Eq. 4.41) has the schematic form

$$
\|\boldsymbol{\eta}_N(t)\|
\;\lesssim\;
\|\mathbf{u}_{\mathrm{in}}\|
\left(\frac{R}{1-e^{a t}}\right)^{N},
\tag{4.7}
$$

which makes the two failure modes explicit:

* **Large $R$** (under-resolved / convection-dominated): need $N\gtrsim
  1/\log(1/R)$, which grows rapidly.
* **Large $T$**: the factor $e^{at}$ (with $a<0$) decays, so the bound
  *improves* with time for a dissipative system; but for a driven system the
  solution may not decay, and the $q$ factor grows.

### 4.3 Implementation

The companion module `pde_common.py` builds (4.4) with sparse Kronecker
products:

```python
from pde_common import burgers_operators, carleman_matrix, carleman_solve

F1, F2, x = burgers_operators(n=8, nu=0.02)   # u_t = -u u_x + nu u_xx
A, dims = carleman_matrix(F1, F2, order=4)     # 8 + 64 + 512 + 4096 = 4680
u = carleman_solve(F1, F2, u0, order=4, t_final=0.5)
```

The key lines of `carleman_matrix` are exactly (4.3):

```python
Akk = sum(kron(kron(I(n**j), F1), I(n**(k-1-j))) for j in range(k))
Ak1 = sum(kron(kron(I(n**j), F2), I(n**(k-1-j))) for j in range(k))
```

### 4.4 What the experiment shows (Demo 1)

We solve the viscous Burgers equation on $n=8$ interior points,
$u_0=\sin(\pi x)$, $T=0.5$, and compare orders $N=1,\dots,5$ against a
high-accuracy `solve_ivp` reference. The convergence parameter is computed
from (4.6) with $\|F_2\|_2$ and $\lambda_1$.

| $\nu$ | Re | $R$ | error $N=1$ | error $N=5$ | behaviour |
|---|---|---|---|---|---|
| 0.20 | 5 | 6.9 | $1.4\times10^{-1}$ | $1.3\times10^{-3}$ | fast convergence |
| 0.10 | 10 | 13.8 | $3.0\times10^{-1}$ | $2.2\times10^{-2}$ | slow |
| 0.05 | 20 | 27.6 | $4.6\times10^{-1}$ | $1.4\times10^{-1}$ | stalling |
| 0.02 | 50 | 69.1 | $6.3\times10^{-1}$ | $4.9\times10^{-1}$ | no convergence |
| 0.01 | 100 | 138 | $7.1\times10^{-1}$ | $7.3\times10^{-1}$ | divergence |

Two lessons:

1. **$R<1$ is sufficient, not necessary.** Even at $R\approx7$ the truncation
   converges; at $R\approx70$ it stalls. This matches Liu et al.'s own
   Burgers experiment ($R\approx44$ still converged for short times).
2. **The truncation order is a blunt instrument.** To get $10^{-3}$ at
   $R\approx7$ you need $N=5$ and $D_5=37{,}448$ (about 16 qubits) for a
   *one-dimensional* problem with 8 grid points. At $R\approx70$ no reasonable
   $N$ helps.

![Carleman convergence](plot/demo1_carleman_convergence.png)

### 4.5 Failure modes and the fixes that the literature proposes

| Failure | Cause | Fix | Representative work |
|---|---|---|---|
| Divergence at long $T$ | Truncation error grows like $(R/(1-e^{at}))^N$; the lifted series has a finite radius of convergence | **Analytic continuation / regularised resummation**; **pivot shifting**; **Lyapunov transform** | 2607.05873, 2605.20071, 2607.14308 |
| High $R$ (convection-dominated) | Nonlinearity exceeds dissipation | **Local Carleman** (re-linearise around a moving centre), **domain decomposition**, **lattice Boltzmann** | 2511.13072, 2605.05901 |
| $F_0\ne0$ (forcing/BCs) | Affine term breaks homogeneity | Augment state with a constant; use the inhomogeneous theorem ($\|F_0\|\le\|F_2\|$) | 2011.03185 |
| Non-polynomial nonlinearity ($\sin u$, $e^{iu}$) | Carleman needs polynomial terms | **Koopman / Koopman–von Neumann** linearisation | 2512.06488, 2608.26268 |
| Unbounded operators / continuum limit | Semi-discretisation may not preserve the semigroup | Semigroup / Trotter–Kato analysis; dissipativity conditions | 2605.03381 |
| Qubit overhead $n^N$ | Kronecker growth | Symmetry reduction, duplicate-aware monomial bases, tensor networks | 2605.05901, 2609.39962 |

### 4.6 The quantum cost of Carleman

Once (4.4) is truncated, you still need to:

1. **Block-encode** $A_N$ (dimension $D_N$, sparsity $s_N$). The block
   encoding normalisation is $\alpha\sim\|A_N\|$, which grows with $N$ and
   with $1/\Delta x$.
2. **Solve the linear ODE** in $A_N$. For time marching with $m_t$ steps, the
   linear systems have condition number $\kappa\sim\|I-\Delta t A_N\|$; for
   direct exponentiation, the cost scales with $\|A_N\|T$.
3. **Postselect** on the ancilla (success probability $\sim1/\alpha^2$ per
   step) or use amplitude amplification.
4. **Read out** $\mathbf{y}_1$ (the physical solution), not the whole lifted
   state.

The upshot: Carleman converts a nonlinear PDE into a *larger, stiffer, more
ill-conditioned* linear problem. It is a beautiful idea, but it is not a free
lunch, and the resource estimates in the papers are dominated by these
factors rather than by the truncation order alone.

---

<a name="5-beyond"></a>
## 5. Beyond Carleman: the full curriculum

This section is the direct answer to *"beside Carleman, what do I need to
know?"*. It is organised as a dependency-ordered curriculum. For each topic:
what it is, why a PDE person needs it, the minimal math, and where to read
more.

### 5.1 Numerical analysis for PDEs (the foundation)

**What.** Discretisation (finite difference, finite volume, finite element,
spectral), consistency, stability, convergence, stiffness, conditioning,
preconditioning, multigrid, domain decomposition, reduced-order models.

**Why.** Every quantum cost is inherited from the discretisation:

* $n$ (grid points) sets the qubit count and the $\log n$ / $\mathrm{poly}(n)$
  scaling;
* $\kappa$ sets the QSVT degree;
* $\|A\|$ sets the block-encoding normalisation and hence the postselection
  probability;
* the CFL condition sets the number of time steps;
* the boundary conditions set the block-encoding structure.

**Minimal math.** You should be comfortable with:

* the method of lines and the matrices $F_1,F_2$;
* the eigenvalues of the 1-D/2-D Laplacian
  ($\lambda_k=4\sin^2(k\pi/2h)/h^2$, $\kappa=\Theta(n^2)$);
* the logarithmic norm $\mu(A)=\lambda_{\max}((A+A^\dagger)/2)$ and why it
  controls stability;
* the difference between *discretisation error* and *algorithmic error*.

**Read.** LeVeque, *Finite Difference Methods for Ordinary and Partial
Differential Equations*; Trefethen, *Spectral Methods in MATLAB*; Saad,
*Iterative Methods for Sparse Linear Systems*.

**Do.** Before any quantum work, write the classical solver and measure its
convergence order and condition number. If the classical problem is
ill-conditioned or under-resolved, the quantum algorithm will be too.

### 5.2 Block encoding, QSVT, LCU, qubitization (the operator layer)

**What.** How to embed a matrix in a unitary, and how to apply a function of
that matrix.

**Why.** This is the *only* way a quantum computer "applies $A^{-1}$" or
"applies $e^{-iHt}$". Every modern PDE algorithm is a composition of these
primitives. Understanding the normalisation $\alpha$, the ancilla count, and
the query model is essential for reading any resource-estimation paper.

**Minimal math.**

* Block encoding definition (2.1) and the LCU PREP/SELECT construction.
* QSVT theorem: for a block encoding of $A$ and a degree-$d$ polynomial $p$
  with definite parity and $|p(x)|\le1$,
  $\mathrm{QSVT}[U_A,p]$ block-encodes $p(A)$ with $d$ queries.
* Polynomial approximation: $1/x$ on $[\kappa^{-1},1]$, $e^{-ixt}$ on
  $[-1,1]$, smooth filters.
* Qubitization: the reflection $2|0\rangle\langle0|\otimes I-I$ plus $U_A$
  gives a walk operator whose eigenvalues are $e^{\pm i\arccos(x/\alpha)}$.

**Read.** Gilyén, Su, Low, Wiebe, *Quantum singular value transformation and
beyond* (arXiv:1806.01838); Low & Chuang, *Hamiltonian simulation by
qubitization* (arXiv:1610.06546); Martyn et al., *Grand unification of quantum
algorithms* (PRX Quantum 2021).

**Do.** Implement a small block encoding (e.g. a 4×4 tridiagonal matrix via
LCU), compute its QSVT inverse polynomial, and verify against
`numpy.linalg.solve`. Demo 3 is the polynomial half of this; extending it to a
full circuit is a good project.

### 5.3 Hamiltonian simulation and Schrödingerisation (the time layer)

**What.** Hamiltonian simulation: implement $e^{-iHt}$ for a sparse or
block-encoded $H$. Schrödingerisation: turn a non-unitary linear PDE into a
unitary Schrödinger equation in one extra dimension.

**Why.** Parabolic and hyperbolic PDEs are evolution equations. Even after
Carleman, you have a linear ODE to solve. Hamiltonian simulation is the
quantum primitive for "evolve for time $T$"; Schrödingerisation is the trick
that makes dissipative problems fit the primitive.

**Minimal math.**

* Product formulas and the Baker–Campbell–Hausdorff error.
* The Schrödingerisation ansatz: for $\partial_t u=Lu$, introduce $p\ge0$ and
  the warped phase $v(t,x,p)=e^{-p}u(t,x)$; after a Fourier transform in $p$,
  the generator becomes Hermitian and the equation is a Schrödinger equation
  in $(x,p)$. The solution is recovered by integrating over $p$.
* The cost: one extra dimension (one more register), and the readout must
  undo the $e^{-p}$ weighting.

**Read.** Jin, Liu, Yu, *Quantum simulation of PDEs via Schrödingerisation*
(arXiv:2212.13969); Jin, Liu, Yu and the 2024 Schrödingerisation lecture notes; Childs &
Liu, *Quantum spectral methods for differential equations*
(arXiv:1901.00961).

**Do.** Demo 2 (Trotter) and Demo 5 (QFT spectral) are the entry points.
Extend Demo 2 to the wave equation (first-order system) or to a
variable-coefficient advection–diffusion equation.

### 5.4 Linear ODE solvers (the time-discretisation layer)

**What.** Algorithms for $\dot u=Au+b$: time marching (Euler, Crank–Nicolson,
Runge–Kutta), high-order methods (Berry et al.), Dyson series, and the
condition-number / decay analysis.

**Why.** Carleman gives you a linear ODE, not a linear system. The choice of
solver determines:

* the number of linear solves ($T/\Delta t$);
* the condition number of each solve ($\sim\|I-\Delta t A\|$);
* the stability and the decay factor $q$.

**Minimal math.**

* Forward/backward Euler, Crank–Nicolson, and their stability functions.
* The local truncation error and global error.
* The inhomogeneous Dyson series:
  $u(T)=e^{AT}u_0+\int_0^T e^{A(T-s)}b(s)\,ds$.
* The decay/normalisation issue: the algorithm prepares $u(T)/\|u(T)\|$;
  repetitions scale with $\|u_0\|/\|u(T)\|$.

**Read.** Berry, Childs, Ostrander, Wang (arXiv:1010.2745); Childs & Liu
(arXiv:1901.00961); and the time-marching literature cited therein.

### 5.5 Koopman and Koopman–von Neumann linearisation

**What.** Instead of lifting powers of the state (Carleman), lift the
*observables*. For a nonlinear ODE $\dot u=f(u)$, the Koopman operator
$U_t g(u)=g(\phi_t(u))$ is linear (though infinite-dimensional) on the space
of observables. Truncating a basis (polynomials, Fourier, Hermite) gives a
finite linear system.

**Why.** Carleman only handles polynomial nonlinearities. Koopman handles
non-polynomial terms such as $e^{iu}$, $\sin u$, and non-analytic
nonlinearities; it is also the basis of the *Koopman–von Neumann* approach,
which maps the nonlinear ODE to a linear PDE for a probability amplitude and
then to a Schrödinger equation.

**Minimal math.**

* The Koopman semigroup and its generator $L_f=g\mapsto f\cdot\nabla g$.
* Hermite / Fourier basis truncation and the resulting closure problem.
* The Koopman–von Neumann PDE:
  $i\partial_t\psi=L_f\psi$ with $\psi$ an amplitude whose square root gives
  the density.

**Read.** arXiv:2512.06488 (Fourier nonlinearity via Koopman), 2608.26268
(Hermite–Galerkin bosonic encodings), 1907.09418 (Vlasov, a Koopman-type
lift).

**Do.** Take the logistic equation $\dot u=u(1-u)$ (non-polynomial in the
Carleman sense? it is quadratic, so Carleman works; try $\dot u=\sin u$),
build a Fourier/Hermite Koopman truncation, and study its convergence.

### 5.6 Newton, Picard, and fixed-point linearisation

**What.** Solve the nonlinear equation by a sequence of linear problems:
Newton's method $J(u^k)\,\delta u=-R(u^k)$, or Picard iteration
$L(u^k)u^{k+1}=f$.

**Why.** It reuses the mature quantum linear-solver stack, avoids the $n^N$
blow-up, and can be combined with preconditioning. The price is the number of
outer iterations and the condition number of the Jacobian.

**Minimal math.** Newton convergence (quadratic near the solution), the
Jacobian's conditioning, and the cost of forming/block-encoding $J$.

**Read.** The quantum Newton / Picard literature is younger than Carleman;
see the QSVT-Jacobi work (2609.24266) for the iterative-solver philosophy and
the variational Picard formulations (2609.13101) for a PDE example.

### 5.7 Variational quantum algorithms (the NISQ route)

**What.** Parameterise the solution by a quantum circuit
$|\theta\rangle=U(\theta)|0\rangle$ and minimise a cost function that
contains the PDE residual, the boundary conditions, and/or data. Families:

* **Differentiable quantum circuits (DQC)** — automatic differentiation of
  the circuit, physics-informed loss;
* **Quantum PINNs (QPINN)** — neural-network-style ansätze with PDE
  residuals;
* **VQLS** — variational linear solver for the discretised system;
* **Block-wise / domain-decomposed VQA** — local ansätze with interface
  penalties.

**Why.** These are the only methods that can run on today's noisy hardware.
They avoid Carleman's qubit overhead and can handle strong nonlinearity, but
they have no proven asymptotic advantage and suffer from barren plateaus,
finite-shot noise, and optimisation cost.

**Minimal math.** Parameter-shift gradients, the residual loss
$\|\mathcal{N}[u_\theta]-f\|^2$, and the interface-penalty formulation for
domain decomposition.

**Read.** Lubasch et al., *Variational quantum algorithms for nonlinear
problems* (2020); Kyriienko et al., *Solving nonlinear differential equations
with differentiable quantum circuits* (2021); 2609.36710 (block-wise VQA);
2608.13041 (nonlinear Burgers on a processor); 2609.09268 (sparse-sensor
reconstruction); 2605.15366 (VQLS for Carleman systems).

**Do.** Implement a 1-D DQC for the Burgers equation on 4–6 qubits and compare
the residual loss with the Carleman truncation error. This is a good
"reality check" experiment.

### 5.8 Quantum lattice Boltzmann and lattice gas

**What.** Discretise the Boltzmann equation on a lattice (D1Q3, D2Q9, …).
The nonlinearity is a *local* collision rule; the streaming step is a shift.
Quantum versions encode the populations in amplitudes and implement
streaming/collision with local gates; Carleman is used only for the collision
nonlinearity, often at low order.

**Why.** LBM is the most hardware-friendly route for fluids:

* local gates, no global linear solve;
* natural boundary conditions (bounce-back, inflow/outflow);
* the nonlinearity is weak per step, so low-order Carleman or LCU suffices;
* explicit circuit implementations exist (including obstacle flow).

**Minimal math.** The lattice Boltzmann equation
$f_i(x+c_i\Delta t,t+\Delta t)=f_i(x,t)+\Omega_i(f)$, the BGK collision
operator, and the Chapman–Enskog expansion that recovers Navier–Stokes.

**Read.** 2606.12770 (Carleman-linearised LBM with explicit circuits),
2605.28135 (obstacle flow with inflow/outflow/no-slip), 2609.32310 (coherent
Carleman LBM with polynomial success probability), 2608.02130 (unconditional
LCU time marching), 2609.06179 (density-matrix encoding with walls),
2610.40851 (hardware benchmarking).

**Do.** Implement a 1-D D1Q3 lattice Boltzmann step classically, then encode
one time step in a 4-qubit circuit and verify against the classical update.

### 5.9 Stochastic PDEs, Monte Carlo, and finance

**What.** For SDEs/PDEs with noise (Black–Scholes, McKean–Vlasov, Langevin),
combine:

* **Carleman for the drift nonlinearity** (probabilistic Carleman);
* **amplitude estimation / quantum Monte Carlo** for the expectation;
* **Schrödingerisation for the stochastic generator**.

**Why.** The payoff is quadratic in $1/\varepsilon$ for Monte Carlo, and
exponential in dimension for the linear PDE part. Finance is the most
developed application area.

**Minimal math.** Itô calculus, the Feynman–Kac formula, multilevel Monte
Carlo, and amplitude estimation.

**Read.** 2610.27416 (high-dimensional nonlinear SDEs via Carleman),
2603.12398 (nonlinear SDEs via probabilistic Carleman + SLCHS), 2412.14868
(SDEs via Schrödingerisation), 2511.04942 (local-volatility option pricing),
2604.24133 (high-dimensional linear SDEs via amplitude estimation),
2507.10926 (McKean–Vlasov).

### 5.10 Other tools worth knowing

* **Homotopy / Lindblad.** Convert a nonlinear PDE into a recursive sequence
  of linear PDEs (homotopy analysis) and embed the solution in a density
  matrix evolved by a Lindbladian. Claimed Hilbert-space dimension grows only
  logarithmically in the truncation error (2604.18924). Interesting but less
  mature.
* **Bosonic / continuous-variable encodings.** Represent Hermite–Galerkin
  coefficients in bosonic modes; useful for high-dimensional PDEs and
  Bayesian inverse problems (2608.26268).
* **Tensor networks.** MPS/PEPS can compress PDE fields and operators; they
  bridge classical discretisations and quantum circuits, and enable
  tensor-programmable VQAs (2609.39962). Also the best classical emulator for
  small quantum PDE experiments.
* **Quantum-inspired classical algorithms.** Dequantised versions of QLS
  (low-rank preconditioned systems) can match the quantum complexity for some
  PDEs; recent work shows they *cannot* achieve exponential dimension
  speedup for high-dimensional Poisson (2607.06533). Know the difference.
* **Error mitigation.** Zero-noise extrapolation, probabilistic error
  cancellation, symmetry verification. Essential for any NISQ PDE demo
  (2608.13041 uses a folding-free ZNE).

### 5.11 A decision tree

```
Is the PDE linear?
├── yes
│   ├── steady (elliptic)?  ──────────────► block encode A, QSVT inverse
│   │                                       (+ preconditioner / iterative solver)
│   └── time-dependent?
│       ├── unitary generator?  ──────────► Hamiltonian simulation (Trotter/qubitization)
│       ├── periodic & constant coeff.? ──► QFT spectral method (log n qubits)
│       └── dissipative/variable coeff.? ─► Schrödingerisation or implicit marching
└── no
    ├── polynomial nonlinearity?
    │   ├── weak (R < ~1)?  ───────────────► Carleman + linear solver
    │   ├── strong / long time?  ──────────► local Carleman, pivot shift,
    │                                        analytic continuation, LBM
    │   └── need NISQ today?  ─────────────► variational (DQC/QPINN/VQLS)
    ├── non-polynomial nonlinearity?  ─────► Koopman / KvN
    └── stochastic?  ──────────────────────► Carleman + amplitude estimation
```

### 5.12 A 12-week study plan

| Week | Topic | Deliverable |
|---|---|---|
| 1–2 | Numerical PDEs: FD/FEM/spectral, stability, conditioning | Classical solver for 1-D Burgers + convergence study |
| 3 | Linear algebra of the discretisation; $\kappa$, preconditioning | Condition-number experiment on Poisson |
| 4 | Block encoding + LCU + QSVT | Block-encode a 4×4 matrix; implement $p(A)$ |
| 5 | QSVT inversion; polynomial approximation | Demo 3 extended to a circuit |
| 6 | Hamiltonian simulation (Trotter, Suzuki, Taylor) | Demo 2 + wave equation |
| 7 | Schrödingerisation | 1-D heat equation via an extra dimension |
| 8 | Carleman: derivation, error, implementation | Demo 1 + a cubic nonlinearity |
| 9 | Carleman fixes: pivot shift, analytic continuation, local | Compare on a stiff problem |
| 10 | Koopman / KvN + Newton/Picard | One small example each |
| 11 | Variational / LBM / Monte Carlo | DQC for Burgers or D1Q3 LBM |
| 12 | End-to-end resource estimation | A written complexity table for your PDE |

---

<a name="6-survey"></a>
## 6. Paper survey 2020–2026

The bibliography below was pulled programmatically from the arXiv API
(`survey/fetch_arxiv.py`, 12 queries, 275 unique papers, snapshot
2026-12-01). It is deliberately *curated*: the goal is a map of the field,
not an exhaustive list. Full metadata is in `survey/papers.json`; a
date-sorted list is in `survey/reading_list.md`.

### 6.1 Reviews, lecture notes, and position papers

| Year | arXiv | Contribution |
|---|---|---|
| 2026 | **2607.09639** | Xiantao Li, *A Quantum Path to PDEs* — 140-page lecture notes; block encoding as the organising principle; elliptic/hyperbolic/parabolic pipelines; final chapter on Carleman and Koopman–von Neumann. **Start here.** |
| 2026 | **2609.39962** | *Quantum Algorithms for CFD* — 41-page review of QLSA, QSVT, Hamiltonian simulation, QLBM, QPINN, tensor networks; benchmarks and limitations. |
| 2025 | 2510.14099 | Review of QML and quantum-inspired methods for CFD. |
| 2026 | 2603.07655 | PDEs in the age of machine learning: classical/ML/quantum synthesis. |
| 2021 | 2011.03185 | Liu et al., *Efficient quantum algorithm for dissipative nonlinear differential equations* — the Carleman convergence theorem and the $R$ parameter. |

### 6.2 Carleman linearization and its fixes

| Year | arXiv | Contribution |
|---|---|---|
| 2026 | 2607.05873 | *Fixing divergence in Carleman linearization via analytical continuation* — identifies the Laurent-expansion origin of divergence; regularised resummation; LCU implementation for the logistic equation. |
| 2026 | 2605.20071 | *Pivot-shifted Carleman linearization* — shift by a pivot state before lifting; removes the lower bound on the initial condition; logarithmic truncation order in time and precision. |
| 2026 | 2606.24473 | *New convergence results for Carleman linearization* — degree-aware error bounds via Dyson–Duhamel; retains logarithmic-norm information. |
| 2026 | 2605.03381 | *Nonlinear semigroups with unbounded generators under Carleman linearization* — semigroup/Trotter–Kato view; dissipativity replaces the norm condition; hyperviscous Burgers. |
| 2026 | 2608.19508 | *Carleman + permutation matrix representation for Burgers* — decomposes the padded generator into diagonal masks and reversible arithmetic; LCHS algorithm. |
| 2026 | 2607.08976 | *Scalable Carleman-linearised Burgers on quantum hardware* — LCNU data loading, VQLS, multigrid warm starts; circuits up to $2^{80}$ discretisation points transpiled. |
| 2026 | 2605.00302 | *Quantum data loading for Carleman systems* — LCNU → LCU embedding; 3-D lattice Boltzmann; T-gate resource estimates. |
| 2026 | 2605.05901 | *Duplicate-aware shift-and-lift Carleman* — removes duplicated monomials; moving-centre expansion. |
| 2026 | 2608.02130 | *Unconditionally successful quantum time-marching via LCU for Burgers* — lattice-gas correspondence avoids probabilistic failure. |
| 2026 | 2610.27416 | *Carleman for high-dimensional nonlinear SDEs* — auxiliary processes, linear SDE for expectations, polylog(N) queries. |
| 2026 | 2607.14308 | *End-to-end weakly nonlinear plasma* — Lyapunov transform, hierarchical block encoding, superquadratic speedup. |

### 6.3 Schrödingerisation and Hamiltonian simulation

| Year | arXiv | Contribution |
|---|---|---|
| 2022 | **2212.13969** | Jin, Liu, Yu — *Quantum simulation of PDEs via Schrödingerisation*; the warped-phase transformation that makes non-unitary PDEs unitary. |
| 2024 | 2412.14868 | Schrödingerisation for stochastic differential equations. |
| 2025 | 2508.16728 | Hamiltonian simulation for advection–diffusion with arbitrary transport field. |
| 2025 | 2506.20478 | Linear PDEs with Robin boundary conditions. |
| 2026 | 2607.00281 | Stokes flow via Schrödingerisation + artificial compressibility. |
| 2026 | 2610.37247 | Elastic wave equations via Schrödingerisation. |
| 2026 | 2610.23405 | Variable-coefficient Vlasov dynamics via Schrödingerisation. |
| 2026 | 2608.09675 | Explicit gate-level algorithm for scalar conservation laws; level-set → Liouville → Schrödingerisation; quantum advantage in high dimensions. |
| 2026 | 2609.03440 | Convolution absorbing boundaries for explicit-circuit wave simulation. |
| 2017 | 1711.05394 | Costa, Jordan, Ostrander — *Quantum algorithm for simulating the wave equation*. |
| 2019 | 1907.09418 | Engel, Smith, Parker — *Quantum algorithm for the Vlasov equation*. |

### 6.4 QSVT, linear systems, and spectral methods

| Year | arXiv | Contribution |
|---|---|---|
| 2019 | **1806.01838** | Gilyén, Su, Low, Wiebe — QSVT. The theoretical backbone. |
| 2017 | 1610.06546 | Low & Chuang — Hamiltonian simulation by qubitization. |
| 2010/2014 | 1010.2745 | Berry, Childs, Ostrander, Wang — high-order linear ODE solver. |
| 2019 | 1901.00961 | Childs & Liu — quantum spectral methods for differential equations. |
| 2026 | 2609.24266 | *QSVT-based quantum Jacobi for the Poisson equation* — iterative solver with constant ancilla overhead; lid-driven cavity pressure Poisson. |
| 2026 | 2607.11410 | *Quantum algorithms for second-order boundary value problems* — discrete exterior calculus / Hodge star, star-local update rules. |
| 2026 | 2609.31372 | *Exponentiation of banded Toeplitz matrices* — QFT-based block encoding of heat-equation propagators with periodic/Dirichlet/Neumann BCs. |
| 2026 | 2604.25825 | *A quantum spectral framework for solving PDEs*. |
| 2025 | 2510.06837 | *A quantum linear-systems pathway for solving differential equations*. |
| 2025 | 2509.16777 | *Explicit quantum circuits for linear differential equations via dilation*. |
| 2024 | 2412.19232 | *High-order schemes for PDEs on a quantum computer*. |
| 2025 | 2510.04511 | Comparative analysis of two quantum algorithms for the heat equation. |
| 2026 | 2603.01358 | Diagonal block-encoding framework for parameterised PDEs. |

### 6.5 Lattice Boltzmann and lattice gas

| Year | arXiv | Contribution |
|---|---|---|
| 2026 | 2606.12770 | *Explicit circuit simulation of nonlinear 1-D fluid with Carleman-linearised LBM* — second-order Carleman, Taylor/QSVT ODE solver, gate and qubit complexity. |
| 2026 | 2605.28135 | *Obstacle flow with Carleman-linearised LBM* — inflow/outflow/no-slip as sparse matrix operations; QSVT solve. |
| 2026 | 2609.32310 | *Conserved and relaxing modes enable polynomial-success coherent Carleman LBM* — MRT collision in Hermite moment basis; success probability near unity. |
| 2026 | 2609.06179 | Density-matrix encoding for LBM with wall boundary conditions. |
| 2026 | 2610.40851 | Benchmarking 1-D quantum LBM on hardware. |
| 2026 | 2609.16721 | Rotation-collision quantum LBM. |
| 2026 | 2606.01426 | Expressive boundary conditions in quantum LBM. |
| 2025 | 2511.13072 | Local Carleman LBM for several time steps; $O(\log^2 N+Q^3)$ per step. |

### 6.6 Variational and NISQ methods

| Year | arXiv | Contribution |
|---|---|---|
| 2026 | 2609.36710 | *Block-wise VQA for PDEs with interface penalties* — domain decomposition, adaptive reblocking, error budget. |
| 2026 | 2608.13041 | *Time evolution of nonlinear dynamics on a quantum processor* — Burgers at $Re\sim10^2$; folding-free zero-noise extrapolation; first experimental nonlinear time propagation. |
| 2026 | 2609.09268 | *Reconstructing fluid velocity from sparse sensors with a VQA* — spacetime encoding, Burgers and Kuramoto–Sivashinsky. |
| 2026 | 2605.15366 | *Measurement-efficient VQLS for Carleman-linearised dynamics* — Duffing equation, IBM and Xanadu. |
| 2026 | 2609.13101 | *VQA for the Grad–Shafranov equation* — weak vs Picard cost functions. |
| 2026 | 2607.14392 | Uncertainty quantification across VQAs and QSVT workloads. |

### 6.7 End-to-end, resource estimation, and complexity

| Year | arXiv | Contribution |
|---|---|---|
| 2026 | **2611.26582** | *End-to-end quantum algorithm for differential equations* — linearised Poisson–Boltzmann; new variable-coefficient grid representation; optimal wavelet preconditioning; polylog in $N_g$ and $1/\varepsilon$. |
| 2026 | 2608.07893 | *Breaking the curse of dimensionality via Gevrey regularity* — smoothness classes and Fourier-basis encodings; Dirichlet collars. |
| 2026 | 2607.06533 | *Quantum-inspired methods for FE discretisations of high-dimensional Poisson* — upper/lower bounds; no exponential dimension speedup classically. |
| 2026 | 2611.10351 | *Unstructured PDE forecasting on 52 superconducting qubits* — quantum reservoir network; 34k-cell cylinder flow at $Re=1000$. |
| 2026 | 2604.18924 | *Lindbladian homotopy analysis method* — recursive linear PDEs + density-matrix embedding; logarithmic Hilbert-space growth. |
| 2026 | 2608.26268 | *Bosonic encodings for Hermite–Galerkin discretisations* — Koopman–von Neumann, block encodings, Bayesian inverse problems. |
| 2026 | 2512.06488 | *Koopman linearisation for Fourier nonlinearities* — $G_0+G_1e^{iu}$; relaxes dissipativity. |

### 6.8 What the survey says about the state of the field

1. **Carleman is alive but no longer the centre.** 2025–2026 work is dominated
   by (a) making Carleman *practical* (data loading, pivot shifts, analytic
   continuation, local/moving-centre versions), and (b) replacing it with
   lattice Boltzmann, Koopman, or variational methods.
2. **QSVT has won the linear-solver argument.** Almost every 2025–2026
   fault-tolerant paper uses block encoding + QSVT (or qubitization), not HHL.
   The interesting research is now in *preconditioning* and *iterative
   solvers* (Jacobi, multigrid) rather than in the inversion polynomial.
3. **Schrödingerisation is the standard answer for non-unitary PDEs.** It has
   been applied to Stokes flow, elastic waves, Vlasov, scalar conservation
   laws, and SDEs. The open problems are the extra dimension and readout.
4. **Lattice Boltzmann is the most credible near-term fluid route.** It has
   explicit circuits, local gates, boundary conditions, and hardware
   benchmarks. Its weakness is the low-order accuracy and the collision
   nonlinearity.
5. **End-to-end resource estimates are the new frontier.** The LPB paper
   (2611.26582) is the template: classical input, explicit circuit
   construction, preconditioning, classical output, and a full cost model.
   Expect more of this.
6. **The classical/quantum boundary is being mapped.** Dequantisation results
   (2607.06533) and lower bounds (2011.03185) are as important as the
   algorithms. Do not trust a speedup claim without a matching lower bound or
   a dequantisation check.
7. **Hardware demos are appearing, but at small scale.** 52-qubit reservoir
   forecasting (2611.10351) and Burgers time evolution (2608.13041) are
   impressive engineering, but they do not yet demonstrate a quantum
   advantage over classical CFD.

---

<a name="7-lab"></a>
## 7. Hands-on lab: the five experiments in this repo

### 7.1 Environment

```bash
# once
uv venv /raid/lincy/ENV/test
source /raid/lincy/ENV/test/bin/activate
uv pip install numpy scipy matplotlib qiskit qiskit-aer

# every run
export TMPDIR=/raid/lincy/tmp UV_CACHE_DIR=/raid/lincy/tmp/uvcache
source /raid/lincy/ENV/test/bin/activate
```

All scripts are CPU-only and run in seconds to a few minutes. No GPU or
Slurm job is required for this tutorial; the demos are deliberately small so
that the *conceptual* scaling is visible without a cluster.

### 7.2 Demo 1 — Carleman linearisation of Burgers

**File.** `scripts/demo1_carleman_burgers.py`
**Outputs.** `plot/demo1_carleman_convergence.png`,
`results/demo1_carleman.json`

What it does:

* builds $F_1=\nu D_2$ and $F_2$ from the centred-difference operators;
* constructs the truncated Carleman matrix (4.4) for $N=1,\dots,5$;
* propagates with `scipy.sparse.linalg.expm_multiply` (the lifted system is
  linear with constant coefficients, so no ODE integrator is needed);
* compares with a tight-tolerance `solve_ivp` reference on the same grid;
* computes $R=\|u_0\|\|F_2\|/|\mathrm{Re}\,\lambda_1|$ for each $\nu$.

**What to look for.** The error decreases geometrically with $N$ for small
$R$ and saturates/diverges for large $R$. The waveform panel shows that a
truncated Carleman solution can be qualitatively wrong (oscillatory) even
when its $L^2$ error is only $O(1)$.

### 7.3 Demo 2 — Trotterised Schrödinger evolution

**File.** `scripts/demo2_schrodinger_qsim.py`
**Outputs.** `plot/demo2_schrodinger_trotter.png`,
`results/demo2_schrodinger.json`

What it does:

* discretises $-\tfrac12\partial_{xx}+V(x)$ on 12 interior points;
* maps the tridiagonal operator to a 12-qubit Pauli Hamiltonian with
  Jordan–Wigner (single-excitation/unary encoding);
* verifies the mapping against the finite-difference matrix to $3\times10^{-13}$;
* evolves a Gaussian wavepacket with `PauliEvolutionGate` (Lie–Trotter and
  Suzuki) and compares with `scipy.linalg.expm`;
* fits the infidelity scaling.

**Measured.** Order 1: $9.7\times10^{-1}$ at $r=1$ down to
$1.1\times10^{-4}$ at $r=128$ ($\propto r^{-1}$). Order 2:
$8.5\times10^{-2}$ down to $4.0\times10^{-10}$ ($\propto r^{-2}$).

![Trotter error scaling](plot/demo2_schrodinger_trotter.png)

**Caveat.** The unary encoding uses one qubit per grid point. It is the
natural encoding for a *local* Hamiltonian, but it does **not** give the
exponential memory advantage. That comes from amplitude encoding + block
encoding (Demo 5 and Section 3.1).

### 7.4 Demo 3 — QSVT inversion polynomial

**File.** `scripts/demo3_qsvt_inverse.py`
**Outputs.** `plot/demo3_qsvt_inverse.png`, `results/demo3_qsvt.json`

What it does:

* fits $1/x$ on $[\kappa^{-1},1]$ with Chebyshev interpolants of degree
  $d=2,\dots,200$;
* measures the max error for $\kappa=10,30,100,300,1000$;
* applies $p_d(A)$ to a $31\times31$ 1-D Poisson matrix ($\kappa\approx414$)
  and compares with `numpy.linalg.solve`.

**Measured.** Degree needed for $10^{-3}$: 16 ($\kappa=10$), 30 ($\kappa=30$),
60 ($\kappa=100$), 116 ($\kappa=300$), $>200$ ($\kappa=1000$). On the Poisson
matrix, the relative error reaches $10^{-8}$ at $d=200$.

![QSVT inversion](plot/demo3_qsvt_inverse.png)

**What to look for.** The linear-in-$\kappa$ degree is the reason
preconditioning is essential. The numerical floor at $\sim10^{-11}$ is
Chebyshev conditioning, not a physical limit.

### 7.5 Demo 4 — Resource accounting

**File.** `scripts/demo4_resource_scaling.py`
**Outputs.** `plot/demo4_resources.png`, `results/demo4_resources.json`

What it does:

* plots logical qubits $\lceil\log_2\sum_{k=1}^N n^k\rceil$ versus
  $\log_2 n$ for $N=1,\dots,4$ in 1-D and 2-D;
* plots the QSVT query proxy $\kappa\log(1/\varepsilon)$ versus $\kappa$ for
  $\varepsilon=10^{-2},10^{-4},10^{-6}$.

![Resource scaling](plot/demo4_resources.png)

**Measured.** For 1-D, $N=1$ uses $m$ qubits, $N=2$ uses $\approx2m$,
$N=4$ uses $\approx4m$. In 2-D the counts double. Carleman's qubit cost is
therefore *linear in the truncation order and logarithmic in the grid size*;
the QSVT cost is *linear in the condition number*.

### 7.6 Demo 5 — QFT spectral method for periodic advection

**File.** `scripts/demo5_qft_spectral.py`
**Outputs.** `plot/demo5_qft_spectral.png`, `results/demo5_qft_spectral.json`

What it does:

* puts a periodic Gaussian on $n=64$ grid points using $m=6$ qubits
  (amplitude encoding);
* implements one exact spectral step
  $U(t)=\mathrm{QFT}^\dagger\,\mathrm{diag}(e^{-2\pi ikct})\,\mathrm{QFT}$;
* compares with the exact spectral solution (FFT) at 11 times.

![QFT spectral method](plot/demo5_qft_spectral.png)

**Measured.** Infidelity $\sim10^{-15}$ (machine precision) at every time.
This is the cleanest demonstration that a quantum PDE step can be *exact for
the semi-discrete problem* and can use exponentially fewer qubits than grid
points — provided the operator is circulant and the data is efficiently
preparable.

### 7.7 Exercises

1. **Carleman with a cubic term.** Add $+\gamma u^3$ to the Burgers
   right-hand side and extend `carleman_matrix` to $A_{k,k+2}$. Measure how
   the qubit count and the convergence order change.
2. **Boundary conditions.** Replace the Dirichlet Laplacian in Demo 3 with a
   Neumann or periodic one. How does $\kappa$ change? How does the block
   encoding change?
3. **Preconditioning.** Apply a simple Jacobi (diagonal) preconditioner to the
   Poisson matrix and re-run Demo 3. How much does the required degree drop?
4. **Wave equation.** Write the 1-D wave equation as a first-order system and
   simulate it with `PauliEvolutionGate`. Compare the CFL-limited time step
   with the Trotter error.
5. **Schrödingerisation.** Implement the constant-coefficient heat equation
   via the warped-phase transform and compare the readout cost with implicit
   Euler.
6. **DQC.** Implement a 4-qubit differentiable quantum circuit for Burgers
   and train it on the residual loss. Compare with Carleman at the same
   qubit count.
7. **Readout.** For Demo 5, estimate $\langle x\rangle$ with a Hadamard test
   and with direct statevector readout. How many shots are needed for 1%
   accuracy?
8. **Resource table.** For your favourite PDE, fill in: $n$, $\kappa$,
   $\|A\|$, $T$, target $\varepsilon$, and the resulting qubit/gate/query
   counts for (a) Carleman + QSVT, (b) Schrödingerisation, (c) LBM.

---

<a name="8-complexity"></a>
## 8. End-to-end complexity: when does quantum actually help?

### 8.1 A cost model

For a fault-tolerant algorithm, write the total cost as

$$
C \;=\; C_{\rm prep} + C_{\rm enc} + C_{\rm solve} + C_{\rm readout},
\tag{8.1}
$$

with

* $C_{\rm prep}$: state preparation. $\mathrm{polylog}(n)$ with QRAM,
  $\Theta(n)$ without; for structured data (Gaussian, Fourier modes) often
  $\mathrm{polylog}(n)$.
* $C_{\rm enc}$: block-encoding cost. For a sparse matrix with sparsity $s$,
  $O(s\log n)$ per query (sparse oracle) or $O(\mathrm{nnz})$ for a Pauli
  decomposition.
* $C_{\rm solve}$: QSVT degree / Hamiltonian-simulation time. For inversion,
  $O(\kappa\log(1/\varepsilon))$; for time evolution,
  $O(\|H\|T+\log(1/\varepsilon))$; for Carleman, multiply by the number of
  time steps and the truncation order.
* $C_{\rm readout}$: amplitude estimation, $O(1/\varepsilon)$ queries per
  observable (or $O(1/\sqrt{\varepsilon})$ with amplitude amplification).

### 8.2 The five bottlenecks

1. **Condition number.** $\kappa=\Theta(n^{2/d})$ for a $d$-dimensional
   Laplacian. Without preconditioning, the QSVT degree grows polynomially in
   $n$, and the exponential advantage disappears. **Preconditioning is the
   single most important open problem.**
2. **Normalisation / postselection.** Block encodings normalise by
   $\alpha\ge\|A\|$. If $\alpha$ is large (small $\Delta x$, high-order
   Carleman), the success probability is $\sim1/\alpha^2$ and amplitude
   amplification costs $\sim\alpha$.
3. **Decay factor $q$.** Quantum ODE solvers produce a normalised state; if
   the solution decays by $q$, you pay $q$ repetitions. Forced/driven systems
   avoid this; homogeneous dissipative systems do not.
4. **State preparation and readout.** The exponential advantage is in the
   amplitudes, but the input and output are classical. Without QRAM and
   without a cheap observable, the advantage can be eaten by
   $\mathrm{poly}(n)$ I/O.
5. **Discretisation error.** To reach PDE error $\varepsilon$ you need
   $n=\mathrm{poly}(1/\varepsilon)$ grid points (or
   $n=\mathrm{polylog}(1/\varepsilon)$ for spectral methods on analytic data).
   The quantum algorithm must be run at that $n$, not at a toy size.

### 8.3 A worked example: 1-D Poisson

Take $A=-D_2$ on $n$ interior points, $\kappa\approx n^2/\pi^2$, sparsity 3.

* **Classical multigrid:** $O(n)$.
* **Quantum QSVT without preconditioning:** $O(\kappa\,\mathrm{polylog}\,n)
  =O(n^2\,\mathrm{polylog}\,n)$ — *worse*.
* **Quantum QSVT with an optimal preconditioner:** $O(\mathrm{polylog}\,n)$
  — exponentially better, *if* the preconditioner can be block-encoded and
  applied cheaply (2611.26582 shows this is possible for variable-coefficient
  LPB with wavelet preconditioning).

This is why the recent literature is obsessed with preconditioning and
iterative solvers rather than with the inversion polynomial itself.

### 8.4 A worked example: 1-D Burgers via Carleman

$n=8$, $N=5$, $R\approx7$: $D_5=37{,}448$, $\approx16$ qubits, truncation
error $1.3\times10^{-3}$. The lifted matrix has $\|A_N\|\sim10^2$–$10^3$
(because of the $1/\Delta x$ factors), so the block-encoding normalisation is
large and the time-marching condition number is large. The quantum advantage,
if any, would come from a *high-dimensional* problem where $n^d$ is huge and
$R$ stays moderate; 1-D Burgers at $n=8$ is a toy.

### 8.5 Rules of thumb

* If your classical solver is multigrid $O(n)$ and your $\kappa\sim n^2$,
  quantum is *not* automatically better.
* If your problem is high-dimensional ($d\ge3$) and you only need an
  observable, quantum memory savings can be real.
* If your nonlinearity is strong ($R\gg1$), Carleman will not save you; look
  at LBM, local Carleman, or variational methods.
* If you need the full field, not an observable, the readout cost kills the
  advantage.
* If your data is unstructured and you have no QRAM, state preparation may
  cost $\Theta(n)$ and cancel the speedup.

---

<a name="9-pitfalls"></a>
## 9. Pitfalls checklist

Use this before believing (or writing) a quantum-PDE speedup claim.

- [ ] **Is the PDE well-posed and the discretisation stable?** Check the
      logarithmic norm and the CFL condition.
- [ ] **What is $\kappa$, and is it preconditioned?** Compute it numerically
      for your actual grid.
- [ ] **What is the block-encoding normalisation $\alpha$?** If
      $\alpha\gg1$, count the postselection/amplification cost.
- [ ] **Is the state preparation oracle realistic?** QRAM is an assumption,
      not a given.
- [ ] **What exactly is measured?** A scalar observable is cheap; the full
      field is not.
- [ ] **Is the nonlinearity in the convergent regime?** Compute $R$; if
      $R\gtrsim1$, do not assume Carleman works.
- [ ] **Is the truncation order affordable?** $D_N=\Theta(n^N)$; check the
      qubit count for your $n$ and $N$.
- [ ] **Is the time step / Trotter count affordable?** $\|H\|T$ and
      $1/\Delta t$ can be enormous for fine grids.
- [ ] **Is there a dequantisation or lower bound?** Check the classical
      baseline and the known hardness results.
- [ ] **Does the error budget add up?** Discretisation + truncation +
      polynomial + sampling + hardware errors must all be below target.

---

<a name="10-bibliography"></a>
## 10. Annotated bibliography

**Foundations**

1. **Liu, Kolden, Krylov, Kopf, Klco, Wiebe**, *Efficient quantum algorithm
   for dissipative nonlinear differential equations*, PNAS 118 (2021),
   arXiv:2011.03185. Carleman convergence theorem, the $R$ parameter, the
   $R\ge\sqrt2$ hardness result. Read Sections 2–4.
2. **Gilyén, Su, Low, Wiebe**, *Quantum singular value transformation and
   beyond*, STOC 2019, arXiv:1806.01838. The QSVT framework. Read the
   statement of the main theorem and the polynomial approximation section.
3. **Low & Chuang**, *Hamiltonian simulation by qubitization*, Quantum 3
   (2019), arXiv:1610.06546. Optimal Hamiltonian simulation.
4. **Berry, Childs, Ostrander, Wang**, *High-order quantum algorithm for
   solving linear differential equations*, arXiv:1010.2745. The
   time-marching/Dyson approach.
5. **Childs & Liu**, *Quantum spectral methods for differential equations*,
   Comm. Math. Phys. (2020), arXiv:1901.00961. Spectral methods and the
   condition-number analysis.

**PDE-specific**

6. **Jin, Liu, Yu**, *Quantum simulation of partial differential equations
   via Schrödingerisation*, arXiv:2212.13969. The warped-phase transform.
7. **Xiantao Li**, *A Quantum Path to Partial Differential Equations*,
   arXiv:2607.09639 (2026). 140-page lecture notes; the best single entry
   point.
8. **Cecile et al.**, *Quantum Algorithms for Computational Fluid Dynamics*,
   arXiv:2609.39962 (2026). 41-page CFD review.
9. **Bagherimehrab et al.**, *End-to-end quantum algorithm for differential
   equations*, arXiv:2611.26582 (2026). The template for a complete resource
   analysis.
10. **Piskol et al.**, *A QSVT-based quantum Jacobi algorithm for linear
    systems with application to the Poisson equation*, arXiv:2609.24266
    (2026). Iterative quantum solvers.

**Carleman extensions**

11. **Zhu et al.**, *Fixing divergence in Carleman linearization via
    analytical continuation*, arXiv:2607.05873 (2026).
12. **Wang, Jia, Veerapaneni, Ding**, *Pivot-shifted Carleman linearization*,
    arXiv:2605.20071 (2026).
13. **Boreale & Collodi**, *New convergence results for Carleman
    linearization*, arXiv:2606.24473 (2026).
14. **Gakkhar, Shayeghi, Del Rey Fernández**, *Nonlinear semigroups with
    unbounded generators under Carleman linearization*, arXiv:2605.03381
    (2026).

**Lattice Boltzmann**

15. **Kanno et al.**, *Explicit quantum circuit simulation of nonlinear 1-D
    fluid with Carleman-linearised Boltzmann method*, arXiv:2606.12770
    (2026).
16. **Ueno, Kanno, Lee**, *Obstacle flow using Carleman-linearised LBM*,
    arXiv:2605.28135 (2026).
17. **Yao & Succi**, *Conserved and relaxing modes enable polynomial-success
    coherent Carleman lattice Boltzmann evolution*, arXiv:2609.32310 (2026).

**Variational / NISQ**

18. **da Costa Jesus et al.**, *Time evolution of nonlinear dynamics on a
    quantum processor*, arXiv:2608.13041 (2026).
19. **Jie, Cui, Kim**, *Block-wise VQA for PDEs with interface penalty
    constraints*, arXiv:2609.36710 (2026).
20. **Liu & Wang**, *Measurement-efficient VQLS for Carleman-linearized
    nonlinear dynamics*, arXiv:2605.15366 (2026).

**Koopman / stochastic**

21. **Katz, Muraleedharan, Alase**, *Efficient quantum algorithm for
    differential equations with Fourier nonlinearity via Koopman
    linearization*, arXiv:2512.06488 (2025).
22. **Miyamoto**, *Quantum algorithm for high-dimensional nonlinear
    stochastic differential equations based on Carleman linearization*,
    arXiv:2610.27416 (2026).
23. **Li et al.**, *Efficient quantum simulation for nonlinear stochastic
    differential equations*, arXiv:2603.12398 (2026).

**Numerical analysis (classical background)**

24. **LeVeque**, *Finite Difference Methods for Ordinary and Partial
    Differential Equations*, SIAM 2007.
25. **Trefethen**, *Spectral Methods in MATLAB*, SIAM 2000.
26. **Saad**, *Iterative Methods for Sparse Linear Systems*, SIAM 2003.

---

<a name="appendix-a"></a>
## Appendix A: deriving the Carleman matrix (index conventions)

Let $n$ be the number of grid points and let $\mathbf{y}_k\in\mathbb{R}^{n^k}$
be indexed by the multi-index $(i_1,\dots,i_k)$, flattened as

$$
\mathrm{idx}(i_1,\dots,i_k)=i_1 n^{k-1}+i_2 n^{k-2}+\cdots+i_k .
$$

Then

$$
\bigl(I^{\otimes j}\otimes F_1\otimes I^{\otimes(k-1-j)}\bigr)_{\mathrm{idx}(i_1,\dots,i_k),\,\mathrm{idx}(i'_1,\dots,i'_k)}
= \prod_{m\ne j+1}\delta_{i_m i'_m}\;(F_1)_{i_{j+1} i'_{j+1}},
$$

and similarly for $F_2$, which acts on two consecutive factors:

$$
\bigl(I^{\otimes j}\otimes F_2\otimes I^{\otimes(k-1-j)}\bigr)_{\mathrm{idx}(i_1,\dots,i_k),\,\mathrm{idx}(i'_1,\dots,i'_{k+1})}
= \prod_{m\notin\{j+1,j+2\}}\delta_{i_m i'_m}\;(F_2)_{i_{j+1} i'_{j+1} i'_{j+2}}.
$$

The truncation at order $N$ sets $A_{N,N+1}=0$. The initial condition is
$\mathbf{y}_k(0)=\mathbf{u}_0^{\otimes k}$.

For a cubic term $F_3(\mathbf{u}\otimes\mathbf{u}\otimes\mathbf{u})$, add a
super-super-diagonal block

$$
A_{k,k+2}=\sum_{j=0}^{k-1} I^{\otimes j}\otimes F_3\otimes I^{\otimes(k-1-j)}.
$$

The dimension is unchanged, but the block bandwidth grows with the polynomial
degree.

---

<a name="appendix-b"></a>
## Appendix B: block-encoding a finite-difference operator

### B.1 Sparse-oracle route (binary encoding)

For a $d$-sparse matrix $A\in\mathbb{C}^{2^m\times2^m}$ with a sparse-access
oracle

$$
O_A|i\rangle|j\rangle|0\rangle=|i\rangle|j\rangle|A_{ij}\rangle,
\qquad
O_{\rm col}|i\rangle|0\rangle=|i\rangle|\text{column}(i)\rangle,
$$

the quantum walk / LCU construction gives a block encoding with $O(\log m)$
ancillas and $O(d)$ oracle queries. This is the standard assumption in the
fault-tolerant literature, and it is why "sparse PDE operators" are
tractable.

### B.2 Unary/Jordan–Wigner route

For the 1-D Laplacian with open boundaries,

$$
H=\frac{1}{2\Delta x^2}\sum_{i=1}^{n}\bigl(2n_i-c_i^\dagger c_{i+1}-c_{i+1}^\dagger c_i\bigr)
+\sum_i V_i n_i,
$$

and with Jordan–Wigner $c_i^\dagger c_{i+1}+\mathrm{h.c.}=
\tfrac12(X_iX_{i+1}+Y_iY_{i+1})$, $n_i=(I-Z_i)/2$:

$$
H=\sum_i h(I-Z_i)+\sum_i \frac{V_i}{2}(I-Z_i)
-\frac{h}{2}\sum_i (X_iX_{i+1}+Y_iY_{i+1}),
\qquad h=\frac{1}{2\Delta x^2}.
$$

This is the construction used in Demo 2. It gives a *local* Hamiltonian with
$O(n)$ Pauli terms, but it uses $n$ qubits (single-excitation subspace). It is
ideal for Hamiltonian simulation and for NISQ demos, not for exponential
memory savings.

### B.3 QFT route (circulant operators)

For periodic constant-coefficient operators, $A$ is circulant and
$A=F^\dagger\Lambda F$ with $\Lambda$ diagonal. Then
$e^{-iAt}=F^\dagger e^{-i\Lambda t}F$, and both $F$ and $e^{-i\Lambda t}$ have
efficient circuits (QFT + phase oracle). This is Demo 5. It is the most
efficient construction for advection/diffusion on periodic domains, and it
extends to banded Toeplitz matrices with Dirichlet/Neumann boundaries via
sine/cosine transforms (see arXiv:2609.31372).

---

<a name="appendix-c"></a>
## Appendix C: glossary

| Term | Meaning |
|---|---|
| **Amplitude encoding** | Store $\mathbf{u}$ in the $2^m$ amplitudes of $m$ qubits. |
| **Block encoding** | Embed $A/\alpha$ in the top-left block of a unitary. |
| **Carleman linearization** | Lift $\mathbf{u}$ to $\mathbf{u}^{\otimes k}$ to turn a polynomial ODE into an infinite linear ODE. |
| **Condition number $\kappa$** | $\lambda_{\max}/\lambda_{\min}$ for SPD $A$; controls QSVT degree. |
| **Dyson series** | Perturbative expansion for time-ordered exponentials; the basis of high-order ODE solvers. |
| **Koopman operator** | Linear operator on observables induced by a nonlinear flow. |
| **LCU** | Linear combination of unitaries; probabilistic construction of block encodings. |
| **LCHS** | Linear combination of Hamiltonian simulations. |
| **LBM** | Lattice Boltzmann method. |
| **Logarithmic norm** | $\mu(A)=\lambda_{\max}((A+A^\dagger)/2)$; controls stability. |
| **QSVT** | Quantum singular value transformation. |
| **Qubitization** | Block encoding + reflection; optimal Hamiltonian simulation. |
| **Schrödingerisation** | Warped-phase transform turning a non-unitary PDE into a unitary Schrödinger equation in one extra dimension. |
| **Sparse access oracle** | Oracle returning the nonzero entries of a sparse matrix. |
| **Trotter / Suzuki** | Product-formula Hamiltonian simulation; error $\propto r^{-1}$ / $r^{-2}$. |
| **$R$ (Carleman)** | $\|\mathbf{u}_0\|\|F_2\|/|\mathrm{Re}\,\lambda_1|$; nonlinearity-to-dissipation ratio. |

---

*Tutorial version 1.0, 2026-12-01. The numerical results in Sections 4 and 7
were produced by the scripts in this repository; rerun them with
`bash run_all.sh`.*

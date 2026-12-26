# Computer-assisted proofs of the spectral and Hadamard instability of periodic gravity waves with constant vorticity

Table of contents

* [Introduction](#introduction)
* [The eigenvalue problem](#the-eigenvalue-problem)
* [Enclosure of the eigenvalues](#enclosure-of-the-eigenvalues)
* [Proof of the unstable eigenvalue bifurcating from the flat state](#proof-of-the-unstable-eigenvalue-bifurcating-from-the-flat-state-folder-resonant_branch)
* [Proof of the co-periodic and antiperiodic families](#proof-of-the-co-periodic-and-antiperiodic-families-folder-quadruplets)
* [Proof of the sign of the Taylor coefficient](#proof-of-the-sign-of-the-taylor-coefficient-folder-taylor_sign)
* [Existence and instability of three irrotational waves](#existence-and-instability-of-three-irrotational-waves-folder-irrotational)
* [Installation and reproducibility](#installation-and-reproducibility)
* [Utilisation and References](#utilisation-and-references)
* [License and Citation](#license-and-citation)
* [Contact](#contact)


# Introduction

This Julia code is a complement to the article

#### [[1]](https://arxiv.org/abs/2612.39198) Spectral and Hadamard instability of periodic gravity waves with constant vorticity, Matthieu Cadiot and Susanna V. Haziot, [ArXiv Link](https://arxiv.org/abs/2612.39198)

as it provides the rigorous computations supporting the computer-assisted proofs of the paper. The code uses the notations of [[1]](https://arxiv.org/abs/2612.39198), and the theorem, equation and table numbers below refer to [[1]](https://arxiv.org/abs/2612.39198). Moreover, it relies on the constructive existence proofs of the article

#### [[2]](https://arxiv.org/abs/2607.13567) Global bifurcation and the constructive existence of overhanging periodic steady water waves, Matthieu Cadiot and Susanna V. Haziot, [ArXiv Link](https://arxiv.org/abs/2607.13567)

for which the code is available at [OverhangingWaterWaves.jl](https://github.com/matthieucadiot/OverhangingWaterWaves.jl).

The main results of [[1]](https://arxiv.org/abs/2612.39198) concern the stability of the branch of steady periodic water waves with constant vorticity $\gamma=-5$ constructed in [[2]](https://arxiv.org/abs/2607.13567), at gravity $g=1$, conformal mean depth $h=2$ and wavelength $2\pi$. The branch bifurcates from the flat state at $m=\overline{m}\approx 0.02493$ and is followed, as the relative mass flux $m$ decreases, through overhanging waves up to a first self-contact at $m=m_T$, where $m_T\in[-0.8884,-0.8781]$. We prove that **every** nontrivial wave before the self-contact is spectrally unstable, with a growth rate $\mathrm{Re}(\lambda)\geq\min\lbrace 450(\overline{m}-m),1/10\rbrace$ (Theorem 1.1). Moreover, the Taylor coefficient is negative at the crest for $m_T < m\leq 0.02455$, so that the linearized equations are ill-posed in the sense of Hadamard, and it is positive on the whole free surface for $0.02456\leq m\leq\overline{m}$ (Theorem 1.2). Finally, we prove the existence of three irrotational waves ($\gamma=0$) and enclose curves of unstable eigenvalues as the Floquet exponent varies, including the figure eight of the modulational instability away from the origin (Theorem 1.3).

The enclosure of the eigenvalues relies on a generalized Gershgorin circle theorem (Section 6 of [[1]](https://arxiv.org/abs/2612.39198)). Using numerical approximations of the eigenvectors, one computes rigorous bounds $Y_n,Z_n$ and verifies that

$$
q=\sup_n\frac{1}{x_n}\left(Z_n+\frac{Y_n}{\overline{r}_n}\right) < 1,
$$

where the $x_n$ are weights and the $\overline{r}_n$ are given in terms of two radii $r<\rho$. There exists exactly one eigenvalue within distance $r$ of its numerical approximation $z_0$, and it is the only eigenvalue within distance $\rho$. Close to a collision, the same result holds for a pair of eigenvalues.

The repository is organised in four folders, following the results of Sections 7 and 8 of [[1]](https://arxiv.org/abs/2612.39198).

- [`resonant_branch`](resonant_branch) contains the proof of the unstable eigenvalue bifurcating from the flat state, and its continuation along the whole branch at a fixed Floquet exponent (Proposition 7.2 and Theorem 7.3).
- [`quadruplets`](quadruplets) contains the proof of nine co-periodic and nine antiperiodic families of eigenvalues, including their collisions on the imaginary axis (Proposition 7.4, Theorem 7.6 and Corollary 7.7).
- [`taylor_sign`](taylor_sign) contains the proof of the sign of the Taylor coefficient along the branch (Theorem 1.2).
- [`irrotational`](irrotational) contains the existence proof of the three irrotational waves and the continuation of their unstable eigenvalues (Proposition 7.8 and Theorem 1.3).

Theorem 1.1 is obtained in Section 7.5 of [[1]](https://arxiv.org/abs/2612.39198) using Theorem 7.3 and Table 3, that is the computations of the first two folders.


# The eigenvalue problem

We look for perturbations of a steady wave which have time dependence $e^{\lambda t}$ and which are multiplied by $e^{2\pi i\mu}$ after one period, where $\mu\in(-1/2,1/2]$ is the Floquet exponent. On Fourier coefficients, the linearized equations at $\gamma=-5$ read $(F-\lambda G)V=0$ (equation (5.4) of [[1]](https://arxiv.org/abs/2612.39198)), where

$$
F =
\begin{pmatrix}
-D_x & 0 \\
-ib & -D_x+i(5a+b)\tanh(-2iD_x)
\end{pmatrix},
\qquad
G =
\begin{pmatrix}
a & -a\tanh(-2iD_x) \\
0 & a
\end{pmatrix}.
$$

Here $D_x$ is the multiplication by $i(j+\mu)$ on mode $j$, and the products by $a$ and $b$ are discrete convolutions. The coefficients $a$ and $b$ only involve first derivatives of the steady wave (Lemma 5.3 of [[1]](https://arxiv.org/abs/2612.39198)). The wave is unstable if $\mathrm{Re}(\lambda)>0$ for some $\mu$. The case $\mu=0$ corresponds to perturbations having the same period as the wave (**co-periodic**), and the case $\mu=1/2$ to perturbations of twice the period (**antiperiodic**).

The branch is parameterised by $\epsilon=\sqrt{\overline{m}-m}$ close to the flat state, and by $m$ for $m\leq-0.1$. The approximate waves are stored in the folder [`data`](data). They are the ones of the folder `main_branch` of [OverhangingWaterWaves.jl](https://github.com/matthieucadiot/OverhangingWaterWaves.jl), and the corresponding error bounds are proven in [[2]](https://arxiv.org/abs/2607.13567). The file `U_local.jld2` contains the local branch, as a Chebyshev polynomial in $\epsilon$ whose coefficients are cosine Fourier series. The files `U_01.jld2` to `U_09.jld2` contain the nine segments of width $0.1$ covering $-1\leq m\leq-0.1$, as Chebyshev polynomials in $m$.


# Enclosure of the eigenvalues

The functions common to all the proofs are contained in [`list_fct.jl`](list_fct.jl).

**1. Approximation of the coefficients.** On each subinterval of the parameter, the function `coefficients_ab` computes trigonometric polynomials $\overline{a},\overline{b}$ of order $K_0$, affine in the parameter, together with rigorous bounds $r_a,r_b$ on the errors in $\ell^1$ (Section 7.1 of [[1]](https://arxiv.org/abs/2612.39198)).

**2. Enclosure of the Gershgorin disks.** The function `gershgorin` computes numerically the center $z_0$, the matrix $P_K$ of the approximate eigenvectors and the approximate inverse $A_K$. The weights $x_n$ are obtained thanks to a power iteration. Then, it computes a rigorous upper bound for $q$, uniformly on the subinterval. If $q<1$, Proposition 6.3 of [[1]](https://arxiv.org/abs/2612.39198) applies.

**3. Continuation.** The eigenvalues on two adjacent subintervals are identified as soon as the disk of radius $r$ of one lies in the disk of radius $\rho$ of the other (condition (6.7) of [[1]](https://arxiv.org/abs/2612.39198)). This is verified by the function `junctions` and provides a continuous branch of eigenvalues.


# Proof of the unstable eigenvalue bifurcating from the flat state (folder `resonant_branch`)

At the flat state, all the eigenvalues are purely imaginary. The unstable eigenvalue bifurcates from a double eigenvalue $\lambda_\ast$, which is obtained at a specific Floquet exponent $\mu_\ast$.

The script [`main_resonant_branch.jl`](resonant_branch/main_resonant_branch.jl) first encloses $\mu_\ast$ and $\lambda_\ast$ (Lemma 7.1). Then, writing $\lambda=\lambda_\ast+512\epsilon^2z$ and dividing the equations by the appropriate powers of $\epsilon$, one obtains a problem which is well defined at $\epsilon=0$ (equation (7.7) of [[1]](https://arxiv.org/abs/2612.39198)). The code verifies that $q<1$ on 400 subintervals covering $0\leq\epsilon\leq 1/20$, which provides a simple eigenvalue satisfying $\mathrm{Re}(\lambda)>486.4\epsilon^2$ for $0<\epsilon\leq 1/20$ (Proposition 7.2).

The script [`main_fixed_exponent.jl`](resonant_branch/main_fixed_exponent.jl) continues this eigenvalue from $\epsilon=1/20$ up to $m=-0.9$, keeping $\mu=\mu_\ast$ (Theorem 7.3). It verifies the bounds of Table 2 of [[1]](https://arxiv.org/abs/2612.39198). In particular, $\mathrm{Re}(\lambda)>1.33$ for $\epsilon\geq 1/20$.

The functions specific to these proofs are collected in [`list_fct_resonance.jl`](resonant_branch/list_fct_resonance.jl).


# Proof of the co-periodic and antiperiodic families (folder `quadruplets`)

Given $1\leq k\leq 18$, we take $\mu=0$ if $k$ is even and $\mu=1/2$ if $k$ is odd. The script [`main_quadruplets.jl`](quadruplets/main_quadruplets.jl) follows two eigenvalues $\lambda_{k,1},\lambda_{k,2}$ from the flat state up to $m=-0.9$ (Theorem 7.6), and proceeds in three steps.

First, the two eigenvalues are enclosed separately on the imaginary axis for $0\leq\epsilon\leq\epsilon_k^--\tau_k$.

Second, they are enclosed in the same disk for $\epsilon_k^--\tau_k\leq\epsilon\leq\epsilon_k^++\tau_k$, where $\epsilon_k^+=\epsilon_k^-+10^{-5}$ (the values of $\epsilon_k^-$ and $\tau_k$ are given in Theorem 7.6 and Table 4 of [[1]](https://arxiv.org/abs/2612.39198)). The code verifies that they are on the imaginary axis at $\epsilon=\epsilon_k^-$ and off the imaginary axis at $\epsilon=\epsilon_k^+$, so that they collide for some $\epsilon\in(\epsilon_k^-,\epsilon_k^+)$.

Third, the eigenvalue with positive real part is continued up to $m=-0.9$, the subintervals being divided by two where needed. This gives the lower bounds on the growth rate in Tables 3 and 4 of [[1]](https://arxiv.org/abs/2612.39198).

Finally, the script verifies that the families are disjoint and that the growth rate for $k=18$ is not monotone in the amplitude (Corollary 7.7). Together with Theorem 7.3, one obtains 74 branches of eigenvalues, counted with multiplicity. The list `k_list` at the beginning of the script can be replaced by any list of integers between 1 and 18. For instance, `k_list = [2]` provides the proof of Proposition 7.4.

The script [`main_additional_eigenvalue.jl`](quadruplets/main_additional_eigenvalue.jl) follows another co-periodic eigenvalue for $0.018\leq\epsilon\leq 0.043$ (first row of Table 3). It is used in Theorem 1.1, which states that the instability already occurs for co-periodic perturbations if $m\leq 0.02460$.

The functions specific to these proofs are collected in [`list_fct_quadruplets.jl`](quadruplets/list_fct_quadruplets.jl).


# Proof of the sign of the Taylor coefficient (folder `taylor_sign`)

The Taylor coefficient is the derivative of the pressure along the inward normal to the free surface. It has the sign of the function

$$
Wb=\xi_xa-5\eta_x^2+i\tanh(-2iD_x)\big((5\xi_x+a)\eta_x\big),
$$

where $W>0$ and where $(\xi,\eta)$ is the parametrization of the free surface (Lemma 5.3 of [[1]](https://arxiv.org/abs/2612.39198)). The script [`main_taylor_sign.jl`](taylor_sign/main_taylor_sign.jl) encloses this function on the partitions of the branch given in Table 5 of [[1]](https://arxiv.org/abs/2612.39198). It proves that $Wb$ is negative at the crest for $-1\leq m\leq 0.02455$ and that it is positive on the whole free surface for $0.02456\leq m\leq\overline{m}$. Combined with the results of Section 4 of [[1]](https://arxiv.org/abs/2612.39198), this proves Theorem 1.2. The last part of the script contains the computations of Remark 8.1.

The functions specific to this proof are collected in [`list_fct_taylor.jl`](taylor_sign/list_fct_taylor.jl).


# Existence and instability of three irrotational waves (folder `irrotational`)

In this folder $\gamma=0$, so that the term $5a$ disappears from the operator $F$. The script [`main_irrotational.jl`](irrotational/main_irrotational.jl) treats the three waves with $m=-2.020$, $m=-2.145$ and $m=-2.148$. The numerical approximations are stored in the folder [`irrotational/data`](irrotational/data), as cosine Fourier series of order 160, 1700 and 2800 respectively, where the coefficient of index zero is replaced by the Bernoulli constant $Q$.

**1. Existence of the waves (Proposition 7.8).** The function `proof_wave` computes the bounds $Y,Z_1,Z_2$ of the Newton–Kantorovich theorem and proves the existence of a wave in a neighborhood of the numerical approximation. Then, the function `geometry` verifies that the profile is a graph which is decreasing from the crest to the trough, that there is no stagnation point on the free surface, and encloses the height of the wave. The corresponding functions are given in [`list_fct_existence.jl`](irrotational/list_fct_existence.jl).

**2. Continuation in the Floquet exponent (Theorem 1.3).** The function `continuation_μ` follows an unstable eigenvalue on consecutive subintervals of $\mu$, covering $0.001\leq\mu\leq 0.3265$, $0.0532\leq\mu\leq 1/2$ and $0\leq\mu\leq 1/2$ respectively. For the first two waves, the script also encloses the collision of $\lambda$ and $-\overline{\lambda}$ on the imaginary axis. Finally, it verifies that the eigenvalue is real at $\mu=1/2$ for the last two waves, and at $\mu=0$ for the last one. The corresponding functions are given in [`list_fct_stability.jl`](irrotational/list_fct_stability.jl).


# Installation and reproducibility

The codes are written in Julia. The versions of the packages are specified in [`Project.toml`](Project.toml) and [`Manifest.toml`](Manifest.toml). We use Julia 1.12, RadiiPolynomial v0.9.11, IntervalArithmetic v1.0.10 and JLD2 v0.6.3.

To recreate the environment, start Julia from the repository root and run

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
```

or, equivalently, from a terminal,

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```


# Utilisation and References

To reproduce a given result, run the corresponding main script from the repository root.

| Result of [[1]](https://arxiv.org/abs/2612.39198) | Command |
| --- | --- |
| Lemma 7.1, Proposition 7.2 | `julia --project=. resonant_branch/main_resonant_branch.jl` |
| Theorem 7.3, Table 2 | `julia --project=. resonant_branch/main_fixed_exponent.jl` |
| Proposition 7.4, Theorem 7.6, Corollary 7.7, Tables 3 and 4 | `julia --project=. quadruplets/main_quadruplets.jl` |
| First row of Table 3 | `julia --project=. quadruplets/main_additional_eigenvalue.jl` |
| Theorem 1.2, Remark 8.1 | `julia --project=. taylor_sign/main_taylor_sign.jl` |
| Proposition 7.8, Theorem 1.3 | `julia --project=. irrotational/main_irrotational.jl` |

The scripts are independent of each other and display the bounds in the terminal. A script stops with an error if one of the inequalities stated in [[1]](https://arxiv.org/abs/2612.39198) is not verified. The longest computations are `main_quadruplets.jl`, which takes about one hour, and `main_irrotational.jl`, which takes about 45 minutes and requires 7 GB of memory. The other scripts take less than 20 minutes each.

The codes are built using the following packages.

- [RadiiPolynomial](https://github.com/OlivierHnt/RadiiPolynomial.jl) for the sequence spaces, operators and radii polynomial.
- [IntervalArithmetic](https://github.com/JuliaIntervals/IntervalArithmetic.jl) for interval computations.
- [LinearAlgebra](https://docs.julialang.org/en/v1/stdlib/LinearAlgebra/) for linear algebra.
- [JLD2](https://github.com/JuliaIO/JLD2.jl) for loading the approximations.


# License and Citation

This code is available as open source under the terms of the [MIT License](http://opensource.org/licenses/MIT).

If you wish to use this code in your publication, research, teaching, or other activities, please cite it using the following BibTeX template.

```
@software{StabilityWaterWaves.jl,
  author = {Matthieu Cadiot},
  title  = {StabilityWaterWaves.jl},
  url    = {https://github.com/matthieucadiot/StabilityWaterWaves.jl},
  note = {\url{https://github.com/matthieucadiot/StabilityWaterWaves.jl}},
  year   = {2026}
}
```


# Contact

You can contact me at matthieu.cadiot@polytechnique.edu.

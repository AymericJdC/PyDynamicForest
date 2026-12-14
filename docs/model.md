# Model, numerical scheme and observation operators

This note states precisely what the code computes. Notation follows the
article; the corresponding names in the code are given in the README.

## Continuous model

Sizes are normalised by the bounds $H$ (height) and $\Phi$ (DBH) of the size
domain, on $\Omega = [0,1]^2$ (study: $H = 50$ m, $\Phi = 1$ m; example:
$\Phi = 0.9$ m). The density
$u(t,h,d)$ is in trees ha⁻¹ per unit of normalised area:

$$
\partial_t u + \partial_h\big(S^\gamma g_h u\big) + \partial_d\big(S g_d u\big) = \kappa\,\Delta u - K(1-S)\,u,
$$

$$
g_h(h) = \frac{c_h}{H}(1-h), \qquad g_d(d) = \frac{c_\varphi}{\Phi}(1-d),
$$

$$
S[u](h,d) = \frac{J(h,d)}{\max(N,\varepsilon)}, \qquad J(h,d) = \int_0^h\!\!\int_0^d u, \qquad N = J(1,1), \qquad \varepsilon = 10^{-15},
$$

with $\kappa$, $K$ constant (`diffusion`, `mortality` in the code) and $\gamma = 1$ except in the sensitivity analysis.
The boundary condition is zero total flux, $(S g\, u - \kappa\nabla u)\cdot n = 0$ on
$\partial\Omega$. For $\gamma > 0$ it reduces to $\partial_n u = 0$, because $S = 0$ on
$\{h = 0\} \cup \{d = 0\}$ and $g \cdot n = 0$ on $\{h = 1\} \cup \{d = 1\}$; the code
imposes zero advective and zero diffusive flux separately. There is no
recruitment: $\mathrm{d}N/\mathrm{d}t = -\int_\Omega K(1-S)\,u \le 0$.

## Discrete scheme

**Grid and time.** Nodes $x_i = i\,\Delta x$, $i = 0, \dots, n-1$,
$\Delta x = 1/(n-1)$, and the same in $d$; $\Delta t = (t_\text{end} - t_\text{start})/n_\text{steps}$
(study: $\Delta t = 51/10000 = 0.0051$ yr).

**Status.** $J_{ij}$ is the cumulative tensor trapezoidal integral of $U$
(exact for the bilinear interpolant), $N_h = J_{n-1,n-1}$ and
$S^n = J^n / \max(N_h^n, \varepsilon)$.

**One time step.** With $q = S^n U^n$ ($q = (S^n)^\gamma U^n$ for the height
flux) and $v_{i+1/2} = \tfrac12\big(g_h(x_i) + g_h(x_{i+1})\big)$:

- upwind face flux $F_{i+1/2} = v_{i+1/2}\, q_i$ if $v_{i+1/2} \ge 0$, else $v_{i+1/2}\, q_{i+1}$;
  $F = 0$ on the boundary faces; the same in $d$;
- $T_{ij} = (F_{i+1/2,j} - F_{i-1/2,j})/\Delta x + (G_{i,j+1/2} - G_{i,j-1/2})/\Delta y$;
- $\big(I + \Delta t\, L_D + \Delta t\, \mathrm{diag}(K(1-S^n))\big)\, U^{n+1} = U^n - \Delta t\, T$,
  where $L_D$ is the 5-point Laplacian with face coefficients
  $\tfrac12(\kappa_i + \kappa_{i+1})/\Delta x^2$ and no boundary faces (Neumann).

The growth velocities are evaluated at $t_n$, $\kappa$ and $K$ at $t_{n+1}$, and
the status at $t_n$ in both transport and mortality (linearly implicit
mortality with a lagged status). This is a cell-centred finite-volume scheme
with cells of width $\Delta x$ centred at the nodes.

**Linear system.** The matrix is symmetric and, when $S \le 1$, a strictly
diagonally dominant M-matrix, hence symmetric positive definite with a
non-negative inverse. It is solved by sparse LU (`scipy.sparse.linalg.spsolve`)
or by conjugate gradient with Jacobi preconditioning (relative tolerance
$10^{-13}$, initial guess $U^n$); the article pipeline uses the latter.

**Positivity.** $U^{n+1} \ge 0$ whenever the right-hand side is non-negative,
which holds if

$$
\Delta t\, \max_{ij}\Big[\frac{v^+_{i+1/2} + v^-_{i-1/2}}{\Delta x} + \frac{w^+_{j+1/2} + w^-_{j-1/2}}{\Delta y}\Big] \le 1 .
$$

In the study this CFL number is about 0.08 on the 313 × 313 grid and 0.16 on
the 625 × 625 grid.

**Conservation.** Since the transport fluxes telescope, the scheme satisfies
exactly

$$
\Delta x\,\Delta y \sum_{ij} U^{n+1}_{ij} = \Delta x\,\Delta y \sum_{ij} U^n_{ij} - \Delta t\, \Delta x\,\Delta y \sum_{ij} K(1-S^n_{ij})\, U^{n+1}_{ij}.
$$

The conserved sum gives the same weight to every node, whereas $N$ and the
diagnostics use the trapezoidal rule (half weights on the boundary). The two
differ by $O(\Delta x)$ when the density is not negligible on the boundary.
The original script prints the right Riemann sum $\Delta x\,\Delta y\sum_{i,j\ge 1} U_{ij}$;
it is computed only in the regression tests (`tests/reference_scheme.py`).

## Initial condition

`initial_conditions.py` builds a Gaussian in $(h,d)$, optionally correlated,
evaluated on the nodes of $\Omega$ (hence truncated) and scaled so that its
trapezoidal integral equals the prescribed number of trees. The article
pipeline does not use it: its initial state is the regularised 1985 inventory.

## Observation operators

`pydynamicforest/observation_operators.py` computes the stand variables of
the article with the trapezoidal weights $w_i w_j$ of the grid. With
$M_{k,l} = \sum_{ij} w_i w_j\, (H h_i)^k (\Phi d_j)^l\, U_{ij}$:

| Variable | Definition | Unit |
|---|---|---|
| $N$ | $M_{0,0}$ | trees ha⁻¹ |
| $G$ | $\frac{\pi}{4} M_{0,2}$ (DBH in m) | m² ha⁻¹ |
| $D_m$ | $M_{0,1}/N$, arithmetic mean DBH | cm |
| $D_g$ | $\sqrt{M_{0,2}/N}$, quadratic mean DBH | cm |
| $\sigma_D$ | $\sqrt{D_g^2 - D_m^2}$ | cm |
| $H_m$ | $M_{1,0}/N$, mean height | m |
| $\rho_{H,D}$ | Pearson correlation of height and DBH | – |
| $H_0$ | dominant height: mean height of the $q = 100$ largest-DBH trees per hectare | m |

$H_0$ (`continuous_dominant_height`) uses the DBH marginal of the density and
the height-weighted DBH marginal, both interpolated linearly in DBH. The DBH
threshold $D_s$ is found by bisection so that $\int_{D_s} m = \min(100, N)$,
and $H_0$ is the mean height of the trees above $D_s$.

## Regularised observations

`studies/ecouves_a5/regularise.py` spreads each tree record (height, DBH,
weight in trees ha⁻¹) over the grid nodes with a tensor product of two hat
functions of half-widths $b_h = 50/39$ m and $b_\varphi = 100/39$ cm, fixed in physical units. The
kernel is renormalised on the grid (which also handles its truncation at the
boundary) and divided by the trapezoidal weights, so that the trapezoidal
integral of the regularised state equals the number of trees per hectare
exactly. The smoothing adds the variance of the kernel ($a^2/6$ for a hat
function of half-width $a$) to the observed height and DBH distributions: it
slightly increases $\sigma_D$ and lowers $\rho_{H,D}$ compared with the tree
values.

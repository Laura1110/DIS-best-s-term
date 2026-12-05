# DIS: exact best s-term approximations in high dimensions

MATLAB code for the paper

> B. Adcock, S. Brugiapaglia, L. Weidensager.
> *Computing exact best s-term approximations in high dimensions.*

The **dimension-iterative search (DIS)** computes the exact best s-term approximation of a function in an orthonormal polynomial basis, i.e. the s largest coefficients and their multi-indices, without enumerating a large candidate index set. It applies to

- **separable functions** `f(x) = f_1(x_1) * ... * f_d(x_d)` (Legendre or Hermite polynomials),
- **ridge functions** `f(x) = g(a'x)` (Hermite polynomials, standard Gaussian measure),
- **sums of a few such functions**.

Only the one-dimensional coefficients of the factors `f_j` or of `g` are needed.

## Requirements

- MATLAB (tested with R2024b)
- [Chebfun](https://www.chebfun.org/) on the MATLAB path, for the Legendre coefficients
- [StableHermiteTransforms](https://github.com/marcusdavidwebb/StableHermiteTransforms) by M. Webb and G. Maierhofer, for the Hermite coefficients. Clone it into `external/`:

  ```
  git clone https://github.com/marcusdavidwebb/StableHermiteTransforms external/StableHermiteTransforms
  ```

## Structure

```
src/                       the algorithms
  get_1d_coeff.m             precomputation of the 1D coefficients (Algorithm 1)
  optimize_epsilon.m         DIS for separable functions with threshold search (Algorithms 2 and 3)
  dis_ridge_precompute.m     precomputation for ridge functions
  dis_ridge.m                DIS for ridge functions (Algorithm 4)
  optimize_epsilon_ridge.m   threshold search for ridge functions
  hermite_coeff_1d.m         1D Hermite coefficients via a stable Hermite transform
  legendre_matrix.m          tensor Legendre polynomials at sample points (Monte Carlo errors)
  test_functions.m           the test functions f_1, ..., f_4 of the paper
experiments/               one script per figure or table of the paper
  run_all.m                  runs all of them
figures/                   output: pdf figures and LaTeX tables
results/                   output: stored intermediate results
```

## Reproducing the paper

In MATLAB, go to `experiments/` and run

```matlab
run_all
```

or a single script:

| Script | Figure / table | Content |
|---|---|---|
| `table_naive_vs_dis.m` | Table 1 | size of the total degree and hyperbolic cross sets that contain the best s-term set of f_1 |
| `table_threshold_search.m` | Table 2 | naive threshold search for model cases |
| `fig_runtime.m` | Figure 1 | computing time of DIS as a function of s and d (f_1, f_2) |
| `fig_legendre.m` | Figures 2 and 3 | error decay of the best s-term approximation of f_1 and f_2 (Legendre) |
| `fig_hermite.m` | Figures 4 and 5 | error and local rates for the ridge functions f_3 and f_4 (Hermite), including d = infinity |
| `table_sums.m` | Table 5.1 | DIS for sums of ridge functions, checked against brute force |

Intermediate results are stored in `results/` and reused. To recompute them, delete the files or set `recompute = true` in the script. 
## Test functions

| Name | Function | Basis |
|---|---|---|
| f_1 | `prod_j sqrt(2 delta_j + delta_j^2) / (x_j + 1 + delta_j)`, `delta_j = j^2` | Legendre on [-1,1]^d |
| f_2 | `prod_j (1 + j^(-2) abs(x_j)^5)` | Legendre on [-1,1]^d |
| f_3 | `g(a'x)`, `g(t) = exp(-0.05 t^2)` | Hermite on R^d |
| f_4 | `g(a'x)`, `g(t) = abs(t)^3` | Hermite on R^d |

## Example

Best 1000-term approximation of f_2 in d = 100 dimensions:

```matlab
addpath('src');
[C, C_abs, Ci_max, csec, order] = get_1d_coeff('legendre', 'f2', 100, 1000);
[eps, Lambda, c] = optimize_epsilon(C_abs, C, Ci_max, csec, 1000, 'poly', 0.7);
Lambda(order, :) = Lambda;     % multi-indices in the original order of the variables
Lambda = Lambda(:, 1:1000);    % best 1000-term index set, c(1:1000) are its coefficients
```

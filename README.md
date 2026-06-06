# GCS MATLAB Package

`+gcs` is a MATLAB package for variational ground-state calculations with the generalized coherent state (GCS) ansatz

```text
|Psi(x,y,M)> = U(y) V(M) U_x(x) |up,...,up>
```

with

```text
V(M) = exp[-(i/4) sum_{n<m} M(n,m) Z_n Z_m].
```

The reduced `x` layer uses only local `Y` rotations:

```text
U_x(x)|up,...,up> = tensor_n exp(-i x_n Y_n)|up>
```

so the local spinor is `[cos(x_n); sin(x_n)]` in the `Z` basis.

The final local layer uses three real parameters per site:

```text
y(n,1:3) = [y_x, y_y, y_z].
```

## Conventions

- Basis states: `|up> = [1;0]`, `|down> = [0;1]`
- Pauli matrices:

```matlab
X = [0 1; 1 0];
Y = [0 -1i; 1i 0];
Z = [1 0; 0 -1];
```

- Spherical Pauli order is fixed everywhere as `[+1, -1, 0]`
- Parameter packing is

```text
theta = [x(:); y(:); M_upper(:)]
```

with `y(:)` in MATLAB column-major order and `M_upper` containing the entries with `n < m`.

## Hamiltonian

The user-facing Hamiltonian is

```text
H = sum_n [ h_x(n) X_n + h_y(n) Y_n + h_z(n) Z_n ]
    + sum_{n<m} [
          W_xx(n,m) X_n X_m
        + W_yy(n,m) Y_n Y_m
        + W_zz(n,m) Z_n Z_m
      ].
```

Only the upper triangle `n < m` is used. Diagonal entries are ignored.

Build it with:

```matlab
H = gcs.makeHamiltonian(W_xx, W_yy, W_zz, h_x, h_y, h_z);
```

## Quick Start

```matlab
N = 20;
W_xx = zeros(N);
W_yy = zeros(N);
J = triu(randn(N) / sqrt(N), 1);
J = J + J.';
W_zz = -J;
h_x = -0.8 * ones(N, 1);
h_y = zeros(N, 1);
h_z = -0.1 * ones(N, 1);

H = gcs.makeHamiltonian(W_xx, W_yy, W_zz, h_x, h_y, h_z);
params0 = gcs.initParams(N, "Mode", "smallRandom", "Seed", 1);

opts = struct( ...
    "Method", "natural", ...
    "Metric", "diag", ...
    "GradMode", "cached", ...
    "MaxIter", 200, ...
    "Verbose", true);

result = gcs.optimize(H, params0, opts);
disp(result.energy)
```

You can also construct a parameter struct directly from explicit initial values in the
standard order `x, M, y`:

```matlab
params0 = gcs.initParams(N, "StandardForm", {x0, M0, y0});
```

## Observables

```matlab
mx3 = gcs.expectationOne(result.params, 3, 'X');
zz12 = gcs.expectationTwo(result.params, 1, 'Z', 2, 'Z');
```

## QGT Metric Options

Natural-gradient steps support three metric options:

- `"diag"`
- `"blockdiag"`
- `"full"`

`"full"` includes the `y-x` and `y-M` mixed blocks. The `x-M` block is exactly
zero for the reduced real `x` parametrization, so it is left empty in the sparse
full metric.

Natural-gradient directions default to a damped linear solve. Set
`SolveMethod="pinv"` in `gcs.qgt` or `gcs.optimize` to use MATLAB's
Moore-Penrose pseudo-inverse on the undamped metric instead.

## Gradient Backend Selection

The cached analytic gradient supports two backends:

```matlab
gradOpt = gcs.gradient(params, H, struct("Mode", "cached", "Backend", "optimized"));
gradOld = gcs.gradient(params, H, struct("Mode", "cached", "Backend", "legacy"));
```

`"optimized"` is the default. `"legacy"` preserves the earlier implementation in case you
want to compare timings or revert behavior while debugging.

## Exact Small-System Utilities

For tests and debugging only:

```matlab
psi = gcs.buildExactState(result.params);
Hexact = gcs.exactHamiltonian(H);
```

These routines build full `2^N` objects and are intended only for small `N`.

## Superposition GCS Extension

The extension API keeps the original single-branch functions intact and adds a
branch-superposition ansatz:

```text
|Psi> = U(y) V(M) sum_s c_s |phi_s>
```

with `theta` and `phi` stored as `ns x N` real arrays and complex amplitudes
`c(ns,1)`. Local branch spinors are

```text
|phi_{s,k}> = cos(theta(s,k)) |up> + exp(i phi(s,k)) sin(theta(s,k)) |down>.
```

Main entry points:

```matlab
params = gcs.initSuperpositionParams(N, ns, "Mode", "productrandom", "Seed", 1);
[Hbranch, S] = gcs.superpositionMatrices(params, H);
E = gcs.superpositionEnergy(params, H);
grad = gcs.superpositionGradient(params, H);
metric = gcs.superpositionQGT(params, struct("Metric", "diag", "ReturnAs", "matrix"));
result = gcs.optimizeSuperposition(H, params);
```

For the nonlinear natural-gradient direction, `gcs.superpositionQGT` accepts
`SolveMethod="pinv"`, and `gcs.optimizeSuperposition` exposes the same choice as
`metricSolveMethod="pinv"`.

By default, superposition line search keeps the current amplitudes fixed while
testing nonlinear steps. Set `lineSearchObjective="profiledC"` to test each
trial step with Rayleigh-Ritz reoptimized amplitudes instead. If the log-det
barrier is enabled, the profiled line search includes that same barrier term.
In this mode the current amplitudes are profiled before nonlinear steps when
needed, and the separate outer linear amplitude step is skipped because
accepted nonlinear steps already carry optimized branch coefficients.

For the compatibility case `ns=1`, `phi=0`, and `theta=x`, use:

```matlab
params = gcs.initSuperpositionParams(N, 1, "FromSingleBranch", oldParams);
```

The production superposition evaluator remains product-factorized over local
two-component spinor matrix elements. It does not build full `2^N` states or
Kronecker-product operators; exact Hilbert-space checks remain confined to the
test/debug utilities.

## Important Implementation Note

For the stated entangler

```text
V(M) = exp[-(i/4) sum_{n<m} M(n,m) Z_n Z_m],
```

the exact conjugation of ladder operators is

```text
V^\dagger sigma_\pm(n) V = sigma_\pm(n) prod_{m!=n} exp[ +/- i M(n,m) Z_m / 2 ].
```

The package follows this exact identity so that product-state formulas match exact Hilbert-space calculations.

Likewise, because the local layer is implemented as

```matlab
u_n = expm(-1i * (y_x X + y_y Y + y_z Z))
```

the exact `y`-gradient and `y`-metric use the corresponding local Jacobian generators `i (du/dy_c) u^\dagger`. This is the exact tangent structure for the implemented parameterization.

## Files

- Public API lives in [`+gcs`](/D:/Dropbox/MATLAB/GCS%20Fast/+gcs)
- Examples live in [`examples`](/D:/Dropbox/MATLAB/GCS%20Fast/examples)
  Includes a 1-D periodic transverse-field Ising example in [demo_tfim_1d_pbc.m](/D:/Dropbox/MATLAB/GCS%20Fast/examples/demo_tfim_1d_pbc.m)
- Algorithm notes live in [`docs/algorithm.md`](/D:/Dropbox/MATLAB/GCS%20Fast/docs/algorithm.md)
- Option reference lives in [`docs/options.md`](docs/options.md)
- Tests live in [`tests`](/D:/Dropbox/MATLAB/GCS%20Fast/tests)

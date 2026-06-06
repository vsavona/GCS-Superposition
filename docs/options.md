# Options Reference

This page lists the user-facing options accepted by the public `gcs` functions.
Legacy single-branch functions mostly use capitalized option names. The
superposition optimizer uses lower-case option names to match the new API.

Options passed as structs are merged with defaults by field name. Unknown fields
are copied into the options struct but have no effect unless the called function
reads them. Name-value APIs based on `inputParser` reject unknown names.

## Hamiltonian Construction

### `gcs.makeHamiltonian(W_xx, W_yy, W_zz, h_x, h_y, h_z, ...)`

Name-value options:

| Option | Default | Description |
| --- | ---: | --- |
| `SymmetrizeW` | `false` | If true, replaces each coupling matrix by `0.5 * (W + W.')` before building the upper-triangle term list. |
| `DropTolerance` | `0` | Sets fields and couplings with `abs(value) <= DropTolerance` to zero and omits them from the term lists. |

## Single-Branch API

### `gcs.initParams(N, ...)`

Name-value options:

| Option | Default | Description |
| --- | ---: | --- |
| `Mode` | `"zeros"` | Initialization mode. Supported values are `"zeros"`, `"smallRandom"`, `"productRandom"`, and `"qskInspired"`; matching is case-insensitive. |
| `ScaleX` | `1` | Multiplier applied to random `x` initialization in modes that sample `x`. |
| `ScaleY` | `1` | Multiplier applied to random `y` initialization in modes that sample `y`. |
| `ScaleM` | `1` | Multiplier applied to random `M` initialization in modes that sample `M`. |
| `Seed` | `[]` | If nonempty, calls `rng(double(Seed), "twister")` before sampling. |
| `StandardForm` | `[]` | Explicit `{x, M, y}` values. When supplied, it overrides `Mode`, scales, and `Seed`; `M` is symmetrized with zero diagonal. |

### `gcs.energy(params, H, opts)`

Struct options:

| Option | Default | Description |
| --- | ---: | --- |
| `UseParallel` | `false` | Allows parallel raw-table construction where the kernel supports it and the Parallel Computing Toolbox is available. |
| `StableProductInner` | `false` | Accepted for compatibility with product-inner options; the current optimized energy path does not rely on it directly. |
| `Cache` | `[]` | Reuse a cache from a compatible previous call, avoiding repeated core precomputation. |

### `gcs.expectationOne(params, n, op, opts)` and `gcs.expectationTwo(params, n, op1, m, op2, opts)`

Struct options:

| Option | Default | Description |
| --- | ---: | --- |
| `Cache` | `[]` | Reuse a compatible cache, typically returned by `gcs.energy`. |
| `UseParallel` | `false` | Passed to raw-table construction if the supplied cache is missing required tables. |

### `gcs.gradient(params, H, opts)`

Struct options:

| Option | Default | Description |
| --- | ---: | --- |
| `Mode` | `"cached"` | Gradient implementation. `"cached"` uses cached product-factor tables; `"safe"` uses direct analytic matrix-element evaluation. |
| `Backend` | `"optimized"` | Cached-gradient backend. Supported values are `"optimized"` and `"legacy"`. Ignored by `"safe"` mode. |
| `UseParallel` | `false` | Passed to energy/cache construction. |
| `Cache` | `[]` | Reuse a compatible cache, typically from `gcs.energy`. |
| `FallbackTolerance` | `1e-12` | Denominator tolerance for cached ratio updates before falling back to direct local recomputation. |

### `gcs.qgt(params, opts)`

Struct options:

| Option | Default | Description |
| --- | ---: | --- |
| `Metric` | `"diag"` | Metric mode: `"diag"`, `"blockdiag"`, or `"full"`. |
| `Damping` | `0` | Diagonal regularization added when returning matrices and when `SolveMethod="regularized"`. Ignored by the `pinv` solver. |
| `SolveMethod` | `"regularized"` | Solver used when `ReturnAs="solver"`: `"regularized"` solves the damped system with backslash; `"pinv"` uses MATLAB `pinv` on the undamped metric. |
| `ReturnAs` | `"struct"` | Return format: `"struct"`, `"matrix"`, or `"solver"`. |
| `Cache` | `[]` | Reuse a compatible core/raw-table cache. |
| `UseParallel` | `false` | Allows supported block construction to use `parfor` when available. |

### `gcs.optimize(H, params0, opts)`

Struct options:

| Option | Default | Description |
| --- | ---: | --- |
| `Method` | `"natural"` | Optimization method. `"natural"` uses QGT-preconditioned steps; `"gd"` uses plain gradient descent. |
| `Metric` | `"diag"` | QGT metric mode for natural-gradient steps: `"diag"`, `"blockdiag"`, or `"full"`. |
| `MaxIter` | `200` | Maximum number of optimization iterations. |
| `LearningRate` | `0.1` | Initial step size for each iteration. |
| `Damping` | `1e-6` | Diagonal regularization passed to `gcs.qgt` for regularized natural-gradient solves. Ignored when `SolveMethod="pinv"`. |
| `SolveMethod` | `"regularized"` | Natural-gradient solve method passed to `gcs.qgt`: `"regularized"` or `"pinv"`. |
| `GradMode` | `"cached"` | Gradient mode passed to `gcs.gradient`. |
| `GradBackend` | `"optimized"` | Cached gradient backend passed to `gcs.gradient`. |
| `TolGrad` | `1e-8` | Stop when the packed gradient norm falls below this tolerance. |
| `TolEnergy` | `1e-10` | Stop when the accepted energy change magnitude falls below this tolerance. |
| `LineSearch` | `true` | If true, backtracks until a non-increasing energy is found. |
| `Verbose` | `true` | If true, prints per-iteration progress. |
| `UseParallel` | `false` | Passed to energy, gradient, and metric routines. |
| `MinLearningRate` | `1e-8` | Smallest step size allowed during backtracking. |
| `LineSearchFactor` | `0.5` | Multiplicative backtracking factor. |
| `MaxLineSearchTrials` | `25` | Maximum backtracking trials per iteration. |

### `gcs.productInner(phiA, phiB, ...)`

Name-value options:

| Option | Default | Description |
| --- | ---: | --- |
| `Stable` | `false` | If true, computes the product through log magnitudes and phases to reduce underflow/overflow risk. |

## Superposition API

### `gcs.initSuperpositionParams(N, ns, ...)`

Name-value options:

| Option | Default | Description |
| --- | ---: | --- |
| `Mode` | `"zeros"` | Initialization mode. Supported values are `"zeros"`, `"smallRandom"`, `"productRandom"`, and `"qskInspired"`; matching is case-insensitive. |
| `Seed` | `[]` | If nonempty, calls `rng(double(Seed), "twister")` before sampling. |
| `ScaleTheta` | `1` | Multiplier applied to random branch `theta` initialization. |
| `ScalePhi` | `1` | Multiplier applied to random branch `phi` initialization. |
| `ScaleY` | `1` | Multiplier applied to random common `y` initialization. |
| `ScaleM` | `1` | Multiplier applied to random common `M` initialization. |
| `Theta` | `[]` | Explicit `ns x N` real branch polar angles. Overrides sampled `theta` when supplied. |
| `Phi` | `[]` | Explicit `ns x N` real branch azimuthal phases. Overrides sampled `phi` when supplied. |
| `c` | `[]` | Explicit `ns x 1` complex amplitudes. Overrides sampled amplitudes when supplied. |
| `y` | `[]` | Explicit `N x 3` real common local-layer parameters. Overrides sampled `y` when supplied. |
| `M` | `[]` | Explicit `N x N` real common entangler matrix. It is symmetrized with zero diagonal. |
| `FromSingleBranch` | `[]` | Legacy parameter struct with fields `x`, `y`, `M`. Requires `ns=1` and creates `theta=x`, `phi=0`, `c=1`. |

### `gcs.superpositionMatrices(params, H, opts)`

Struct options:

| Option | Default | Description |
| --- | ---: | --- |
| `Cache` | `[]` | Reuse a compatible superposition cache. |
| `UseHermiticity` | `true` | If true, computes the upper triangle of `Hbranch` and mirrors it. If false, evaluates every branch pair before numerical Hermitization. |

### `gcs.superpositionEnergy(params, H, opts)`

Struct options:

| Option | Default | Description |
| --- | ---: | --- |
| `Cache` | `[]` | Reuse a compatible cache. If it already contains `HBranch`, it is reused directly. |
| `UseHermiticity` | `true` | Passed to `gcs.superpositionMatrices` when matrices must be built. |

### `gcs.superpositionGradient(params, H, opts)`

Struct options:

| Option | Default | Description |
| --- | ---: | --- |
| `Cache` | `[]` | Reuse a compatible cache, typically from `gcs.superpositionEnergy` or `gcs.superpositionMatrices`. |
| `BarrierKappa` | `0` | Log-determinant barrier strength. When nonzero, barrier terms are added only to branch-shape gradients `theta` and `phi`. |
| `GramTolerance` | `1e-10` | Minimum accepted Cholesky diagonal for barrier-related Gram solves. |
| `DebugTolerance` | `1e-8` | Relative tolerance for warning on imaginary residuals in real `y` gradients. |

### `gcs.superpositionQGT(params, opts)`

Struct options:

| Option | Default | Description |
| --- | ---: | --- |
| `Metric` | `"diag"` | Nonlinear metric mode: `"diag"`, `"blockdiag"`, or `"full"`. Amplitude blocks are not included. |
| `Damping` | `0` | Diagonal regularization added when returning matrices and when `SolveMethod="regularized"`. Ignored by the `pinv` solver. |
| `SolveMethod` | `"regularized"` | Solver used when `ReturnAs="solver"`: `"regularized"` solves the damped system with backslash; `"pinv"` uses MATLAB `pinv` on the undamped nonlinear metric. |
| `ReturnAs` | `"struct"` | Return format: `"struct"`, `"matrix"`, or `"solver"`. |
| `Cache` | `[]` | Reuse a compatible superposition cache. |

### `gcs.solveSuperpositionAmplitudes(Hbranch, S, opts)`

Struct options:

| Option | Default | Description |
| --- | ---: | --- |
| `GramTolerance` | `1e-10` | Minimum accepted Cholesky diagonal for the branch Gram matrix. |

The solver Hermitizes `Hbranch` and `S`, solves the lowest generalized
eigenpair through a Cholesky reduction, normalizes `c' * S * c = 1`, and fixes
the global phase.

### `gcs.superpositionObjective(params, H, opts)`

Struct options:

| Option | Default | Description |
| --- | ---: | --- |
| `BarrierKappa` | `0` | Log-determinant barrier strength. If zero, the objective is the Rayleigh quotient energy. |
| `GramTolerance` | `1e-10` | Minimum accepted Cholesky diagonal when evaluating the log-determinant barrier. |
| `Cache` | `[]` | Reuse a compatible cache. |

### `gcs.optimizeSuperposition(H, params0, opts)`

Struct options use lower-case field names:

| Option | Default | Description |
| --- | ---: | --- |
| `nOuter` | `50` | Maximum number of alternating outer iterations. |
| `nNG` | `1` | Number of fixed-amplitude nonlinear natural-gradient steps per outer iteration. |
| `eta` | `0.1` | Initial nonlinear step size. |
| `metricMode` | `"diag"` | Metric mode passed to `gcs.superpositionQGT`: `"diag"`, `"blockdiag"`, or `"full"`. |
| `metricRegularization` | `1e-6` | Diagonal regularization used in regularized nonlinear metric solves. Ignored when `metricSolveMethod="pinv"`. |
| `metricSolveMethod` | `"regularized"` | Nonlinear natural-gradient solve method passed to `gcs.superpositionQGT`: `"regularized"` or `"pinv"`. |
| `gramTolerance` | `1e-10` | Positive-definiteness tolerance for branch Gram Cholesky checks. |
| `eigTolerance` | `1e-10` | Accepted for amplitude-eigensolver configuration; currently reserved for future eigensolver tolerance handling. |
| `lineSearch` | `true` | If true, backtracks nonlinear steps until the fixed-amplitude objective decreases and `S` remains positive definite. |
| `lineSearchObjective` | `"fixedC"` | Nonlinear line-search objective. `"fixedC"` preserves the original fixed-amplitude objective and outer linear amplitude update; `"profiledC"` first profiles the current amplitudes if needed, solves the trial generalized eigenproblem during nonlinear line search, accepts using the reoptimized Rayleigh-Ritz objective with the existing log-det barrier when enabled, and skips the separate outer linear step. |
| `lineSearchFactor` | `0.5` | Multiplicative backtracking factor for `eta`. |
| `minEta` | `1e-8` | Smallest nonlinear step size allowed during backtracking. |
| `barrierKappa` | `0` | Default log-determinant barrier strength. |
| `barrierSchedule` | `[]` | Optional barrier schedule. Empty uses `barrierKappa`; numeric scalar/vector gives fixed or per-outer values; function handle is called as `schedule(outer, barrierKappa)`. |
| `tolEnergy` | `1e-10` | Stop when outer energy change magnitude is below this tolerance and the nonlinear update is small. |
| `tolStep` | `1e-8` | Stop when nonlinear update norm is below this tolerance and the energy change is small. |
| `verbose` | `true` | If true, prints progress after every nonlinear inner step and every linear amplitude update, including `logdet(S)`. |
| `hotStop` | `false` | If true, opens a small key-listener window. Press `hotStopKey` in that window to request a graceful stop after the current nonlinear inner step; the current outer iteration still finishes the linear amplitude solve before returning. |
| `hotStopKey` | `"q"` | Key listened for by the hot-stop window. Use `"escape"`, `"space"`, a character such as `"q"`, or `"any"` to stop on any key. |
| `hotStopPollFcn` | `[]` | Optional function handle for programmatic stop requests. It is called as `pollFcn(state)` after inner and linear steps, where `state.outer`, `state.inner`, and `state.phase` describe the current point. Returning true triggers the same graceful hot-stop path. |

## Cache Notes

Cache options are performance hooks. A cache must come from the same nonlinear
parameters and a compatible Hamiltonian. Reusing a stale cache can silently give
incorrect results because the low-level kernels trust cached local spinors,
phase tables, rotation matrices, and branch matrices.

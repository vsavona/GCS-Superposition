# AGENTS.md

This project is a new extension of the previous GCS MATLAB package.

The current repository already contains the previous GCS implementation. Treat that implementation as the baseline and preserve its public API, tests, conventions, parameter ordering, Hamiltonian format, and mathematical definitions unless explicitly instructed otherwise.

Important baseline context:
- The package implements variational ground-state calculations using the GCS ansatz.
- The original implementation was based on the attached research article and, more importantly, on the implementation notes "Generalized Coherent States: Mathematical Formalism and Numerical Implementation".
- The implementation notes are the authoritative reference for the GCS ansatz, reduced x-parametrization, spherical-basis conventions, energy evaluation, gradients, and QGT approximations.
- Do not reimplement the core GCS machinery from scratch unless necessary.
- Prefer extending, refactoring carefully, and adding tests around existing behavior.
- Preserve backward compatibility with the existing public API unless the task explicitly requests an API change.
- Before modifying code, inspect the existing README, tests, examples, and core +gcs functions.
- Run the existing test suite before and after changes.
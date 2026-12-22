# Exact QR and the numerical examples

The files here concern the experiments in Section 4. All theorem names below belong to the namespace `Papers.GSXO.V10`. The algorithm uses column indices starting at zero. A prefix of length $k$ consists of indices $0,\ldots,k-1$. In the reversal theorem, $n+1$ in the Lean code is the number of columns.

## Build

Install Lean using [elan](https://github.com/leanprover/elan) and use a shell in this directory. The toolchain and the Mathlib release are pinned to 4.34.0. Fetching dependencies and precompiled Mathlib files requires network access on the first build.

```sh
lake exe cache get
lake build
python audit.py
```

The ordinary build checks the modules separately and produces the executable for the binary64 tests. The audit also checks groups of related declarations in a single source file. It removes the local import boundaries, keeps the Mathlib imports, and appends a type check and an axiom report for each theorem. Both the individual file hashes and the combined source hash are recorded.

## Local LEAP check

Run `python audit.py --check-reports` to compare the archived hashes, theorem names and axiom lists with the current sources. This is an integrity check only. The four groups overlap and contain 63 distinct theorems in total.

Use the [LEAP verification tool](https://github.com/google-deepmind/superhuman/tree/main/leap) from an existing local installation. With `lean_verifier_tool_bin` on the search path and the build above available, run

```sh
python audit.py --leap
```

For an installation of [LEAP CLI](https://github.com/billkunghappy/LEAP-CLI) with a dedicated environment and settings directory, pass `--leap-install PATH` where PATH is its installation root. The script sets the backend to local and requests local verification explicitly. It checks the verifier status and the axiom list for every theorem. The permitted dependencies are `propext`, `Classical.choice` and `Quot.sound`. No remote prover is required. Pass `--out DIRECTORY` to keep a new audit separate from the supplied records in `reports/`. To check one group use `--groups qr`, `--groups family`, `--groups spectra` or `--groups projection`.

## What each proof checks

| File | Statements and assumptions |
|---|---|
| Kernel.lean | The same program takes scalar and vector operations as arguments. It computes inner products from left to right, reads a symmetric Gram matrix from its lower triangle, applies inner-product Cholesky and two triangular substitutions, and divides the components by the computed norm. It also implements the single-pass MGS and CGS steps. |
| Solve.lean | For orthonormal real columns the actual Cholesky loop has unit pivots, and the two substitutions return the inner products. These are the premises reached in the real QR induction. |
| Projection.lean | For an orthonormal prefix, `exact_column` identifies the vector before normalization and the coefficients of all three algorithms. `normal_equations` checks the equations for the GSXO step. |
| Factor.lean | `qr_correct` assumes linear independence of the finite family of input columns. The specification includes orthonormality, positive diagonal entries equal to the norms before normalization, upper triangularity and $A=QR$ column by column. `gsxo_correct` and `mgs_correct` specialize it. |
| Bidiagonal.lean | For any orthonormal family $U$ and real $\rho$, `bidiag_factors` proves that the exact outputs in the original order are $Q=U$, $W=U$ and the prescribed upper bidiagonal $R$. The ratio in `forward_ratio` is $\sqrt{1+\rho^2}$ after the first column. |
| Reverse.lean | `reversed_last` proves that after reversal the last exact vector is $z/S$ where $`z=\sum_{i=0}^{n}\rho^i u_i`$ and $`S=\sum_{i=0}^{n}(\rho^i)^2`$. Its norm is $1/\sqrt S$ and the corresponding ratio is $\sqrt S$. |
| Spectra.lean | `singular_permutation` preserves the full list of singular values, defined by the square roots of the eigenvalues of $A^TA$. `left_isometry_sv` covers $UR$. `random_target` checks the condition number for orthonormal factors and a diagonal with entries in $[1/K,1]$ attaining both endpoints. `lauchli_target` proves the prescribed condition number of the normalized Läuchli matrix for at least two columns and $`K \gt 1`$. These are formulas before rounding. |
| OnePass.lean | `mgs_coefficient` and `mgs_remaining` give the exact MGS coefficient recurrence and the resulting inner products for any fixed previous columns. `corrected_remaining` gives zero inner products if the coefficients solve the normal equations exactly. It makes no assumption that a floating-point solve attains equality. |

## Inner products in the MGS experiment

The two final theorems of `OnePass.lean` use an $m\times(k+1)$ matrix $Q$. Its last column has index `Fin.last k`, corresponding to the last of the previously computed columns in Section 4.2. In this paragraph $e$ is the last coordinate vector. Let $G=Q^TQ$, let $L$ be its strictly lower triangular part, and put $B=I+L-G$.

For any stored $a,r,w$, `mgs_computed_identity` defines $g=Q^Ta-(I+L)r$ and $f=w-(a-Qr)$ and proves

```math
Q^Tw=-\rho Be+B(r+\rho e)+g+Q^Tf.
```

For $i$ preceding the last column, `mgs_last_contribution` gives $`(-\rho Be)_i=\rho q_i^T q_{\rm last}`$. Both identities hold over the reals for arbitrary $Q$ and $\rho$, without assuming $Q^TQ=I$ or a particular rounding model. The [measurements](../MECHANISM.md) address how large the other terms are and how normalization affects the inner products.

## Executable comparison

From the parent directory, after `lake build` and installing the Python dependencies, run

```sh
python tests/lean_compare.py
```

`Cases.lean` instantiates the program with Lean's native Float arithmetic. It supplies ten examples, including four dyadic Hadamard examples with known exact factors. Python supplies 84 additional cases using seed 20261222. These small tests include nearly dependent columns, changes of scale, and both orders of the bidiagonal examples. The function-valued Lean loops recompute some entries, so the executable serves as a reference on small matrices.

Each output line contains the case label, method, dimensions, then $A,Q,R,W$ in column order as unsigned decimal binary64 bit patterns. Column $j$ of $W$ is the vector before normalization, with $`w_1=a_1`$. The comparison includes signs of zeros. The checksum in `reports/lean_compare.json` covers the full output with LF newlines. The script accepts `--out FILE` to write a fresh comparison record.

The proofs quantify over exact real inner product spaces. The executable tests compare two implementations on listed inputs. They give no proof of IEEE 754 conformance, floating-point error bounds for the compiled programs, or a general ordering of the errors of the three methods.

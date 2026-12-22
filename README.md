# Numerical Stability of Gram–Schmidt Orthogonalization with an Inverse Gram Matrix Correction

This repository contains the experiments for Section 4. It includes all input arrays, the algorithms and independent implementations, measurements for each matrix, the figure and table sources, and the Lean 4 programs and local LEAP verification records.

## How the proofs and experiments fit together

The arrows in this directed acyclic graph (DAG) point from each prerequisite to the result or calculation that uses it.

![Dependency graph from Algorithm 1 through the stability bounds to the three comparisons in Section 4](figures/dependencies.png)

[Overview source](figures/dependencies.mmd) · [Five detailed diagrams (PDF)](Dependencies.pdf)

The detailed diagrams cover [notation, proofs and the induction](MANUSCRIPT_DAG.md) and [the numerical experiments](NUMERICAL_DAG.md).

See [the numerical results](NUMERICAL_REVIEW.md), [the effect of the projection coefficients](MECHANISM.md) and [the verification report](VERIFICATION_STATUS.md).

## Reproduce the figures and table

Clone the repository or extract the entire archive. Run the commands from its top-level directory. In a fresh Python 3.11 environment, install the packages below. The figures use Matplotlib's PGF backend. Put `pdflatex` on the path with PGF/TikZ, Latin Modern and the standard LaTeX packages installed. Install TeX dependencies before an offline run.

```sh
python -m pip install -r requirements.txt
python run.py
```

The default command verifies `SHA256SUMS`, rebuilds the summaries from individual measurements, checks the published table rows, runs the short numerical and report checks and produces the following files.

- `build/figures/comparison.pdf` and `build/figures/bidiagonal.pdf`
- `build/results/table_rows.tex` and `build/results/table.csv`
- `build/results/comparison.csv`, `primary.csv`, `distribution.csv`, `streams.csv`, `regions.csv` and `lauchli.csv` in the same results directory

Run `python figures/draw_dependencies.py` to regenerate the overview in `build/figures/dependencies.png`.

This command uses archived measurements. To perform every factorization and recalculate the errors and figures from the stored inputs, use a new output directory.

```sh
python run.py all --workers 3 --output build/full
```

Allow several hours for the full calculation. The most expensive part is resolving the extreme singular values and the leading blocks of every matrix in the bound test. Use fewer processes on a machine with limited memory. The program sets library thread counts to one. Run without `-O` and without `PYTHONOPTIMIZE`. The archived files remain in place. A new full calculation requires a fresh directory for the intermediate precision files.

## Independent checks

| Command | Purpose |
|---|---|
| `python tests/dependencies.py` | Check the overview and five detailed graphs for cycles, missing nodes and required dependencies. |
| `python run.py check` | File checksums, local proof record hashes, printed values, randomized and special cases. No TeX or Lean required. |
| `python run.py verify` | Recompute numerical tests, including bit comparisons of all factorizations, MPFR checks, direct high-precision singular values and pairing checks. |
| `python run.py regenerate` | Regenerate the base arrays and auxiliary controls from their seeds and check exact equality. This is a library reproducibility test. |
| `python run.py lean` | Compile the Lean modules and executable and compare the binary64 outputs with Python. |
| `python run.py leap --leap-install PATH` | Run the Lean checks and recheck the grouped proof sources using a local LEAP CLI installation. Omit the last two arguments if `lean_verifier_tool_bin` is on the search path. |

The two Lean commands require elan and the Mathlib dependencies. First run `lake exe cache get` from `formal/`. See [formal/README.md](formal/README.md) for the versions, theorems, assumptions, verifier and audit commands. No hosted service is required. The proof sources, LEAP driver and records are included here. The Lean toolchain, Mathlib and the external LEAP distribution are installed separately.

## Inputs and seeds

We use NumPy's default PCG64 generator. `design.py` specifies the order of all draws. The files under `data/` contain binary64 arrays. Use `numpy.load` with `allow_pickle=False`.

- The ten `sweep_NNN.npz` files hold 5,400 matrices. The file number is the first of 20 consecutive sample indices, starting with 000. Each seed from 20261105 through 20261304 determines one independent pair of Gaussian QR factors, reused at all 27 targets. `sweep_lauchli.npz` holds one deterministic matrix per target. Figure 1 uses the median condition number and the median and 10th and 90th percentiles of each error across the 200 random matrices at each target. Percentiles use linear interpolation between order statistics.
- `bounds_s_t_k.npz` holds the matrices of size index `s`, spectrum `t` and target index `k`. The indices start at zero in the order in Section 4.3. The small cases use `SeedSequence([20261111,1006000,s,t,k,i])` and the largest use `[20261111,1000100,t,k]`.
- `frames_m_n.npz` holds the columns of each $U$. We use a positive diagonal in Gaussian QR here and in the bound test. For replicate `i`, `SeedSequence([20261221+i%4,10092026,m,n,i//4,stream])` separates the draws for the frame, noise, permutation, powers of two and decimal scaling, with stream numbers 0 through 4.
- `controls_m_n.npz` holds the auxiliary draws, multipliers and column norms for the first 256 frames of four sizes. We store them to avoid differences in norm reductions and elementary functions across platforms. Each ordered test matrix has its own digest in `precise_paired.csv`. The 67 base archives have file and array checksums in `inputs.json`. The release manifest covers these and the four controls.

The seed test is deliberately strict. Different QR, BLAS, or math libraries can change the final bits of a regenerated input. For comparisons of the algorithms use the distributed arrays. Numerical results are independent of the byte layout of ZIP containers or PDF metadata. The reference system used 64-bit Windows, CPython 3.11.15, NumPy 2.4.6, OpenBLAS, python-flint 0.9.0 and MiKTeX. The Python versions are pinned in `requirements.txt`.

## Calculation and file conventions

1. `orthogonalize.py` computes $Q,R,W$ in binary64. Column $j$ of $W$ holds the vector before normalization. `studies.py` performs the three comparisons and gives the raw `sweep.csv`, `paired.csv` and `bounds.csv`.
2. `accuracy.py` represents each binary64 matrix by an integer matrix times a power of two. `precision.py` recomputes the factorizations and evaluates spectra in higher precision. The `precise_*.csv` files supply the values used for reporting. Raw and precise records are joined by ordered keys and checked for duplicates. A blank bound ratio indicates that the sufficient condition fails.
3. `mechanism.py` switches the choice of coefficients, basis and subtraction order in the last iteration. `propagation.py` compares successive MGS columns before and after normalization on all 1,024 frames of size $128\times32$ in the original order. The file names and diagnostic fields are described in [MECHANISM.md](MECHANISM.md).
4. `summarize.py` produces quantiles, counts, maxima and table rows. `plots.py` reads `comparison.csv` and `primary.csv`. The supplied vector PDFs can also be used directly.
5. `tests/` contains the independent algorithms, arithmetic tests, printed-value checks, pairing tests and Lean comparison. `results/checks/` records the numerical checks. `formal/reports/` contains the proof and executable checks.

In the paired files `G` and `M` identify GSXO and MGS. `orth` denotes the spectral norm of $I-Q^TQ$ and `rep` the spectral norm of $A-QR$ divided by that of $A$. The paired ratios divide the MGS error by the GSXO error on the same input. Subscripts `p10`, `p50` and `p90` indicate percentiles. The `matched` rows summarize the same subset used in the sensitivity tests. Do not pool the two orders or repeated changes of the same frame as independent observations.

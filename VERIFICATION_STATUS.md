# Verification of Section 4

## Scope

The exact algorithms and specified algebraic properties have Lean proofs. The implementations used to produce numerical measurements have independent numerical tests. The finite-sample comparisons, the explanation of error propagation on these inputs and the precision diagnostics have different kinds of support, described below. No new stability theorem is asserted.

## 1. Mathematical statements and formal checks

The [formal project](formal/README.md) uses Lean and Mathlib 4.34.0. We compiled the modules with Lake, then ran the [Google DeepMind LEAP verifier](https://github.com/google-deepmind/superhuman/tree/main/leap) locally on four groups of source files. The local upstream checkout was `afc016d23579d8236050a157fe6cac8f17b13096`. The verification driver is `formal/audit.py`. It assembles the exact sources, requests the local backend, checks each theorem type and collects the kernel's axiom report. The four groups have **63 distinct theorems**. The counts below overlap.

| LEAP group | Count | Result and correspondence |
|---|---:|---|
| `qr` | 24 | The common program `run` with exact real operations, including the first column, Cholesky pivots, substitutions and normalization, satisfies `QRSpec` for linearly independent finite input columns. This includes GSXO and MGS. |
| `family` | 43 | Includes the QR group. For orthonormal $U$ and real $\rho$ the outputs in the original order have $Q=W=U$ and the stated upper bidiagonal factor. The norm ratio after the first column is $\sqrt{1+\rho^2}$. For reversal the last vector is $x/S$ and its norm is $1/\sqrt S$, with $`S=\sum_{i=0}^{n-1}\rho^{2i}`$. |
| `spectra` | 13 | Permuting columns preserves the list of singular values with multiplicity. A left isometry preserves it as well. The prescribed diagonal and normalized Läuchli constructions have the asserted exact condition numbers under the hypotheses in `formal/README.md`. These theorems concern the inputs before rounding. |
| `projection` | 15 | The recurrence for a single MGS pass and its remaining inner products hold on any fixed basis. If the coefficients solve the full normal equations exactly, those inner products vanish. The computed MGS identity and the entry $`\rho q_i^Tq_k`$ for $`i \lt k`$ are also proved. The decomposition is an algebraic identity for the stored vectors and coefficients treated as real numbers. It permits a nonorthogonal basis and nonzero errors in both operations. |

**Correspondence.** The program's active indices run from zero to one less than the number of columns. The reversal theorem uses $n+1$ for the total number of columns. The inner product and norm are the standard real inner product space operations. The specification requires an orthonormal output, upper triangular entries, each diagonal equal to the positive norm of its actual vector before normalization, and reconstruction of each input column. In the exact-real QR induction the preceding vectors are orthonormal. The Cholesky and substitution proofs apply to the Gram systems reached in that induction. The separate fixed-basis result on the normal equations assumes a solution of those equations. It does not verify a floating-point solve on arbitrary data.

All four local checks passed. Each proof group has the original source hashes, the hash of the combined file, a list of theorem names and their dependencies, and theorem types in `formal/reports/leap_*.json` and `.txt`. No proof holes, admitted goals or additional axioms were used. Dependencies are confined to the standard Lean principles `propext`, `Classical.choice` and `Quot.sound`. The source files and Lake configuration in the release were compared byte for byte with the compiled project. Checking the hashes of the supplied reports alone does not run the prover. Use `python run.py leap` to repeat local verification with the prerequisites described in the README.

**Limits.** LEAP was used as a local checker of supplied Lean proofs. The proof of the paper's finite-precision stability bounds, IEEE 754 semantics, the Python/Numba implementation, compiled machine code and all reported numerical inequalities have not been formally verified together. The accuracy of the approximation by $`-\rho B e_k`$ and the comparison after normalization in Section 4.2, the observed decay for Läuchli matrices and all counts and ratios are numerical results. The explanatory calculations for the Läuchli off-diagonal block and the supplementary bidiagonal inverse formula are elementary mathematical arguments outside the Lean checks.

## 2. Algorithm and floating-point arithmetic

| Operation | Production implementation | Independent comparison |
|---|---|---|
| Gram matrix and right-hand side | At iteration $j$, compute a triangle of $`Q_{j-1}^TQ_{j-1}`$, reflect it, and compute the inner products with $`a_j`$. Recompute from the stored columns. | Construct both triangles independently in the arithmetic tests. The second full factorization updates the Cholesky factor by one row. |
| Cholesky and substitutions | Inner-product lower triangular Cholesky. Form the dot product, subtract it once, then take the pivot square root or divide. Forward substitution is followed by backward substitution. The inner indices in each dot product increase. | Independent scalar and MPFR calculations of the matrix entries, pivots, two solutions and coefficients. No explicit inverse. |
| GSXO and CGS update | Form $v=Qr$ row by row, then subtract once. CGS uses inner products with the original incoming column. | Compare the bits of every entry of $Q,R,W$ on the sweep. |
| MGS update | Form each coefficient from the current vector, then subtract that multiple of the corresponding basis column. | Independent code updates all remaining columns when a new basis column is ready. |
| Norm and division | Round multiplications and additions separately, compute the square root of the rounded inner product and divide each component by the resulting number. | Compare the unnormalized vector, norm and normalized components. Tests include roundoff controls, zero, signed zero and breakdown. |

The present implementation uses scalar loops with fast math disabled. BLAS is used for constructing matrices and some diagnostics. It never supplies the QR algorithms under test. The lower Cholesky loop is the transposed inner-product factorization corresponding to Algorithm 10.2 of Higham as cited in the manuscript. Independent entries can be scheduled by columns without reversing a sum. The earlier experiment formed both triangles before reflecting one. The surviving entries and factors agreed bit for bit. A separate historical MATLAB implementation used library norms and solves, so it was unsuitable as a reference for the order of operations.

- **139,027 factorizations.** The independent implementations agreed on the binary64 bits of $Q,R,W$ for 16,281 factorizations in Section 4.1, 6,010 bound tests and 116,736 bidiagonal factorizations. The separate regression check for the original 324 factorizations in Section 4.1 is included only once in the total. All archived $Q,R$ regression checksums matched. The complete comparison passed again with the stored perturbation and scaling controls.
- **Arithmetic checks.** We checked 108 systems from computed bases and 30 from deliberately perturbed bases, 112 normalizations and two tests designed to distinguish summation order and fused operations. We used a deterministic set of 120 property-based cases with all three methods, 45 special factorizations and separate rejection tests. The MPFR reference rounds individual operations to binary64 precision. See [test details](tests/README.md).
- **Lean executable.** `Cases.lean` runs the same algorithm with native Float operations. Ten Lean examples and 84 additional inputs gave 282 factorizations. All 14,229 checked binary64 entries of $Q,R,W$ matched the Python outputs, including signs of zeros. Twelve factorizations also have known exact factors. This is a regression test.

## 3. Numerical accuracy, pairing and statistical interpretation

We encode the stored entries as integers times powers of two. This gives exact entries of $Q^TQ-I$, $QR-A$, $A^TA$ and the Gram matrix of the residual. Norms are unchanged by the sign convention for the first two matrices. The higher-precision calculation uses FLINT/Arb enclosures of the real symmetric spectra. It increases the working precision until the relevant values have at least 70 bits of relative accuracy, then exports binary64 estimates for aggregation. The CSV files contain estimates and accuracy indicators, not full interval certificates. The fixed-basis diagnostic uses exact inner products and sums of squares with a final floating-point conversion and square root. For the comparisons of successive MGS columns, `propagation.py` uses exact integers and 256-bit Arb. It checks the thresholds on the squared integer norms. An independent implementation uses a different order of matrix operations, integer inner products and 320-bit MPFR. All 31,744 ratios before normalization and 30,720 after normalization agreed upon rounding to binary64. The last nine columns were identified by examining the complete set of results. See [the calculation](MECHANISM.md).

| Study | Records | Working precision in bits | Smallest recorded accuracy in bits | Changes to membership in (6) |
|---|---:|---|---:|---:|
| Comparison | 16,281 | 224, 320, 448 | 125 | 0 |
| Bounds | 6,010 | 224 | 122 | 0 |
| Ordered bidiagonal inputs | 58,368 | 224, 320 | 70 | 0 |

For Section 4.1 we selected a different random pair at every target and three Läuchli cases. We replayed the 90 factorizations in MPFR with binary64 rounding after each operation. A direct calculation at 110 decimal digits used rectangular singular values and a symmetric eigensolver. Each condition number, loss of orthogonality, relative residual and threshold agreed with its Arb enclosure to relative error below $10^{-85}$. All 360 comparisons agreed with the corresponding archived binary64 values after rounding. See `results/checks/sweep_precision.csv`. The ordinary binary64 SVD differed from the higher-precision condition number by up to $1.03\times10^{-3}$ in relative terms. The classification by (6) was unchanged.

An independent 85-decimal-digit evaluation on 26 matrices and 52 factorizations used direct rectangular singular values for the input and residual, and symmetric eigenvalues for the Gram error. After conversion to binary64 the condition numbers and error estimates agreed to zero units in the last place. See `results/checks/high_precision.csv`.

**A discrepancy worth retaining.** On reversed frame 87 of size $256\times64$, a binary64 SVD estimated $\kappa(A)$ as $3.43955\times10^{15}$. The higher-precision value is $6.45907\times10^{16}$. A separate 85-digit rectangular SVD confirmed the latter. See `tests/extreme.py` and `results/checks/extreme.json`. The reported comparisons use the higher-precision values throughout. No classification changed. In the paired tests the maximum relative difference between ordinary norm evaluation on the accurately formed error matrices and the higher-precision loss estimates was below $1.13\times10^{-14}$.

All 67 base data archives and four control archives regenerated with matching array checksums on the reference system. The 58,368 ordered matrices matched the recorded input hashes. We checked 26,112 exact reversals, 3,072 other permutations and 2,048 power-of-two scaling comparisons. We keep the pair as the unit of comparison and never count controls or the two orders as independent frames. The [numerical report](NUMERICAL_REVIEW.md) gives both methods' proportions, quantiles, results by seed and limitations.

## 4. Figures, table and printed claims

The figure script reads regenerated summaries. `tests/claims.py` independently checks the group memberships, medians of the measured condition numbers and errors, percentile bands, order statistics, fixed-basis numbers, tail behavior and all table maxima. `tests/previous.py` repeats the earlier full-matrix calculation. The eight inputs maximizing (7) were retrieved by identifier and every leading block was evaluated again. The maximizing column and the runner-up on each such input are recorded in `results/checks/maximizers.csv`. The old full-matrix ratios are retained as `relaxed` in `results/table.csv`.

Both figures use log scales for the errors, color plus shape and line style, and embedded Latin Modern fonts. The two lower panels of Figure 1 have different vertical ranges because of the small Läuchli residuals. The black bounds end at the threshold. The colored bands in both figures show pointwise 10th to 90th percentiles. We checked the rendered figures at manuscript size and the plotted extrema against the axis limits. Design references include [a numerical orthogonalization comparison](https://arxiv.org/pdf/2408.10109), the [Nature figure guide](https://research-figure-guide.nature.com/figures/preparing-figures-our-specifications/) and [Rougier, Droettboom and Bourne](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1003833).

## 5. Structure and writing

The [overview](README.md) connects the stability results to the experiments. The [two numerical diagrams](NUMERICAL_DAG.md) show how we obtain Figure 1 and Table 1 from the measured errors and bounds, and how we compare the two column orders in Figure 2. The [three proof diagrams](MANUSCRIPT_DAG.md) trace the definitions, the results and the induction. Run `python tests/dependencies.py` to check all six graphs and print their node and edge counts.

Section 4 distinguishes the prescribed factor $`R_0`$ from the computed $R$ and separates the exact identities from the measured values. It uses approximately four pages including two figures and one table. The supplement gives the additional column orders and distributions.

## 6. Reproduction and compilation

The paper uses two vector figures and one table generated from the measurements in this repository. The numerical results and references to the numbered equations were checked against the paper. The Overleaf source compiled from a clean directory with pdfLaTeX and BibTeX in 31 pages without unresolved references or overfull boxes. All fonts are embedded, and neither figure contains a raster image.

The release includes a SHA-256 manifest, input arrays, scripts, measurements and formal records. The default command rebuilds the summaries, figures and table from the archived measurements. The separate full calculation and independent replay are documented in [README.md](README.md). The individual calculation stages were run with completed batches retained across sessions.

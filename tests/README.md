# Numerical verification

From the repository root, run

```sh
python tests/verify.py --quick
python tests/verify.py --out build/checks
```

The first command exercises the small tests. The second includes them, then runs the precision checks and full factor comparisons. It overwrites the two numerical reports at the specified location. Choose a different output directory for a separate copy. The tests use one thread.

## Independent implementations

* `arithmetic.py` compares both Gram triangles, the right-hand side, the lower Cholesky factor and both triangular solutions with MPFR. It uses 30 perturbed bases and 108 computed bases, and also checks 112 normalizations. Two scalar examples distinguish separate rounding from a fused multiply-add and increasing from decreasing summation order.
* The production code computes a triangle of the Gram matrix from scratch, copies that triangle, and factors the resulting matrix at every GSXO iteration. The comparison code in `reference.py` appends a row to the Cholesky factor of the previous Gram matrix. The first rows are reusable because earlier basis vectors have not changed. The row recurrence uses the inner product of the previously computed entries, followed by subtraction and division or square root. The same order is used for the two substitutions. For MGS the second implementation updates all remaining columns as soon as a new basis vector becomes available. The first implementation updates a single incoming column at a time.
* The scalar implementation uses Python lists. It can use either native float operations or MPFR with the IEEE binary64 exponent range, precision 53, subnormal support and round-to-nearest, ties-to-even. Each multiplication and addition is a separate operation. CGS takes inner products with the original incoming column. MGS takes each inner product after the preceding updates. All three methods evaluate the norm by rounding the inner product, taking the square root and dividing each component separately.
* All factor comparisons use the bits of Q, R and the unnormalized columns W, including the sign of a zero. In the coordinate-basis tests the comparison to exact mathematics allows either sign for zero. A signed-zero example separately tests agreement with MPFR.

## Inputs and regression data

Hypothesis varies dimensions, integer entries, column order and powers-of-two scalings in 120 deterministic examples. The leading block before scaling and permutation is strictly diagonally dominant. Identity-column examples with upper bidiagonal factors have known exact outputs. Zero and repeated columns exercise breakdown. Nonfinite and invalid inputs are rejected before the main loop.

`archived_hashes.json` records SHA-256 checksums of the earlier factors for the 108 varying-condition-number inputs and 6,010 tests of the bounds. The numbers in this file are independent regression targets. To compute one digest, sort the inputs in a data archive by key. For each key append Q and R successively. For each array append its two dimensions as unsigned little-endian 64-bit integers followed by its entries in row-major, little-endian binary64 order. W was not saved with the earlier results and is compared only between the two implementations. The current paired checksums follow the generation order in `design.py` and include Q, R and W. Every reversal is also checked against the same original columns in the opposite order.

## Independent high-precision calculation

`high_precision.csv` contains a predetermined subset of sweep, bound and bidiagonal tests. In these cases the MPFR factors are reevaluated with mpmath at 85 decimal digits. The singular values of A and the residual are computed by direct rectangular SVD. A symmetric eigensolver gives the spectral norm of the orthogonality error. This calculation uses neither the integer products nor the eigensolver in the main measurement code. Each independently rounded matrix entry is compared to the corresponding integer-based value, and the two norm estimates and condition number are compared to the interval calculation after binary64 conversion. The columns ending in `_ulp` measure differences in units of the local binary64 spacing. These are numerical comparisons, distinct from the exact-arithmetic proofs in `formal/`.

## Condition numbers and successive MGS columns

Run `python tests/sweep_precision.py build/checks` for all 5,427 matrices in Section 4.1. This compares 16,281 factorizations entry by entry. The archived regression test covers the first three Gaussian pairs and all 27 deterministic examples again. Its original `sweep.npz` key identifies the subset now in `sweep_000.npz` and `sweep_lauchli.npz`. Count those 324 factorizations only once.

For each target we select one of the additional Gaussian pairs by index, independently of the errors. We also select three deterministic cases. For all three methods we repeat the binary64 operations in MPFR, then compute the singular values and symmetric eigenvalues directly at 110 decimal digits. The test compares the 90 results with freshly computed Arb enclosures before rounding and reports differences after binary64 conversion in `sweep_precision.csv` and `sweep_precision.json`.

Run `python tests/propagation.py results` to compare the MGS inner products in Section 4.2 with a second calculation from the stored inputs. It applies the updates to the remaining columns, forms the differences before the inner products using Python integers, and evaluates the ratios with 320-bit MPFR arithmetic. See [the derivation and sample sizes](../MECHANISM.md).

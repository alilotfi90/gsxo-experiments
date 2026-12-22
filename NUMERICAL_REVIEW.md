# Numerical experiments for GSXO

## Main finding

At $m=128$, $n=32$ and $\rho=2$, GSXO lost less orthogonality than MGS on all 1,024 matrices in the original order. The median of the paired ratios was $3.67\times10^8$. After reversing exactly the same columns, it was $1.21$. In reverse order GSXO had the smaller error 710 times and MGS 314 times. Almost all of the change in the comparison came from GSXO. The median of the reversed loss divided by the original loss **within each method** was $3.05\times10^8$ for GSXO and $1.09$ for MGS. In 451 cases MGS actually improved after reversal. See `results/checks/reverse_over_forward.csv`.

The distinction between the two errors matters. At this size all four median relative residuals are below $3\times10^{-16}$. The order of the columns changes the loss of orthogonality substantially even though it preserves the singular values. There is no general ranking of the two algorithms.

## 1. Varying the condition number

We use 200 independent pairs of Gaussian QR factors to form $96\times24$ matrices. For each pair we use all 27 target condition numbers. Thus each target has 200 independent realizations, and observations at different targets are paired by the factors. We also use one deterministic Läuchli matrix at each target. Each of the 5,427 matrices is factored by all three methods. In the random panels of Figure 1, both coordinates are sample medians. The colored bands show the pointwise 10th and 90th percentiles of the errors. They describe the variation among matrices.

We use the condition number of each stored binary64 array. Before rounding, the geometric spectrum has endpoints 1 and $`1/\kappa_{\rm t}`$. The normalized Läuchli Gram matrix has one eigenvalue 1 and 23 eigenvalues $\mu^2/(24+\mu^2)$. The condition number of the input matrix is therefore $\sqrt{24+\mu^2}/\mu$. The thresholds from (6) are $`45\,330\,050\,513.01`$ and $`78\,171\,209\,558.15`$, respectively. The largest relative difference between the target and the measured condition number on the random grid was $1.58\times10^{-3}$. The condition held for 4,000 random and 20 deterministic inputs.

GSXO had a smaller median loss of orthogonality than MGS at all 27 targets. GSXO had the smaller loss in 5,000 of 5,400 pairs, ranging from 165 to 192 of the 200 inputs per target. MGS had a smaller median relative residual than GSXO at 26 of the 27 targets. At target $10^8$ the median losses were $1.55\times10^{-9}$ for GSXO, $5.07\times10^{-9}$ for MGS and $0.613$ for CGS. The largest relative residual among all three methods on the random grid was below $1.98\times10^{-16}$.

The largest observed GSXO loss on the Läuchli grid is about $1.06\times10^{-7}$ at target $10^{8.5}$. The first-row pattern in Section 4.1 holds on each of the last eleven inputs. In particular, for $j\ge2$, $`q_1^Tq_j=q_{21}q_{2j}`$. The values of $`\lVert z\rVert_2/\mu`$ round to 0.979. The off-diagonal block alone gives eigenvalues $`\pm\lVert z\rVert_2`$. The remaining diagonal blocks have norms $`q_{21}^2`$ and less than $1.3\times10^{-15}$. Direct measurements of $`\kappa(A)\lVert I-Q^TQ\rVert_2`$ round to 4.80 at all eleven targets. The first row of $QR-A$ vanishes on all 33 factorizations in this range. The product is evaluated on the stored factors without rounding its entries to working precision first. Data are in `results/lauchli.csv` and `results/sweep.csv`.

## 2. Matrices with an upper bidiagonal factor

Write $`A=UR_0`$ with $U^TU=I$, $`(R_0)_{jj}=1`$ and $`(R_0)_{j-1,j}=-\rho`$. All other entries are zero. $`R_0`$ denotes the prescribed exact factor. The actual input includes the errors in generating $U$ and forming the columns. The two orders are compared on the same stored entries.

The main comparison has 8,192 independent frames, 1,024 for each of eight sizes. Every primary input satisfies (6). We added 1,536 frames for other sizes. The 58,368 ordered inputs include both orders and the changes to the same frames described below. Counting all these rows as independent draws would overstate the evidence. There were no breakdowns.

### Comparison with the exploratory medians

These are medians of $`\lVert I-Q^TQ\rVert_2`$ in the original order. The exploratory values were supplied as approximate numbers without their input arrays. They are used here only as a comparison.

| Size | Earlier GSXO | Current GSXO | Earlier MGS | Current MGS |
|---|---:|---:|---:|---:|
| 32×8 | 1.25e−15 | 1.213e−15 | 3.35e−14 | 3.458e−14 |
| 64×16 | 1.76e−15 | 1.798e−15 | 1.00e−11 | 1.018e−11 |
| 96×24 | 2.19e−15 | 2.211e−15 | 3.55e−9 | 3.173e−9 |
| 128×32 | 2.58e−15 | 2.564e−15 | 9.48e−7 | 9.675e−7 |

The largest relative difference is about 11% for MGS at $n=24$. The trend reproduces. The exact reason for the difference cannot be separated into sampling and arithmetic effects without the original inputs and operation order. No seeds were selected to fit those medians.

### Paired comparisons

For each input we divide the MGS error by the GSXO error **before** computing quantiles. A ratio greater than one favors GSXO. The two method columns are marginal medians. The ratio column gives the paired median followed by the 10th and 90th percentiles. G and M are the percentages with a strictly smaller error for GSXO and MGS. A tie is counted for neither method. There was one tie in loss at $n=4$ in the original order. For frame 511 the two computed matrices $Q$ are identical. We use linear interpolation of order statistics. The shaded bands in Figure 2 show quantiles of each method separately.

#### Loss of orthogonality

| n | Order | GSXO | MGS | MGS/GSXO [10%, 90%] | Smaller error G / M (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 | forward | 7.72e-16 | 2e-15 | 2.57 [1.11, 4.18] | 92.68 / 7.23 |
| 4 | reverse | 1.29e-15 | 1.98e-15 | 1.45 [0.544, 4.22] | 70.80 / 29.20 |
| 8 | forward | 1.21e-15 | 3.46e-14 | 28.7 [11.8, 55.6] | 100.00 / 0.00 |
| 8 | reverse | 2.77e-14 | 3.82e-14 | 1.34 [0.579, 3.61] | 68.85 / 31.15 |
| 12 | forward | 1.53e-15 | 5.95e-13 | 404 [167, 783] | 100.00 / 0.00 |
| 12 | reverse | 5.18e-13 | 6.98e-13 | 1.28 [0.603, 3.48] | 66.89 / 33.11 |
| 16 | forward | 1.8e-15 | 1.02e-11 | 5.93e3 [2.74e3, 1.17e4] | 100.00 / 0.00 |
| 16 | reverse | 9.01e-12 | 1.24e-11 | 1.39 [0.603, 3.48] | 69.63 / 30.37 |
| 20 | forward | 2e-15 | 1.81e-10 | 9.41e4 [4.09e4, 1.78e5] | 100.00 / 0.00 |
| 20 | reverse | 1.52e-10 | 2.21e-10 | 1.38 [0.629, 3.34] | 69.82 / 30.18 |
| 24 | forward | 2.21e-15 | 3.17e-9 | 1.48e6 [6.13e5, 2.9e6] | 100.00 / 0.00 |
| 24 | reverse | 2.57e-9 | 3.69e-9 | 1.34 [0.619, 3.12] | 69.53 / 30.47 |
| 28 | forward | 2.42e-15 | 5.66e-8 | 2.27e7 [1.07e7, 4.34e7] | 100.00 / 0.00 |
| 28 | reverse | 4.6e-8 | 6.24e-8 | 1.27 [0.654, 2.68] | 71.97 / 28.03 |
| 32 | forward | 2.56e-15 | 9.67e-7 | 3.67e8 [1.73e8, 6.87e8] | 100.00 / 0.00 |
| 32 | reverse | 7.27e-7 | 1.03e-6 | 1.21 [0.677, 2.47] | 69.34 / 30.66 |

#### Representativity measured by the relative residual in the 2-norm

| n | Order | GSXO | MGS | MGS/GSXO [10%, 90%] | Smaller error G / M (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 | forward | 5.39e-17 | 5.47e-17 | 0.999 [0.72, 1.37] | 49.90 / 50.10 |
| 4 | reverse | 6.13e-17 | 6.39e-17 | 1.02 [0.835, 1.33] | 59.08 / 40.92 |
| 8 | forward | 6.37e-17 | 8.73e-17 | 1.38 [1.1, 1.68] | 96.68 / 3.32 |
| 8 | reverse | 6.79e-17 | 8.44e-17 | 1.25 [1.04, 1.5] | 94.43 / 5.57 |
| 12 | forward | 6.8e-17 | 1.18e-16 | 1.75 [1.49, 2.05] | 100.00 / 0.00 |
| 12 | reverse | 7.15e-17 | 1e-16 | 1.4 [1.22, 1.62] | 99.90 / 0.10 |
| 16 | forward | 6.95e-17 | 1.46e-16 | 2.1 [1.85, 2.41] | 100.00 / 0.00 |
| 16 | reverse | 7.28e-17 | 1.12e-16 | 1.54 [1.37, 1.76] | 100.00 / 0.00 |
| 20 | forward | 6.97e-17 | 1.7e-16 | 2.43 [2.17, 2.78] | 100.00 / 0.00 |
| 20 | reverse | 7.32e-17 | 1.24e-16 | 1.69 [1.52, 1.89] | 100.00 / 0.00 |
| 24 | forward | 7.06e-17 | 1.9e-16 | 2.69 [2.45, 2.99] | 100.00 / 0.00 |
| 24 | reverse | 7.34e-17 | 1.33e-16 | 1.81 [1.65, 2] | 100.00 / 0.00 |
| 28 | forward | 7.07e-17 | 2.08e-16 | 2.94 [2.71, 3.24] | 100.00 / 0.00 |
| 28 | reverse | 7.34e-17 | 1.41e-16 | 1.92 [1.77, 2.1] | 100.00 / 0.00 |
| 32 | forward | 7.11e-17 | 2.26e-16 | 3.18 [2.94, 3.5] | 100.00 / 0.00 |
| 32 | reverse | 7.35e-17 | 1.48e-16 | 2.01 [1.85, 2.2] | 100.00 / 0.00 |

At $n=32$ the nominal 95% binomial order-statistic intervals for the median loss ratio are $[3.47,3.82]\times10^8$ and $[1.16,1.26]$ in the original and reversed orders. The Wilson intervals for the proportion favoring GSXO are $[0.9963,1]$ and $[0.6644,0.7208]$. The corresponding intervals for the median residual ratio are $[3.167,3.193]$ and $[2.000,2.024]$. These are pointwise intervals for the sampling procedure. The percentile ranges in the tables describe variability of individual matrices. All counts, ties and additional quantiles are in `results/primary.csv`.

### Why ordering matters

In exact arithmetic the first $j-1$ columns of $A$ span the first $j-1$ columns of $U$. Consequently $`w_j=u_j`$ in the original order and $`\lVert a_j\rVert_2/\lVert w_j\rVert_2=\sqrt{1+\rho^2}`$ for $`j \gt 1`$. After reversal, the final vector is $x/(x^Tx)$ where $`x=\sum_{i=1}^n\rho^{i-1}u_i`$. At $n=32$ its ideal norm is $4.03\times10^{-10}$. The computed vectors agree closely with these lengths at that size. Small inner products with the vector before normalization can therefore become much larger in reverse order.

There is a second effect. For a fixed preceding basis, an exact pass of MGS solves $`(I+G_L)r=Q^Ta`$ with $`G_L`$ the strictly lower triangular part of $G=Q^TQ$. Hence $`Q^T(a-Qr)=(I+G_L-G)r`$. The full normal equations remove this term in exact arithmetic. For the preceding **computed** MGS columns and $n=32$, the measured inner products of the last unnormalized vector differ from $`-2(I+G_L-G)e_{31}`$ by less than $2.48\times10^{-8}$ relative to that vector in all original-order cases. The last coefficient is important because it multiplies the inner products with the preceding column.

For the same 1,024 matrices we compared the inner products of $`q_j`$ and $`2q_{j-1}`$ with the first $j-2$ columns at every $3\le j\le32$. The maximum relative difference in Euclidean norm fell from $0.0300$ at $j=8$ to $1.56\times10^{-4}$ at $j=16$. All 9,216 comparisons in columns 24 through 32 gave relative differences below $10^{-6}$. The choice of these columns is descriptive. At $j=23$, nine of the 1,024 differences were at least $10^{-6}$. See [the derivation](MECHANISM.md) and `results/propagation_summary.csv` for every column. The comparison concerns the inner products with common preceding columns. It gives no fixed growth factor for the norm of the full Gram error.

Holding the MGS basis fixed and changing only the coefficients before the same product and subtraction reduces the median $`\lVert Q_{31}^Tq_{32}\rVert_2`$ from $8.38\times10^{-7}$ to $6.74\times10^{-16}$. Holding a GSXO basis fixed gives a much smaller difference. This comparison measures the new column. It cannot correct earlier columns. The [comparison of coefficients](MECHANISM.md) includes the opposite order, the two subtraction orders, the exact error identities on the stored vectors and results from 65,536 evaluations on 4,096 frames.

### Sensitivity

The following tables use the same first 256 frames at $128\times32$ unless another sample size is specified. Tests were also made at $n=8,16,24$. See `results/distribution.csv` for all 192 groups, including the matched subsets.

#### Coefficient

| ρ and order | Median κ | Loss ratio [10%, 90%] | G / M (%) | Residual ratio [10%, 90%] | G / M (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| -2.0 forward | 8.58e9 | 3.72e8 [1.58e8, 7.07e8] | 100.00 / 0.00 | 3.2 [2.96, 3.44] | 100.00 / 0.00 |
| -2.0 reverse | 8.58e9 | 1.28 [0.733, 2.67] | 76.56 / 23.44 | 2 [1.85, 2.19] | 100.00 / 0.00 |
| 0.0 forward | 1 | 1 [0.87, 1.21] | 51.17 / 48.83 | 2.1 [1.9, 2.29] | 100.00 / 0.00 |
| 0.0 reverse | 1 | 1 [0.823, 1.21] | 50.00 / 50.00 | 2.06 [1.88, 2.27] | 100.00 / 0.00 |
| 0.5 forward | 2.97 | 1.17 [0.962, 1.43] | 84.77 / 15.23 | 2.11 [1.93, 2.31] | 100.00 / 0.00 |
| 0.5 reverse | 2.97 | 1.23 [0.987, 1.55] | 88.67 / 11.33 | 2.02 [1.88, 2.22] | 100.00 / 0.00 |
| 1.0 forward | 41.3 | 6.54 [4.98, 8.48] | 100.00 / 0.00 | 2.35 [2.13, 2.62] | 100.00 / 0.00 |
| 1.0 reverse | 41.3 | 4.5 [2.32, 7.37] | 99.61 / 0.39 | 2.17 [2, 2.34] | 100.00 / 0.00 |
| 1.25 forward | 6.3e3 | 626 [379, 936] | 100.00 / 0.00 | 2.99 [2.77, 3.21] | 100.00 / 0.00 |
| 1.25 reverse | 6.3e3 | 2.29 [0.96, 4.84] | 87.50 / 12.50 | 2.11 [1.97, 2.29] | 100.00 / 0.00 |
| 1.5 forward | 1.29e6 | 9.09e4 [5.07e4, 1.72e5] | 100.00 / 0.00 | 3.14 [2.89, 3.38] | 100.00 / 0.00 |
| 1.5 reverse | 1.29e6 | 1.74 [0.805, 4.03] | 79.69 / 20.31 | 2.08 [1.91, 2.24] | 100.00 / 0.00 |
| 1.75 forward | 1.4e8 | 7.52e6 [3.81e6, 1.37e7] | 100.00 / 0.00 | 3.14 [2.91, 3.42] | 100.00 / 0.00 |
| 1.75 reverse | 1.4e8 | 1.42 [0.515, 3.27] | 67.58 / 32.42 | 2.06 [1.91, 2.24] | 100.00 / 0.00 |
| 2.0 forward | 8.58e9 | 3.72e8 [1.75e8, 6.67e8] | 100.00 / 0.00 | 3.17 [2.94, 3.51] | 100.00 / 0.00 |
| 2.0 reverse | 8.58e9 | 1.15 [0.645, 2.49] | 67.58 / 32.42 | 2.01 [1.86, 2.21] | 100.00 / 0.00 |
| 2.25 forward | 3.35e11 | 1.17e10 [4.93e9, 2.42e10] | 100.00 / 0.00 | 3.24 [3, 3.47] | 100.00 / 0.00 |
| 2.25 reverse | 3.35e11 | 1.25 [0.473, 2.86] | 63.67 / 36.33 | 2.05 [1.89, 2.25] | 100.00 / 0.00 |
| 2.5 forward | 9.03e12 | 2.61e11 [1e11, 6.02e11] | 100.00 / 0.00 | 3.23 [2.96, 3.51] | 100.00 / 0.00 |
| 2.5 reverse | 9.03e12 | 1.27 [0.533, 3.11] | 64.45 / 35.55 | 2.04 [1.9, 2.26] | 100.00 / 0.00 |
| 3.0 forward | 2.77e15 | 5.67e13 [2.67e13, 1.06e14] | 100.00 / 0.00 | 3.22 [2.99, 3.5] | 100.00 / 0.00 |
| 3.0 reverse | 2.77e15 | 1.52 [0.531, 3.57] | 69.92 / 30.08 | 2.04 [1.91, 2.23] | 100.00 / 0.00 |

The original-order effect is small at $\rho=0$ and increases rapidly for the tested positive values above 1. Changing 2 to −2 gives a comparable median ratio. Varying $\rho$ changes both the coefficients and conditioning. The paired permutations below separate column order from the singular values.

#### Permutations and scalings

| Change | Median κ | Loss ratio [10%, 90%] | G / M (%) | Residual ratio [10%, 90%] | G / M (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| forward | 8.58e9 | 3.72e8 [1.75e8, 6.67e8] | 100.00 / 0.00 | 3.17 [2.94, 3.51] | 100.00 / 0.00 |
| reverse | 8.58e9 | 1.15 [0.645, 2.49] | 67.58 / 32.42 | 2.01 [1.86, 2.21] | 100.00 / 0.00 |
| permute | 8.58e9 | 844 [2.58, 2.47e5] | 97.27 / 2.73 | 1.33 [1.11, 1.53] | 98.83 / 1.17 |
| rotate | 8.58e9 | 1.02 [0.378, 2.29] | 50.39 / 49.61 | 1.67 [1.46, 1.87] | 100.00 / 0.00 |
| odd_even | 8.58e9 | 2.01e8 [9.2e7, 3.87e8] | 100.00 / 0.00 | 1.42 [1.31, 1.57] | 100.00 / 0.00 |
| powers_two | 2.91e15 | 3.72e8 [1.75e8, 6.67e8] | 100.00 / 0.00 | 2.92 [1.69, 3.75] | 99.22 / 0.78 |
| decimal | 1.63e14 | 3.76e8 [1.82e8, 7.66e8] | 100.00 / 0.00 | 2.81 [1.74, 3.82] | 98.05 / 1.95 |
| unit | 5.73e9 | 3.78e8 [1.67e8, 7.16e8] | 100.00 / 0.00 | 3.16 [2.96, 3.43] | 100.00 / 0.00 |

Moving the first column to the end, leaving the others in order (`rotate`), gives only 129 GSXO wins out of 256. A random permutation (`permute`) gives a wide range of paired ratios. Grouping odd-numbered columns before even-numbered columns (`odd_even`) retains a large difference. Thus reversal is one of several orders for which the two losses become comparable.

We multiply columns by independent powers $2^p$ for integral $-12\le p\le12$, by $10^s$ with $s$ uniform on $[-3,3]$, or divide by the column norms. For powers of two the computed $Q$ is bitwise unchanged and the columns of $R,W$ scale exactly in all 2,048 method/input checks. The relative residual can still change because its columns have different weights. The results for decimal and unit scalings are empirical. The unscaled sufficient condition need not hold for the scaled inputs.

#### Perturbations

We use $`A+\epsilon(\lVert A\rVert_F/\lVert Z\rVert_F)Z`$ with the same Gaussian direction $Z$ at all six levels for each frame. The relative size is prescribed before the rounding of this addition. Reversal uses the perturbed matrix itself.

| Change | Median κ | Loss ratio [10%, 90%] | G / M (%) | Residual ratio [10%, 90%] | G / M (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1e-16 forward | 8.58e9 | 3.66e8 [1.64e8, 7.46e8] | 100.00 / 0.00 | 3.19 [2.97, 3.52] | 100.00 / 0.00 |
| 1e-16 reverse | 8.58e9 | 1.28 [0.627, 2.61] | 66.02 / 33.98 | 2.05 [1.89, 2.25] | 100.00 / 0.00 |
| 1e-12 forward | 8.58e9 | 3.57e8 [1.58e8, 6.58e8] | 100.00 / 0.00 | 3.35 [3.1, 3.66] | 100.00 / 0.00 |
| 1e-12 reverse | 8.58e9 | 1.4 [0.58, 3.38] | 66.80 / 33.20 | 3.25 [3.01, 3.57] | 100.00 / 0.00 |
| 1e-10 forward | 7.53e9 | 3.15e8 [1.54e8, 5.96e8] | 100.00 / 0.00 | 3.36 [3.13, 3.68] | 100.00 / 0.00 |
| 1e-10 reverse | 7.53e9 | 1.38 [0.617, 3.65] | 69.92 / 30.08 | 3.22 [2.99, 3.54] | 100.00 / 0.00 |
| 1e-08 forward | 1.58e8 | 6.61e6 [3.18e6, 1.4e7] | 100.00 / 0.00 | 3.34 [3.09, 3.63] | 100.00 / 0.00 |
| 1e-08 reverse | 1.58e8 | 1.39 [0.529, 3.33] | 65.62 / 34.38 | 3.27 [3.04, 3.56] | 100.00 / 0.00 |
| 0.0001 forward | 1.58e4 | 894 [380, 1.65e3] | 100.00 / 0.00 | 3.27 [3.06, 3.57] | 100.00 / 0.00 |
| 0.0001 reverse | 1.58e4 | 1.47 [0.563, 3.37] | 68.36 / 31.64 | 3.24 [3, 3.58] | 100.00 / 0.00 |
| 0.01 forward | 158 | 10.3 [5.1, 19.8] | 100.00 / 0.00 | 3.22 [2.99, 3.48] | 100.00 / 0.00 |
| 0.01 reverse | 158 | 1.38 [0.529, 2.98] | 66.02 / 33.98 | 3.22 [3.02, 3.52] | 100.00 / 0.00 |

The difference decreases as the perturbation grows. At 1% the paired median loss ratio is about 10 in the original order. Conditioning has changed substantially by then.

#### Separate seed streams

The four streams have 256 independent frames each at $n=32$ in the main comparison. All four show the same order effect.

| Seed | Order | GSXO smaller loss | Loss ratio [10%, 90%] | Residual ratio [10%, 90%] |
| --- | ---: | ---: | ---: | ---: |
| 20261221 | forward | 256 | 3.64e8 [1.74e8, 7.07e8] | 3.17 [2.96, 3.5] |
| 20261221 | reverse | 185 | 1.25 [0.724, 2.59] | 2.02 [1.84, 2.2] |
| 20261222 | forward | 256 | 3.67e8 [1.8e8, 6.63e8] | 3.21 [2.93, 3.46] |
| 20261222 | reverse | 173 | 1.15 [0.646, 2.16] | 2.02 [1.86, 2.21] |
| 20261223 | forward | 256 | 3.82e8 [1.64e8, 6.92e8] | 3.16 [2.93, 3.57] |
| 20261223 | reverse | 169 | 1.24 [0.668, 2.48] | 2 [1.85, 2.2] |
| 20261224 | forward | 256 | 3.49e8 [1.71e8, 6.65e8] | 3.19 [2.96, 3.5] |
| 20261224 | reverse | 183 | 1.22 [0.672, 2.56] | 2 [1.88, 2.21] |

#### Other dimensions

| Size | Order | N | Median κ | GSXO loss | MGS loss | Loss ratio [10%, 90%] | G / M (%) | Residual ratio [10%, 90%] | G / M (%) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32×32 | forward | 256 | 8.58e9 | 1.69e-15 | 5.56e-7 | 3.24e8 [1.3e8, 5.94e8] | 100.00 / 0.00 | 3.09 [2.71, 3.49] | 100.00 / 0.00 |
| 32×32 | reverse | 256 | 8.58e9 | 6.26e-7 | 8.55e-7 | 1.45 [0.73, 2.34] | 78.91 / 21.09 | 2.43 [2.17, 2.72] | 100.00 / 0.00 |
| 64×32 | forward | 256 | 8.58e9 | 2.04e-15 | 7.65e-7 | 3.78e8 [1.52e8, 6.88e8] | 100.00 / 0.00 | 3.16 [2.85, 3.5] | 100.00 / 0.00 |
| 64×32 | reverse | 256 | 8.58e9 | 6.47e-7 | 8.32e-7 | 1.2 [0.664, 2.32] | 65.23 / 34.77 | 2.19 [2, 2.39] | 100.00 / 0.00 |
| 256×32 | forward | 256 | 8.58e9 | 3.44e-15 | 1.25e-6 | 3.72e8 [1.69e8, 6.87e8] | 100.00 / 0.00 | 3.24 [3.04, 3.44] | 100.00 / 0.00 |
| 256×32 | reverse | 256 | 8.58e9 | 9.29e-7 | 1.27e-6 | 1.24 [0.727, 3.13] | 71.09 / 28.91 | 1.9 [1.8, 2.03] | 100.00 / 0.00 |
| 128×16 | forward | 256 | 1.31e5 | 2.29e-15 | 1.49e-11 | 5.87e3 [2.86e3, 1.25e4] | 100.00 / 0.00 | 2.12 [1.87, 2.37] | 100.00 / 0.00 |
| 128×16 | reverse | 256 | 1.31e5 | 9.9e-12 | 1.48e-11 | 1.28 [0.491, 3.61] | 64.84 / 35.16 | 1.49 [1.35, 1.66] | 100.00 / 0.00 |
| 160×40 | forward | 128 | 2.2e12 | 2.97e-15 | 0.000282 | 9.3e10 [4.46e10, 1.72e11] | 100.00 / 0.00 | 3.61 [3.36, 3.9] | 100.00 / 0.00 |
| 160×40 | reverse | 128 | 2.2e12 | 0.000194 | 0.000258 | 1.22 [0.666, 2.14] | 72.66 / 27.34 | 2.21 [2.05, 2.36] | 100.00 / 0.00 |
| 192×48 | forward | 128 | 5.63e14 | 3.26e-15 | 0.0736 | 2.25e13 [9.77e12, 4.56e13] | 100.00 / 0.00 | 3.95 [3.75, 4.25] | 100.00 / 0.00 |
| 192×48 | reverse | 128 | 5.63e14 | 0.0492 | 0.0731 | 1.26 [0.72, 2.32] | 73.44 / 26.56 | 2.35 [2.19, 2.55] | 100.00 / 0.00 |
| 224×56 | forward | 128 | 5.68e16 | 3.38e-15 | 0.982 | 2.85e14 [2.34e14, 3.29e14] | 100.00 / 0.00 | 4.33 [4.12, 4.57] | 100.00 / 0.00 |
| 224×56 | reverse | 128 | 5.68e16 | 0.921 | 0.873 | 0.953 [0.851, 1.07] | 30.47 / 69.53 | 2.5 [2.36, 2.68] | 100.00 / 0.00 |
| 256×64 | forward | 128 | 6.13e16 | 3.76e-15 | 0.99 | 2.61e14 [2.24e14, 3.11e14] | 100.00 / 0.00 | 4.65 [4.45, 4.87] | 100.00 / 0.00 |
| 256×64 | reverse | 128 | 6.13e16 | 0.929 | 0.866 | 0.948 [0.84, 1.04] | 25.00 / 75.00 | 2.66 [2.53, 2.84] | 100.00 / 0.00 |

The forward effect persists across the aspect ratios. All tests with $n=40,48,56,64$ lie outside (6). At $n=64$ in reverse order MGS gives the smaller loss in 96 of 128 comparisons. Both losses are large. At that size even the original-order median of the computed $`\lVert w_n\rVert_2`$ for GSXO is about 2, although the ideal norm is 1. The exact identity for an orthonormal $U$ does not extend to these extremely ill-conditioned rounded inputs. The reported condition numbers here come from the stored matrix in high precision.

## 3. Tests of the bounds

The original 6,000 trials and ten large trials were repeated. The smaller sizes give 4,800 matrices inside (6) and 1,200 outside. The large size contributes eight and two, respectively. There is only one realization per spectrum and target at $1000\times100$, so the eight large eligible cases do not give a distribution estimate comparable to the smaller tests.

The earlier comparison used $\kappa(A)$ at every $j$. All 18 printed cells of the earlier table and the additional printed error and threshold values were reproduced. The factors of decrease in that orthogonality column are 18.90 and 15.00, while $mn^{3/2}$ grows by a factor of 15.59. These maxima can occur at different targets. The common-target comparison at 100 was also reproduced by `tests/previous.py`.

Table 1 now tests (7) directly with $`\kappa(A_j)`$ and $\eta$ evaluated for the full input. This is distinct from applying the separate leading-column refinement in Remark 3.10. The other columns test (9) and both bounds in (10). The largest ratios over inputs satisfying the sufficient condition are 0.00592415 for orthogonality, 0.0707504 for a column, 0.0482515 for the Frobenius norm and 0.0167274 for the spectral norm. We maximize the four quantities separately. In seven rows of the table, the largest orthogonality ratio occurs at the first column. The exception has one small singular value at $1000\times100$ and its maximum occurs at $j=4$. See `results/table.csv` and `results/checks/maximizers.csv`.

All 6,010 GSXO factorizations completed. The maxima outside the sufficient condition are $4.63\times10^{-4}$ for loss of orthogonality and $1.71\times10^{-16}$ for the relative residual. These samples indicate considerable slack. They cannot establish the bounds for other inputs or justify relaxing a sufficient hypothesis.

## Related work

The fixed-basis triangular representation follows the compact representation of MGS in [Świrydowicz et al.](https://doi.org/10.1002/nla.2343) and the [Gauss–Seidel description by Thomas et al., equation (2.3)](https://arxiv.org/pdf/2205.07805). We retain the actual diagonal of the computed Gram matrix when taking the difference. [Björck and Paige](https://doi.org/10.1137/0613015) analyze loss and recapture of orthogonality in MGS. [Giraud, Langou and Rozložník](https://www.cerfacs.fr/algor/reports/2003/TR_PA_03_25.pdf#page=2) discuss dependence on conditioning of the first columns. Changing the order can change those submatrices while preserving every singular value of the full input.

[Higham, Section 2](https://arxiv.org/pdf/2311.06609) gives the inverse formula for a nonsingular bidiagonal matrix. For the present $`R_0`$, its inverse has entries $\rho^{j-i}$ for $i\le j$. This relates the powers of $\rho$ to an established example of a poorly conditioned triangular factor. The literature search covered bidiagonal factors, order, conditioning of successive column sets and propagation in MGS. No claim is made that the construction or the observed order effect is new.

The report tables can be regenerated with `python tables.py`. The raw and summary files and all tests are listed in [README.md](README.md).

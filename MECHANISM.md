# Orthogonality of the computed columns

We form $`a_1=u_1`$ and $`a_j=u_j-2u_{j-1}`$ from the columns of the QR factor $U$ of a Gaussian matrix. We use the same 1,024 matrices at each of $n=8,16,24,32$ as in the comparison with $m=4n$. We use each matrix in the original and reversed orders. In the following experiment $Q$ consists of the first $k=n-1$ computed columns and $a$ is the last input column in the specified order.

## Effect of the projection coefficients

We first compute $Q$ by MGS. We keep it fixed and compute $r$ by each of the following two methods.

1. Solve the normal equations as in Algorithm 1.
2. Apply one pass of MGS to $a$ using the columns of $Q$ in order. Retain its coefficients.

For each $r$, we start again with $a$ and form $w$ in two ways. We either compute $v=Qr$ and subtract $v$ from $a$, or subtract $`r_iq_i`$ successively. We use the same normalization as in Algorithm 1 and measure $`\lVert Q^Tq_n\rVert_2`$ for the resulting $`q_n`$. We repeat the experiment with $Q$ computed by GSXO.

The table gives medians for $n=32$ with **the first 31 MGS columns held fixed**. The last column counts matrices with a smaller value of $`\lVert Q^Tq_{32}\rVert_2`$ for the GSXO coefficients. There were no ties. The ratios use the MGS value divided by the GSXO value for each matrix before taking quantiles.

| Column order | Subtraction | GSXO coefficients | MGS coefficients | Paired ratio, median [10%, 90%] | Count |
|---|---|---:|---:|---:|---:|
| Original | One product | 6.74e−16 | 8.38e−7 | 1.21e9 [3.83e8, 2.98e9] | 1,024 |
| Original | Successive | 7.31e−16 | 8.38e−7 | 1.07e9 [3.70e8, 2.44e9] | 1,024 |
| Reversed | One product | 7.47e−7 | 1.05e−6 | 1.23 [0.777, 2.33] | 840 |
| Reversed | Successive | 7.46e−7 | 1.03e−6 | 1.19 [0.777, 2.30] | 810 |

In the original order the difference persists when we use the same subtractions for both sets of coefficients. Changing the last coefficients cannot repair any loss of orthogonality among the first 31 columns. The experiment measures the inner products with the **new** column only.

The starting basis matters. When we fix the first 31 GSXO columns instead and use one product, the corresponding medians in the original order are $6.75\times10^{-16}$ and $1.64\times10^{-15}$. The large difference in the first row arises when the preceding columns already have appreciable inner products.

## Earlier inner products in MGS

Let $G=Q^TQ$, let $`G_L`$ be the strictly lower triangular part of $G$, and put $`B=I+G_L-G`$. We use the stored $Q$ in these expressions, so the diagonal entries of $B$ need not vanish. If the last MGS step on this given $Q$ were performed in exact arithmetic, then

```math
r_i=q_i^T\left(a-\sum_{\ell \lt i}q_\ell r_\ell\right),
\qquad (I+G_L)r=Q^Ta,\qquad Q^T(a-Qr)=Br .
```

Solving $Gr=Q^Ta$ exactly instead would give $Q^T(a-Qr)=0$. For the computed $r,w$ define $f=w-(a-Qr)$ and $h=Q^Ta-Gr$. Then

```math
Q^Tw=h+Q^Tf,\qquad
h=Br+g,\qquad
g=Q^Ta-(I+G_L)r .
```

We evaluate these identities on the actual computed vectors. With MGS throughout and $n=32$ in the original order, the medians of $`\lVert Br\rVert_2`$, $`\lVert g\rVert_2`$ and $`\lVert Q^Tf\rVert_2`$ are $8.38\times10^{-7}$, $4.68\times10^{-16}$ and $2.75\times10^{-16}$, respectively. In this calculation the term $Br$ accounts for almost all of $Q^Tw$.

For the ideal bidiagonal factor the last coefficient vector is $`-2e_k`$. To see how well it explains this term we compare $Q^Tw$ with $`-2Be_k`$. The latter vector has entries $`2q_i^Tq_k`$ for $`i \lt k`$ and $`2(\lVert q_k\rVert_2^2-1)`$ for $i=k$. Over the 1,024 original-order MGS runs at $n=32$ we obtained

```math
\max \frac{\lVert Q^Tw+2Be_k\rVert_2}{\lVert 2Be_k\rVert_2} \lt 2.48\times10^{-8}.
```

Thus, in this last step the earlier inner products with $`q_k`$ reappear with a factor close to two. This comparison uses the computed coefficients throughout. The ideal coefficients enter only in the diagnostic $`-2Be_k`$.

## Propagation from one column to the next

We repeat the calculation at each $j=2,\ldots,32$ on the same 1,024 matrices of size $128\times32$ in the original order. Here $k=j-1$, $`Q=Q_k`$, $`a=a_j`$ and $`w=w_j`$. Replacing $Br$ by $`-2Be_k+B(r+2e_k)`$ in the preceding identities gives

```math
Q_k^Tw_j+2Be_k=B(r+2e_k)+g+Q_k^Tf.
```

This equality uses the computed MGS coefficients. It does not require $`r=-2e_k`$. If the right-hand side is small relative to $`2Be_k`$, then the vector of inner products before normalization is close to $`-2Be_k`$. To check whether the factor of two persists after normalization we also compare the inner products of $`q_j`$ and $`q_{j-1}`$ with their common predecessors. We use

```math
d_w(j)=\frac{\lVert Q_k^Tw_j+2Be_k\rVert_2}{2\lVert Be_k\rVert_2},
\qquad
d_q(j)=\frac{\lVert Q_{j-2}^T(q_j-2q_{j-1})\rVert_2}
                  {2\lVert Q_{j-2}^Tq_{j-1}\rVert_2},\quad j\ge3.
```

The last entry of $`-2Be_k`$ contains the norm error of $`q_k`$. We exclude that entry in the comparison of inner products after normalization. The denominators of both ratios were nonzero wherever the ratios were defined.

| $j$ | Median $`d_w`$ | Maximum $`d_w`$ | Median $`d_q`$ | Maximum $`d_q`$ |
|---:|---:|---:|---:|---:|
| 8 | 8.41e−3 | 1.17e−1 | 2.16e−3 | 3.00e−2 |
| 16 | 3.52e−5 | 4.68e−4 | 1.47e−5 | 1.56e−4 |
| 23 | 2.98e−7 | 4.49e−6 | 1.55e−7 | 1.71e−6 |
| 24 | 1.53e−7 | 2.82e−6 | 7.59e−8 | 9.76e−7 |
| 25 | 7.90e−8 | 8.09e−7 | 4.07e−8 | 4.23e−7 |
| 32 | 4.32e−9 | 2.47e−8 | 1.54e−8 | 8.62e−8 |

At $j=23$, nine matrices had $`d_q(j)\ge 10^{-6}`$. For $24\le j\le32$ all 9,216 comparisons gave $`d_q(j) \lt 10^{-6}`$, with maximum $9.76097\times10^{-7}$ at $j=24$. In the same range the maximum of $`d_w`$ was $2.81521\times10^{-6}$. All the $`d_w`$ values were below $10^{-6}$ from $j=25$ onwards. The largest $`d_w(32)`$ was $2.47391\times10^{-8}$. These column ranges summarize the observed data. The agreement is much weaker in the first few columns. A small vector norm ratio need not imply a small relative discrepancy in every component.

## Effect of reversal

For the exact problem, write $`z=\sum_{i=1}^n \rho^{i-1}u_i`$. In the original order $`w_n=u_n`$. In reverse order $z$ is orthogonal to $`a_2,\ldots,a_n`$ and $`z^Tu_1=1`$. These $n-1$ preceding columns are independent in the span of $U$, so the exact vector left after projecting $`u_1`$ is $`z/\lVert z\rVert_2^2`$. This gives $`\lVert w_n\rVert_2=(\sum_{i=0}^{n-1}\rho^{2i})^{-1/2}`$. The two ideal values for $n=32$ are $1$ and approximately $4.03\times10^{-10}$.

We measured $w$ before normalization. For both methods and orders at $n=32$, the largest relative difference between the computed norm and the corresponding ideal value was below $1.60\times10^{-7}$. With GSXO throughout in the reversed order the median $`\lVert Q^Tw\rVert_2`$ was $2.93\times10^{-16}$, while the median $`\lVert Q^Tq_{32}\rVert_2`$ was $7.27\times10^{-7}$. For MGS the corresponding medians were $4.14\times10^{-16}$ and $1.03\times10^{-6}$. The small norm of $w$ explains why both methods have appreciable inner products after normalization in this order. The ideal norm alone does not explain the difference between the two methods in the original order.

All numerical comparisons here are observations for the specified samples. The algebraic identities hold for the indicated inputs independently of the tests.

## Reproduction and checks

Run `python -B mechanism.py --out build/mechanism` from the experiment directory. This requires only the four corresponding archives of stored frames and the numerical dependencies. We use each frame for both orders, both choices of the preceding basis, both coefficient calculations, and both forms of subtraction. These 65,536 rows are repeated measurements on 4,096 independent frames.

- `mechanism.csv` gives every measurement. The field `native` marks the original method without any change of coefficients or subtraction. The fields `qtw` and `qtv` are $`\lVert Q^Tw\rVert_2`$ and $`\lVert Q^Tq_n\rVert_2`$. The fields `dr`, `delta`, `qtf` and `h` give the norms of $Br$, $g$, $Q^Tf$ and $h$, respectively. The fields `lead` and `remainder` measure $`\lVert 2Be_k\rVert_2`$ and $`\lVert Q^Tw+2Be_k\rVert_2`$ where applicable.
- `mechanism_summary.csv` gives each distribution separately. `mechanism_pairs.csv` gives the paired ratios of $`\lVert Q^Tq_n\rVert_2`$, win counts and the largest relative remainder in the original order. All quantiles use linear interpolation.
- Binary64 operations in the two original methods are checked by comparing the bits of $`r,w,q_n`$ with a fresh factorization. The script tests strict diagonal dominance with positive diagonal on every fixed Gram matrix. The two residual identities are checked using integer products with common powers of two. The Euclidean norms use exact sums of squares followed by a floating-point conversion and square root.

For the comparison at every MGS column, run

```sh
python -B propagation.py --out build/mechanism
python -B tests/propagation.py build/mechanism
```

The file `propagation.csv` gives the two discrepancies, strict threshold comparisons, $`\lvert r_{j-1,j}+2\rvert`$ and $`\lvert r_{jj}-1\rvert`$ by matrix and column. Fields for $`d_q(2)`$ are empty. The file `propagation_summary.csv` gives the medians, maxima, zero-based matrix indices attaining the maxima and counts below each threshold. The columns within each run are dependent.

We use integer products to check the full identity above on the stored binary64 values. We evaluate the ratios using 256-bit Arb arithmetic and check that both ends of each enclosure round to the same binary64 value. The comparisons with $10^{-6}$ and $2.48\times10^{-8}$ use integer inequalities on the squared norms. The independent test uses right-looking MGS, forms the column differences before taking the inner products, and uses Python integers and 320-bit MPFR arithmetic. It checks all the reported discrepancies and the summary table.

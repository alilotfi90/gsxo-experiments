# Orthogonality of the last column

We form $a_1=u_1$ and $a_j=u_j-2u_{j-1}$ from the columns of the QR factor $U$ of a Gaussian matrix. We use the same 1,024 matrices at each of $n=8,16,24,32$ as in the comparison with $m=4n$. We use each matrix in the original and reversed orders. In the following experiment $Q$ consists of the first $k=n-1$ computed columns and $a$ is the last input column in the specified order.

## Effect of the projection coefficients

We first compute $Q$ by MGS. We keep it fixed and compute $r$ by each of the following two methods.

1. Solve the normal equations as in Algorithm 1.
2. Apply one pass of MGS to $a$ using the columns of $Q$ in order. Retain its coefficients.

For each $r$, we start again with $a$ and form $w$ in two ways. We either compute $v=Qr$ and subtract $v$ from $a$, or subtract $r_iq_i$ successively. We use the same normalization as in Algorithm 1 and measure $\|Q^Tq_n\|_2$ for the resulting $q_n$. We repeat the experiment with $Q$ computed by GSXO.

The table gives medians for $n=32$ with **the first 31 MGS columns held fixed**. The last column counts matrices with a smaller value of $\|Q^Tq_{32}\|_2$ for the GSXO coefficients. There were no ties. The ratios use the MGS value divided by the GSXO value for each matrix before taking quantiles.

| Column order | Subtraction | GSXO coefficients | MGS coefficients | Paired ratio, median [10%, 90%] | Count |
|---|---|---:|---:|---:|---:|
| Original | One product | 6.74e−16 | 8.38e−7 | 1.21e9 [3.83e8, 2.98e9] | 1,024 |
| Original | Successive | 7.31e−16 | 8.38e−7 | 1.07e9 [3.70e8, 2.44e9] | 1,024 |
| Reversed | One product | 7.47e−7 | 1.05e−6 | 1.23 [0.777, 2.33] | 840 |
| Reversed | Successive | 7.46e−7 | 1.03e−6 | 1.19 [0.777, 2.30] | 810 |

In the original order the difference persists when we use the same subtractions for both sets of coefficients. Changing the last coefficients cannot repair any loss of orthogonality among the first 31 columns. The experiment measures the inner products with the **new** column only.

The starting basis matters. When we fix the first 31 GSXO columns instead and use one product, the corresponding medians in the original order are $6.75\times10^{-16}$ and $1.64\times10^{-15}$. The large difference in the first row arises when the preceding columns already have appreciable inner products.

## Earlier inner products in MGS

Let $G=Q^TQ$, let $G_L$ be the strictly lower triangular part of $G$, and put $D=I+G_L-G$. We use the stored $Q$ in these expressions, so the diagonal entries of $D$ need not vanish. If the last MGS step on this given $Q$ were performed in exact arithmetic, then

$$
r_i=q_i^T\left(a-\sum_{\ell<i}q_\ell r_\ell\right),
\qquad (I+G_L)r=Q^Ta,\qquad Q^T(a-Qr)=Dr .
$$

Solving $Gr=Q^Ta$ exactly instead would give $Q^T(a-Qr)=0$. For the computed $r,w$ define $f=w-(a-Qr)$ and $h=Q^Ta-Gr$. Then

$$
Q^Tw=h+Q^Tf,\qquad
h=Dr+\delta,\qquad
\delta=Q^Ta-(I+G_L)r .
$$

We evaluate these identities on the actual computed vectors. With MGS throughout and $n=32$ in the original order, the medians of $\|Dr\|_2$, $\|\delta\|_2$ and $\|Q^Tf\|_2$ are $8.38\times10^{-7}$, $4.68\times10^{-16}$ and $2.75\times10^{-16}$, respectively. In this calculation the term $Dr$ accounts for almost all of $Q^Tw$.

For the ideal bidiagonal factor the last coefficient vector is $-2e_k$. To see how well it explains this term we compare $Q^Tw$ with $-2De_k$. The latter vector has entries $2q_i^Tq_k$ for $i<k$ and $2(\|q_k\|_2^2-1)$ for $i=k$. Over the 1,024 original-order MGS runs at $n=32$ we obtained

$$
\max \frac{\|Q^Tw+2De_k\|_2}{\|2De_k\|_2}<2.48\times10^{-8}.
$$

Thus, in this last step the earlier inner products with $q_k$ reappear with a factor close to two. This comparison uses the computed coefficients throughout. The ideal coefficients enter only in the diagnostic $-2De_k$.

## Effect of reversal

For the exact problem, write $z=\sum_{i=1}^n \rho^{i-1}u_i$. In the original order $w_n=u_n$. In reverse order $z$ is orthogonal to $a_2,\ldots,a_n$ and $z^Tu_1=1$. These $n-1$ preceding columns are independent in the span of $U$, so the exact vector left after projecting $u_1$ is $z/\|z\|_2^2$. This gives $\|w_n\|_2=(\sum_{i=0}^{n-1}\rho^{2i})^{-1/2}$. The two ideal values for $n=32$ are $1$ and approximately $4.03\times10^{-10}$.

We measured $w$ before normalization. For both methods and orders at $n=32$, the largest relative difference between the computed norm and the corresponding ideal value was below $1.60\times10^{-7}$. With GSXO throughout in the reversed order the median $\|Q^Tw\|_2$ was $2.93\times10^{-16}$, while the median $\|Q^Tq_{32}\|_2$ was $7.27\times10^{-7}$. For MGS the corresponding medians were $4.14\times10^{-16}$ and $1.03\times10^{-6}$. The small norm of $w$ explains why both methods have appreciable inner products after normalization in this order. The ideal norm alone does not explain the difference between the two methods in the original order.

All numerical comparisons here are observations for the specified samples. The algebraic identities hold for the indicated inputs independently of the tests.

## Reproduction and checks

Run `python -B mechanism.py --out build/mechanism` from the experiment directory. This requires only the four corresponding archives of stored frames and the numerical dependencies. We use each frame for both orders, both choices of the preceding basis, both coefficient calculations, and both forms of subtraction. These 65,536 rows are repeated measurements on 4,096 independent frames.

- `mechanism.csv` gives every measurement. The field `native` marks the original method without any change of coefficients or subtraction. The fields `qtw` and `qtv` are $\|Q^Tw\|_2$ and $\|Q^Tq_n\|_2$. The fields `dr`, `delta`, `qtf` and `h` are the norms of the terms above. The fields `lead` and `remainder` measure $\|2De_k\|_2$ and $\|Q^Tw+2De_k\|_2$ where applicable.
- `mechanism_summary.csv` gives each distribution separately. `mechanism_pairs.csv` gives the paired ratios of $\|Q^Tq_n\|_2$, win counts and the largest relative remainder in the original order. All quantiles use linear interpolation.
- Binary64 operations in the two original methods are checked by comparing the bits of $r,w,q_n$ with a fresh factorization. The script tests strict diagonal dominance with positive diagonal on every fixed Gram matrix. The two residual identities are checked using integer products with common powers of two. The Euclidean norms use exact sums of squares followed by a floating-point conversion and square root.

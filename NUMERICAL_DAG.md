# Numerical experiments and their dependencies

The [proofs](MANUSCRIPT_DAG.md) give bounds for GSXO. The experiments compare the errors on the stored matrices. An arrow points from an input or result to the calculation that uses it.

## 4. Comparing the methods and testing the bounds

```mermaid
flowchart TD
  Sweep["4.1 · Random and Läuchli"] --> Stored["Stored matrices"]
  Design["4.3 · Two spectra, four sizes"] --> Stored
  Stored --> QR["Factorizations"]
  Model["Algorithm 1, CGS and MGS"] --> QR
  Stored --> Measured["Measured κ(A)"]
  Measured --> Region["Condition (6)"]
  Scale["η and β from (4)–(5)"] -->|η| Region
  QR --> Rows["Läuchli factors"]
  Rows --> Decay["Decreasing branch"]
  QR --> Loss["Computed errors"]
  Stored --> Loss
  Stored --> Prefix["Leading κ(Aⱼ)"]
  Prefix --> Bounds["(7), (9), (10)"]
  Scale --> Bounds
  Region --> Inside["Inside (6)"]
  Loss --> Outside["Errors outside (6)"]
  Region --> Outside
  Region --> Figure["Figure 1"]
  Loss --> Figure
  Bounds --> Figure
  Bounds --> Divide["Error / bound"]
  Inside --> Divide
  Loss --> Divide
  Divide --> Table["Table 1 · Maxima"]
```

**Section 4.1.** For each of 27 targets we use 200 random matrices and one Läuchli matrix. The same 200 pairs of orthonormal factors are used across targets. The median loss of orthogonality is smaller for GSXO than MGS at all 27 targets. MGS has the smaller median relative residual at 26. The first-row explanation uses the computed factors at the eleven largest Läuchli targets.

**Section 4.3.** The threshold $`\kappa_*=(10\sqrt n\,\eta)^{-1}`$ comes from (6). Of 6,010 matrices, 4,808 satisfy (6). For orthogonality we divide by $`(5/2)\sqrt j\,\eta\kappa(A_j)`$ before maximizing over $j$ and the matrices in a row. Table 1 uses the full $n$ in $\eta,\beta$. The 1,202 remaining matrices are reported separately.

[Inputs and seeds](README.md) · [Measurements](NUMERICAL_REVIEW.md) · [Numerical and formal checks](VERIFICATION_STATUS.md)

## 5. Column order and the upper bidiagonal factor

```mermaid
flowchart TD
  Family["A = UR₀, ρ = 2"] --> Pair["Original and reverse orders"]
  Pair --> Exact["Exact w in both orders"]
  Pair --> Spectrum["Same singular values"]
  Pair --> Runs["GSXO and MGS"]
  Runs --> Ratios["Paired errors"]
  Ratios --> Fig["Figure 2"]
  Spectrum --> Fig
  Runs --> Normal["Measured w and q"]
  Exact --> Normal
  Normal --> Rev["Last normalization"]
  MGS["MGS recurrence"] --> Id["Decompose Qₖᵀwⱼ"]
  Exact --> Id
  Id --> Compare["Inner products"]
  Runs --> Compare
  Runs --> Fixed["Fixed MGS basis"]
  Solve["Normal equations"] --> Fixed
  Fixed --> Diff["Vary coefficients"]
  Ratios --> Obs["Effect of column order"]
  Diff --> Obs
  Rev --> Obs
  Compare --> Obs
```

**Exact arithmetic.** In the original order $`w_j=u_j`$. After reversal the last vector has norm $`(\sum_{i=0}^{n-1}\rho^{2i})^{-1/2}`$. The parameter $\rho$ here specifies the superdiagonal. Lemma 3.2 uses the same letter locally for a computed norm.

**Computed quantities.** With $`G=Q_k^TQ_k`$, $`G_L`$ strictly lower triangular and $`B=I+G_L-G`$, we have $`-\rho Be_k=\rho(G-I)e_k`$. The last entry is $`\rho(\lVert q_k\rVert_2^2-1)`$. The comparison after normalization uses only the $j-2$ common predecessors. The observed factor of two for columns 24 through 32 concerns the original order at $n=32$.

**Paired comparisons.** All 8,192 primary matrices satisfy (6) in both orders. The 128 additional matrices with $n=64$ lie outside (6). At $n=32$, reversal raises the median loss for GSXO close to that of MGS. The MGS median stays near $10^{-6}$. The [fixed-basis experiment](MECHANISM.md) separates the choice of coefficients from the order of subtraction.

The [additional experiments](NUMERICAL_REVIEW.md) vary the dimensions, $\rho$, perturbations, permutations and scalings. Variants derived from one frame share that frame.

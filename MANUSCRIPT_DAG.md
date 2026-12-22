# Definitions and proofs in the GSXO stability analysis

Each arrow points from a prerequisite to a result that uses it. The numbers refer to the manuscript. Appendix proofs appear with the results they establish. The [numerical experiments](NUMERICAL_DAG.md) use the proved bounds.

## 1. Where the notation enters

```mermaid
flowchart TD
  A["Columns of A and Qₖ"] --> P["Projection (1)"]
  P --> Alg["Algorithm 1"]
  FP["Arithmetic model (2)"] --> Alg
  FP --> Gamma["γℓ (3)"]
  Gamma --> Eta["η (4)"]
  Gamma --> Beta["β (5)"]
  Gamma --> Nu["ν (18)"]
  Alg --> W["w before normalization"]
  Alg --> Err["Column error (8)"]
  A --> K["Column scaling (15)–(17)"]
  W --> Loc["Local errors (23)–(27)"]
  Nu --> Loc
  Eta --> Loc
  Beta --> Rep["Representativity (9)–(10)"]
  Err --> Rep
  Eta --> Hyp["Scaled condition (49)"]
  K --> Hyp
```

| First use | Meaning and role |
|---|---|
| Section 1 | At iteration $j$, $k=j-1$ and $`Q_k`$ contains the preceding columns. The projector $`P_k`$ explains why we solve the normal equations. |
| Algorithm 1 | Line 3 forms $s$ and $X$. Line 4 computes $L,y,r$. Line 5 computes $v,w$. Only line 6 divides by $`r_{jj}`$ for $j\ge 2$. |
| Section 2 | $`A_j,Q_j`$ denote the first $j$ columns. The same $m,n$ enter $\eta,\beta$ at every iteration. Equation (8) defines $`\delta a_j`$ with $\Delta A=QR-A$. |
| Equations (15)–(17) | $`K_j=\inf_{D_j}\kappa(A_jD_j)`$ over positive diagonal $`D_j`$. The inequality $`K_i\le K_j`$ for $i\le j$ permits the induction. The input remains $A$. |
| Section 3.1 | $\nu$ bounds the error in the squared norm of a computed column. The superscripts on $\delta w^{(1)}$ and $\delta w^{(2)}$ distinguish subtraction and division. |
| Section 3.2 | Lemma 3.4 defines $G,h,c,\chi$ for a general $Q$. We then set $`Q=Q_k`$ and use (34). The inequality $`\epsilon \lt \sigma^2`$ makes the denominator of $c$ positive before the estimates involving $\zeta,b$ in (35). |
| Section 3.5 | In Remark 3.10 the analysis of $`A_j`$ uses $`\eta_j,\beta_j`$ in place of $\eta,\beta$. It requires the same order of arithmetic operations. |

## 2. How the results fit together

```mermaid
flowchart TD
  Round["Model and dot products<br/>(2), (59), (60)"] --> L32["3.2 · Normalization"]
  Round --> L33["3.3 · Cholesky and solves"]
  L31["3.1 · Scalar bounds"] --> L33
  L31 --> L35["3.5 · Local constants"]
  L34["3.4 · Perturbed equations"] --> L35
  L32 --> P36["3.6 · One iteration"]
  L33 --> P36
  L34 --> P36
  L35 --> P36
  K["Scaling (15)–(17)"] --> P39["3.9 · Induction"]
  L37["3.7 · Rank bound"] --> P39
  P36 --> P39
  L38["3.8 · Gram matrix bound"] --> P39
  P39 --> Joint["Shared proof in Section 3.4"]
  P39 --> R310["3.10 · Leading columns"]
  Joint --> C24["2.4 · Column scaling"]
  Joint --> T21["2.1 · Orthogonality"]
  Joint --> T22["2.2 · Representativity"]
  T21 --> Many["Appendix C · n ≥ 2"]
  T22 --> Many
  L32 --> One["Appendix C · n = 1"]
  One --> C23["2.3 · Explicit bounds"]
  Many --> C23
```

**Appendix A.** Lemma 3.1 supplies the scalar inequalities, including (61) used in bounding the combined solve error. Lemma 3.2 uses the norm estimate (60). Lemma 3.3 proves that Cholesky factorization succeeds before applying the backward error bounds for the factorization and the solves.

**Appendix B.** Lemma 3.5 uses the definitions in Lemma 3.4 and (34)–(35). In Proposition 3.6, Lemma 3.4 bounds the coefficient vector and the projection error. Lemma 3.5 supplies the constants in (36)–(37).

**Section 3.4.** Proposition 3.9 proves completion and the column bounds under (49). Summation gives the matrix bound. Equation (17) and the choice $D=I$ give the unscaled conclusions. The statement of Corollary 2.4 refers to the theorems to specify the bounds being sharpened.

**Appendix C.** For $n\ge2$, condition (11) implies (6). For $n=1$, the proof uses Lemma 3.2 directly. The abstract quotes (11)–(13).

## 3. Why the induction closes

The initial column is handled by Lemma 3.2 and (51). In the diagram, $j\ge2$ and $k=j-1$. Each step uses only results for the preceding columns or quantities already computed at iteration $j$.

```mermaid
flowchart TD
  Old["Columns 1 to k<br/>3.9 (i), (ii), (iv)"] --> H["Local hypotheses (25)"]
  Scale["(17) and (49)"] --> H
  H --> Pre["Lines 3–5 and both bounds in (38)"]
  Old --> F["First k columns of F"]
  Pre --> Last["Last column of F"]
  F --> Rank["Rank and column conditions (44)"]
  Last --> Rank
  Rank --> Low["Lemma 3.7 gives (52)"]
  Scalar["Lemma 3.1 and β"] --> Margin["Positive margin (53)"]
  Scale --> Margin
  Low --> Pos["w ≠ 0 and ratio (54)"]
  Margin --> Pos
  Pos --> Norm["Line 6 and (39)"]
  Norm --> New["3.9 (i) and (ii) for j"]
  Norm --> Cross["Inner products (40)"]
  Pre --> Cross
  Pos --> Cross
  Cross --> Inner["3.9 (iii) for j"]
  OldInner["3.9 (iii) for columns 2 to k"] --> Full["Lemma 3.8 and (55)–(56)"]
  Inner --> Full
  New --> Full
  Old --> Full
  Full --> Done["3.9 (iv) for j"]
```

The matrix $F$ satisfies $`A_j-F-we_j^T=Q_k[R_k,r]`$. Its last column is $`a_j-Q_kr-w`$. This is why the proof can use the first bound in (38) before computing $`q_j`$. The second bound in (38) enters the estimate for the inner products after division by $`\lVert w\rVert_2`$.

The conclusion for $j$ supplies the hypotheses at $j+1$. Keeping the two iterations distinct avoids a circular dependence on the new column.

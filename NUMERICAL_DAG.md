# Section 4 · Dependencies

An arrow points from a prerequisite to a calculation or an interpretation. A comparison of observed errors with an upper bound cannot justify the bound.

```mermaid
flowchart TD
  model["Algorithm 1 and arithmetic model"] --> runs["GSXO and single-pass CGS and MGS"]
  checks["Independent implementations and arithmetic checks"] --> runs
  runs --> errors["Errors in orthogonality and representativity"]
  constants["Equations for eta and beta"] --> region["Condition (6) and kappa star"]
  stored["Stored input matrices"] --> kappas["Measured singular values"]
  stored --> runs
  kappas --> region
  region --> bounds["Applicable bounds in Theorems 2.1 and 2.2"]
  sweeps["Random and Läuchli matrices with prescribed spectra"] --> stored
  sweeps --> compare["4.1 · Error versus condition number"]
  errors --> compare
  bounds --> compare
  compare --> rows["First two rows of the computed factors"]
  rows --> decay["Explanation of the decreasing Läuchli branch"]
  family["A = U R with upper bidiagonal R"] --> stored
  family --> exact["Exact QR and last vector in both orders"]
  family --> paired["Identical entries in opposite column orders"]
  paired --> stored
  paired --> dist["4.2 · Paired errors and quantiles"]
  errors --> dist
  dist --> order["Observed advantage and dependence on ordering"]
  local["Normal equations and local projection bounds"] --> mech["Compare computed coefficients and norms of w"]
  exact --> mech
  runs --> mech
  gs["One-pass MGS coefficient recurrence"] --> mech
  gs --> identity["Exact decomposition for the stored MGS coefficients"]
  exact --> identity
  identity --> inner["Compare inner products before and after normalization"]
  runs --> inner
  inner --> mech
  fixed["Same preceding columns and subtraction order"] --> mech
  mech --> order
  variants["Other rho, sizes, seeds, scalings, permutations and perturbations"] --> limits["Sensitivity and limits of the comparison"]
  variants --> stored
  errors --> limits
  order --> limits
  design["Two spectra, four sizes and five targets"] --> stored
  design --> ratios["4.3 · Ratios for inputs satisfying (6)"]
  errors --> ratios
  bounds --> ratios
  stored --> prefix["Condition numbers of the first j columns"]
  prefix --> ratios
  ratios --> slack["Observed size of the gap to the bounds"]
  design --> outside["Errors and completion beyond (6)"]
  region --> outside
  errors --> outside
```

| Where | Question and inputs | Theoretical reference in the source | Evidence and limits |
|---|---|---|---|
| Opening | What is compared and how are errors measured? | alg:GSXO-1, eq:arithmetic, eq:column-error-definition | Define the two errors once and give the code location. Comparisons use the stored input, including its rounding. |
| 4.1 | What changes with the condition number? | eq:parameters, eq:beta, eq:smallness, eq:orth-bound, eq:repr-bound | A four-panel figure contrasts the methods. A matrix with prescribed singular values need not have exactly that spectrum after rounding. Reuse each of 200 independent pairs of factors across the 27 targets. Summarize each target by medians and the 10th and 90th percentiles. |
| 4.1 | Why does GSXO loss decrease on this Läuchli example? | The given matrix and the computed first row of Q | Inspect all eleven large targets. A row identity and a small trailing block explain this branch only. |
| 4.2 | Does column order matter at fixed singular values? | eq:gsxo-projector-intro, eq:local-model, eq:unnormalized, eq:cross-q | First define the bidiagonal factor, then the two orders. Pair each matrix with its reversal. Separate exact vector norms from measured ones. Contrast medians, quantiles, fractions of wins and representativity. |
| 4.2 | Do earlier inner products reappear in the next column? | Single-pass MGS equations on a fixed basis and the computed coefficient identity | Compare all 31 updates of each 32-column input before normalization. For columns 3 through 32 compare the two vectors of inner products with their common predecessors. The observed range of agreement depends on the data. |
| Supplement | What limits the effect? | Same identities, with the additional analysis kept separate | Change one feature at a time where possible. Variants sharing a frame are paired interventions, not new independent draws. |
| 4.3 | How conservative are the bounds? | eq:smallness, eq:orth-bound, eq:prefix-conditioning, eq:column-bound, eq:repr-bound | Divide before maximizing, over columns when relevant. Report counts inside and errors outside separately. Keep the original full-matrix denominator as a cross-check. |

## Editorial decisions

Give the implementation convention once. Omit the unused alternative CGS normalization. Introduce the threshold when first needed. Keep the two constructions for varying the condition number in one comparison. Use the same error definitions for the bidiagonal example. Keep sensitivity tables, input generation details, seeds and checksums with the code. Place the larger size alongside the other tests of the bounds. Avoid repeating the table in the text. Leave the statements and proofs of the theorems unchanged.

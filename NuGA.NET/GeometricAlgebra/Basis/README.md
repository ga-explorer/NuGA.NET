# Basis blades

Types and functions describing **basis blades** e_{i1} ∧ ... ∧ e_{ik} (i1 < ... < ik) and the signs
of all products between them. Everything above this folder reduces products of multivectors to
products of basis blades.

| File | Purpose |
| --- | --- |
| `XGaBasisBlade.cs` | Value type for a basis blade: its id (`IndexSet` of basis vector indices) and metric. Provides blade-level products (`Gp`, `Op`, `Lcp`, ...) returning signed basis blades. |
| `XGaSignedBasisBlade.cs`, `IXGaSignedBasisBlade.cs` | A basis blade times a sign +1, -1 or 0 (result of blade products). |
| `BasisBladeUtils.cs` | Sign rules that depend on the grade only: reverse, grade involution, Clifford conjugate, and grade/id conversions for small ids. |
| `BasisBladeProductUtils.cs` | Euclidean product signs (`EGpSign`, `OpSign`, `ELcpSign`, ...) and the grade filters (`OpIsNonZero`, `ELcpIsNonZero`, ...) used by all products. |
| `BasisVectorUtils.cs`, `BasisBivectorUtils.cs` | Index conversions for vectors and bivectors (e.g. linear bivector index ↔ (i, j) pair). |
| `BasisBladeData*.cs` | Lookup tables for small dimensions. |
| `*ComposerUtils.cs` | Factory extension methods. |

## Sign rules

For blades with ids A and B (as sets of indices):

* the Euclidean geometric product is `(-1)^s e_{A Δ B}` where `s` is the number of pairs
  (i ∈ A, j ∈ B) with i > j (swaps needed to sort the concatenation), and `A Δ B` is the symmetric
  difference;
* the metric geometric product multiplies this by the product of the squares of the shared basis
  vectors (`A ∩ B`), which is zero as soon as one shared vector is null.
  `XGaMetric.GpSignAndId` implements both with bit operations for ids below 64;
* the other products keep the GP term only when the grade of `A Δ B` matches their grade rule
  (see the table in the [namespace README](../README.md)).

Grade-only signs: reverse `(-1)^(k(k-1)/2)`, grade involution `(-1)^k`, Clifford conjugate
`(-1)^(k(k+1)/2)`.

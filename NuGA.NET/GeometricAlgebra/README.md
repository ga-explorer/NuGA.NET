# `NuGA.NET.GeometricAlgebra`

Sparse geometric (Clifford) algebra over an **unbounded** set of basis vectors with an
arbitrary metric signature Cl(p, q, r). Multivectors store only their non-zero terms,
so a vector in a 1000-dimensional space with three non-zero components costs three
terms, and products only visit pairs of stored terms.

## Folder map

| Folder | Contents |
| --- | --- |
| [`Basis`](Basis/README.md) | Basis blades, their ids (`IndexSet`), grades and sign rules of all products on basis blades. |
| `XGaMetric.cs` | The metric `Cl(p, q, r)` and the allocation-free product kernels `GpSignAndId` / `EGpSignAndId`. |
| [`Multivectors`](Multivectors/README.md) | Multivector types over `double`, their products and composers. |
| [`Processors`](Processors/README.md) | `XGaFloat64Processor`, the entry point of the algebra: a metric plus factories. |
| [`LinearMaps`](LinearMaps/README.md) | Outermorphisms, rotors, versors, reflectors and projectors. |
| [`Frames`](Frames/README.md), [`Subspaces`](Subspaces/README.md) | Vector frames and Gram-Schmidt; subspaces represented by blades. |
| `Spaces`, [`Spaces/Conformal`](Spaces/Conformal/README.md) | Euclidean, projective and conformal spaces. `XGaQuadraticSpaceAlgebra` gives the full algebra of any `QuadraticSpaces` metric, also one that is not diagonal, and converts subspaces, bivectors and similitudes to multivectors and back. |
| [`Calculus`](Calculus/README.md) | Derivatives of functions of multivectors, of any order, curved surfaces, and integrals. |
| [`Forms`](Forms/README.md) | Alternating and differential forms. |
| `Combinations` | Linear combinations of named multivectors, used to build expressions. |
| [`Numerical`](Numerical/README.md) | Numerical algorithms on bivectors (alignment, 4D bivector exponentials). |
| [`Structures`](Structures/README.md), `GuidedBinaryTraversal` | Legacy dense/sparse storage and the guided binary traversal product algorithm used by code generators. |
| [`Validations`](Validations/README.md) | Accuracy evaluators against 128-bit references and `QuadraticSpaces`. |
| `Euclidean2D` | A small fixed-size 2D Euclidean multivector (`Ega2Multivector`). |

## Conventions

* **Basis vectors and metric.** `XGaMetric(q, r)` (created through a processor) makes basis
  vectors `0 .. q-1` square to **-1**, `q .. q+r-1` square to **0** and every other index to **+1**.
  Examples: `XGaFloat64Processor.Euclidean` = (0, 0), `.Projective` = (0, 1) (e0² = 0),
  `.Conformal` = (1, 0) (e0² = -1, e1² = +1).
* **Basis blade ids.** A basis blade e_{i1} ∧ ... ∧ e_{ik} with i1 < ... < ik is identified by the
  `IndexSet` {i1, ..., ik}. Sets whose indices are all below 64 are stored in one `ulong`
  bit pattern; larger sets use an array of 64-bit blocks.
* **Products.** All products are defined from the geometric product (GP) of basis blades
  by grade selection, for blades A (grade a) and B (grade b):

  | Method | Product | Grade kept |
  | --- | --- | --- |
  | `Gp` | geometric product | all |
  | `Op` | outer (wedge) product | a + b |
  | `Lcp` | left contraction A ⌋ B | b - a (zero if a > b) |
  | `Rcp` | right contraction A ⌊ B | a - b (zero if b > a) |
  | `Sp` | scalar product A ∗ B | 0 |
  | `Fdp` | fat-dot product | abs(a - b) |
  | `Hip` | Hestenes inner product | abs(a - b), zero if a = 0 or b = 0 |
  | `Cp` / `Acp` | commutator (AB - BA)/2 / anti-commutator (AB + BA)/2 | |

  Every product has an `E`-prefixed **Euclidean** variant (`EGp`, `ELcp`, ...) that ignores the
  metric (all basis vectors square to +1). It is useful for coordinate manipulations,
  Euclidean norms and the Hermitian pseudo-inverse.
* **Involutions.** `Reverse` multiplies grade k by (-1)^(k(k-1)/2), `GradeInvolution` by (-1)^k and
  `CliffordConjugate` by both.
* **Norms.** `NormSquared()` is the metric A ∗ Ã (may be negative or zero); `Norm()` is
  `sqrt(|A ∗ Ã|)`; `ENorm()`/`EMagnitude()` are always the Euclidean coefficient norm.
* **Duality.** `Dual(n) = A ⌋ I⁻¹` and `UnDual(n) = A ⌋ I` with I the pseudo-scalar of the first n
  basis vectors, so `UnDual(Dual(A)) = A` in non-degenerate metrics. `EDual`/`EUnDual` use the
  Euclidean metric and are also defined for degenerate metrics.
* **Inverses.** `VersorInverse()` is Ã / (A Ã) (correct in any non-degenerate metric for versors
  and blades). `VersorHermitianInverse()` uses the
  Euclidean norm instead and only equals the true inverse in Euclidean metrics.
* **Rotors.** A rotor R acts by `R x R̃`. `CreatePureRotor(u, v)` returns the rotor taking the
  direction of u to that of v in the plane u ∧ v. Rotor factories that take vectors or angles
  (`CreatePureRotor`, `CreateEuclidean*`, `GivensRotor`) use **Euclidean** angles; in a
  non-Euclidean metric the result is not a rotation of that metric. `GivensRotor(i, j, θ)` is
  `cos(θ/2) + sin(θ/2) e_i e_j`; it maps e_i to cos θ e_i - sin θ e_j.
* **Tolerances.** Products never prune terms by magnitude: a zero coefficient is dropped, a tiny one
  is kept. Predicates named `IsNear*` take a tolerance (default `Float64Utils.DefaultTolerance` =
  1e-12) that is **absolute**, so scale your data or pass a tolerance relative to its magnitude.

## Typical use

```csharp
var ga = XGaFloat64Processor.Create(1, 0);        // Cl(n-1, 1): e0² = -1
var a = ga.Vector(1, 2, 3);                        // e0 + 2 e1 + 3 e2
var b = ga.VectorTerm(70, 2.5);                    // 2.5 e70 (sparse, any index)
var ab = a.Gp(b);                                  // geometric product
var blade = a.Op(b);                               // outer product
var proj = ga.VectorTerm(1).ProjectOn(blade.ToSubspace()); // projection on a blade

var e3 = XGaFloat64Processor.Euclidean;
var u = e3.Vector(1, 2, 3);
var rotor = u.CreatePureRotor(e3.Vector(0, 0, 1)); // rotor taking u to the direction of e2
var image = rotor.OmMap(u);                        // R u R~ = |u| e2
```

Mixed-grade results are returned as the most specific type available
(`XGaFloat64Scalar`, `XGaFloat64Vector`, ..., `XGaFloat64GradedMultivector`).

## Performance notes

* Products iterate over all pairs of stored terms (O(n₁ n₂)) and accumulate into a dictionary
  keyed by `IndexSet` in a composer. The sign and id of each pair come from
  `XGaMetric.GpSignAndId`, which is allocation-free and uses bit operations when both ids fit in
  64 bits.
* Geometric products with many pairs of terms and at most 12 basis vectors accumulate into an
  array instead (`XGaFloat64DenseGeometricProduct`).
* `GpVectorPart`, `GpBivectorPart` and `GpHigherKVectorPart` compute one grade of a geometric
  product. They are faster than selecting the grade of the full product, and rotors use them.
* Basis vectors with index ≥ 64 force the block representation of `IndexSet`, which allocates an
  array per blade id. Prefer low indices for dense work.
* `VSpaceDimensions` on multivectors scans all ids; cache it in loops.

## Tests

Reference tests live in `NuGA.NET.Tests/GeometricAlgebra`. They compare the products, involutions, duals, projections and
rotors with an independent implementation (`ReferenceAlgebra.cs`). The accuracy validations, including the comparison
with `QuadraticSpaces`, are described in `Validations/README.md`.

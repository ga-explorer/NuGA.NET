# Float64 subspaces

`XGaFloat64Subspace` represents the subspace spanned by a blade A (create it with
`blade.ToSubspace()`). It caches A⁻¹ = A / (A ∗ A) and offers:

| Operation | Formula |
| --- | --- |
| `Project(X)` | (X ⌋ A⁻¹) ⌋ A |
| `Reflect(X)` | (-1)^(x(a+1)) A X A⁻¹ (table 7.1 of *Geometric Algebra for Computer Science*) |
| `VersorProduct(X)` | A X̂ A⁻¹ |
| `Complement(X)` | X ⌋ A |
| `Contains(X)` | X - Project(X) ≈ 0, or x ∧ A ≈ 0 for vectors |

Projections use the true inverse, so they are orthogonal projections in the metric of the algebra;
the blade must be non-null (A ∗ A ≠ 0). `GetBladePseudoInverse()` gives the Euclidean
(Hermitian) pseudo-inverse for callers that need it.

`XGaFloat64VectorListOrthonormalizer` incrementally builds an orthonormal basis from a list of
vectors.

# Float64 linear maps

All maps implement `ILinFloat64UnilinearMap` (N-D) or `ILinFloat64UnilinearMap3D/4D`, whose
contract is: the matrix with columns `MapBasisVector(j)` is the map; `MapVector` multiplies by
it; `SwapsHandedness` ⇔ det < 0; `IsReflection` ⇔ orthogonal; `GetInverseMap` inverts it.
The contract is checked for every type by `LinFloat64LinearMapContractTests` (N-D) and
`LinFloat64FixedDimensionMapContractTests` (3-D/4-D).

## SpaceND

* `LinFloat64UnilinearMap`: immutable sparse matrix, column-major. `Count` (stored entries)
  and `VSpaceDimensions` are cached. `MapVector` iterates over the smaller of the stored
  columns and the vector's terms. `Map(B)` composes (this ∘ B). Determinant, inverse and the
  orthogonality checks densify the map (MathNet) and are meant for moderate n.
* `LinFloat64UnilinearMapComposer`: COO builder; `AddTerm` adds, `SubtractTerm` subtracts,
  `Times(B)` replaces A by A·B, `GetMap()` converts to the column-major map.
* `LinFloat64UnilinearMapBase`: default implementations of the contract for map classes that
  can only map vectors (rotations, reflections, scalings); derive from it for new maps.
* `Rotation/`: planar rotations (`LinFloat64PlanarRotation`), vector-to-vector rotations;
  `Composers/LinFloat64PlanarRotationSequence` applies its rotations in order.
* `Reflection/`: hyperplane reflections (x ↦ x − 2(x·n)n), axis reflections, and line
  reflections `LinFloat64VectorReflection` (x ↦ 2(x·u)u − x, det = (−1)ⁿ⁻¹).
* `Scaling/`: directional scalings x ↦ x + (f − 1)(x·u)u and their sequences.
* `LinFloat64OrthogonalLinearMapSequence.CreateFromMatrix` factors an orthogonal matrix into
  pair-wise orthogonal planar rotations and hyperplane reflections (angles are measured from the
  matrix, so either member of a complex-conjugate eigenpair works).
* `LinFloat64UnilinearMapUtils.CreateBasisToVectorRotationMap(u, k)` is the rotation taking eₖ
  to the unit vector u in the plane (eₖ, u); the transpose maps u back to eₖ.

## Space3D / Space4D

The same families with fixed-size vectors. `LinFloat64MatrixLinearMap3D/4D.Create` wraps a
`SquareMatrix3/4`. The 4-D maps compute determinants with `ComputeDeterminant()` because
`Numerical.Matrices.SquareMatrix4.Determinant` has sign errors (see the audit report).

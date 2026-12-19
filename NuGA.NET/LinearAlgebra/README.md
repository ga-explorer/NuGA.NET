# LinearAlgebra

Sparse and fixed-dimension linear algebra used by the geometric algebra code: vectors, linear
maps (matrices, rotations, reflections, scalings), angles, subspaces, frames and small tuples.
`Numerical/` (dense numerical routines: decompositions, matrix functions, quadratic spaces) is
documented and reviewed separately.

Linear algebra over `double`.

| Folder | Contents |
|---|---|
| `Vectors/SpaceND` | `LinFloat64Vector` (immutable sparse vector), `LinFloat64VectorComposer` (builder), `LinFloat64VectorTerm` |
| `Vectors/Space2D`, `Space3D`, `Space4D` | fixed-size vectors, bivectors, small multivectors, quaternions and dual quaternions |
| `LinearMaps/SpaceND` | sparse matrix `LinFloat64UnilinearMap` and its composer, rotations, reflections, scalings and their sequences, `LinFloat64UnilinearMapBase` |
| `LinearMaps/Space3D`, `Space4D` | the same map families specialized to 3-D/4-D vectors |
| `Angles` | `LinFloat64PolarAngle` (cos/sin pair in [0, 2π)), `LinFloat64DirectedAngle` (radians in [−2π, 2π]), `LinFloat64TurnAngle` (angle plus full turns), conversions |
| `SubSpaces` | lines, planes and eigen-subspaces with projection and containment tests |
| `Frames` | affine and orthonormal frames, normals and frame interpolation |
| `Tuples` | small int/bool/complex/double tuples and intervals used by the geometry code |

## Numerical notes

* Norms use a scaled two-pass algorithm (`L2NormRobust`) only when the plain sum of squares
  would overflow or underflow; otherwise one pass.
* Angles between vectors clamp the cosine to [−1, 1]; rotation planes are found with
  atan2-style formulas and re-orthogonalized, so nearly parallel and opposite vectors work.
* `LinFloat64PolarAngle.HalfAngleFromCosSin` takes the larger of cos(θ/2), sin(θ/2) from a
  square root and the other from sin θ, so it stays accurate for tiny angles.
* Many 3-D/4-D map classes expect unit direction vectors. Their public `Create` factories
  normalize their input; the private constructors assert it.
* `Vectors/Space3D/LinFloat64Vector3D` and `Space4D/LinFloat64Vector4D` index components by
  0-based index; `Space2D/LinFloat64Vector2D` indexes by basis-blade id (1 → x, 2 → y).
## Conventions

* **Indices are 0-based component indices.** Basis vector eᵢ has index i. (Some fixed-size
  generic vectors and `LinFloat64Vector2D` also expose an indexer by basis-blade id 1, 2, 4, 8;
  see the README of `Float64/` and `Generic/`.)
* **Sparse vectors** (`LinFloat64Vector`, `LinVector<T>`) store index → coefficient with no
  stored zeros. Their `VSpaceDimensions` is one more than the largest stored index; they do not
  record the dimension of the ambient space, and missing indices read as zero.
* **Sparse maps** (`LinFloat64UnilinearMap`, `LinUnilinearMap<T>`) are column-major: column j is
  the image of eⱼ. Composers store (row, column) pairs and convert on `GetMap()`.
* **Immutability.** Vectors and maps never change after construction. Composers are the
  mutable builders; `GetVector()` hands the composer's storage over and leaves it empty.
* **Linear-map contract** (`ILinFloat64UnilinearMap`, and the 3-D/4-D interfaces): every map
  agrees with the matrix whose columns are `MapBasisVector(j)`. `SwapsHandedness` means
  det < 0; `IsReflection` / `IsNearReflection` mean *orthogonal* (MᵀM = I, either sign of the
  determinant; the name is historical); `GetInverseMap` is the matrix inverse.
* **Rotations** follow the right-hand rule: a planar rotation by θ in the plane (u, v) maps u
  towards v. Quaternions are geometric-algebra rotors (see `Float64/Vectors`).
* **Tolerances** default to `Float64Utils.DefaultTolerance` (1e-12 for most "Near" predicates).

## Testing

`GeometricAlgebraFulcrumLib.UnitTests/Algebra/LinearAlgebra` compares the sparse types with a
dense reference on random data in dimensions 1 to 130 (`LinFloat64SparseReferenceTests`,
`LinGenericSparseReferenceTests`), checks every map type against its closed-form matrix
(`LinFloat64LinearMapContractTests`, `LinFloat64FixedDimensionMapContractTests`), and checks
quaternions, basis-vector rotations and the generic square matrices.

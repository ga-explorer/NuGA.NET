# LinearAlgebra

Sparse and fixed-dimension linear algebra used by the geometric algebra code: vectors, linear
maps (matrices, rotations, reflections, scalings), angles, subspaces, frames and small tuples.
Dense numerical routines (decompositions, matrix functions) are in the `Matrices` folder, and
quadratic spaces of any signature in `QuadraticSpaces`.

Linear algebra over `double`.

| Folder | Contents |
|---|---|
| `Vectors/SpaceND` | `LinFloat64Vector` (immutable sparse vector), `LinFloat64VectorComposer` (builder), `LinFloat64VectorTerm` |
| `Vectors/Space2D`, `Space3D`, `Space4D` | fixed-size vectors, bivectors, small multivectors, quaternions and dual quaternions |
| `LinearMaps/SpaceND` | sparse matrix `LinFloat64UnilinearMap` and its composer, rotations, reflections, scalings and their sequences, `LinFloat64UnilinearMapBase` |
| `LinearMaps/Space3D`, `Space4D` | the same map families specialized to 3-D/4-D vectors |
| `Angles` | `LinFloat64PolarAngle` (cos/sin pair in [0, 2π)), `LinFloat64DirectedAngle` (radians in [−2π, 2π]), `LinFloat64TurnAngle` (angle plus full turns), conversions |
| `SubSpaces` | lines, planes and eigen-subspaces with projection and containment tests |
| `Basis` | signed unit basis vectors, used as axes and as sparse terms |
| `Validations` | accuracy evaluators against 128-bit references and `QuadraticSpaces` |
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

* **Indices are 0-based component indices.** Basis vector eᵢ has index i. `LinFloat64Vector2D` is the
  exception: its indexer takes the basis-blade id (1 or 2).
* **Sparse vectors** (`LinFloat64Vector`) store index → coefficient with no
  stored zeros. Their `VSpaceDimensions` is one more than the largest stored index; they do not
  record the dimension of the ambient space, and missing indices read as zero.
* **Sparse maps** (`LinFloat64UnilinearMap`) are column-major: column j is
  the image of eⱼ. Composers store (row, column) pairs and convert on `GetMap()`.
* **Immutability.** Vectors and maps never change after construction. Composers are the
  mutable builders; `GetVector()` hands the composer's storage over and leaves it empty.
* **Linear-map contract** (`ILinFloat64UnilinearMap`, and the 3-D/4-D interfaces): every map
  agrees with the matrix whose columns are `MapBasisVector(j)`. `SwapsHandedness` means
  det < 0; `IsReflection` / `IsNearReflection` mean *orthogonal* (MᵀM = I, either sign of the
  determinant; the name is historical); `GetInverseMap` is the matrix inverse.
* **Rotations** follow the right-hand rule: a planar rotation by θ in the plane (u, v) maps u
  towards v. Quaternions are geometric-algebra rotors (see `Vectors/README.md`).
* **Tolerances** default to `Float64Utils.DefaultTolerance` (1e-12 for most "Near" predicates).

## Testing

`NuGA.NET.Tests/LinearAlgebra` checks every map type against its closed-form matrix, the vectors, the small matrices and
the index sets. The accuracy validations, including the comparison with `QuadraticSpaces`, are described in
`Validations/README.md`.

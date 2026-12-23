# Float64 vectors

## SpaceND: sparse vectors of any dimension

`LinFloat64Vector` is an immutable map index → coefficient. Invariants: no zeros, no NaN,
non-negative indices, `EmptyDictionary`/`SingleItemDictionary` for 0/1 terms. Create vectors
with `LinFloat64Vector.Create(...)`, `ToLinVector()` on an array or a MathNet vector (the input is copied) or build them
term by term with `LinFloat64VectorComposer` and `GetVector()` (no copy; the composer is left
empty). Binary operations are O(nnz) and never depend on the ambient dimension.

## Space2D / Space3D / Space4D

Value-type vectors (`LinFloat64Vector2D/3D/4D`) with the usual Euclidean operations, plus the
small exterior algebras of 2-D and 3-D (scalar, vector, bivector, trivector, multivector).

### Quaternions (`Space3D/LinFloat64Quaternion`)

* Stored as (w, x, y, z); the imaginary part is the bivector part of a geometric-algebra rotor.
* `CreateFromAxisAngle(n, θ)` = (cos θ/2, −sin θ/2·n). `RotateVector` rotates by θ about n
  using the right-hand rule, in agreement with Rodrigues' formula; q and −q are the same rotation.
* `GetAngleAndBivector` / `GetAngleAndNormal` return θ ∈ [0, 2π) via atan2 of the bivector norm
  and the scalar: exact near 0 and π, and the identity gives θ = 0 with a zero bivector.
* `CreateFromRotationMatrix(SquareMatrix3)` is double precision (Shepperd's method); the
  `Matrix4x4` overload is single precision (≈1e-7).
* `ToRotationVector()` has length θ/2π (a fraction of a full turn), not θ.
* `Slerp` takes the shorter arc and falls back to normalized lerp for nearly equal inputs.

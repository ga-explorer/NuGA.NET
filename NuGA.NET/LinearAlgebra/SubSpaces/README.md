# Float64 subspaces

`ILinFloat64Subspace` describes a subspace by an orthonormal basis: null, line, plane, and
`LinFloat64SimpleEigenSubspace` (the line or plane of one eigenvalue of a real matrix).

* `VSpaceDimensions` is the ambient dimension needed by the basis vectors; `SubspaceDimensions`
  is the dimension of the subspace itself.
* `NearContains(vector)` tests the residual of the orthogonal projection;
  `NearContains(subspace)` requires `SubspaceDimensions` ≤ this one and every basis vector of the
  other subspace to be contained.
* For a real eigenvalue the eigen-subspace uses the larger of the real and imaginary parts of the
  complex eigenvector, which is robust to the arbitrary phase the eigen-solver may return.

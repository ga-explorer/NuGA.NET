# Float64 frames

A frame is an ordered list of vectors with optional specifications (linearly independent,
orthogonal, orthonormal, ...).

* `XGaFloat64VectorFrame`, `XGaFloat64VectorFrameFixed`, `XGaFloat64VectorFrameSpecs`: general
  vector frames and their validation.
* `XGaFloat64BasisVectorFrame`, `XGaFloat64BasisKVectorFrame`, `XGaFloat64BasisMultivectorFrame`:
  frames made of basis elements.
* `XGaFloat64GramSchmidtFrame`: orthonormal frame computed with a Householder QR decomposition
  (MathNet), together with the norms of the successive orthogonal components (curvatures) and
  Darboux bivectors. Accepts sparse vectors with any indices.

Gram-Schmidt on lists of vectors is available as `ApplyGramSchmidt` (blade based, numerically
normalized at every step) and `ApplyGramSchmidtByProjections` (modified Gram-Schmidt) in
`XGaFloat64VectorUtils`. Linearly dependent inputs are skipped using a test relative to the input
magnitude.

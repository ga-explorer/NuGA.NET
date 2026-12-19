# Float64 processors

`XGaFloat64Processor` is the entry point of the Float64 algebra. It is an `XGaMetric` (signature
q negative, r zero basis vectors) plus factories:

* `Create(q, r)` returns the shared instance for (0, 0), (0, 1) and (1, 0) and a new processor otherwise; `Euclidean`, `Projective` (e0² = 0) and `Conformal`
  (e0² = -1) are ready-made instances (`XGaFloat64EuclideanProcessor`, `XGaFloat64ProjectiveProcessor`,
  `XGaFloat64ConformalProcessor`).
* `*MultivectorOperations.cs`: scalars, vectors, bivectors, k-vectors, pseudo-scalars, basis blades.
* `*ComposerUtils.cs`: `CreateKVectorComposer`, `CreateMultivectorComposer`, ...
* `*LinearMapOperations.cs`, `*FrameOperations.cs`, `*SubspaceOperations.cs`: rotors (including
  `GivensRotor`), reflectors, frames and subspaces.
* `*RandomOperations.cs`: random elements.

The conformal processor uses `En = e0` (squares to -1), `Ep = e1`, `Eo = (e0 + e1)/2` and
`Ei = e0 - e1`, so `Eo · Ei = -1`.

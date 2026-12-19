# Float64 linear maps

| Folder / file | Contents |
| --- | --- |
| `IXGaFloat64UnilinearMap`, `XGaFloat64*UnilinearMap` | General linear maps on multivectors: computed (from a function), stored (per basis blade images), diagonal and identity. |
| `Outermorphisms` | Outermorphisms f(a ∧ b) = f(a) ∧ f(b) built from vector maps (`ColumnsToOutermorphism`, `XGaFloat64LinearMapOutermorphism`), sequences, and the musical automorphism of the conformal space. |
| `Rotors` | Rotors R (R R̃ = 1) acting by R x R̃: `XGaFloat64PureRotor` (exponential of a 2-blade), `XGaFloat64Rotor` (general even versor), scaling rotors, rotor sequences, 2D Euclidean scaling rotors, and `XGaFloat64RotorUtils`. |
| `Versors` | Versors (products of invertible vectors) acting by the twisted sandwich V x̂ V⁻¹. A pure versor (single vector v) maps x to -v x v⁻¹, the reflection in the hyperplane orthogonal to v. |
| `Reflectors` | `XGaFloat64PureReflector` maps x to v x v⁻¹, the reflection in the line of v (note the sign difference with pure versors). |
| `Projectors` | Projection onto a blade, (x ⌋ A⁻¹) ⌋ A. |

## Rotor construction

`XGaFloat64RotorUtils.GetEuclideanRotationHalfAngleAndPlane(u, v)` is the single numerical kernel
used by every "rotor from two vectors" factory. It computes the angle with
`atan2(|v ∧ u|, v · u)` on unit vectors (accurate for tiny angles and near π), uses the identity
when the vectors are parallel, and picks a well-conditioned rotation plane through a normal vector
when they are anti-parallel. The angles are Euclidean even when the processor metric is not.

`IsValid()` on rotors and versors checks R R̃ ≈ 1 (or ≈ ±1 for pure versors) with a tolerance and
that the grades are even (rotors) or a single vector (pure versors).

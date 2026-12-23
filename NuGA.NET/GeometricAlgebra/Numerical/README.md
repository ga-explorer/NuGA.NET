# Numerical algorithms

The bivector algorithms are in the folder `Bivectors`, and the last file is in this folder.

| File | Contents |
| --- | --- |
| `XGaFloat64BivectorAlignment.cs`, `LinFloat64BivectorAlignment.cs` | 4D bivector alignment: computes two simple rotors (and their composite) that rotate one bivector onto another, in GA and matrix form. |
| `BivectorAlignment4D.cs` | The shared algorithm of the two classes above: splits a bivector into self-dual and anti-self-dual parts, so the result is accurate for nearly equal and nearly opposite bivectors. |
| `Cl400BivectorExp.cs` | Closed-form exponential of a general bivector of the 4D Euclidean algebra Cl(4, 0) through its decomposition into two orthogonal simple bivectors. |
| `Bivector4DGeodesicRotation.cs` | Experimental 4D helpers (`Bivector`, `SimpleRotation`, `GeodesicRotationComposer`) for interpolating rotations; the `Bivector` type normalizes itself on construction. |
| `NumericalGeometricAlgebraUtils.cs` | Conversions between orthogonal matrices and versors, and random vectors. |

These are self-contained numerical utilities and are not used by the core algebra.

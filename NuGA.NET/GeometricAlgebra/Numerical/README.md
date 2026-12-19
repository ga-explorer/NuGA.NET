# Numerical bivector algorithms

| File | Contents |
| --- | --- |
| `XGaFloat64BivectorAlignment.cs`, `LinFloat64BivectorAlignment.cs` | 4D bivector alignment: computes two simple rotors (and their composite) that rotate one bivector onto another, in GA and matrix form. |
| `Cl400BivectorExp.cs` | Closed-form exponential of a general bivector of the 4D Euclidean algebra Cl(4, 0) through its decomposition into two orthogonal simple bivectors. |
| `Bivector4DGeodesicRotation.cs` | Experimental 4D helpers (`Bivector`, `SimpleRotation`, `GeodesicRotationComposer`) for interpolating rotations; the `Bivector` type normalizes itself on construction. |

These are self-contained numerical utilities and are not used by the core algebra.

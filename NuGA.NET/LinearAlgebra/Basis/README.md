# Basis

`LinBasisVector` is a signed unit basis vector ±eᵢ (or zero). It is used

* as a lightweight term when building sparse vectors (`ToVectorTerm`, composer `SetTerm`),
* as an axis in 3-D/4-D code (`Px`, `Nx`, `Py`, `Ny`, `Pz`, `Nz`, `Pw`, `Nw`), and
* to build axis-aligned rotations (`VectorToVectorRotationQuaternion`, `RotationAxisAngleToQuaternion`).

`Index` is the 0-based component index; `Sign` is ±1. `ShiftIndex(offset, n)` shifts the index
cyclically modulo n (negative offsets wrap). `LinBasisVectorPair3D` is an ordered pair of axes.

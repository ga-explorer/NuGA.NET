# Accuracy validations of LinearAlgebra

These evaluators use the harness of `QuadraticSpaces/Validations`: random problems, a reference solution in 128-bit
arithmetic, and a paired sign test between the implementations. Errors are printed in units of κ·eps, where κ is the
measured condition number of each problem. The inputs include nearly equal and nearly opposite vectors, vectors scaled by
1e±6, tiny angles and angles close to π.

| Evaluator | Compared implementations | Operations |
| --- | --- | --- |
| `LinearMapAccuracyEvaluator(n)` | `LinFloat64Vector` and the n-D maps, `EuclideanQuadraticSpace` | products, distances and angles, projections on lines and planes, directional scaling, reflections, rotations and their sequences, factorisation of orthogonal matrices |
| `FixedSizeVectorAccuracyEvaluator(2, 3 or 4)` | the 2D, 3D or 4D vectors, `LinFloat64Vector`, `EuclideanQuadraticSpace` | norms, distances, angles, projections, rejections, reflections |
| `Rotation3DAccuracyEvaluator` | quaternions and 3D rotations, `EuclideanQuadraticSpace` | cross product, volume, rotation, composition, inverse, matrices, rotation vectors, interpolation |
| `SpatialGeometryAccuracyEvaluator` | LinearAlgebra against the reference only | angles, spherical coordinates, dual quaternions (rigid motions, screw interpolation, lines and planes) |

`VectorProblemAccuracyEvaluator` holds the random problems and the reference formulas shared by all of them.

```csharp
LinearMapAccuracyEvaluator.RunFullBenchmarks([2, 3, 4, 8], trials: 100);
FixedSizeVectorAccuracyEvaluator.RunFullBenchmarks([2, 3, 4], trials: 100);
Rotation3DAccuracyEvaluator.RunFullBenchmarks(trials: 100);
SpatialGeometryAccuracyEvaluator.RunFullBenchmarks(trials: 100);
```

`NuGA.NET.Tests/LinearAlgebra/ValidationTests.cs` runs all of them with a few trials and fails if LinearAlgebra has a
defect. The error of "Factor a rotation into planar rotations" grows slowly with n (about 4 eps at n = 4 and 12 eps at
n = 10), as expected from an eigenvalue algorithm, so it can be listed as a candidate for n ≥ 10.

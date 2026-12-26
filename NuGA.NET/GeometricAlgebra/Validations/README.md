# Accuracy validations of GeometricAlgebra

These evaluators use the harness of `QuadraticSpaces/Validations` (`AccuracyEvaluatorBase`, `AccuracyHarness`): random
problems, several difficult families of inputs (strata), a reference solution in 128-bit arithmetic, and a paired sign
test between the implementations. Errors are printed in units of κ·eps, where κ is the measured condition number of
each problem. An operation is reported as a defect when it fails, or when its 95th percentile exceeds 10 κ·eps.

| Evaluator | Compared implementations | Operations |
| --- | --- | --- |
| `GeometricAlgebraAccuracyEvaluator` | GeometricAlgebra, `CanonicalQuadraticSpace`, and `EuclideanQuadraticSpace` in Euclidean metrics | vectors, blades and their products, duals, projections, reflections, versors, bivectors and rotors, outermorphisms, orthogonal matrices, in the metrics listed by `Signatures(n)` |
| `ConformalAccuracyEvaluator` | `XGaFloat64ConformalSpace`, `CanonicalCGaGeometricSpace` and `WittCGaGeometricSpace` | points, spheres and hyperplanes, from encoded elements and through given points |
| `MultivectorAccuracyEvaluator` | graded and uniform storage | operations without a counterpart in QuadraticSpaces: products of general multivectors, involutions, norms, exponential, inverse, blade factors, scaling rotors |
| `MultivectorCalculusAccuracyEvaluator` | the derivatives of `XGaFloat64Calculus` | differentials of the products, norms, inverse, exponential, versor maps, and the operators |

`Float128Algebra` is the reference: a small dense geometric algebra over a diagonal metric with 128-bit scalars, which
shares no code with `Multivectors/`.

```csharp
GeometricAlgebraAccuracyEvaluator.RunFullBenchmarks([2, 3, 4, 5], trials: 100);
ConformalAccuracyEvaluator.RunFullBenchmarks([2, 3], trials: 100);
MultivectorAccuracyEvaluator.RunFullBenchmarks([2, 3, 4], trials: 100);
MultivectorCalculusAccuracyEvaluator.RunFullBenchmarks([2, 3, 4], trials: 100);

// Look at one problem in detail
new GeometricAlgebraAccuracyEvaluator(4, 1, 0, 100).ReplayTrial("Left contraction", 12);
```

`NuGA.NET.Tests/GeometricAlgebra/ValidationTests.cs` runs all of them with a few trials and fails if GeometricAlgebra has
a defect. The conformal validation also fails for a defect of the QuadraticSpaces classes. In the other validations,
findings about QuadraticSpaces are printed, but do not fail the tests.

## Reading the results

* Two results are measured against the size of the intermediate terms, because that error is inherent to the
  representation: a versor multiplied out in an indefinite metric (coefficients cancel when a factor is almost null),
  and conformal spheres (a null vector stores (|x|² ± 1)/2). The code comments give the exact scales.
* "Rotate one vector to another" is written for QuadraticSpaces with two reflections, the second in the bisector of the
  two directions. This loses accuracy for nearly opposite vectors in the plane. It is a property of that formulation,
  not of the QuadraticSpaces classes.

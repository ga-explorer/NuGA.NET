# Derivatives by vectors, bivectors, blades and similitudes

`space.GetCalculus()` differentiates functions of the objects of a quadratic space, for all five families of spaces. The
first derivatives are exact up to rounding, and the cost is polynomial in the dimension.

```csharp
var space = EuclideanQuadraticSpace.Euclidean(3);
var calculus = space.GetCalculus();
var p = DenseVector.OfArray([1, 2, 3]);
var plane = space.Subspace([DenseVector.OfArray([1, 0, 0]), DenseVector.OfArray([0, 1, 0])]);
var spin = space.BivectorFromOuterProduct(DenseVector.OfArray([1, 0, 0]), DenseVector.OfArray([0, 0, 1]));

// The image of a point under exp(B), and its derivative when B changes.
var velocity = calculus.Differential(b => b.Exp().MapVector(p), spin * 0.5, spin);

// A function of two variables: the projection of a moving point on a moving plane.
var variable = calculus.Variable(plane).And(calculus.Variable(p));
var tilt = calculus.Rate(plane, 0, DenseMatrix.OfArray(new double[,] { { 0, 0 }, { 0, 0 }, { 1, 0 } }));
var shadow = variable.Differential(v => v.Item1.ProjectVector(v.Item2), (tilt, DenseVector.OfArray([0, 1, 0])));

// The gradient with respect to a blade.
var gradient = calculus.Variable(plane).Gradient(u => u.ProjectVector(p).NormSquared());

// The shortest path between two planes, and the point in the middle of it.
var other = space.Subspace([DenseVector.OfArray([1, 0, 0]), DenseVector.OfArray([0, 1, 1])]);
var direction = calculus.GeodesicLogarithm(plane, other);
var middle = calculus.GeodesicExponential(plane, direction * 0.5);

// How the distance of the planes changes when the first one tilts. It is the root of the mean of the squared principal angles.
var distanceRate = calculus.Variable(plane).Differential(u => u.GetGeodesicDistance(other), tilt);

// A condition number of 10^k means that the logarithm can lose about k digits.
var condition = calculus.LogarithmCondition((spin * 3).Exp());
```

| Variable or result | Its derivative |
| --- | --- |
| Vector | A vector |
| Bivector | A bivector |
| Blade w·q₁∧…∧q_k | `QuadraticSubspaceRate`: the relative rate of the weight, and the rate of the basis, orthogonal to the blade |
| Similitude s·R | `QuadraticSimilitudeRate`: the relative rate of the scale, and the skew matrix of the angular velocity |

* `calculus.Variable(x)` has `Differential`, `Jacobian`, `Gradient`, `SecondDifferential`, `MixedDifferential`, and `And` for
  functions of several variables. `calculus` itself has `Differential`, `Divergence`, `Curl` and `FiniteDifference`.
* The function receives a tangent (`VectorTangent`, `BivectorTangent`, `SubspaceTangent`, `SimilitudeTangent`). Its methods
  have the names of the library methods. Fixed objects can be arguments; to call a method on a fixed object `m`, write
  `x.Constant(m)`, where `x` is any tangent.
* Where a derivative does not exist, an exception says why. Examples are a join whose dimension is about to change, the
  logarithm at a half turn, and a single principal angle when two angles are equal.
* Second derivatives are extrapolated differences of exact first derivatives, with an error estimate. About 10 digits are
  correct.
* `FiniteDifference` is for functions that cannot use the tangent types. It also returns an error estimate.
* `GeodesicLogarithm`, `GeodesicExponential`, `TangentBivector`, `ParallelTransport` and `SectionalCurvature` treat the
  blades of one grade as points of a curved space (the Grassmannian). They need a positive definite metric, and they
  accept tangents too. `SubspaceTangent` has `Slerp`, `GetGeodesicDistance` and `GetKarcherMean`.
* `ExponentialCondition` and `LogarithmCondition` say how many digits the exponential and the logarithm can lose.
  `ExponentialAdjoint` and `LogarithmAdjoint` are the adjoint derivatives.
* `XGaQuadraticSpaceAlgebra.FromSubspaceRate` converts the derivative of a blade to a k-vector.

The methods of the conformal and projective spaces also accept tangents: see `Geometry/Calculus`. Fits to measured data are
in `Estimation`.

The Math Guide of NuGApy derives the rules, in the chapter "Geometric calculus".
`Validations/Calculus/SpaceCalculusAccuracyEvaluator.cs` compares every rule with a 128-bit reference that knows no
derivative rules.

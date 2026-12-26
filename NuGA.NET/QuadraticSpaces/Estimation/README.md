# Fits to measured data

`TransformationFit` finds the motor, similarity or conformal map that moves measured objects to their targets.
`FittedObjects` finds the best flat, round or subspace for data points, and its derivatives by the data.

```csharp
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

var pga = PGaGeometricSpace.Create(3);
RealVector[] points = [DenseVector.OfArray([0, 0, 0]), DenseVector.OfArray([1, 0, 0]), DenseVector.OfArray([0, 2, 0]), DenseVector.OfArray([0, 0, 3])];
RealVector[] measured = [DenseVector.OfArray([1, 0, 0]), DenseVector.OfArray([1, 1, 0.01]), DenseVector.OfArray([-1, 0, 0]), DenseVector.OfArray([1, 0, 3])];

// The motor that moves the points nearest to their measured places.
var fit = TransformationFit.Create(pga).FitPoints(points, measured);
var motion = pga.DecodeMotion(fit.Transformation);

// The same fit with an error function of your own.
var own = TransformationFit.Create(pga).FitFunction(versor => points.Zip(measured,
    (p, q) => pga.DecodePoint(versor.MapSubspace(pga.Point(p))) - q));

// The best plane through points, and its rates when the last point moves up.
RealVector[] corners = [DenseVector.OfArray([0, 0, 0]), DenseVector.OfArray([1, 0, 0]), DenseVector.OfArray([0, 1, 0]), DenseVector.OfArray([1, 1, 0])];
RealVector[] rates = [new DenseVector(3), new DenseVector(3), new DenseVector(3), DenseVector.OfArray([0, 0, 1])];
var plane = FittedObjects.FitFlat(FittedObjects.WithRates(corners, rates), 2);
var centerRate = plane.Center.Derivative();
```

| Method of `TransformationFit` | Residuals |
| --- | --- |
| `FitPoints` | Differences of the points. |
| `FitPointsToPlanes` | Signed distances from the planes. |
| `FitLines`, `FitPlanes` | Differences of position and of direction. |
| `FitSpheres` | Differences of the centres and of the radii. |
| `FitFunction` | The numbers or vectors that your function returns. |

* `TransformationGroup` is `Translation`, `Rotation` (about the origin), `Rigid`, `Similarity` or `Conformal`. A
  `PGaGeometricSpace` has the first three.
* The Levenberg-Marquardt method multiplies the versor by the exponential of a small bivector, so the result is always a
  valid versor.
* A fit that does not converge returns its best result with `IsConverged` false. It throws no exception.
* The fits of points in all groups except `Conformal` use the known closed forms. Other fits are iterations, and they can end
  in a local minimum that is not the best one, above all with few and noisy points. Pass a `start` if you know one, or a larger
  `startCount`.
* `FitFlat`, `FitRound` and `GetPrincipalSubspace` accept plain points, or points with rates from `FittedObjects.WithRates` or
  `WithAllRates`. If the best object is not unique, for example the best line through the corners of a square, they throw an
  exception.
* `WithPrior` adds an uncertain transformation that is known before the fit. Its error counts in standard deviations, so the
  weights of the objects must be the inverse variances of their coordinates:

  ```csharp
  var poses = MotorStates.Create(pga);
  var start = poses.CreateGaussian(poses.Exp(new DenseVector(6)), poses.GetCovariance(1, 0.7));
  var fit = TransformationFit.Create(pga).WithPrior(start);
  ```

* `LeastSquares.Minimize` is the solver for problems of your own.

The Math Guide of NuGApy explains the methods, in the section "Fits with derivatives".

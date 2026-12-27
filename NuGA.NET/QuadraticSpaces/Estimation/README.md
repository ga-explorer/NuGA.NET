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

## Linear maps, homographies and cameras

`ProjectiveMapFit` and `OutermorphismFit` find maps that are not motions. The data of this example are simulated.

```csharp
var space = PGaGeometricSpace.Create(3);
var image = PGaGeometricSpace.Create(2);
var calibration = DenseMatrix.OfArray(new double[,] { { 800, 0, 320 }, { 0, 800, 240 }, { 0, 0, 1 } });
var original = space.PinholeCamera(calibration, translation: DenseVector.OfArray([0.1, -0.2, 6]));

// The corners and the face centres of a cube, seen with whole pixels. One corner has a wrong match.
double[] signs = [-1, 1];
var corners = from x in signs from y in signs from z in signs select DenseVector.OfArray([x, y, z]);
var faces = from s in signs from axis in Enumerable.Range(0, 3) select DenseVector.Create(3, i => i == axis ? s : 0);
RealVector[] points = [.. corners, .. faces];
var seen = points.Select(p => original.MapPoint(p).PointwiseRound()).ToArray();
seen[3] += DenseVector.OfArray([40, -25]);

var fit = new ProjectiveMapFit(space, image, options: new MapFitOptions(Loss: new StudentTLoss())).Fit(points, seen);
var (k, rotation, translation) = fit.Map.GetCameraParameters();      // focal lengths of 801.1 and 800.4 pixels
var weight = fit.Weights[3];                                         // 0.00025
var deviation = fit.StandardDeviation;                               // 0.31 pixels
var uncertainty = fit.GetPointCovariance(new DenseVector(3));        // of the image of the origin
```

| Member | Purpose |
| --- | --- |
| `new ProjectiveMapFit(inputSpace, outputSpace, isAffine, options)` | A homography if both spaces have the same dimension, a camera if the output space has one dimension less, or an affine map between any two spaces. |
| `Fit(source, target, weights)`, `Fit(source, target, sourceLines, targetLines, weights, lineWeights)` | The map for points, or for points and lines. Two points give each line, and the measured points of a line need not be the images of the given ones. |
| `OutermorphismFit.Fit(inputSpace, outputSpace, source, target, weights, options)` | A linear map between two quadratic spaces. |
| `MapFitOptions` | The loss, a known standard deviation, and the limits of the iteration. |
| `MapFitResult` | `Map`, `Matrix`, `Covariance` of the numbers of the matrix by rows, `GetPointCovariance(point)`, `Residuals`, `LineResiduals`, `Weights` of the loss, `StandardDeviation`, `Error`, `IsConverged` and `Iterations`. |

* The errors are distances in the output space. The matrix of a homography or a camera has the norm 1.
* With a loss, such as `new StudentTLoss()`, a wrong measurement gets a weight near 0. The fit then starts from small sets of
  the data and takes the best one.
* If the data do not determine the map, for example a camera from points of one plane, the fit throws.
* The covariance is a linear approximation for small errors. With a loss it is less exact.

The Math Guide of NuGApy explains the first methods, in the section "Fits with derivatives". The fits of maps are in both Math Guides, in the
section "Fits of linear maps, homographies and cameras".

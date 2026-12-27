# Kalman filters

A filter estimates a state from measurements with errors, together with the covariance of the estimate. The state can be a
vector, a motor, an extended pose, a subspace with its velocity, or a circle or sphere. The covariance belongs to the
coordinates of small changes. For a motor these are bivectors, so every estimate is again a motor.

```csharp
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

// A body with an uncertain pose. The standard deviations are 1 for the position and 0.7 rad for the angles.
var poses = MotorStates.Create(PGaGeometricSpace.Create(3));
var start = poses.CreateGaussian(poses.Exp(new DenseVector(6)), poses.GetCovariance(1, 0.7));
var filter = MotorFilter.Create(start, gate: 0.999);

// Known points of the world, and where the body sees them. Its position is (1, 0, 0).
RealVector[] marks = [DenseVector.OfArray([4, 0, 0]), DenseVector.OfArray([0, 5, 0]), DenseVector.OfArray([0, 0, 3])];
RealVector[] seen = [DenseVector.OfArray([3, 0, 0]), DenseVector.OfArray([-1, 5, 0]), DenseVector.OfArray([-1, 0, 3])];
filter.Update(filter.Measurements.Points(marks, seen, Covariance.FromVariance(3, 0.01)));

// The body moves by 0.5 along its x axis. Then a wrong measurement comes.
var velocity = new RigidVelocity(DenseVector.OfArray([0.5, 0, 0]), new DenseMatrix(3, 3));
filter.PredictVelocity(velocity, 1, poses.GetCovariance(0.02, 0.02));
var isUsed = filter.Update(filter.Measurements.Points([marks[0]], [DenseVector.OfArray([9, 0, 0])], Covariance.FromVariance(3, 0.01))).IsAccepted;

var position = poses.Decode(filter.Mean).Translation;
var deviations = filter.Covariance.Deviations;
var path = filter.Smooth();
```

| Class | State |
| --- | --- |
| `LinearKalmanFilter` | A vector with linear functions. Exact measurements, singular noise and an unknown start are allowed. |
| `MotorFilter` | A versor of PGA or CGA for a rotation, a rigid motion or a similarity. |
| `InertialFilter` | Rotation, velocity, position, landmarks, and the constant errors of an inertial sensor. |
| `SubspaceMotionFilter` | A subspace that turns, and its velocity. The metric must be positive definite. |
| `RoundFilter` | A pair of points, a circle or a sphere. |
| `KalmanFilter` | Any `StateSpace`, also several states together (`ProductStates`), with your own functions. |
| `SymmetricKalmanFilter` in `SymmetryOperators.Filtering` | A vector of a linear system that commutes with a group. It is split into small filters. |
| `PolyphaseTracker` in the same namespace | The phasors of the sequences and harmonics of a polyphase signal, and its frequencies if they are unknown. |
| `RotatingFrameFilter` in the same namespace | A vector of a system that is constant in a turning frame, such as a salient machine. |

All filters have `Predict`, `Update` and `Smooth`. `Gaussian<TValue, TTangent>` is an uncertain object. It can be mapped by a
function, composed, inverted, sampled and combined with another estimate. `GetBestLinearPart` splits a function of it into a
matrix and a distortion that is not correlated with the state.

## Update modes

| `UpdateMode` | Meaning |
| --- | --- |
| `Iterated` | The most probable state, with several steps. This is the default. |
| `SingleStep` | One step, the extended Kalman filter. |
| `Invariant` | One step with a derivative that does not depend on the estimate. Not every measurement allows it. |
| `Unscented` | Sample states in place of a derivative. |
| `Quadrature` | Many more sample states, `QuadratureOrder` in each direction (5). It is accurate for functions with strong bends, such as saturation, but only fast for at most three or four coordinates. |

If the first estimate is good, all modes are similar. For a first attitude with an error of 40° about each axis, and four
points at the distance 3 to 5, the mean error after the first measurement was 1.7° for `Iterated`, 20° for `SingleStep` and
`Invariant`, and 29° for `Unscented`.

## Camera measurements

`MotorMeasurements.CameraPoints` and `CameraLines` compare the images of known points and lines with measured ones, so that a
`MotorFilter` finds the pose of a camera. The camera is a `PGaProjectiveMap`. A measured line is given by two of its points, which
need not be the images of special points. Both work with robust losses. The README of
[Outermorphisms](../Outermorphisms/README.md) has an example.

## Wrong measurements and unknown noise

A robust loss gives a wrong measurement a small weight. Each object of a measurement, such as one marker, has its own weight.
`NoiseEstimate` takes the place of a noise covariance, and the filter changes it with each measurement.

```csharp
// Eight measured positions of a body at rest. The two sensors have errors of 0.1, and one value is wrong.
double[,] values = { { 5.1, 4.9 }, { 5.0, 5.1 }, { 4.9, 5.0 }, { 5.1, 9.0 }, { 5.0, 4.9 }, { 4.9, 5.1 }, { 5.1, 5.0 }, { 5.0, 4.9 } };
var both = DenseMatrix.OfArray(new double[,] { { 1 }, { 1 } });
var known = new LinearKalmanFilter(new DenseVector(1), Covariance.UnknownIn(1));
foreach (var row in DenseMatrix.OfArray(values).EnumerateRows())
{
    // With the group size 1, each sensor has its own weight.
    var weights = known.Update(row, both, Covariance.FromVariance(2, 0.01), loss: new StudentTLoss(), groupSize: 1).Weights;
}

// If the noise is not known, an estimate takes its place. It learns from each measurement.
var noise = new NoiseEstimate(DenseMatrix.CreateIdentity(2), NoiseStructure.Scale);
LinearKalmanFilter Run()
{
    var filter = new LinearKalmanFilter(new DenseVector(1), Covariance.UnknownIn(1));
    foreach (var row in DenseMatrix.OfArray(values).EnumerateRows()) filter.Update(row, both, noise, loss: new StudentTLoss(), groupSize: 1);

    return filter;
}

// For recorded data, this finds the noise with the largest likelihood.
var fit = NoiseFit.Find(Run, [noise]);
var deviation = Math.Sqrt(noise.Matrix[0, 0]);
```

| Class | Use |
| --- | --- |
| `HuberLoss` | Limits the influence of a wrong measurement. For rare wrong values. |
| `StudentTLoss` | A very distant measurement has almost no influence. For many wrong values. The noise is then the scale matrix of the errors. |
| `NoiseEstimate` | A full matrix, a diagonal one, one factor (`NoiseStructure`), or a matrix that commutes with a group. `memory` lets it follow a slow change. |
| `NoiseFit.Find` | The noise with the largest likelihood for recorded data. `VarianceDeviations` says how well the data determine it. |

In a test with four markers, of which 10% were wrong, the errors of the position were 0.115 without protection, 0.039 with a
gate, 0.021 with `HuberLoss` and 0.014 with `StudentTLoss`. Without wrong markers they were 0.012 to 0.013.

- The errors of different groups must be independent. A gate and a loss together are not allowed.
- `LinearKalmanFilter` cannot recognise a wrong value before the state is known. `KalmanFilter.Smooth` finds new weights.
- A first guess of the noise that is much too small needs many measurements to grow. Start with a value that is too large.
- `SymmetricKalmanFilter` and `RotatingFrameFilter` need known noise. `PolyphaseTracker` with unknown frequencies estimates it only
  with `NoiseFit.Find`.

## Analysis of a linear filter

A covariance P is also a blade: the subspace of the vectors (P·y, y). An exact state and an unknown state are ordinary blades
too. `FilterStep` maps such blades and finds the steady state.

```csharp
// A position and a velocity. The position is measured.
var f = DenseMatrix.OfArray(new[,] { { 1, 0.1 }, { 0, 1 } });
var h = DenseMatrix.OfArray(new double[,] { { 1, 0 } });
var noise = new Covariance(DenseMatrix.OfArray(new[,] { { 0 }, { 0.05 } }));
var step = new FilterStep(f, noise, h, Covariance.FromVariance(1, 0.01));
var steady = step.GetSteadyState();

// The same covariance after many steps from an unknown start.
var later = CovarianceBlades.FromBlade(step.Apply(Covariance.UnknownIn(2).ToBlade(), 200));
var distance = CovarianceBlades.GetDistance(steady.Prediction, later);

// A measured velocity does not show the position.
var hidden = CovarianceBlades.GetObservability(f, DenseMatrix.OfArray(new double[,] { { 0, 1 } })).Missing;
```

## Is the covariance right?

`Consistency.Simulate` runs a filter many times with random data and compares its errors with its covariance.
`FilterEvaluator` in `Validations/Filtering` does this for the filters of this folder, and compares the linear filter with
solutions in 128-bit arithmetic.

## Limits

- A Gaussian has one maximum. If the measurements allow several separate poses, the filter can choose a wrong one.
- The variances of a noise are variances. Use `Covariance.FromDeviations` for standard deviations.
- There are no particle filters, H-infinity filters, sparse solvers for large maps, or filters in continuous time.

The Math Guide of NuGApy explains the theory in its chapter on Kalman filters.

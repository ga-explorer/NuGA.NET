using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Subspaces;
using Xunit;
using static NuGA.NET.Tests.Filtering.FilterTesting;

namespace NuGA.NET.Tests.Filtering;

using MotorGaussian = Gaussian<CanonicalSimilitude, SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>>;
using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The filter for poses: its measurements, update modes, predictions and smoother.</summary>
public class MotorFilterTests
{
    private const double Noise = 0.05;

    /// <summary>All ready measurements of random objects with random errors.</summary>
    private static IEnumerable<(string Name, StateMeasurement<TSim, SimilitudeTangent<TSub, TBiv, TSim>> Measurement)> GetMeasurements<TSub, TBiv, TSim>(
        MotorStates<TSub, TBiv, TSim> s, TSim x, Random random) where TSub : class where TBiv : class where TSim : class
    {
        var m = new MotorMeasurements<TSub, TBiv, TSim>(s);
        const int n = 4;
        RealVector[] Rows(double scale) => Enumerable.Range(0, n).Select(_ => random.Vector(3, scale)).ToArray();
        double[] Numbers(double scale) => random.Vector(n, scale).ToArray();
        static Covariance R(int k) => Covariance.FromVariance(k, Noise * Noise);

        var world = s.Decode(x);
        var r = world.Rotation.Transpose();
        var body = new EuclideanMotion(r, -(r * world.Translation) / world.ScalingFactor, 1 / world.ScalingFactor);
        foreach (var frame in new[] { Frame.Body, Frame.World })
        {
            var map = frame == Frame.World ? world : body;
            var (p, d, a) = (Rows(1), Rows(1).Select(v => v / v.L2Norm()).ToArray(), Numbers(1));
            var (y, u) = (p.Select(map.MapPoint).ToArray(), d.Select(v => map.Rotation * v).ToArray());
            RealVector[] Disturb(RealVector[] v) => v.Zip(Rows(Noise), (b, e) => b + e).ToArray();
            double[] Shift(IEnumerable<double> v) => v.Zip(Numbers(Noise), (b, e) => b + e).ToArray();

            yield return ("points", m.Points(p, Disturb(y), R(3), frame));
            yield return ("directions", m.Directions(d, Disturb(u), R(3), frame));
            yield return ("planes", m.Planes(d, a, Disturb(u), Shift(a.Select((b, k) => map.ScalingFactor * b + u[k].DotProduct(map.Translation))), R(4), frame));
            yield return ("lines", m.Lines(p, d, Disturb(y.Select((v, k) => v + a[k] * u[k]).ToArray()), Disturb(u), R(6), frame));
            yield return ("spheres", m.Spheres(p, a, Disturb(y), Shift(a.Select(b => map.ScalingFactor * b)), R(4), frame));
            yield return ("scan", m.PointsOnPlanes(p, u, Shift(y.Select((v, k) => v.DotProduct(u[k]))), R(1), frame == Frame.World ? Frame.Body : Frame.World));
        }

        yield return ("motor", m.Motor(new(s, s.Move(x, random.Vector(s.Dimension, Noise)), R(s.Dimension))));
    }

    private static List<(string Name, RealMatrix Pose, RealMatrix Covariance, double LogLikelihood)> CheckUpdates<TSub, TBiv, TSim>(
        MotorStates<TSub, TBiv, TSim> s) where TSub : class where TBiv : class where TSim : class
    {
        var random = new Random(7);
        var body = (MotorStates<TSub, TBiv, TSim>)s.WithSide(ErrorSide.Body);
        var scale = s.Group == TransformationGroup.Similarity ? 1.3 : 1;
        var x = s.Encode(new EuclideanMotion(s.Decode(s.Exp(random.Vector(6, 0.8).ToArray() is var c && s.Dimension == 7
            ? DenseVector.OfEnumerable(c.Append(0)) : DenseVector.OfArray(c))).Rotation, V(1, -2, 0.5), scale));
        var prior = new Gaussian<TSim, SimilitudeTangent<TSub, TBiv, TSim>>(body, body.Move(x, random.Vector(s.Dimension, 0.35)),
            Covariance.FromVariance(s.Dimension, 0.35 * 0.35)).WithSide(s.Side);
        var result = new List<(string, RealMatrix, RealMatrix, double)>();
        foreach (var (name, m) in GetMeasurements(body, x, random))
        {
            const double h = 1e-6;
            var (_, derivative) = m.Linearize(s, prior.Mean);
            var differences = DenseMatrix.OfColumns(Enumerable.Range(0, s.Dimension).Select(i =>
            {
                var e = new DenseVector(s.Dimension) { [i] = h };

                return (m.Linearize(s, s.Move(prior.Mean, -e)).Residual - m.Linearize(s, s.Move(prior.Mean, e)).Residual) / (2 * h);
            }));
            Near(differences, derivative, 1e-7);

            var filter = MotorFilter.Create(prior);
            var update = filter.Update(m);
            Assert.True(update.IsConverged, name);

            // The most probable state, from the general least-squares method.
            var minimum = LeastSquares.Minimize((d, _) =>
            {
                var (r, k) = m.Linearize(s, s.Move(prior.Mean, d));
                var w = DenseMatrix.CreateDiagonal(m.Noise.Dimension, m.Noise.Dimension, 1 / Noise);

                return (DenseVector.OfEnumerable((prior.Covariance.Root.Solve(d)).Concat(w * r)),
                    prior.Covariance.Root.Inverse().Stack(-w * k * s.GetMoveDerivative(prior.Mean, d)));
            }, (d, step) => d + step, (RealVector)new DenseVector(s.Dimension), new LeastSquaresOptions(200, 1e-13));
            Near(minimum.State, s.Difference(prior.Mean, filter.Mean), 2e-6);

            var motion = s.Decode(filter.Mean);
            result.Add((name, motion.Rotation.Append(motion.Translation.ToColumnMatrix() / 10), filter.Estimate.WithSide(ErrorSide.Body).Covariance.Matrix, update.LogLikelihood));
        }

        return result;
    }

    [Theory]
    [InlineData(TransformationGroup.Rigid)]
    [InlineData(TransformationGroup.Similarity)]
    public void IteratedUpdateFindsTheMostProbablePoseInEveryModel(TransformationGroup group)
    {
        List<List<(string Name, RealMatrix Pose, RealMatrix Covariance, double LogLikelihood)>> all = [];
        foreach (var side in new[] { ErrorSide.Body, ErrorSide.World })
        {
            if (group == TransformationGroup.Rigid) all.Add(CheckUpdates(MotorStates.Create(Pga, group, side)));
            all.Add(CheckUpdates(MotorStates.Create(Cga, group, side)));
            all.Add(CheckUpdates(MotorStates.Create(Witt, group, side)));
        }

        foreach (var other in all.Skip(1))
            for (var k = 0; k < other.Count; k++)
            {
                Near(all[0][k].Pose, other[k].Pose, 1e-9);
                Near(all[0][k].Covariance, other[k].Covariance, 1e-9);
                Assert.Equal(all[0][k].LogLikelihood, other[k].LogLikelihood, 1e-9);
            }
    }

    [Fact]
    public void ExactPointsAndUnknownStart()
    {
        var random = new Random(8);
        var s = MotorStates.Create(Pga);
        var x = s.Exp(V(1, 2, 3, 0.5, 0.6, -0.7));
        var map = s.Decode(x);
        var points = Enumerable.Range(0, 5).Select(_ => random.Vector(3)).ToArray();
        var seen = points.Select(map.MapPoint).ToArray();
        var start = s.Exp(V(1, 2, 3, 0, 0, 0));

        var one = MotorFilter.Create(s.CreateGaussian(start, Covariance.FromVariance(6, 0.3)));
        Assert.True(one.Update(one.Measurements.Points([points[0]], [seen[0]], Covariance.Zero(3), Frame.World)).IsConverged);
        Near(seen[0], s.Decode(one.Mean).MapPoint(points[0]), 1e-13);

        var all = MotorFilter.Create(s.CreateGaussian(start, Covariance.UnknownIn(6)));
        Assert.True(all.Update(all.Measurements.Points(points, seen, Covariance.Zero(3), Frame.World)).IsConverged);
        Near(new DenseVector(6), s.Difference(x, all.Mean), 1e-12);
        Assert.True(all.Covariance.Deviations.Max() < 1e-12);

        var wrong = seen.Select(p => p + random.Vector(3, 0.01)).ToArray();
        var other = MotorFilter.Create(s.CreateGaussian(start, Covariance.UnknownIn(6)));
        Assert.Throws<InvalidOperationException>(() => other.Update(other.Measurements.Points(points, wrong, Covariance.Zero(3), Frame.World)));
        // Without knowledge of the start, the update is the fit of the points.
        other.Update(other.Measurements.Points(points, wrong, Covariance.FromVariance(3, 1e-4), Frame.World));
        Near(new DenseVector(6), s.Difference(TransformationFit.Create(Pga).FitPoints(points, wrong).Transformation, other.Mean), 1e-8);
    }

    [Fact]
    public void PredictionsAgreeInAllFramesAndSides()
    {
        RealMatrix? expected = null;
        foreach (var side in new[] { ErrorSide.Body, ErrorSide.World })
        {
            var s = MotorStates.Create(Pga, side: side);
            var body = MotorStates.Create(Pga);
            var start = new MotorGaussian(
                body, body.Exp(V(1, 2, 3, 0.2, 0.5, 0.1)), Covariance.FromVariance(6, 0.01)).WithSide(side);
            var velocity = s.GetVelocity(V(1, 0, 0.5, 0.3, 0.4, -0.2));
            var q = s.GetCovariance(0.1, 0.02);

            var change = s.GetChange(velocity, 0.7);
            var step = s.Exp(change);

            var closed = MotorFilter.Create(start);
            closed.PredictVelocity(velocity, 0.7, q);
            var composed = MotorFilter.Create(start);
            composed.PredictMotion(new MotorGaussian(body, step, q.Map(body.GetMoveDerivative(step, change))));
            Near(closed.Covariance.Matrix, composed.Covariance.Matrix, 1e-15);

            // The same motion without noise as a function, and as a velocity of the world.
            var general = MotorFilter.Create(start);
            general.Predict(x => x.Compose(step));
            var other = MotorFilter.Create(start);
            var pose = s.Decode(start.Mean);
            var w = pose.Rotation * velocity.Angular * pose.Rotation.Transpose();
            other.PredictVelocity(new RigidVelocity(pose.Rotation * velocity.Linear - w * pose.Translation, w), 0.7, null, Frame.World);
            Near(new DenseVector(6), s.Difference(general.Mean, other.Mean), 1e-14);

            var inBody = closed.Estimate.WithSide(ErrorSide.Body).Covariance.Matrix;
            expected ??= inBody;
            Near(expected, inBody, 1e-15);
        }
    }

    // ------------------------------------------------------------------------------------------------- consistency

    private static readonly RealVector[] Landmarks = [V(4, 0, 0), V(0, 5, 0), V(0, 0, 3), V(-3, 2, 1)];

    /// <summary>A body that moves with a known velocity and sees landmarks, with random errors.</summary>
    private static SimulationResult Simulate(UpdateMode mode, double angle, bool isSmoothed = false, int count = 1000)
    {
        var s = MotorStates.Create(Pga);
        var (p, q, r) = (s.GetCovariance(1, angle), s.GetCovariance(0.02, 0.02), Covariance.FromVariance(3, 0.01));
        var velocity = s.GetVelocity(V(0.5, 0, 0, 0, 0.1, 0.2));
        var one = s.Exp(new DenseVector(6));

        return Consistency.Simulate(random =>
        {
            var x = s.Move(one, p.Root * random.Vector(6));
            var filter = MotorFilter.Create(s.CreateGaussian(one, p), mode, keepsHistory: isSmoothed);
            var path = new List<CanonicalSimilitude>();
            var result = new List<(MotorGaussian, CanonicalSimilitude)>();
            for (var k = 0; k < 6; k++)
            {
                if (k > 0)
                {
                    x = s.Move(x.Compose(s.Exp(s.GetChange(velocity))), q.Root * random.Vector(6));
                    filter.PredictVelocity(velocity, 1, q);
                }

                var map = s.Decode(x);
                filter.Update(filter.Measurements.Points(Landmarks,
                    Landmarks.Select(l => map.Rotation.TransposeThisAndMultiply(l - map.Translation) + random.Vector(3, 0.1)).ToArray(), r));
                path.Add(x);
                result.Add((filter.Estimate, x));
            }

            return isSmoothed ? filter.Smooth().Zip(path, (g, y) => (g, y)).ToList() : result;
        }, count, 5);
    }

    /// <summary>A motion that is known in the other frame has a noise that depends on the pose. The poses come from NuGApy.</summary>
    [Fact]
    public void TheSmootherHandlesNoiseThatDependsOnTheState()
    {
        var plane = PGaGeometricSpace.Create(2);
        var (s, other) = (MotorStates.Create(plane), MotorStates.Create(plane, side: ErrorSide.World));
        var f = MotorFilter.Create(s.CreateGaussian(s.Exp(V(0.3, 0.2, -0.4)), Covariance.FromMatrix(DenseMatrix.OfDiagonalArray([0.1, 0.3, 0.2]))));
        RealVector[] marks = [V(1, 0), V(0, 2), V(-1, 1)], errors = [V(0.5, -0.3), V(-0.2, 0.4), V(0.1, 0.6)];
        RealVector[] motions = [V(0.4, -0.2, 0.1), V(0.1, 0.3, -0.2)];
        for (var k = 0; k < 2; k++)
        {
            f.PredictMotion(other.CreateGaussian(s.Exp(motions[k]), Covariance.FromMatrix(DenseMatrix.OfDiagonalArray([0.02, 0.01, 0.03]))), Frame.World);
            f.Update(f.Measurements.Points(marks, marks.Zip(errors, (p, e) => p + (k + 1) * e).ToArray(), Covariance.FromVariance(2, 0.04)));
        }

        RealVector[] expected =
        [
            V(-0.011322046244, -0.308458381076, -0.219041371477), V(0.09902543468, 0.013650311998, -0.437533653171),
            V(0.068901685301, -0.072000055333, -0.285573510805)
        ];
        foreach (var (e, g) in expected.Zip(f.Smooth()))
        {
            var map = s.Decode(g.Mean);
            Near(e, V(Math.Atan2(map.Rotation[1, 0], map.Rotation[0, 0]), map.Translation[0], map.Translation[1]), 1e-9);
        }
    }

    [Fact]
    public void LongRunsKeepAFewReflections()
    {
        var s = MotorStates.Create(Pga);
        var f = MotorFilter.Create(s.CreateGaussian(s.Exp(new DenseVector(6)), Covariance.FromVariance(6, 0.01)));
        RealVector change = V(0.1, 0, 0, 0.02, 0, 0.01);
        for (var k = 0; k < 300; k++)
        {
            f.PredictVelocity(s.GetVelocity(change), 1, s.GetCovariance(0.01, 0.01));
            Assert.True(f.Mean.GetReflectionHyperplanes().Length <= 24);
        }

        // Without measurements, the mean is the product of all steps.
        Assert.True(s.Difference(s.Exp(300 * change), f.Mean).AbsoluteMaximum() < 1e-9);
    }

    [Fact]
    public void ErrorsOfTheFilterHaveTheEstimatedCovariance()
    {
        var iterated = Simulate(UpdateMode.Iterated, 0.7);
        var smoothed = Simulate(UpdateMode.Iterated, 0.7, true, 300);
        for (var k = 0; k < 6; k++)
        {
            Assert.True(iterated.At(k, 0.999).IsConsistent, $"{k}: {iterated.At(k, 0.999)}");
            Assert.True(smoothed.At(k, 0.999).IsConsistent, $"{k}: {smoothed.At(k, 0.999)}");
        }

        // All modes are correct for a small start error, and only the iterated update is for a large one.
        foreach (var mode in new[] { UpdateMode.SingleStep, UpdateMode.Invariant, UpdateMode.Unscented })
        {
            Assert.InRange(Simulate(mode, 0.02).Means[5], 0.9, 1.1);
            Assert.True(Simulate(mode, 0.7, count: 200).Means[0] > 3);
        }
    }
}

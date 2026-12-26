using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices.MatrixFunctions;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using Xunit;
using static NuGA.NET.Tests.Filtering.FilterTesting;

namespace NuGA.NET.Tests.Filtering;

using PoseGaussian = Gaussian<CanonicalSimilitude, SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>>;
using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>Extended poses, moving subspaces, round objects, and fits with a prior estimate.</summary>
public class TrackingTests
{
    private static readonly RealVector Gravity = V(0, 0, -9.81);

    private static RealMatrix Hat(RealVector w)
        => DenseMatrix.OfArray(new[,] { { 0, -w[2], w[1] }, { w[2], 0, -w[0] }, { -w[1], w[0], 0 } });

    private static RealMatrix Differences(Func<RealVector, RealVector> f, int n, double h = 1e-6)
        => DenseMatrix.OfColumns(Enumerable.Range(0, n).Select(i =>
            (f(new DenseVector(n) { [i] = h }) - f(new DenseVector(n) { [i] = -h })) / (2 * h)));

    private static void CheckMeasurement<TValue, TTangent>(StateSpace<TValue, TTangent> s, TValue x, StateMeasurement<TValue, TTangent> m)
        => Near(Differences(d => -m.Linearize(s, s.Move(x, d)).Residual, s.Dimension), m.Linearize(s, x).Derivative, 1e-6);

    private static void CheckConsistency(SimulationResult result, int steps)
    {
        for (var k = 0; k < steps; k++) Assert.True(result.At(k, 0.999).IsConsistent, $"{k}: {result.At(k, 0.999)}");
    }

    // ----------------------------------------------------------------------------------------------- extended poses

    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(5)]
    public void VersorsAreTheMatricesOfExtendedPoses(int count)
    {
        var random = new Random(count);
        foreach (var side in new[] { ErrorSide.Body, ErrorSide.World })
        {
            var s = new ExtendedPoseStates(count, side);
            RealMatrix Matrix(CanonicalSimilitude x)
            {
                var m = DenseMatrix.CreateIdentity(3 + count);
                m.SetSubMatrix(0, 0, s.Decode(x).Rotation);
                m.SetSubMatrix(0, 3, s.Decode(x).Vectors);

                return m;
            }

            var d = random.Vector(s.Dimension, 0.6);
            var a = new DenseMatrix(3 + count, 3 + count);
            a.SetSubMatrix(0, 0, Hat(d));
            for (var i = 0; i < count; i++) a.SetColumn(3 + i, 0, 3, d.SubVector(3 + 3 * i, 3));
            var (x, y) = (s.Exp(d), s.Exp(random.Vector(s.Dimension, 0.5)));
            Near(a.ExpViaPade().Result, Matrix(x), 1e-12);
            Near(Matrix(x) * Matrix(y), Matrix(x.Compose(y)), 1e-12);
            Near(new DenseVector(s.Dimension), s.Difference(x, s.Encode(s.Decode(x).Rotation, s.Decode(x).Vectors.EnumerateColumns())), 1e-12);

            // The matrices in closed form agree with those of general versors.
            var generators = Enumerable.Range(0, s.Dimension).Select(i => s.GetBivector(new DenseVector(s.Dimension) { [i] = 1 })).ToArray();
            var v = VersorStates.Create(CanonicalQuadraticSpace.FromSignature(3, 0, count), generators, side);
            Near(v.GetAdjoint(x), s.GetAdjoint(x), 1e-12);
            Near(v.GetCommutatorMatrix(d), s.GetCommutatorMatrix(d), 1e-12);
            Near(v.GetMoveDerivative(x, d), s.GetMoveDerivative(x, d), 1e-12);
            Near(v.GetStartDerivative(x, d), s.GetStartDerivative(x, d), 1e-12);
            CheckStates(s, x, random);
        }
    }

    [Fact]
    public void InertialStepsAndMeasurementsHaveExactDerivatives()
    {
        var random = new Random(1);
        foreach (var side in new[] { ErrorSide.Body, ErrorSide.World })
        {
            var s = new ExtendedPoseStates(4, side);
            var (w, a, x) = (random.Vector(3), random.Vector(3, 5), s.Exp(random.Vector(s.Dimension, 0.7)));
            var (y, f, g) = s.GetInertialStep(x, w, a, 0.4, Gravity);
            Near(Differences(d => s.Difference(y, s.GetInertialStep(s.Move(x, d), w, a, 0.4, Gravity).State), s.Dimension), f, 1e-6);
            Near(Differences(d => s.Difference(y, s.GetInertialStep(x, w + d.SubVector(0, 3), a + d.SubVector(3, 3), 0.4, Gravity).State), 6), g, 1e-6);

            // Two steps are one step of the double time.
            var half = s.GetInertialStep(s.GetInertialStep(x, w, a, 0.2, Gravity).State, w, a, 0.2, Gravity).State;
            Near(new DenseVector(s.Dimension), s.Difference(y, half), 1e-12);

            var (m, one, r) = (s.Measurements, V(1, 1, 1), Covariance.FromVariance(3, 0.1));
            RealVector[] points = [random.Vector(3), random.Vector(3)];
            foreach (var z in new[]
                     {
                         m.Position(one, r, V(0.5, 0.2, 0.1)), m.Velocity(one, r), m.Velocity(one, r, Frame.Body), m.Points(points, points, r),
                         m.Directions(points, points, r), m.Landmarks([1, 0], points, r)
                     })
                CheckMeasurement(s, x, z);
        }
    }

    [Fact]
    public void ErrorOfAnInertialPathFollowsALinearLaw()
    {
        var random = new Random(2);
        var s = new ExtendedPoseStates();
        var (x, d, law) = (s.Exp(random.Vector(9)), V(0.9, -0.5, 0.7, 1, 2, -1, 3, 0.5, 2), (RealMatrix)DenseMatrix.CreateIdentity(9));
        var y = s.Move(x, d);
        for (var k = 0; k < 100; k++)
        {
            var (w, a) = (random.Vector(3), random.Vector(3, 3));
            (x, var f, _) = s.GetInertialStep(x, w, a, 0.01, Gravity);
            y = s.GetInertialStep(y, w, a, 0.01, Gravity).State;
            law = f * law;
        }

        Near(law * d, s.Difference(x, y), 1e-10);
    }

    [Fact]
    public void LandmarksEnterAndLeave()
    {
        var random = new Random(4);
        var s = new ExtendedPoseStates();
        var pose = new PoseGaussian(s, s.Encode(Hat(V(0.3, 0.2, 0.1)).ExpViaPade().Result, V(1, 0, 0), V(2, 3, 4)), new Covariance(0.1 * random.Matrix(9, 9)));
        var f = new InertialFilter(pose, Gaussian.OfVector(new DenseVector(6), Covariance.FromVariance(6, 1e-4)));
        var seen = V(1, 2, 0.5);
        Assert.Equal(0, f.AddLandmark(seen, Covariance.FromVariance(3, 0.01)));

        // The covariance of the landmark comes from the pose and the measurement.
        RealVector Place(RealVector d)
        {
            var (r, t) = s.Decode(s.Move(pose.Mean, d));

            return t.Column(1) + r * seen;
        }

        var h = Differences(Place, 9);
        Near(Place(new DenseVector(9)), f.Landmarks[0], 1e-13);
        Near(h * pose.Covariance.Matrix * h.Transpose() + 0.01 * f.Rotation * f.Rotation.Transpose(), f.GetVector(2).Covariance.Matrix, 1e-8);
        Near(new DenseVector(3), f.Update(f.Measurements.Landmarks([0], [seen], Covariance.FromVariance(3, 0.01))).Innovation, 1e-12);

        Assert.Equal(1, f.AddKnownLandmark(V(5, 6, 7), Covariance.FromVariance(3, 0.04)));
        Near(0.04 * DenseMatrix.CreateIdentity(3), f.GetVector(3).Covariance.Matrix, 1e-13);
        f.PredictInertial(V(0.1, 0.2, 0.3), V(0, 0, 9.8), 0.1, Covariance.FromVariance(6, 1e-4), Covariance.FromVariance(6, 1e-6));
        Near(V(5, 6, 7), f.Landmarks[1], 1e-12);
        f.RemoveLandmark(0);
        Near(V(5, 6, 7), Assert.Single(f.Landmarks), 1e-12);
        f.RemoveLandmark(0);
        Near(f.Pose.Covariance.Block(6, 3).Map(f.Rotation).Matrix, f.GetVector(1).Covariance.Matrix, 1e-14);
        Assert.Equal(15, f.States.Dimension);
        Assert.Single(f.Smooth());
    }

    /// <summary>A body that turns and accelerates, with unknown biases, and measures its position and known points.</summary>
    private static SimulationResult Navigate(int count, bool isSmoothed)
    {
        var (start, noise) = (Covariance.FromDeviations(Enumerable.Range(0, 9).Select(i => i < 3 ? 0.4 : i < 6 ? 0.5 : 1)),
            Covariance.FromDeviations(0.01, 0.01, 0.01, 0.1, 0.1, 0.1));
        var biases = Covariance.FromDeviations(0.02, 0.02, 0.02, 0.1, 0.1, 0.1);
        RealVector[] points = [V(5, 0, 0), V(0, 5, 1), V(-4, 0, 2)];
        var (s, r) = (new ExtendedPoseStates(), Covariance.FromVariance(3, 0.01));
        var first = s.Encode(DenseMatrix.CreateIdentity(3), V(1, 0, 0), V(0, 0, 0));

        return Consistency.Simulate(random =>
        {
            var f = new InertialFilter(new(s, first, start), Gaussian.OfVector(new DenseVector(6), biases), Gravity, keepsHistory: isSmoothed);
            var (x, b) = (s.Move(first, start.Root * random.Vector(9)), biases.Root * random.Vector(6));
            var (w, a) = (V(0.1, 0.2, 0.5), V(0.5, 0, 9.5));
            List<(CanonicalSimilitude, RealVector)> truth = [(x, b)];
            var result = new List<(Gaussian<(CanonicalSimilitude First, RealVector Second), (SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>, VectorTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>)>, (CanonicalSimilitude, RealVector))>();
            for (var k = 0; k < 4; k++)
            {
                for (var i = 0; i < 5; i++)
                {
                    f.PredictInertial(w, a, 0.1, noise);
                    var e = noise.Root * random.Vector(6) + b;
                    x = s.GetInertialStep(x, w - e.SubVector(0, 3), a - e.SubVector(3, 3), 0.1, Gravity).State;
                    truth.Add((x, b));
                }

                var (q, t) = s.Decode(x);
                f.Update(f.Measurements.Points(points, points.Select(p => q.TransposeThisAndMultiply(p - t.Column(1)) + random.Vector(3, 0.1)).ToArray(), r));
                f.Update(f.Measurements.Position(t.Column(1) + random.Vector(3, 0.1), r));
                result.Add((f.Estimate, (x, b)));
            }

            return isSmoothed ? f.Smooth().Zip(truth, (g, y) => (g, y)).Where((_, i) => i % 5 == 0).ToList() : result;
        }, count, 5);
    }

    [Fact]
    public void NavigationErrorsHaveTheEstimatedCovariance() => CheckConsistency(Navigate(1000, false), 4);

    [Fact]
    public void SmoothedNavigationErrorsHaveTheEstimatedCovariance() => CheckConsistency(Navigate(200, true), 5);

    // ---------------------------------------------------------------------------------------------------- subspaces

    [Fact]
    public void MeasuredSubspacesAndVectors()
    {
        var random = new Random(1);
        var basis = random.Matrix(4, 2);
        Check(EuclideanQuadraticSpace.Euclidean(4));
        Check(SylvesterQuadraticSpace.Sylvester(DenseMatrix.CreateIdentity(4) + 0.4 * DenseMatrix.Create(4, 4, 1)));

        void Check<TSpace, TSubspace, TBivector, TSimilitude>(QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space)
            where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
            where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
            where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
            where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        {
            var x = space.Subspace(basis);
            // A measured subspace, whose blade has another basis than the state and perhaps the opposite orientation.
            var other = space.Subspace((basis + 0.2 * random.Matrix(4, 2)) * random.Matrix(2, 2));
            var vectors = (basis * random.Matrix(2, 5) * 3).EnumerateColumns().ToArray();
            CheckOne(SubspaceStates.Create(space, 2), x, s => s.Measurements.Subspace(other, Covariance.FromVariance(4, 0.01)), s => s.Measurements.Vectors(vectors, 0.01));
            CheckOne(SubspaceStates.CreateWithVelocity(space, 2), (x, space.BivectorFromCoefficientsMatrix(new DenseMatrix(4, 4))),
                s => s.Measurements.Subspace(other, Covariance.FromVariance(4, 0.01)), s => s.Measurements.Vectors(vectors, 0.01));

            var states = SubspaceStates.Create(space, 2);
            var f = new KalmanFilter<TSubspace, SubspaceTangent<TSubspace, TBivector, TSimilitude>>(states.CreateGaussian(x, Covariance.FromVariance(4, 0.04)));
            f.Update(states.Measurements.Subspace(other, Covariance.FromVariance(4, 1e-14)));
            Assert.Equal(0, f.Mean.GetGeodesicDistance(other), 1e-6);
            Assert.Throws<InvalidOperationException>(() => f.Update(states.Measurements.Vectors(vectors, 0.01), UpdateMode.Unscented));
        }

        void CheckOne<TValue, TTangent, TStates>(TStates s, TValue x, params Func<TStates, StateMeasurement<TValue, TTangent>>[] measurements)
            where TStates : StateSpace<TValue, TTangent>
        {
            x = s.Check(x);
            foreach (var m in measurements) CheckMeasurement(s, x, m(s));
            Near(new DenseVector(20 - 10), measurements[1](s).Linearize(s, x).Residual, 1e-12);
        }
    }

    [Fact]
    public void SubspaceErrorsHaveTheEstimatedCovariance()
    {
        var space = EuclideanQuadraticSpace.Euclidean(4);
        var s = SubspaceStates.CreateWithVelocity(space, 2);
        var p = Covariance.FromDeviations(0.3, 0.3, 0.3, 0.3, 0.1, 0.1, 0.1, 0.1);
        var start = (space.Subspace(DenseMatrix.CreateIdentity(4).SubMatrix(0, 4, 0, 2)), space.BivectorFromCoefficientsMatrix(new DenseMatrix(4, 4)));
        CheckConsistency(Consistency.Simulate(random =>
        {
            var x = s.Move(start, p.Root * random.Vector(8));
            var f = SubspaceMotionFilter.Create(s.CreateGaussian(start, p));
            var result = new[] { (f.Estimate, x) }.ToList();
            result.Clear();
            for (var k = 0; k < 3; k++)
            {
                if (k > 0)
                {
                    var step = SubspaceMotionFilter.Create(s.CreateGaussian(x));
                    step.PredictMotion(1, 1e-3);
                    x = step.Estimate.Sample(random);
                    f.PredictMotion(1, 1e-3);
                }

                f.Update(k == 1
                    ? f.Measurements.Vectors((x.Item1.GetBasisMatrix() * random.Matrix(2, 6) + 0.1 * random.Matrix(4, 6)).EnumerateColumns().ToArray(), 0.01)
                    : f.Measurements.Subspace(s.Subspaces.Move(x.Item1, random.Vector(4, 0.1)), Covariance.FromVariance(4, 0.01)));
                result.Add((f.Estimate, x));
            }

            return result;
        }, 1000, 5), 3);
    }

    // -------------------------------------------------------------------------------------------- unscented filters

    private static void CheckUnscented<TValue, TTangent>(
        KalmanFilter<TValue, TTangent> f, KalmanFilter<TValue, TTangent> g, StateMeasurement<TValue, TTangent> m, double tolerance, double relative)
    {
        f.Update(m);
        g.Update(m, UpdateMode.Unscented);
        Assert.InRange(f.States.Difference(f.Mean, g.Mean).L2Norm(), 0, tolerance);
        foreach (var (a, b) in f.Covariance.Deviations.Zip(g.Covariance.Deviations)) Assert.Equal(1, b / a, relative);
    }

    [Fact]
    public void UnscentedFiltersForSmallErrors()
    {
        var e = new ExtendedPoseStates();
        var x = e.Exp(DenseVector.Create(9, i => -0.5 + i / 8d));
        PoseGaussian start = new(e, x, e.GetCovariance(0.01, 0.02, 0.03));
        var (w, a, q) = (V(0.1, 0.3, 0.2), V(1, 2, 9), Covariance.FromVariance(9, 1e-6));
        var (f, g) = (new KalmanFilter<CanonicalSimilitude, SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>>(start),
            new KalmanFilter<CanonicalSimilitude, SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>>(start));
        var step = e.GetInertialPrediction(w, a, 0.1, Gravity);
        f.Predict(y => step(y) with { Noise = q });
        g.PredictUnscented(y => e.GetInertialStep(y, w, a, 0.1, Gravity).State, q);
        RealVector[] points = [V(1, 0, 0), V(0, 1, 0), V(0, 0, 1)];
        var (r, t) = e.Decode(x);
        CheckUnscented(f, g, e.Measurements.Points(points, points.Select(p => r.Transpose() * (p - t.Column(1))).ToArray(), Covariance.FromVariance(3, 1e-3)), 4e-3, 0.02);

        var space = EuclideanQuadraticSpace.Euclidean(4);
        var s = SubspaceStates.CreateWithVelocity(space, 2);
        var plane = space.Subspace(DenseMatrix.CreateIdentity(4).SubMatrix(0, 4, 0, 2));
        var moving = s.CreateGaussian(s.Move((plane, space.BivectorFromCoefficientsMatrix(new DenseMatrix(4, 4))), V(0, 0, 0, 0, 0.1, 0.2, -0.1, 0.05)),
            Covariance.FromDeviations(0.03, 0.03, 0.03, 0.03, 0.01, 0.01, 0.01, 0.01));
        var calculus = space.GetCalculus();
        var (k, u) = (SubspaceMotionFilter.Create(moving), SubspaceMotionFilter.Create(moving));
        k.PredictMotion(1);
        u.PredictUnscented(y => (calculus.GeodesicExponential(y.Subspace, y.Velocity), calculus.ParallelTransport(y.Subspace, y.Velocity, y.Velocity)));
        CheckUnscented(k, u, k.Measurements.Subspace(s.Subspaces.Move(plane, V(0.12, 0.18, -0.1, 0.1)), Covariance.FromVariance(4, 1e-3)), 3e-4, 0.02);

        var c = new RoundStates(EuclideanQuadraticSpace.Euclidean(3), 2);
        var circle = c.CreateGaussian(new Round(V(1, 2, 3), c.Space.Subspace(DenseMatrix.CreateIdentity(3).SubMatrix(0, 3, 0, 2)), 2), c.GetCovariance(0.02, 0.01, 0.01));
        CheckUnscented(new RoundFilter(circle), new RoundFilter(circle),
            c.Measurements.Round(c.CreateGaussian(c.Move(circle.Mean, V(0.02, 0.01, 0, 0.01, -0.01, 0.01)), Covariance.FromVariance(6, 1e-4))), 1e-6, 1e-3);
    }

    // ------------------------------------------------------------------------------------------------ round objects

    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    public void RoundStatesAndTheirMeasurements(int k)
    {
        var random = new Random(k);
        var s = new RoundStates(EuclideanQuadraticSpace.Euclidean(3), k);
        var x = s.Check(new Round(V(1, 2, 3), k < 3 ? s.Space.Subspace(random.Matrix(3, k)) : null, 0.7));
        Near(new DenseVector(s.Dimension), s.Difference(x, s.Decode(Cga, s.Encode(Cga, x))), 1e-12);
        Near(new DenseVector(s.Dimension), s.Difference(x, s.Decode(Witt, s.Encode(Witt, x))), 1e-12);
        CheckStates(s, x, random, k == 3);

        var y = s.Move(x, random.Vector(s.Dimension, 0.2));
        var q = y.Direction?.GetBasisMatrix() ?? DenseMatrix.CreateIdentity(3);
        var points = Enumerable.Range(0, 8).Select(_ => y.Center + q * (y.Radius * (RealVector)random.Vector(k).Normalize(2))).ToArray();
        CheckMeasurement(s, y, s.Measurements.Points(points, 0.01));
        CheckMeasurement(s, x, s.Measurements.Round(s.CreateGaussian(y, Covariance.FromVariance(s.Dimension, 0.01))));
        if (k == 1) return;

        var f = new RoundFilter(s.CreateGaussian(x, Covariance.FromVariance(s.Dimension, 1)));
        Assert.True(f.Update(f.Measurements.Points(points, 1e-8)).IsConverged);
        Near(new DenseVector(s.Dimension), s.Difference(y, f.Mean), 1e-6);
    }

    [Fact]
    public void RoundObjectMovesWithAVersor()
    {
        var random = new Random(4);
        for (var k = 2; k <= 3; k++)
        {
            var s = new RoundStates(EuclideanQuadraticSpace.Euclidean(3), k);
            var m = MotorStates.Create(Cga, TransformationGroup.Similarity);
            var x = s.Check(new Round(V(1, 2, 3), k == 2 ? s.Space.Subspace(random.Matrix(3, 2)) : null, 0.7));
            var versor = m.Exp(random.Vector(7, 0.5));
            var (p, q) = (new Covariance(0.1 * random.Matrix(s.Dimension, s.Dimension)), new Covariance(0.1 * random.Matrix(7, 7)));
            var f = new RoundFilter(s.CreateGaussian(x, p));
            f.PredictMotion(m.CreateGaussian(versor, q));
            // The versor acts on the blade of the conformal space.
            Near(new DenseVector(s.Dimension), s.Difference(f.Mean, s.Decode(Cga, versor.MapSubspace(s.Encode(Cga, x)))), 1e-12);

            RealVector Moved(RealVector a, RealVector b)
            {
                var g = new RoundFilter(s.CreateGaussian(s.Move(x, a)));
                g.PredictMotion(m.CreateGaussian(m.Move(versor, b)));

                return s.Difference(f.Mean, g.Mean);
            }

            var a = Differences(d => Moved(d, new DenseVector(7)), s.Dimension);
            var b = Differences(d => Moved(new DenseVector(s.Dimension), d), 7);
            Near(a * p.Matrix * a.Transpose() + b * q.Matrix * b.Transpose(), f.Covariance.Matrix, 1e-7);
        }
    }

    [Fact]
    public void CircleErrorsHaveTheEstimatedCovariance()
    {
        var s = new RoundStates(EuclideanQuadraticSpace.Euclidean(3), 2);
        var m = MotorStates.Create(Pga);
        var start = s.Check(new Round(V(1, 0, 0), s.Space.Subspace(DenseMatrix.CreateIdentity(3).SubMatrix(0, 3, 0, 2)), 2));
        var (p, q, step) = (s.GetCovariance(0.3, 0.2, 0.1), m.GetCovariance(0.05, 0.05), m.Exp(V(0.3, 0, 0.1, 0, 0.2, 0.1)));
        CheckConsistency(Consistency.Simulate(random =>
        {
            var x = s.Move(start, p.Root * random.Vector(6));
            var f = new RoundFilter(s.CreateGaussian(start, p));
            var result = new List<(Gaussian<Round, RoundTangent>, Round)>();
            for (var i = 0; i < 3; i++)
            {
                if (i > 0)
                {
                    var g = new RoundFilter(s.CreateGaussian(x));
                    g.PredictMotion(m.CreateGaussian(m.Move(step, q.Root * random.Vector(6))));
                    x = g.Mean;
                    f.PredictMotion(m.CreateGaussian(step, q));
                }

                f.Update(f.Measurements.Points(Enumerable.Range(0, 8).Select(_ =>
                {
                    var (sin, cos) = Math.SinCos(2 * Math.PI * random.NextDouble());

                    return x.Center + x.Direction!.GetBasisMatrix() * V(x.Radius * cos, x.Radius * sin) + random.Vector(3, 0.05);
                }).ToArray(), 0.0025));
                result.Add((f.Estimate, x));
            }

            return result;
        }, 1000, 5), 3);
    }

    // ------------------------------------------------------------------------------------------------ fit with a prior

    [Theory]
    [InlineData(TransformationGroup.Rigid, ErrorSide.Body)]
    [InlineData(TransformationGroup.Rigid, ErrorSide.World)]
    [InlineData(TransformationGroup.Similarity, ErrorSide.Body)]
    [InlineData(TransformationGroup.Rotation, ErrorSide.World)]
    [InlineData(TransformationGroup.Translation, ErrorSide.Body)]
    public void FitWithAPriorIsTheUpdateOfAFilter(TransformationGroup group, ErrorSide side)
    {
        var random = new Random(1);
        var isSimilarity = group == TransformationGroup.Similarity;
        var s = isSimilarity ? MotorStates.Create(Cga, group, side) : MotorStates.Create(Pga, group, side);
        var fit = isSimilarity ? TransformationFit.Create(Cga, group) : TransformationFit.Create(Pga, group);
        var n = s.Dimension;
        var prior = s.CreateGaussian(s.Exp(random.Vector(n, 0.4)), new Covariance(0.3 * random.Matrix(n, n)));
        var map = s.Decode(s.Move(prior.Mean, random.Vector(n, 0.2)));
        var x = Enumerable.Range(0, 3).Select(_ => random.Vector(3) + (group == TransformationGroup.Rotation ? 0 : 5)).ToArray();
        var y = x.Select(v => map.MapPoint(v) + random.Vector(3, 0.1)).ToArray();
        foreach (var count in new[] { 1, 3 })
        {
            var f = MotorFilter.Create(prior);
            f.Update(f.Measurements.Points(x[..count], y[..count], Covariance.FromVariance(3, 0.01), Frame.World));
            var result = fit.WithPrior(prior).FitPoints(x[..count], y[..count], Enumerable.Repeat(100d, count).ToArray());
            Assert.True(result.IsConverged);
            Near(new DenseVector(n), s.Difference(f.Mean, result.Transformation), 1e-6);
            var last = result.Residuals.SubVector(3 * count, n);
            Assert.Equal(prior.GetNormalizedErrorSquared(result.Transformation), last.DotProduct(last), 1e-6);
        }

        Assert.Throws<InvalidOperationException>(() => fit.WithPrior(s.CreateGaussian(prior.Mean)));
        Assert.Throws<ArgumentException>(() => TransformationFit.Create(Cga, TransformationGroup.Conformal).WithPrior(prior));
    }
}

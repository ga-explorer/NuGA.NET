using MathNet.Numerics;
using MathNet.Numerics.Integration;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.SymmetryOperators.Filtering;
using NuGA.NET.SymmetryOperators.Symmetry;
using Xunit;
using static NuGA.NET.Tests.Filtering.FilterTesting;

namespace NuGA.NET.Tests.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>Updates with a robust loss, and the estimation of the noise while a filter runs and from recorded data.</summary>
public class RobustAndNoiseTests
{
    private static RealMatrix Eye(int n) => DenseMatrix.CreateIdentity(n);

    private static RealVector Draw(Random random, int n, double deviation = 1)
        => DenseVector.Create(n, _ => MathNet.Numerics.Distributions.Normal.Sample(random, 0, deviation));

    private static FiniteMatrixGroup Ring => new("ring", [SymmetryGroups.TimeShiftMatrix(3)]);

    public static TheoryData<string> LossNames => ["huber", "huber 2", "student", "student 1.5"];

    private static RobustLoss GetLoss(string name) => name switch
    {
        "huber" => new HuberLoss(), "huber 2" => new HuberLoss(2), "student" => new StudentTLoss(), _ => new StudentTLoss(1.5)
    };

    // ----------------------------------------------------------------------------------------------- robust updates

    [Theory, MemberData(nameof(LossNames))]
    public void Density(string name)
    {
        var loss = GetLoss(name);
        foreach (var size in new[] { 1, 2, 3, 6 })
        {
            var area = 2 * Math.Pow(Math.PI, 0.5 * size) / SpecialFunctions.Gamma(0.5 * size);
            var edge = loss is HuberLoss h ? h.GetThreshold(size) : 3;

            // Outside of the edge, the variable is 1/r.
            double Integrate(Func<double, double> f) => GaussLegendreRule.Integrate(f, 0, edge, 128)
                + Enumerable.Range(0, 60).Sum(i => GaussLegendreRule.Integrate(u => f(1 / u) / (u * u), Math.Pow(0.5, i + 1) / edge, Math.Pow(0.5, i) / edge, 32));

            Assert.Equal(1, Integrate(r => area * Math.Pow(r, size - 1) * Math.Exp(loss.GetLogDensity(r * r, size))), 1e-9);
            foreach (var s in new[] { 0.3, 5, 60 })
                Assert.Equal((loss.GetCost(s + 1e-5, size) - loss.GetCost(s - 1e-5, size)) / 2e-5, loss.GetWeight(s, size), 1e-6);
            if (loss is HuberLoss)
                Assert.Equal(loss.GetMeanShare(size), Integrate(r => area * Math.Pow(r, size + 1) * Math.Exp(-0.5 * r * r)
                    / Math.Pow(2 * Math.PI, 0.5 * size) / size * loss.GetWeight(r * r, size)), 1e-9);
        }
    }

    private static (RealMatrix P, RealMatrix H, RealMatrix R, RealVector Z) CreateProblem()
    {
        var random = new Random(3);
        var (a, h) = (DenseMatrix.OfRows(Enumerable.Range(0, 3).Select(_ => Draw(random, 3))), DenseMatrix.OfRows(Enumerable.Range(0, 6).Select(_ => Draw(random, 3))));
        var z = h * V(0.2, -0.4, 0.7) + Draw(random, 6, 0.1);
        z[2] += 4;

        return (a.TransposeAndMultiply(a), h, Eye(3).KroneckerProduct(DenseMatrix.OfArray(new[,] { { 0.04, 0.01 }, { 0.01, 0.02 } })), z);
    }

    [Theory, MemberData(nameof(LossNames))]
    public void LinearUpdateIsTheMostProbableState(string name)
    {
        var loss = GetLoss(name);
        var (p, h, r, z) = CreateProblem();
        foreach (var isKnown in new[] { true, false })
        {
            var prior = isKnown ? p : Covariance.UnknownIn(3);
            var filter = new LinearKalmanFilter(new DenseVector(3), prior);
            var result = filter.Update(z, h, r, loss: loss, groupSize: 2);
            Assert.True(result.IsConverged);
            Assert.Equal(result.Weights!.Min(), result.Weights![1]);

            double GetCost(RealVector x)
            {
                var e = z - h * x;

                return (isKnown ? x * p.Solve(x) : 0) + Enumerable.Range(0, 3).Sum(i =>
                {
                    var v = e.SubVector(2 * i, 2);

                    return loss.GetCost(v * r.SubMatrix(0, 2, 0, 2).Solve(v), 2);
                });
            }

            for (var i = 0; i < 3; i++)
            {
                var d = new DenseVector(3) { [i] = 1e-4 };
                var (up, down, here) = (GetCost(filter.Mean + d), GetCost(filter.Mean - d), GetCost(filter.Mean));
                Assert.True(Math.Min(up, down) > here && Math.Abs(up - down) < 1e-3 * (up + down - 2 * here));
            }

            // The iterated filter and the one with sample points give the same.
            foreach (var mode in new[] { UpdateMode.Iterated, UpdateMode.SingleStep, UpdateMode.Unscented })
            {
                if (mode == UpdateMode.Unscented && !isKnown) continue;

                var other = CreateFilter(prior, mode, loss, z, h, r);
                Near(filter.Mean, other.Mean, 1e-8);
                Near(filter.Covariance.Matrix, other.Covariance.Matrix, 1e-8);
                Assert.Equal(result.LogLikelihood, other.LogLikelihood, 1e-7);
            }
        }

        static (RealVector Mean, Covariance Covariance, double LogLikelihood) CreateFilter(
            Covariance prior, UpdateMode mode, RobustLoss loss, RealVector z, RealMatrix h, RealMatrix r)
        {
            var g = Filter(Gaussian.OfVector(new DenseVector(3), prior));
            g.Update(StateMeasurement.Linear(h, z, r, 2));

            return (g.Mean, g.Covariance, g.LogLikelihood);

            KalmanFilter<TValue, TTangent> Filter<TValue, TTangent>(Gaussian<TValue, TTangent> start) => new(start, mode, loss: loss);
        }
    }

    [Fact]
    public void WrongUseOfLosses()
    {
        var f = new LinearKalmanFilter(new DenseVector(2), Eye(2));
        var one = Covariance.FromVariance(2, 1);
        Assert.Throws<ArgumentException>(() => f.Update(V(1, 2), Eye(2), one, gate: 0.99, loss: new HuberLoss()));
        Assert.Throws<ArgumentException>(() => f.Update(V(1, 2), Eye(2), DenseMatrix.OfArray(new[,] { { 1, 0.5 }, { 0.5, 1 } }), loss: new HuberLoss(), groupSize: 1));
        Assert.Throws<ArgumentException>(() => f.Update(V(1, 2), Eye(2), Covariance.Zero(2), loss: new HuberLoss()));
        Assert.Throws<ArgumentException>(() => f.Update(V(1, 2), Eye(2), one, loss: new HuberLoss(), groupSize: 3));
        Near(new DenseVector(2), f.Mean, 0);
        var step = new FilterStep(Eye(2), 0.01 * Eye(2), Eye(2), Eye(2));
        var steady = new RotatingFrameFilter(step, Eye(2), Eye(2), new DenseVector(2), Covariance.Zero(2), true);
        Assert.Throws<ArgumentException>(() => steady.Update(V(1, 0), loss: new HuberLoss()));
    }

    [Theory, InlineData("huber"), InlineData("student")]
    public void PoseWithAWrongMarker(string name)
    {
        var s = MotorStates.Create(PGaGeometricSpace.Create(3));
        RealVector[] marks = [V(3, 1, 2), V(-4, 2, 1), V(1, -5, 3), V(0, 4, -2)];
        var random = new Random(0);
        var velocity = new RigidVelocity(V(0.3, 0, 0.05), DenseMatrix.OfArray(new[,] { { 0, -0.12, 0.02 }, { 0.12, 0, -0.05 }, { -0.02, 0.05, 0 } }));
        var x = s.Exp(new DenseVector(6));
        var start = s.CreateGaussian(x, Covariance.FromVariance(6, 1e-2));
        var (robust, normal) = (MotorFilter.Create(start, loss: GetLoss(name)), MotorFilter.Create(start));
        var errors = new double[2];
        for (var k = 0; k < 12; k++)
        {
            x = s.Move(s.Move(x, s.GetChange(velocity, 1)), Draw(random, 6, 0.02));
            var (r, t, _) = s.Decode(x);
            var z = marks.Select(m => r.TransposeThisAndMultiply(m - t) + Draw(random, 3, 0.05)).ToArray();
            if (k % 3 == 0) z[k % 4] += V(6, -5, 4);
            foreach (var f in new[] { robust, normal })
            {
                f.PredictVelocity(velocity, 1, Covariance.FromVariance(6, 4e-4));
                var result = f.Update(f.Measurements.Points(marks, z, Covariance.FromVariance(3, 0.0025)));
                Assert.True(result.IsConverged);
                if (f == robust && k % 3 == 0) Assert.True(result.Weights!.Min() == result.Weights![k % 4] && result.Weights!.Min() < 0.3);
            }

            errors[0] += Math.Pow(s.Difference(robust.Mean, x).L2Norm(), 2);
            errors[1] += Math.Pow(s.Difference(normal.Mean, x).L2Norm(), 2);
        }

        Assert.True(errors[0] < 0.1 * errors[1], $"{errors[0]} {errors[1]}");
        Assert.Equal(13, robust.Smooth().Count);
    }

    // --------------------------------------------------------------------------------------------- noise estimation

    private static readonly RealMatrix F = DenseMatrix.OfArray(new[,] { { 1, 0.1, 0 }, { 0, 1, 0.1 }, { 0, 0, 0.9 } });
    private static readonly RealMatrix G = DenseMatrix.OfArray(new[,] { { 0, 0 }, { 1, 0.2 }, { 0, 1 } });
    private static readonly RealMatrix H = DenseMatrix.OfArray(new double[,] { { 1, 0, 0 }, { 0, 1, 0 }, { 1, 0, 0 }, { 0, 1, 0 } });
    private static readonly RealMatrix H2 = DenseMatrix.OfArray(new double[,] { { 0, 0, 1 } });

    private static (RealVector First, RealVector Second)[] CreateData(int count)
    {
        var random = new Random(1);
        RealVector x = new DenseVector(3);
        var data = Enumerable.Range(0, count).Select(_ =>
        {
            x = F * x + G * Draw(random, 2).PointwiseMultiply(V(0.3, 0.5));

            return (H * x + Draw(random, 4, 0.2), H2 * x + Draw(random, 1, 0.8));
        }).ToArray();
        (data[3].Item1[1], data[7].Item1[2], data[9].Item1[0], data[9].Item1[1], data[9].Item1[2], data[9].Item1[3])
            = (double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN);

        return data;
    }

    private static LinearKalmanFilter Run((RealVector First, RealVector Second)[] data, NoiseEstimate[] e, Covariance? start = null)
    {
        var f = new LinearKalmanFilter(new DenseVector(3), start ?? Covariance.UnknownIn(3));
        var process = e[0].Through(G);
        for (var k = 0; k < data.Length; k++)
        {
            f.Predict(F, process);
            f.Update(data[k].First, H, e[1]);
            if (k % 3 == 0) f.Update(data[k].Second, H2, e[2]);
        }

        return f;
    }

    /// <summary>The derivative of the likelihood by the relative changes of the noises, from finite differences.</summary>
    private static double[] GetSlopes(Func<NoiseEstimate[], ILikelihoodFilter> run, NoiseEstimate[] estimates, double h = 1e-5)
        => estimates.SelectMany((e, i) =>
        {
            var n = e.Dimension;
            var evd = e.Matrix.Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Symmetric);
            var root = evd.EigenVectors * DenseMatrix.OfDiagonalVector(evd.EigenValues.Map(x => Math.Sqrt(x.Real))) * evd.EigenVectors.Transpose();
            var pairs = e.ParameterCount == n * (n + 1) / 2 ? Enumerable.Range(0, n).SelectMany(a => Enumerable.Range(0, a + 1).Select(b => (a, b)))
                : Enumerable.Range(0, n).Select(a => (a, b: a));
            var basis = e.ParameterCount == 1 ? [Eye(n) / Math.Sqrt(n)] : pairs.Select(p =>
            {
                RealMatrix m = new DenseMatrix(n, n);
                m[p.a, p.b] = m[p.b, p.a] = p.a == p.b ? 1 : Math.Sqrt(0.5);

                return m;
            }).ToArray();

            return basis.Select(x => (At(h * x) - At(-h * x)) / (2 * h));

            double At(RealMatrix x)
            {
                var changed = estimates.ToArray();
                changed[i] = new NoiseEstimate(root * (Eye(n) + x) * root) { IsFixed = true };

                return run(changed).LogLikelihood;
            }
        }).ToArray();

    [Fact]
    public void DerivativeOfTheLikelihood()
    {
        var data = CreateData(25);
        NoiseEstimate[] e =
        [
            new(DenseMatrix.OfArray(new[,] { { 0.1, 0.02 }, { 0.02, 0.2 } })) { IsFixed = true },
            new(DenseMatrix.OfArray(new[,] { { 0.05, 0.01 }, { 0.01, 0.03 } })) { IsFixed = true }, new(0.1) { IsFixed = true }
        ];
        foreach (var start in new Covariance?[] { null, Eye(3) })
        {
            var learner = Run(data, e, start).NoiseLearner!;
            var score = DenseVector.OfEnumerable(e.SelectMany(learner.GetScore));
            Near(DenseVector.OfArray(GetSlopes(x => Run(data, x, start), e)), score, 1e-7 * score.AbsoluteMaximum());
        }
    }

    [Fact]
    public void FitFindsTheLargestLikelihood()
    {
        var data = CreateData(300);
        NoiseEstimate[] e = [new(Eye(2)), new(Eye(2)), new(1)];
        var fit = NoiseFit.Find(() => Run(data, e), e);
        Assert.True(fit.IsConverged && !e[0].IsFixed);
        double[][] truth = [[0.09, 0.25], [0.04, 0.04], [0.64]];
        for (var i = 0; i < 3; i++)
            for (var j = 0; j < truth[i].Length; j++) Assert.InRange((e[i].Matrix[j, j] - truth[i][j]) / e[i].VarianceDeviations[j], -4, 4);
        foreach (var x in e) x.IsFixed = true;
        Assert.All(GetSlopes(x => Run(data, x), e), x => Assert.Equal(0, x, 2e-3));
    }

    [Theory, InlineData("full"), InlineData("diagonal"), InlineData("scale"), InlineData("group")]
    public void RunningEstimate(string structure)
    {
        var random = new Random(4);
        RealMatrix truth = structure switch
        {
            "full" => DenseMatrix.OfArray(new[,] { { 1, 0.3, 0 }, { 0.3, 0.5, 0.1 }, { 0, 0.1, 0.7 } }), "diagonal" => DenseMatrix.OfDiagonalArray([1, 0.2, 0.5]),
            "scale" => 0.4 * Eye(3), _ => 0.6 * Eye(3) + 0.2
        };
        var r = structure switch
        {
            "group" => SymmetricFiltering.CreateNoiseEstimate(3 * Eye(3), Ring), "full" => new NoiseEstimate(3 * Eye(3)),
            "diagonal" => new NoiseEstimate(3 * Eye(3), NoiseStructure.Diagonal), _ => new NoiseEstimate(3 * Eye(3), NoiseStructure.Scale)
        };
        Assert.Equal(structure switch { "full" => 6, "diagonal" => 3, "scale" => 1, _ => 2 }, r.ParameterCount);
        var (f, root) = (new LinearKalmanFilter(new DenseVector(3), Eye(3), false), truth.Cholesky().Factor);
        RealVector x = new DenseVector(3);
        for (var k = 0; k < 1500; k++)
        {
            x = 0.9 * x + Draw(random, 3, 0.1);
            f.Predict(0.9 * Eye(3), 0.01 * Eye(3));
            f.Update(x + root * Draw(random, 3), Eye(3), r);
        }

        Near(truth, r.Matrix, 0.2);
        for (var i = 0; i < 3; i++) Assert.InRange((r.Matrix[i, i] - truth[i, i]) / r.VarianceDeviations[i], -4, 4);
        if (structure == "group") Near(Ring.Average(r.Matrix), r.Matrix, 1e-12);
    }

    [Fact]
    public void MemoryFollowsAChange()
    {
        var random = new Random(5);
        NoiseEstimate[] noises = [new(1, memory: 60), new(1)];
        var filters = noises.Select(_ => new LinearKalmanFilter(new DenseVector(1), Eye(1), false)).ToArray();
        for (var k = 0; k < 900; k++)
        {
            var z = Draw(random, 1, k < 600 ? 1 : 4);
            for (var i = 0; i < 2; i++)
            {
                filters[i].Predict(Eye(1), 1e-6 * Eye(1));
                filters[i].Update(z, Eye(1), noises[i]);
            }
        }

        Assert.InRange(noises[0].Matrix[0, 0], 8, 24);
        Assert.True(noises[1].Matrix[0, 0] < 13);
    }

    [Theory, InlineData(UpdateMode.Iterated, 0.01), InlineData(UpdateMode.Invariant, 0.01), InlineData(UpdateMode.Unscented, 0.05)]
    public void CurvedStates(UpdateMode mode, double tolerance)
    {
        // The derivative leaves out the change of the linearisation, so it is only nearly exact.
        var s = MotorStates.Create(PGaGeometricSpace.Create(3));
        RealVector[] marks = [V(3, 1, 2), V(-4, 2, 1), V(1, -5, 3)];
        var random = new Random(7);
        var velocity = new RigidVelocity(V(0.3, 0, 0.05), new DenseMatrix(3, 3));
        var x = s.Exp(new DenseVector(6));
        var start = s.CreateGaussian(x, Covariance.FromVariance(6, 1e-4));
        var seen = Enumerable.Range(0, 8).Select(_ =>
        {
            x = s.Move(s.Move(x, s.GetChange(velocity, 1)), Draw(random, 6, 0.01));
            var (r, t, _) = s.Decode(x);

            return marks.Select(m => r.TransposeThisAndMultiply(m - t) + Draw(random, 3, 0.01)).ToArray();
        }).ToArray();
        NoiseEstimate[] e = [new(2e-4 * Eye(6), NoiseStructure.Scale) { IsFixed = true }, new(2e-4 * Eye(3), NoiseStructure.Diagonal) { IsFixed = true }];

        ILikelihoodFilter Run(NoiseEstimate[] e)
        {
            var f = MotorFilter.Create(start, mode);
            foreach (var z in seen)
            {
                f.PredictVelocity(velocity, 1, e[0]);
                f.Update(f.Measurements.Points(marks, z, e[1]));
            }

            return f;
        }

        var (slopes, learner) = (DenseVector.OfArray(GetSlopes(Run, e)), Run(e).NoiseLearner!);
        Near(slopes, DenseVector.OfEnumerable(e.SelectMany(learner.GetScore)), tolerance * slopes.AbsoluteMaximum());
    }

    [Fact]
    public void Tracker()
    {
        var random = new Random(9);
        var clean = DenseMatrix.Create(100, 3, (k, p) => Math.Cos(2 * Math.PI * (0.0502 * k - p / 3d)));
        var z = clean + DenseMatrix.OfRows(Enumerable.Range(0, 100).Select(_ => Draw(random, 3, 0.05)));
        var r = new NoiseEstimate(0.1 * Eye(3), NoiseStructure.Scale);

        PolyphaseTracker Run()
        {
            var f = new PolyphaseTracker(new PolyphaseModel(1000, [50], r, 1e-6) { FrequencyDeviation = 1 });
            f.Track(z);

            return f;
        }

        Assert.Throws<ArgumentException>(Run);
        Assert.True(NoiseFit.Find(Run, [r]).IsConverged);
        Assert.InRange((r.Matrix[0, 0] - 0.0025) / r.VarianceDeviations[0], -3, 3);

        // The noise of the amplitudes, and wrong samples.
        var q = new NoiseEstimate(1);
        var known = new PolyphaseTracker(new PolyphaseModel(1000, [50.2], 0.0025 * Eye(3), 0) { AmplitudeNoiseEstimate = q });
        known.Track(z);
        Assert.InRange(q.Matrix[0, 0], 0, 0.5);
        for (var k = 5; k < 100; k += 10) z[k, k % 3] += 3;
        var errors = new RobustLoss?[] { null, new StudentTLoss() }.Select(loss =>
        {
            var f = new PolyphaseTracker(new PolyphaseModel(1000, [50], 0.0025 * Eye(3), 1e-4) { FrequencyDeviation = 1, Loss = loss, GroupSize = 1 });
            f.Track(z);

            return Math.Abs(f.Estimate.Frequencies[0] - 50.2);
        }).ToArray();
        Assert.True(errors[1] < 0.5 * errors[0] && errors[1] < 0.08, $"{errors[0]} {errors[1]}");
    }

    [Fact]
    public void OtherFiltersAndWrongUse()
    {
        var random = new Random(8);
        var (accelerations, positions) = (new NoiseEstimate(1e-2 * Eye(6), NoiseStructure.Scale), new NoiseEstimate(1));
        var poses = new ExtendedPoseStates();
        var f = new InertialFilter(poses.CreateGaussian(poses.Exp(new DenseVector(9)), Covariance.FromVariance(9, 1e-4)));
        for (var k = 0; k < 40; k++)
        {
            f.PredictInertial(new DenseVector(3), V(0, 0, 9.80665), 0.05, accelerations);
            if (k % 2 == 1) f.Update(f.Measurements.Position(Draw(random, 3, 0.1), positions));
        }

        Assert.True(positions.Matrix[0, 0] < 0.2 && f.NoiseLearner!.Count == 20);
        f.AddLandmark(V(1, 2, 3), positions);
        f.PredictInertial(new DenseVector(3), V(0, 0, 9.80665), 0.05, accelerations);
        f.Update(f.Measurements.Landmarks([0], [V(1, 2, 3)], positions), loss: new HuberLoss());

        Assert.Throws<ArgumentException>(() => new NoiseEstimate(0));
        Assert.Throws<ArgumentException>(() => new NoiseEstimate(DenseMatrix.Create(2, 2, 1)));
        Assert.Throws<ArgumentException>(() => new NoiseEstimate(DenseMatrix.OfArray(new[,] { { 1, 0.5 }, { 0.5, 1 } }), NoiseStructure.Diagonal));
        Assert.Throws<ArgumentException>(() => SymmetricFiltering.CreateNoiseEstimate(DenseMatrix.OfDiagonalArray([1, 2, 3]), Ring));
        var e = new NoiseEstimate(Eye(2));
        Assert.Throws<ArgumentException>(() => new LinearKalmanFilter(new DenseVector(3), Eye(3)).Predict(Eye(3), e));
        Assert.Throws<ArgumentException>(() => new SymmetricKalmanFilter(Ring, new DenseVector(3), Eye(3)).Predict(Eye(3), new NoiseEstimate(Eye(3))));
        Assert.Throws<ArgumentException>(() => NoiseFit.Find(() => new LinearKalmanFilter(new DenseVector(1), Eye(1)), [e]));
    }
}

using System.Numerics;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.SymmetryOperators.Filtering;
using Float128 = NuGA.NET.Scalars.Float128;
using Float128Matrix = NuGA.NET.Scalars.Float128Matrix;

namespace NuGA.NET.QuadraticSpaces.Validations.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>Measures the accuracy of the linear filters and tests the covariances of all filters with simulated data.</summary>
/// <remarks>
/// The reference of the linear filter and its smoother is the solution of the whole problem in 128-bit arithmetic: all states and
/// measurements have one joint distribution, and one large matrix is inverted. The errors are in units of κ·ε. The condition number
/// κ comes from small random changes of all numbers of the problem.
/// </remarks>
public static class FilterEvaluator
{
    /// <summary>The kinds of the random linear problems.</summary>
    public static readonly IReadOnlyList<string> Strata =
        ["generic", "unknown start", "exact measurements", "nearly equal precise measurements", "scales 1e±4"];

    /// <summary>The errors of one quantity in units of κ·ε.</summary>
    /// <param name="Name">The quantity and the kind of the problem.</param>
    /// <param name="Median">The median of the errors.</param>
    /// <param name="Percentile95">The 95th percentile of the errors.</param>
    /// <param name="Largest">The largest error.</param>
    /// <param name="LargestInDeviations">
    /// The largest error in units of the standard deviation plus the size of the mean, or of their products for a covariance.
    /// </param>
    public sealed record Statistics(string Name, double Median, double Percentile95, double Largest, double LargestInDeviations)
    {
        /// <summary>True if the errors are larger than those that the arithmetic explains.</summary>
        /// <remarks>
        /// κ comes from the numbers of the problem only. The filter also rounds the state between the steps, and a very precise
        /// measurement can make that error larger. So a few errors over 10 κ·ε are allowed as long as they do not matter.
        /// </remarks>
        public bool IsDefect => !(Median <= 10) || !(Percentile95 <= 10) && !(LargestInDeviations <= 1e-8);
    }

    /// <summary>The test of one filter at one time.</summary>
    /// <param name="Name">The filter.</param>
    /// <param name="Time">The number of steps in time.</param>
    /// <param name="Result">The test of the normalised squared errors.</param>
    public sealed record ConsistencyCase(string Name, int Time, ConsistencyResult Result);

    /// <summary>The errors of an update mode.</summary>
    /// <param name="Problem">The measurements.</param>
    /// <param name="Mode">The update mode.</param>
    /// <param name="First">The mean angle between the estimated and the true attitude after the first measurement, in degrees.</param>
    /// <param name="Last">The same angle after the last measurement.</param>
    public sealed record ModeError(string Problem, UpdateMode Mode, double First, double Last);

    private const double Change = 1e-20;

    private static double Normal(this Random random) => MathNet.Numerics.Distributions.Normal.Sample(random, 0, 1);

    private static RealVector Vector(this Random random, int n, double scale = 1) => DenseVector.Create(n, _ => scale * random.Normal());

    private static RealMatrix Matrix(this Random random, int n, int m) => DenseMatrix.Create(n, m, (_, _) => random.Normal());

    private static RealMatrix Diagonal(double[] d) => DenseMatrix.CreateDiagonal(d.Length, d.Length, i => d[i]);

    private static RealMatrix Empty(int rows) => new DenseMatrix(rows, 0);

    // ------------------------------------------------------------------------------------------------- linear filters

    /// <summary>F, H, G, R, the start S·u + D·c, the offsets, and one column of measured values for each time.</summary>
    private sealed record Problem(RealMatrix F, RealMatrix H, RealMatrix G, RealMatrix R, RealMatrix S, RealMatrix D, RealMatrix C, RealMatrix Z)
    {
        public Float128Matrix[] ToExact() => new[] { F, H, G, R, S, D, C, Z }.Select(Float128Matrix.FromReal).ToArray();
    }

    private static Problem MakeProblem(Random random, int stratum, int n, int m, int steps)
    {
        var p = new Problem(DenseMatrix.CreateIdentity(n) + 0.2 * random.Matrix(n, n), random.Matrix(m, n), 0.3 * random.Matrix(n, 1),
            0.3 * DenseMatrix.CreateIdentity(m), random.Matrix(n, n), Empty(n), random.Matrix(n, 1), 3 * random.Matrix(m, steps));
        switch (stratum)
        {
            case 1:
                return p with { S = Empty(n), D = DenseMatrix.CreateIdentity(n) };
            case 2:
                return p with { R = p.R.SubMatrix(0, m, 1, m - 1) };
            case 3:
                p.H.SetRow(1, p.H.Row(0) + random.Vector(n, 1e-3));

                return p with { R = 1e-6 * DenseMatrix.CreateIdentity(m) };
            case 4:
                double[] Units(int k) => Enumerable.Range(0, k).Select(_ => Math.Pow(10, 8 * random.NextDouble() - 4)).ToArray();
                var (us, vs) = (Units(n), Units(m));
                var (u, v, w) = (Diagonal(us), Diagonal(vs), Diagonal([.. us.Select(x => 1 / x)]));

                return p with { F = u * p.F * w, H = v * p.H * w, G = u * p.G, R = v * p.R, S = u * p.S, C = u * p.C, Z = v * p.Z };
            default:
                return p;
        }
    }

    private static Float128Matrix Stack(Float128Matrix a, Float128Matrix b) => a.Transpose().Append(b.Transpose()).Transpose();

    private static Float128Matrix Placed(Float128Matrix a, int start, int columns)
    {
        var result = new Float128Matrix(a.Rows, columns);
        for (var i = 0; i < a.Rows; i++)
            for (var j = 0; j < a.Columns; j++) result[i, start + j] = a[i, j];

        return result;
    }

    /// <summary>The means and covariances of all states given all measurements, for a start with the mean 0.</summary>
    private static (Float128Matrix Mean, Float128Matrix Covariance)[] SolveJointly(Float128Matrix[] problem)
    {
        var (f, h, g, r, s, d) = (problem[0], problem[1], problem[2], problem[3], problem[4], problem[5]);
        var (c, z) = (problem[6], problem[7]);
        var (n, steps, q) = (h.Columns, z.Columns, d.Columns);
        var size = s.Columns + steps * r.Columns + (steps - 1) * g.Columns;
        var (a, b, mean, at) = (Placed(s, 0, size), d, new Float128Matrix(n, 1), s.Columns);
        var states = new List<(Float128Matrix Mean, Float128Matrix A, Float128Matrix B)>();
        Float128Matrix? noise = null, blind = null, e = null;
        for (var k = 0; k < steps; k++)
        {
            var row = h * a + Placed(r, at, size);
            at += r.Columns;
            var (seen, rest) = (h * b, z.Column(k) - h * mean);
            (noise, blind, e) = noise is null ? (row, seen, rest) : (Stack(noise, row), Stack(blind!, seen), Stack(e!, rest));
            states.Add((mean, a, b));
            if (k == steps - 1) break;

            (a, b, mean) = (f * a + Placed(g, at, size), f * b, f * mean + c);
            at += g.Columns;
        }

        // The most probable numbers u and c with N·u + B·c = e, for the independent numbers u and the unknown numbers c.
        var total = Stack((noise! * noise!.Transpose()).Append(blind!), blind!.Transpose().Append(new Float128Matrix(q, q)));
        var right = Stack(e!, new Float128Matrix(q, 1));

        return states.Select(x =>
        {
            var k = (x.A * noise.Transpose()).Append(x.B);
            var y = total.Solve(right.Append(k.Transpose()));

            return (x.Mean + k * y.Column(0), x.A * x.A.Transpose() - k * y.SubColumns(1, n));
        }).ToArray();
    }

    /// <summary>The largest errors of the means and of the covariances, in units of the standard deviations and the means.</summary>
    private static double[] GetErrors((Float128Matrix Mean, Float128Matrix Covariance)[] actual, (Float128Matrix Mean, Float128Matrix Covariance)[] truth)
    {
        double[] result = [0, 0];
        for (var k = 0; k < truth.Length; k++)
        {
            var (m, p) = truth[k];
            var units = Enumerable.Range(0, m.Rows).Select(i => Math.Sqrt(Math.Abs(p[i, i].ToDouble())) + Math.Abs(m[i, 0].ToDouble())).ToArray();
            var (dm, dp) = (actual[k].Mean - m, actual[k].Covariance - p);
            for (var i = 0; i < m.Rows; i++)
            {
                result[0] = Math.Max(result[0], Math.Abs(dm[i, 0].ToDouble()) / units[i]);
                for (var j = 0; j < m.Rows; j++) result[1] = Math.Max(result[1], Math.Abs(dp[i, j].ToDouble()) / units[i] / units[j]);
            }
        }

        return result;
    }

    /// <summary>The errors of the linear filter with its smoother.</summary>
    public static IReadOnlyList<Statistics> MeasureLinearFilter(int trials = 40, int seed = 42, int dimension = 3, int measured = 2, int steps = 4)
    {
        var errors = new Dictionary<string, List<(double Relative, double InDeviations)>>();
        for (var trial = 0; trial < trials; trial++)
        {
            var random = new Random(seed * 7919 + trial);
            var stratum = trial % Strata.Count;
            var p = MakeProblem(random, stratum, dimension, measured, steps);
            var filter = new LinearKalmanFilter(new DenseVector(dimension), new Covariance(p.S, p.D));
            for (var k = 0; k < steps; k++)
            {
                filter.Update(p.Z.Column(k), p.H, new Covariance(p.R));
                if (k < steps - 1) filter.Predict(p.F, new Covariance(p.G), p.C.Column(0));
            }

            var actual = filter.Smooth().Select(x => (Float128Matrix.FromVector(x.Mean), Float128Matrix.FromReal(x.Covariance.Matrix))).ToArray();
            var exact = p.ToExact();
            var truth = SolveJointly(exact);
            var error = GetErrors(actual, truth);
            double[] kappa = [1, 1];
            for (var i = 0; i < 3; i++)
            {
                var other = GetErrors(SolveJointly(exact.Select(a => a.Map(x => x * (Float128.One + (Float128)(Change * (2 * random.NextDouble() - 1))))).ToArray()), truth);
                for (var j = 0; j < 2; j++) kappa[j] = Math.Max(kappa[j], other[j] / Change);
            }

            foreach (var (j, name) in new[] { (0, "mean"), (1, "covariance") })
            {
                var key = $"{name}, {Strata[stratum]}";
                if (!errors.TryGetValue(key, out var list)) errors[key] = list = [];
                list.Add((error[j] / (kappa[j] * (Math.BitIncrement(1.0) - 1)), error[j]));
            }
        }

        return errors.Select(x =>
        {
            var sorted = x.Value.Select(y => y.Relative).Order().ToArray();
            double At(double f) => sorted[(int)Math.Round(f * (sorted.Length - 1))];

            return new Statistics(x.Key, At(0.5), At(0.95), sorted[^1], x.Value.Max(y => y.InDeviations));
        }).ToArray();
    }

    // ---------------------------------------------------------------------------------------------- simulated filters

    private static readonly RealMatrix Points = DenseMatrix.OfArray(new double[,] { { 4, 0, 0 }, { 0, 5, 0 }, { 0, 0, 3 }, { -3, 2, 1 } });

    private static readonly RealVector Gravity = DenseVector.OfArray([0, 0, -9.81]);

    private static RealVector V(params double[] x) => DenseVector.OfArray(x);

    private static Func<Random, IEnumerable<(Gaussian<CanonicalSimilitude, SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>>, CanonicalSimilitude)>>
        MakePose(UpdateMode mode, double angle, int steps = 3, string kind = "points", bool smooths = false)
    {
        var s = MotorStates.Create(PGaGeometricSpace.Create(3));
        var (p, q) = (s.GetCovariance(1, angle), s.GetCovariance(0.02, 0.02));
        var motion = new RigidVelocity(V(0.5, 0, 0), DenseMatrix.OfArray(new[,] { { 0, -0.2, 0.1 }, { 0.2, 0, 0 }, { -0.1, 0, 0 } }));
        var (one, step) = (s.Exp(new DenseVector(6)), s.Exp(s.GetChange(motion)));
        var points = Points.EnumerateRows().ToArray();

        return random =>
        {
            var x = s.Move(one, p.Root * random.Vector(6));
            var f = MotorFilter.Create(s.CreateGaussian(one, p), mode);
            var pairs = new List<(Gaussian<CanonicalSimilitude, SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>> Estimate, CanonicalSimilitude Truth)>();
            for (var k = 0; k < steps; k++)
            {
                if (k > 0)
                {
                    x = s.Move(x.Compose(step), q.Root * random.Vector(6));
                    f.PredictVelocity(motion, 1, q);
                }

                var pose = s.Decode(x);
                var (r, t) = (pose.Rotation, pose.Translation);
                RealVector[] Seen(RealVector[] y) => y.Select(v => r.Transpose() * (v - t) + random.Vector(3, 0.1)).ToArray();
                var noise = Covariance.FromVariance(3, 0.01);
                switch (kind)
                {
                    case "points":
                        f.Update(f.Measurements.Points(points, Seen(points), noise));
                        break;
                    case "far points":
                        var far = points.Select(v => 10 * v).ToArray();
                        f.Update(f.Measurements.Points(far, Seen(far), noise));
                        break;
                    case "marks on the body":
                        var marks = points.Take(3).Select(v => 0.25 * v).ToArray();
                        f.Update(f.Measurements.Points(marks, marks.Select(v => r * v + t + random.Vector(3, 0.1)).ToArray(), noise, Frame.World));
                        break;
                    default:
                        var error = s.GetCovariance(0.1, 0.5);
                        f.Update(f.Measurements.Motor(s.CreateGaussian(s.Move(x, error.Root * random.Vector(6)), error)));
                        break;
                }

                pairs.Add((f.Estimate, x));
            }

            return smooths ? f.Smooth().Zip(pairs, (g, y) => (g, y.Truth)) : pairs;
        };
    }

    private static SimulationResult SimulateNavigation(int runs, int seed)
    {
        var p = Covariance.FromDeviations(0.4, 0.4, 0.4, 0.5, 0.5, 0.5, 1, 1, 1);
        var b = Covariance.FromDeviations(0.02, 0.02, 0.02, 0.1, 0.1, 0.1);
        var noise = Covariance.FromDeviations(0.01, 0.01, 0.01, 0.1, 0.1, 0.1);
        var s = new ExtendedPoseStates();
        var (start, points) = (s.Encode(DenseMatrix.CreateIdentity(3), V(1, 0, 0), V(0, 0, 0)), Points.EnumerateRows().ToArray());

        return Consistency.Simulate(random =>
        {
            var f = new InertialFilter(s.CreateGaussian(start, p), Gaussian.OfVector(new DenseVector(6), b), Gravity);
            var (x, biases) = (s.Move(start, p.Root * random.Vector(9)), b.Root * random.Vector(6));
            var (w, a, one) = (V(0.1, 0.2, 0.5), V(0.5, 0, 9.5), Covariance.FromVariance(3, 0.01));
            var pairs = new[] { (f.Estimate, (x, biases)) }.ToList();
            pairs.Clear();
            for (var k = 0; k < 3; k++)
            {
                for (var i = 0; i < 5; i++)
                {
                    f.PredictInertial(w, a, 0.1, noise);
                    var e = biases + noise.Root * random.Vector(6);
                    x = s.GetInertialStep(x, w - e.SubVector(0, 3), a - e.SubVector(3, 3), 0.1, Gravity).State;
                }

                var (r, t) = s.Decode(x);
                f.Update(f.Measurements.Points(points, points.Select(v => r.Transpose() * (v - t.Column(1)) + random.Vector(3, 0.1)).ToArray(), one));
                f.Update(f.Measurements.Position(t.Column(1) + random.Vector(3, 0.1), one));
                pairs.Add((f.Estimate, (x, biases)));
            }

            return pairs;
        }, runs, seed);
    }

    private static SimulationResult SimulateSubspace(int runs, int seed)
    {
        var space = EuclideanQuadraticSpace.Euclidean(4);
        var s = SubspaceStates.CreateWithVelocity(space, 2);
        var p = Covariance.FromDeviations(0.2, 0.2, 0.2, 0.2, 0.05, 0.05, 0.05, 0.05);
        var start = (space.Subspace(DenseMatrix.CreateIdentity(4).SubMatrix(0, 4, 0, 2)), space.BivectorFromCoefficientsMatrix(new DenseMatrix(4, 4)));

        return Consistency.Simulate(random =>
        {
            var x = s.Move(start, p.Root * random.Vector(8));
            var f = SubspaceMotionFilter.Create(s.CreateGaussian(start, p));
            var pairs = new[] { (f.Estimate, x) }.ToList();
            pairs.Clear();
            for (var k = 0; k < 3; k++)
            {
                if (k > 0)
                {
                    var step = SubspaceMotionFilter.Create(s.CreateGaussian(x));
                    step.PredictMotion(1, 1e-3);
                    x = step.Estimate.Sample(random);
                    f.PredictMotion(1, 1e-3);
                }

                f.Update(f.Measurements.Subspace(s.Subspaces.Move(x.Item1, random.Vector(4, 0.1)), Covariance.FromVariance(4, 0.01)));
                pairs.Add((f.Estimate, x));
            }

            return pairs;
        }, runs, seed);
    }

    private static SimulationResult SimulateCircle(int runs, int seed)
    {
        var (s, m) = (new RoundStates(EuclideanQuadraticSpace.Euclidean(3), 2), MotorStates.Create(PGaGeometricSpace.Create(3)));
        var start = s.Check(new Round(V(1, 0, 0), s.Space.Subspace(DenseMatrix.CreateIdentity(3).SubMatrix(0, 3, 0, 2)), 2));
        var (p, q, step) = (s.GetCovariance(0.3, 0.2, 0.1), m.GetCovariance(0.05, 0.05), m.Exp(V(0.3, 0, 0.1, 0, 0.2, 0.1)));

        return Consistency.Simulate(random =>
        {
            var x = s.Move(start, p.Root * random.Vector(6));
            var f = new RoundFilter(s.CreateGaussian(start, p));
            var pairs = new List<(Gaussian<Round, RoundTangent>, Round)>();
            for (var k = 0; k < 3; k++)
            {
                if (k > 0)
                {
                    var truth = new RoundFilter(s.CreateGaussian(x));
                    truth.PredictMotion(m.CreateGaussian(m.Move(step, q.Root * random.Vector(6))));
                    x = truth.Mean;
                    f.PredictMotion(m.CreateGaussian(step, q));
                }

                var basis = x.Direction!.GetBasisMatrix();
                f.Update(f.Measurements.Points(Enumerable.Range(0, 8).Select(_ =>
                    x.Center + basis * (x.Radius * random.Vector(2).Normalize(2)) + random.Vector(3, 0.05)).ToArray(), 0.0025));
                pairs.Add((f.Estimate, x));
            }

            return pairs;
        }, runs, seed);
    }

    /// <summary>Three phases with noise, whose phasors and frequency change slowly. The estimates are taken after 20, 40 and 60 samples.</summary>
    private static SimulationResult SimulateTracker(bool isKnown, int runs, int seed)
    {
        var model = new PolyphaseModel(1000, [50], Covariance.FromVariance(3, 4e-4), 1e-3)
        {
            FrequencyDeviation = isKnown ? null : 1, FrequencyNoise = isKnown ? 0 : 0.5
        };
        var states = new VectorStates(isKnown ? 6 : 7);

        return Consistency.Simulate(random =>
        {
            var z = new[] { (0.0, 0.0), (0, 0), (0.8, 0.6) }.Select(m => new Complex(m.Item1 + 0.1 * random.Normal(), m.Item2 + 0.1 * random.Normal())).ToArray();
            var frequency = isKnown ? 50 : 50 + random.Normal();
            var tracker = new PolyphaseTracker(model, false);
            var pairs = new List<(Gaussian<RealVector, VectorTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>>, RealVector)>();
            for (var k = 0; k < 60; k++)
            {
                if (k > 0)
                {
                    var turn = Complex.FromPolarCoordinates(1, 2 * Math.PI * frequency / 1000);
                    z = z.Select(x => turn * x + 1e-3 * new Complex(random.Normal(), random.Normal())).ToArray();
                    if (!isKnown) frequency += Math.Sqrt(0.5e-3) * random.Normal();
                }

                tracker.Update(DenseVector.Create(3, p => z.Select((x, s) => (x * Complex.FromPolarCoordinates(1, 2 * Math.PI * p * s / 3)).Real).Sum()
                                                          + 0.02 * random.Normal()));
                if (k % 20 != 19) continue;

                var truth = z.SelectMany(x => new[] { x.Real, x.Imaginary });
                var e = tracker.Estimate;
                pairs.Add((new(states, e.Mean, e.Covariance), DenseVector.OfEnumerable(isKnown ? truth : truth.Prepend(frequency))));
            }

            return pairs;
        }, runs, seed);
    }

    /// <summary>Tests whether the errors of the filters have the estimated covariance.</summary>
    /// <param name="runs">The number of runs of each filter.</param>
    /// <param name="seed">The seed of the random numbers.</param>
    /// <param name="probability">The probability that a correct filter passes one test.</param>
    public static IReadOnlyList<ConsistencyCase> CheckConsistency(int runs = 1000, int seed = 42, double probability = 0.9999)
        => new[]
        {
            ("pose", Consistency.Simulate(MakePose(UpdateMode.Iterated, 0.7), runs, seed)),
            ("smoothed pose", Consistency.Simulate(MakePose(UpdateMode.Iterated, 0.7, smooths: true), runs, seed)),
            ("inertial navigation", SimulateNavigation(runs, seed)), ("subspace", SimulateSubspace(runs, seed)), ("circle", SimulateCircle(runs, seed)),
            ("polyphase signal", SimulateTracker(true, runs, seed)), ("polyphase signal with an unknown frequency", SimulateTracker(false, runs, seed))
        }.SelectMany(x => Enumerable.Range(0, 3).Select(k => new ConsistencyCase(x.Item1, k, x.Item2.At(k, probability)))).ToArray();

    /// <summary>The errors of the update modes for a body with a large first error.</summary>
    /// <remarks>The quadrature is not in this comparison: for the six numbers of a pose it needs 5⁶ points in every update.</remarks>
    /// <param name="runs">The number of runs.</param>
    /// <param name="seed">The seed of the random numbers.</param>
    /// <param name="angle">The standard deviation of the first attitude about each axis, in degrees. The one of the position is 1.</param>
    /// <param name="steps">The number of measurements.</param>
    public static IReadOnlyList<ModeError> CompareUpdateModes(int runs = 400, int seed = 42, double angle = 40, int steps = 12)
    {
        var s = MotorStates.Create(PGaGeometricSpace.Create(3));
        var results = new List<ModeError>();
        foreach (var kind in new[] { "points", "far points", "marks on the body", "measured poses" })
            foreach (var mode in new[] { UpdateMode.Iterated, UpdateMode.SingleStep, UpdateMode.Invariant, UpdateMode.Unscented })
            {
                // There is no such update.
                if ((kind, mode) == ("measured poses", UpdateMode.Invariant)) continue;

                var run = MakePose(mode, angle * Math.PI / 180, steps, kind);
                var angles = new double[runs][];
                Parallel.For(0, runs, k => angles[k] = run(new Random(seed * 7919 + k)).Select(x =>
                    2 * Math.Asin(Math.Min(1, (s.Decode(x.Item1.Mean).Rotation - s.Decode(x.Item2).Rotation).FrobeniusNorm() / Math.Sqrt(8))) * 180 / Math.PI).ToArray());
                results.Add(new ModeError(kind, mode, angles.Average(a => a[0]), angles.Average(a => a[^1])));
            }

        return results;
    }

    /// <summary>Runs everything and prints the results.</summary>
    /// <param name="trials">The number of random linear problems.</param>
    /// <param name="runs">The number of runs of each simulated filter.</param>
    public static void RunFullBenchmarks(int trials = 200, int runs = 1000)
    {
        foreach (var x in MeasureLinearFilter(trials))
            Console.WriteLine($"{x.Name,-50} median {x.Median,8:G3}  p95 {x.Percentile95,8:G3}  max {x.Largest,8:G3}  in deviations {x.LargestInDeviations,8:G3} {(x.IsDefect ? "FAIL" : "")}");
        foreach (var x in CheckConsistency(runs))
            Console.WriteLine($"{x.Name,-25} time {x.Time}  {x.Result.Mean:F3} in [{x.Result.Lower:F3}, {x.Result.Upper:F3}] {(x.Result.IsConsistent ? "" : "FAIL")}");
        foreach (var x in CompareUpdateModes(Math.Max(1, runs / 5)))
            Console.WriteLine($"{x.Problem,-20} {x.Mode,-12} first {x.First,7:F2}°  last {x.Last,7:F2}°");
    }
}

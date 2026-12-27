using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using Float128 = NuGA.NET.Scalars.Float128;
using Float128Matrix = NuGA.NET.Scalars.Float128Matrix;

namespace NuGA.NET.QuadraticSpaces.Validations.Outermorphisms;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

/// <summary>Measures the accuracy of the outermorphisms against references in 128-bit arithmetic.</summary>
/// <remarks>
/// Random matrices map random blades, bivectors and hyperplanes between spaces of any metric. A blade is compared by all its
/// coefficients, which are minors in the reference, so its weight and orientation are included. The errors are in units of κ·ε. The
/// condition number κ comes from small random changes of the matrix, the metric and the object. A quarter of the trials also check
/// the pseudoinverse, the polar decomposition, the exponential, the logarithm and the invariants.
/// </remarks>
public static class OutermorphismAccuracyEvaluator
{
    /// <summary>The kinds of the random matrices.</summary>
    public static readonly IReadOnlyList<string> Strata = ["generic", "nearly singular", "scales 1e±4"];

    /// <summary>The errors of one operation.</summary>
    /// <param name="Name">The spaces, the operation and the kind of the matrix.</param>
    /// <param name="Median">The median of the errors in units of κ·ε.</param>
    /// <param name="Percentile95">The 95th percentile of the errors in units of κ·ε.</param>
    /// <param name="LargestRelative">The largest relative error.</param>
    /// <param name="Limit">
    /// The largest percentile that counts as correct. It is larger for the functions, whose results come from several factorizations.
    /// </param>
    public sealed record Statistics(string Name, double Median, double Percentile95, double LargestRelative, double Limit)
    {
        /// <summary>True if the errors are larger than those that the arithmetic explains.</summary>
        /// <remarks>
        /// κ is an estimate from a few random changes, so a relative error of 1e-12 is always allowed.
        /// </remarks>
        public bool IsDefect => !(Percentile95 <= Limit) && !(LargestRelative <= 1e-12);
    }

    private const double Change = 1e-20;

    private static double Normal(Random random) => MathNet.Numerics.Distributions.Normal.Sample(random, 0, 1);

    private static RealMatrix Draw(Random random, int m, int n) => DenseMatrix.Create(m, n, (_, _) => Normal(random));

    private static RealMatrix DrawMatrix(Random random, int stratum, int m, int n)
    {
        var a = Draw(random, m, n);
        if (stratum == 1)
        {
            var svd = a.Svd();
            var k = Math.Min(m, n);
            var s = new DenseMatrix(m, n);
            for (var i = 0; i < k; i++) s[i, i] = i == k - 1 ? 1e-8 * svd.S[0] : svd.S[i];

            return svd.U * s * svd.VT;
        }

        if (stratum == 2)
            for (var i = 0; i < m; i++) a.SetRow(i, Math.Pow(10, 8 * random.NextDouble() - 4) * a.Row(i));

        return a;
    }

    private static IEnumerable<int[]> Subsets(int n, int k)
        => k == 0 ? [[]] : Enumerable.Range(k - 1, n - k + 1).SelectMany(last => Subsets(last, k - 1).Select(s => (int[])[.. s, last]));

    /// <summary>All coefficients of c·a₁ ∧ … ∧ a_k as one column.</summary>
    private static Float128Matrix Minors(Float128Matrix a, Float128 c)
    {
        var rows = Subsets(a.Rows, a.Columns).ToArray();
        var result = new Float128Matrix(rows.Length, 1);
        for (var r = 0; r < rows.Length; r++)
        {
            var block = new Float128Matrix(a.Columns, a.Columns);
            for (var i = 0; i < a.Columns; i++)
                for (var j = 0; j < a.Columns; j++) block[i, j] = a[rows[r][i], j];
            result[r, 0] = c * block.Determinant();
        }

        return result;
    }

    private static Float128Matrix Coefficients(QuadraticSubspaceBase blade) => Minors(Float128Matrix.FromReal(blade.BasisMatrix), blade.Weight);

    private static Float128Matrix Changed(Float128Matrix a, Random random, bool isSymmetric)
    {
        var result = new Float128Matrix(a.Rows, a.Columns);
        for (var i = 0; i < a.Rows; i++)
            for (var j = 0; j < a.Columns; j++)
                result[i, j] = isSymmetric && j < i ? result[j, i] : a[i, j] * (1 + (Float128)(Change * (2 * random.NextDouble() - 1)));

        return result;
    }

    private sealed record Case(
        string Name, Float128Matrix Actual, Float128Matrix[] Inputs, Func<Float128Matrix[], Float128Matrix> Exact, bool IsFunction = false);

    // --------------------------------------------------------------------------------- references for the functions of maps

    /// <summary>The isometry of the polar decomposition by Newton's method.</summary>
    private static Float128Matrix PolarIsometry(Float128Matrix a, Float128Matrix metricIn, Float128Matrix metricOut)
    {
        for (var i = 0; i < 60; i++)
        {
            var next = (Float128)0.5 * (a + metricOut.Solve(a.Inverse().Transpose() * metricIn));
            var change = (next - a).Norm / next.Norm;
            a = next;
            if (change <= 1e-27) break;
        }

        return a;
    }

    private static SylvesterQuadraticSpace DrawDefinite(Random random, int n)
    {
        var a = Draw(random, n, n);
        var m = a.TransposeAndMultiply(a) + 0.1 * DenseMatrix.CreateIdentity(n);

        return SylvesterQuadraticSpace.Sylvester(0.5 * (m + m.Transpose()));
    }

    private static IEnumerable<Case> FunctionCases<TIn>(Random random, int stratum, TIn space, int n, int m) where TIn : QuadraticSpaceBase
    {
        var (x, y) = (DrawDefinite(random, n), DrawDefinite(random, m));
        var f = Outermorphism.FromMatrix(x, y, DrawMatrix(random, stratum, m, n));
        Float128Matrix[] inputs = [Float128Matrix.FromReal(f.Matrix), Float128Matrix.FromReal(x.MetricMatrix), Float128Matrix.FromReal(y.MetricMatrix)];
        yield return new Case("pseudoinverse", Float128Matrix.FromReal(f.Pseudoinverse(Math.Min(m, n)).Matrix), inputs, a => m >= n
            ? (a[0].Transpose() * a[2] * a[0]).Solve(a[0].Transpose() * a[2])
            : a[1].Solve(a[0].Transpose() * (a[0] * a[1].Solve(a[0].Transpose())).Inverse()), true);
        if (m == n)
            yield return new Case("polar decomposition", Float128Matrix.FromReal(f.PolarDecomposition().Isometry.Matrix), inputs,
                a => PolarIsometry(a[0], a[1], a[2]), true);

        var map = Outermorphism.FromMatrix(space, DrawMatrix(random, stratum, n, n));
        var exact = Float128Matrix.FromReal(map.Matrix);
        yield return new Case("adjugate", Float128Matrix.FromReal(map.Adjugate().Matrix), [exact], a => a[0].Determinant() * a[0].Inverse(), true);
        yield return new Case("characteristic coefficients", Float128Matrix.FromReal(DenseMatrix.OfColumnArrays(map.CharacteristicCoefficients())), [exact], a =>
        {
            var result = new Float128Matrix(n + 1, 1) { [0, 0] = 1 };
            for (var k = 1; k <= n; k++)
                foreach (var s in Subsets(n, k))
                {
                    var minor = new Float128Matrix(k, k);
                    for (var i = 0; i < k; i++)
                        for (var j = 0; j < k; j++) minor[i, j] = a[0][s[i], s[j]];
                    result[k, 0] += minor.Determinant();
                }

            return result;
        }, true);

        var d = Draw(random, n, n);
        yield return new Case("exponential", Float128Matrix.FromReal(OuterDerivation.FromMatrix(space, d).Exp().Matrix), [Float128Matrix.FromReal(d)],
            a => Float128Matrix.Exp(a[0]), true);
        var near = OuterDerivation.FromMatrix(space, 0.5 / d.FrobeniusNorm() * d).Exp();
        yield return new Case("logarithm", Float128Matrix.FromReal(near.Log().Matrix), [Float128Matrix.FromReal(near.Matrix)], a => Float128Matrix.PrincipalLog(a[0]), true);
        if (space.IsDegenerate) yield break;
        var metric = Float128Matrix.FromReal(space.MetricMatrix);
        yield return new Case("polar decomposition, any metric", Float128Matrix.FromReal(near.PolarDecomposition().Isometry.Matrix),
            [Float128Matrix.FromReal(near.Matrix), metric, metric.Transpose()], a => PolarIsometry(a[0], a[1], a[1]), true);
    }

    /// <summary>The errors of all operations for random m×n matrices between two spaces.</summary>
    public static IReadOnlyList<Statistics> Measure<TIn, TInSub, TInBiv, TInSim>(
        QuadraticSpace<TIn, TInSub, TInBiv, TInSim> inputSpace, SylvesterQuadraticSpace outputSpace, int trials = 24, int seed = 42)
        where TIn : QuadraticSpace<TIn, TInSub, TInBiv, TInSim>
        where TInSub : QuadraticSubspace<TIn, TInSub, TInBiv, TInSim>
        where TInBiv : QuadraticBivector<TIn, TInSub, TInBiv, TInSim>
        where TInSim : QuadraticSimilitude<TIn, TInSub, TInBiv, TInSim>
    {
        var (n, m) = (inputSpace.Dimensions, outputSpace.Dimensions);
        var (metricIn, metricOut) = (Float128Matrix.FromReal(inputSpace.MetricMatrix), Float128Matrix.FromReal(outputSpace.MetricMatrix));
        var errors = new Dictionary<string, List<(double Units, double Relative)>>();

        var functions = new HashSet<string>();
        for (var trial = 0; trial < trials; trial++)
        {
            var random = new Random(seed + 7919 * trial + 104729 * n + 1299709 * m);
            var stratum = trial % Strata.Count;
            var a = DrawMatrix(random, stratum, m, n);
            var map = Outermorphism.FromMatrix((TIn)inputSpace, outputSpace, a);
            var k = 1 + random.Next(Math.Min(4, Math.Min(m, n)));
            var blade = inputSpace.Subspace(Draw(random, n, k), Normal(random));
            var c = Draw(random, n, n);
            var bivector = inputSpace.BivectorFromCoefficientsMatrix(c - c.Transpose());
            var upper = Float128Matrix.FromReal(bivector.CoefficientsMatrix.UpperTriangle());
            var exact = Float128Matrix.FromReal(a);

            var cases = new List<Case>
            {
                new("blade", Coefficients(map.MapSubspace(blade)), [exact, Float128Matrix.FromReal(blade.BasisMatrix)],
                    x => Minors(x[0] * x[1], blade.Weight)),
                new("bivector", Float128Matrix.FromReal(map.MapBivector(bivector).CoefficientsMatrix), [exact, upper],
                    x => x[0] * (x[1] - x[1].Transpose()) * x[0].Transpose())
            };

            if (!inputSpace.IsDegenerate)
                cases.Add(new Case("adjoint", Float128Matrix.FromReal(map.Adjoint().Matrix), [exact, metricIn, metricOut],
                    x => x[1].Solve(x[0].Transpose() * x[2])));

            if (m == n)
            {
                var determinant = new Float128Matrix(1, 1) { [0, 0] = Outermorphism.FromMatrix((TIn)inputSpace, a).Determinant() };
                cases.Add(new Case("determinant", determinant, [exact], x => new Float128Matrix(1, 1) { [0, 0] = x[0].Determinant() }));
                var target = outputSpace.Subspace(Draw(random, n, k), 1.0);
                cases.Add(new Case("pull-back", Coefficients(PullBack(map, target)), [exact, Float128Matrix.FromReal(target.BasisMatrix)],
                    x => Minors(x[0].Solve(x[1]), x[0].Determinant() * target.Weight)));
                cases.Add(new Case("map of normals", Float128Matrix.FromReal(map.InverseAdjoint().Matrix), [exact, metricIn, metricOut],
                    x => x[2].Solve(x[0].Transpose().Solve(x[1]))));
            }

            if (trial < Math.Max(Strata.Count, trials / 4)) cases.AddRange(FunctionCases(random, stratum, (TIn)inputSpace, n, m));

            foreach (var item in cases)
            {
                var truth = item.Exact(item.Inputs);
                var size = truth.Norm;
                var kappa = 1.0;
                for (var i = 0; i < 8; i++)
                {
                    var other = item.Inputs.Select((x, j) => Changed(
                        x, random, item.IsFunction ? j > 0 : ReferenceEquals(x, metricIn) || ReferenceEquals(x, metricOut))).ToArray();
                    // The functions come from factorizations, whose errors have the size of the largest numbers.
                    if (item.IsFunction)
                        other[0] = item.Inputs[0] + Float128Matrix.FromReal(
                            Change * (double)item.Inputs[0].Norm / item.Inputs[0].Rows * Draw(random, item.Inputs[0].Rows, item.Inputs[0].Columns));
                    // The dual of the given blade is a rounded orthonormal basis, so a pull-back has the errors of its small entries.
                    if (item.Name == "pull-back") other[1] += Float128Matrix.FromReal(Change * Draw(random, n, k));
                    kappa = Math.Max(kappa, (item.Exact(other) - truth).Norm / size / Change);
                }

                var error = (item.Actual - truth).Norm / size;
                var key = $"{item.Name}, {Strata[stratum]}";
                if (!errors.TryGetValue(key, out var list)) errors[key] = list = [];
                if (item.IsFunction) functions.Add(key);
                list.Add((error / (kappa * (Math.BitIncrement(1.0) - 1)), error));
            }
        }

        var prefix = $"{inputSpace.GetType().Name}({n}) to {outputSpace.GetType().Name}({m})";

        return errors.Select(x =>
        {
            var sorted = x.Value.Select(y => y.Units).Order().ToArray();
            double At(double f) => sorted[(int)Math.Round(f * (sorted.Length - 1))];

            return new Statistics($"{prefix} {x.Key}", At(0.5), At(0.95), x.Value.Max(y => y.Relative), functions.Contains(x.Key) ? 50 : 10);
        }).ToArray();
    }

    /// <summary>The pull-back in the coordinates of the input space, for an input space of any class.</summary>
    private static CanonicalSubspace PullBack<TIn>(Outermorphism<TIn, SylvesterQuadraticSpace> map, SylvesterSubspace target)
        where TIn : QuadraticSpaceBase
        // The pull-back uses no metric, so the class of the input space makes no difference.
        => Outermorphism.FromMatrix(CanonicalQuadraticSpace.Euclidean(map.InputSpace.Dimensions), map.OutputSpace, map.Matrix).PullBack(target);

    /// <summary>All statistics for square, wide and tall matrices from spaces of every class.</summary>
    public static IEnumerable<Statistics> MeasureAll(int minDimensions, int maxDimensions, int trials = 24, int seed = 42)
    {
        for (var n = Math.Max(2, minDimensions); n <= maxDimensions; n++)
            foreach (var m in new[] { n, n - 1, n + 1 }.Where(m => m >= 2))
            {
                var output = DenseSpace(m, seed);
                foreach (var x in Measure(EuclideanQuadraticSpace.Euclidean(n), output, trials, seed)) yield return x;
                foreach (var x in Measure(CanonicalQuadraticSpace.Minkowski(n), output, trials, seed)) yield return x;
                foreach (var x in Measure(CanonicalQuadraticSpace.Galilean(n), output, trials, seed)) yield return x;
                foreach (var x in Measure(WittQuadraticSpace.Minkowski(n), output, trials, seed)) yield return x;
                foreach (var x in Measure(DenseSpace(n, seed + 1), output, trials, seed)) yield return x;
            }
    }

    private static SylvesterQuadraticSpace DenseSpace(int n, int seed)
    {
        var random = new Random(seed + n);
        var q = Draw(random, n, n).QR().Q;
        var metric = q * DenseMatrix.CreateDiagonal(n, n, i => (i % 3 == 1 ? -1 : 1) * (0.5 + 1.5 * i / (n - 1))) * q.Transpose();

        return SylvesterQuadraticSpace.Sylvester(0.5 * (metric + metric.Transpose()));
    }

    /// <summary>Prints the errors of all operations.</summary>
    public static void RunFullBenchmarks(int trials = 60, int minDimensions = 2, int maxDimensions = 6)
    {
        foreach (var x in MeasureAll(minDimensions, maxDimensions, trials))
            Console.WriteLine($"{x.Name,-90} median {x.Median,8:G3}  p95 {x.Percentile95,8:G3}  largest {x.LargestRelative,8:G3}{(x.IsDefect ? "  DEFECT" : "")}");
    }
}

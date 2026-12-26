using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Spaces;
using Float128 = NuGA.NET.Scalars.Float128;
using Float128Matrix = NuGA.NET.Scalars.Float128Matrix;
using Float64ScalarJet = NuGA.NET.Scalars.Float64ScalarJet;

namespace NuGA.NET.QuadraticSpaces.Validations.Calculus;

using EuclideanSubspaceTangent = SubspaceTangent<QuadraticSpaces.Subspaces.EuclideanSubspace, QuadraticSpaces.Bivectors.EuclideanBivector, QuadraticSpaces.Similitudes.EuclideanSimilitude>;
using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// Measures the accuracy of the rates in CGA and PGA, of the geodesic calculus, of the adjoint derivative of the exponential and
/// of the curvature of surfaces, against differences in 128-bit arithmetic.
/// </summary>
/// <remarks>
/// The references use only elementary formulas. A reference is a chain of steps, and each step gives the numbers that the library
/// stores between two operations, for example the coordinates of a sphere. The condition number κ comes from small random changes of
/// the value and the rate at each step. So an object far from the origin has a large κ, because its conformal coordinates grow with
/// the square of the distance.
/// </remarks>
public sealed class GeometryCalculusAccuracyEvaluator(int trials = 40, int seed = 42)
{
    /// <summary>The errors of one operation in units of κ·ε.</summary>
    /// <param name="Name">The space and the operation.</param>
    /// <param name="Median">The median of the errors.</param>
    /// <param name="Percentile95">The 95th percentile of the errors.</param>
    /// <param name="Largest">The largest error.</param>
    public sealed record Statistics(string Name, double Median, double Percentile95, double Largest);

    /// <summary>One step of a reference.</summary>
    /// <param name="Function">The formula. It takes and returns lists of numbers.</param>
    /// <param name="VersorSize">The size of the versor matrix at the start of the argument, or zero.</param>
    private sealed record Step(Func<Float128[], Float128[]> Function, int VersorSize = 0);

    private const double Change = 1e-17;
    private const int Distance = 1;
    private static readonly Float128 One = Float128.One;

    private readonly Dictionary<string, List<double>> _errors = [];

    /// <summary>The largest 95th percentile that is not a defect.</summary>
    public double DefectThreshold { get; init; } = 10;

    /// <summary>The statistics of all operations.</summary>
    public IReadOnlyList<Statistics> Results => _errors.Select(p =>
    {
        var sorted = p.Value.Order().ToArray();
        double At(double f) => sorted[(int)Math.Round(f * (sorted.Length - 1))];

        return new Statistics(p.Key, At(0.5), At(0.95), sorted[^1]);
    }).ToArray();

    /// <summary>The operations whose 95th percentile is over the limit.</summary>
    public IReadOnlyList<Statistics> Defects => Results.Where(r => !(r.Percentile95 <= DefectThreshold)).ToArray();

    /// <summary>Runs all trials and prints the statistics if <paramref name="isVerbose"/> is true.</summary>
    public void Run(bool isVerbose = false)
    {
        _errors.Clear();
        for (var trial = 0; trial < trials; trial++)
        {
            var random = new Random(HashCode(seed, trial));
            var x = new Operands(random, trial % 5);
            AddConformal("Canonical", CanonicalCGaGeometricSpace.Create(3), x, random);
            AddConformal("Witt", WittCGaGeometricSpace.Create(3), x, random);
            AddProjective(x, random);
            AddGeodesics(random, trial % 5);
            AddQuadrics(random, trial);
        }

        if (!isVerbose) return;
        foreach (var r in Results) Console.WriteLine($"{r.Name,-55} median {r.Median,8:G3}  p95 {r.Percentile95,8:G3}  max {r.Largest,8:G3}");
    }

    private static int HashCode(int a, int b) => a * 7919 + b;

    // ------------------------------------------------------------------------------------------------------- measure

    private static double Norm(IEnumerable<Float128> x) => Float128.Sqrt(x.Aggregate(Float128.Zero, (s, v) => s + v * v)).ToDouble();

    private static double Error(double[] actual, Float128[] truth, double kappa)
        => Norm(truth.Select((t, i) => t - (Float128)actual[i])) / Norm(truth) / (kappa * double.BitIncrement(1) - kappa);

    private static Float128[] Changed(Float128[] x, Random random)
    {
        var size = x.Length == 0 ? 0 : Change * x.Max(v => Math.Abs(v.ToDouble()));

        return x.Select(v => v + (Float128)(size * (2 * random.NextDouble() - 1))).ToArray();
    }

    /// <summary>The operands have three numbers each, with their own sizes.</summary>
    private static Float128[] ChangedOperands(Float128[] x, int blockSize, Random random)
        => x.Chunk(blockSize).SelectMany(b => Changed(b, random)).ToArray();

    /// <summary>The library stores the rate of a versor as its velocity S′S⁻¹, so that is changed for a versor.</summary>
    private static Float128[] ChangedRate(Float128[] x, Float128[] dx, int versorSize, Random random)
    {
        if (versorSize == 0) return Changed(dx, random);
        var n = versorSize;
        var s = ToMatrix(x, 0, n, n);
        var velocity = Changed(ToArray(ToMatrix(dx, 0, n, n) * s.Inverse()), random);

        return [.. ToArray(ToMatrix(velocity, 0, n, n) * s), .. Changed(dx[(n * n)..], random)];
    }

    /// <summary>The derivative of f at x along dx by differences of the fourth order.</summary>
    private static Float128[] Difference(Func<Float128[], Float128[]> f, Float128[] x, Float128[] dx)
    {
        // The step is small against the smallest angles of the trials, and the 128-bit differences keep about 20 digits.
        const double step = 1e-10;
        Float128[] At(double t) => f(x.Select((v, i) => v + (Float128)t * dx[i]).ToArray());
        var (a, b, c, d) = (At(step), At(-step), At(2 * step), At(-2 * step));

        return a.Select((_, i) => (((Float128)8 * (a[i] - b[i])) - (c[i] - d[i])) / (Float128)(12 * step)).ToArray();
    }

    private static Float128[] Follow(Step[] steps, Float128[] x, Float128[] dx, int blockSize, int changed, Random random)
    {
        for (var i = 0; i < steps.Length; i++)
        {
            if (changed == i)
            {
                var y = i == 0 ? ChangedOperands(x, blockSize, random) : Changed(x, random);
                dx = i == 0 ? ChangedOperands(dx, blockSize, random) : ChangedRate(x, dx, steps[i].VersorSize, random);
                x = y;
            }

            (x, dx) = (steps[i].Function(x), Difference(steps[i].Function, x, dx));
        }

        return dx;
    }

    private void Measure(string name, double[] actual, Float128[] x, Float128[] dx, int blockSize, Random random, params Step[] steps)
    {
        var truth = Follow(steps, x, dx, blockSize, -1, random);
        var (size, kappa) = (Norm(truth), 1d);
        for (var i = 0; i < steps.Length; i++)
            for (var k = 0; k < 3; k++)
                kappa = Math.Max(kappa, Norm(Follow(steps, x, dx, blockSize, i, random).Zip(truth, (a, b) => a - b)) / size / Change);
        Add(name, Error(actual, truth, kappa));
    }

    private void Add(string name, double error)
    {
        if (!_errors.TryGetValue(name, out var list)) _errors[name] = list = [];
        list.Add(error);
    }

    // --------------------------------------------------------------------------------------------- 128-bit arithmetic

    private static Float128Matrix ToMatrix(Float128[] x, int start, int rows, int columns)
    {
        var y = new Float128Matrix(rows, columns);
        for (var i = 0; i < rows; i++)
            for (var j = 0; j < columns; j++) y[i, j] = x[start + i * columns + j];

        return y;
    }

    private static Float128[] ToArray(Float128Matrix x)
    {
        var y = new Float128[x.Rows * x.Columns];
        for (var i = 0; i < x.Rows; i++)
            for (var j = 0; j < x.Columns; j++) y[i * x.Columns + j] = x[i, j];

        return y;
    }

    private static Float128[] ToArray(RealVector x) => x.Select(v => (Float128)v).ToArray();

    private static Float128 Dot(Float128[] a, Float128[] b) => a.Zip(b, (x, y) => x * y).Aggregate(Float128.Zero, (x, y) => x + y);

    private static Float128[] Scale(Float128[] a, Float128 s) => a.Select(x => x * s).ToArray();

    private static Float128[] Sum(Float128[] a, Float128[] b) => a.Zip(b, (x, y) => x + y).ToArray();

    private static Float128[] Map(Float128Matrix a, Float128[] x) => ToArray(a * ToMatrix(x, 0, x.Length, 1));

    private static Float128Matrix Outer(Float128[] a, Float128[] b) => ToMatrix(a, 0, a.Length, 1) * ToMatrix(b, 0, 1, b.Length);

    private static Float128Matrix Span(Float128Matrix a) => a * (a.Transpose() * a).Solve(a.Transpose());

    private static Float128[] Orthonormal(Float128[] x, int start, int n, int k)
    {
        // The Gram-Schmidt method keeps the first direction, so the result is a smooth function of the columns.
        var q = ToMatrix(x, start, n, k);
        for (var j = 0; j < k; j++)
        {
            var v = ToArray(q.Column(j));
            for (var r = 0; r < 2; r++)
                for (var i = 0; i < j; i++) v = Sum(v, Scale(ToArray(q.Column(i)), -Dot(ToArray(q.Column(i)), v)));
            v = Scale(v, One / Float128.Sqrt(Dot(v, v)));
            for (var i = 0; i < n; i++) q[i, j] = v[i];
        }

        return ToArray(q);
    }

    private static Float128Matrix Rotation(Float128[] axis, Float128 angle)
    {
        var d = Scale(axis, One / Float128.Sqrt(Dot(axis, axis)));
        var k = new Float128Matrix(3, 3);
        (k[0, 1], k[0, 2], k[1, 0], k[1, 2], k[2, 0], k[2, 1]) = (-d[2], d[1], d[2], -d[0], -d[1], d[0]);

        return Float128Matrix.Identity(3) + Float128.Sin(angle) * k + (One - Float128.Cos(angle)) * (k * k);
    }

    // ------------------------------------------------------------------------------------------------------ operands

    /// <summary>Two points C and Y, two directions D and U, and an angle, a number and a positive number, all with rates.</summary>
    private sealed class Operands
    {
        public Operands(Random random, int stratum)
        {
            double Next() => 2 * random.NextDouble() - 1;
            RealVector Vector(double size = 1)
            {
                var s = size * (stratum == 2 ? Math.Pow(10, 3 * Next()) : 1);

                return DenseVector.Create(3, _ => s * Next());
            }

            var far = stratum == Distance ? 1e3 : 1;
            var (c, y, d, u) = (Vector(far), Vector(far), Vector(), Vector());
            if (stratum == 4) u = d + 1e-3 * Vector();
            var numbers = DenseVector.OfArray([(stratum == 3 ? 1e-6 : 1) * (0.9 + 0.6 * Next()), Next(), 1.25 + 0.75 * Next()]);
            Values = [c, y, d, u, numbers];
            Rates = Values.Select(v => (RealVector)DenseVector.Create(3, _ => Next() * Math.Max(1, 1e-2 * v.AbsoluteMaximum()))).ToArray();
            Rates[4] = DenseVector.Create(3, _ => Next());
        }

        private RealVector[] Values { get; }
        private RealVector[] Rates { get; }

        public Float128[] X => Values.SelectMany(ToArray).ToArray();
        public Float128[] DX => Rates.SelectMany(ToArray).ToArray();
        public double CenterDistance => Values[0].L2Norm();

        public dynamic Vector(int i) => EuclideanQuadraticSpace.Euclidean(3).GetCalculus().Variable(Values[i]).WithRates(Rates[i]);
        public dynamic Number(int i) => Float64ScalarJet.FromRates(Values[4][i], [Rates[4][i]]);
    }

    private static Float128[] C(Float128[] p) => p[..3];
    private static Float128[] Y(Float128[] p) => p[3..6];
    private static Float128[] D(Float128[] p) => p[6..9];
    private static Float128[] U(Float128[] p) => p[9..12];

    private static (Float128Matrix Rotation, Float128[] Translation) Screw(Float128[] p)
    {
        var r = Rotation(D(p), p[12]);
        var axis = Scale(D(p), p[13] / Float128.Sqrt(Dot(D(p), D(p))));

        return (r, Sum(Sum(C(p), Scale(Map(r, C(p)), -One)), axis));
    }

    // --------------------------------------------------------------------------------------------------- CGA and PGA

    private static readonly Float128[] Infinity = [Float128.Zero, Float128.Zero, Float128.Zero, One, One];

    private static Float128Matrix Metric { get; } = Diagonal(1, 1, 1, 1, -1);

    private static Float128Matrix Diagonal(params double[] x)
        => Float128Matrix.FromReal(DenseMatrix.OfDiagonalArray(x));

    private static Float128[] Sphere(Float128[] c, Float128 squaredRadius)
    {
        var s = Dot(c, c) - squaredRadius;

        return [.. c, (s - One) * 0.5, (s + One) * 0.5];
    }

    private static Float128[] Center(Float128[] s) => Scale(s[..3], One / (s[4] - s[3]));

    private static Float128Matrix Translation(Float128[] t)
    {
        Float128[] y = [.. t, Float128.Zero, Float128.Zero];

        return Float128Matrix.Identity(5) + Outer(Infinity, Map(Metric, y))
            - Outer(Sum(y, Scale(Infinity, Dot(t, t) * 0.5)), Map(Metric, Infinity));
    }

    private static Float128Matrix Dilation(Float128 f)
    {
        var s = Float128Matrix.Identity(5);
        s[3, 3] = s[4, 4] = (One / f + f) * 0.5;
        s[3, 4] = s[4, 3] = (f - One / f) * 0.5;

        return s;
    }

    private static Float128Matrix Rigid(Float128Matrix r, Float128[] t)
    {
        var s = Float128Matrix.Identity(5);
        for (var i = 0; i < 3; i++)
            for (var j = 0; j < 3; j++) s[i, j] = r[i, j];

        return Translation(t) * s;
    }

    private static Float128[] DecodeRound(Float128[] v)
    {
        var q = ToMatrix(v, 0, 5, 3);
        var mq = Metric * q;
        var g = Map(mq.Transpose(), Infinity);
        var nu = Map(q, Map((q.Transpose() * mq).Inverse(), g));
        var squaredRadius = -One / Dot(nu, Map(Metric, nu));
        var k = Enumerable.Range(0, 3).MaxBy(j => Math.Abs(g[j].ToDouble()));
        var flat = new Float128Matrix(3, 2);
        var others = Enumerable.Range(0, 3).Where(j => j != k).ToArray();
        for (var c = 0; c < 2; c++)
            for (var i = 0; i < 3; i++) flat[i, c] = q[i, others[c]] * g[k] - q[i, k] * g[others[c]];

        return [.. Scale(nu[..3], squaredRadius), squaredRadius, .. ToArray(Span(flat))];
    }

    private static double[] Numbers(params object[] parts) => parts.SelectMany(x => x switch
    {
        double s => [s],
        RealVector v => v.ToArray(),
        RealMatrix m => m.ToRowMajorArray(),
        Float64ScalarJet s => [s.Derivative()],
        EuclideanSubspaceTangent s => ProjectorRate(s),
        _ => ((RealVector)((dynamic)x).Derivative(1)).ToArray()
    }).ToArray();

    private static double[] ProjectorRate(EuclideanSubspaceTangent s)
    {
        var half = s.Derivative().BasisRate.TransposeAndMultiply(s.Value.GetBasisMatrix());

        return (half + half.Transpose()).ToRowMajorArray();
    }

    /// <summary>The operations of a CGA space. The space is dynamic, because the two families have no common type.</summary>
    private void AddConformal(string name, dynamic g, Operands x, Random random)
    {
        var (c, y, d, u) = (x.Vector(0), x.Vector(1), x.Vector(2), x.Vector(3));
        var (angle, number, size) = (x.Number(0), x.Number(1), x.Number(2));
        void Check(string operation, double[] actual, params Step[] steps) => Measure($"{name}, {operation}", actual, x.X, x.DX, 3, random, steps);
        double[] Moved(dynamic versor) => Numbers((object)g.DecodeIpnsHyperSphereCenter(versor.MapSubspace(g.Point(y))));
        var apply = new Step(v => Map(ToMatrix(v, 0, 5, 5), v[25..]), 5);

        var sphere = g.DecodeIpnsHyperSphere(g.IpnsHyperSphere(c, size));
        Check("sphere", Numbers((object)sphere.Center, (object)sphere.SquaredRadius), new Step(p => Sphere(C(p), p[14])), new Step(s =>
        {
            var w = s[4] - s[3];

            return [.. Center(s), Dot(s, Map(Metric, s)) / (w * w)];
        }));

        var plane = EuclideanSubspaceTangent.FromVectors(d, u);
        var circle = g.DecodeOpnsRound(g.OpnsRound(c, plane, size));
        Check("circle", Numbers((object)circle.Center, (object)circle.SquaredRadius, (object)circle.Attitude), new Step(p =>
        {
            var q = ToMatrix(Orthonormal([.. D(p).Zip(U(p), (a, b) => new[] { a, b }).SelectMany(v => v)], 0, 3, 2), 0, 3, 2);
            var r = Float128.Sqrt(p[14]);
            var points = new[] { Scale(ToArray(q.Column(0)), r), Scale(ToArray(q.Column(1)), r), Scale(ToArray(q.Column(0)), -r) }
                .Select(w => Sphere(Sum(C(p), w), Float128.Zero)).ToArray();

            return Orthonormal(Enumerable.Range(0, 5).SelectMany(i => points.Select(v => v[i])).ToArray(), 0, 5, 3);
        }), new Step(DecodeRound));

        var motor = g.ScrewMotion3D(c, d, angle, number);
        Check("point moved by a screw", Moved(motor), new Step(p =>
        {
            var (r, t) = Screw(p);

            return [.. ToArray(Rigid(r, t)), .. Sphere(Y(p), Float128.Zero)];
        }), apply, new Step(Center));

        // Scaling(c, s) multiplies the reflections in two spheres around c and loses many more digits far from the origin.
        Check("point moved by a scaling", Moved(g.Translation(c).Compose(g.Scaling(size)).Compose(g.Translation(-c))), new Step(p =>
                [.. ToArray(Translation(C(p))), .. ToArray(Dilation(p[14])), .. ToArray(Translation(Scale(C(p), -One))), .. Sphere(Y(p), Float128.Zero)]),
            new Step(v => [.. ToArray(ToMatrix(v, 0, 5, 5) * ToMatrix(v, 25, 5, 5) * ToMatrix(v, 50, 5, 5)), .. v[75..]]), apply, new Step(Center));

        // The library treats a small sphere very far from the origin as a point.
        if (x.CenterDistance < 100)
            Check("point moved by an inversion", Moved(g.SphericalInversion(c, size)),
                new Step(p => [.. Sphere(C(p), p[14]), .. Sphere(Y(p), Float128.Zero)]),
                new Step(v =>
                {
                    var (s, m) = (v[..5], Map(Metric, v[..5]));

                    return [.. ToArray(Float128Matrix.Identity(5) - (Float128)2 / Dot(s, m) * Outer(s, m)), .. v[5..]];
                }), apply, new Step(Center));
    }

    private void AddProjective(Operands x, Random random)
    {
        var g = PGaGeometricSpace.Create(3);
        var (c, y, d, u) = (x.Vector(0), x.Vector(1), x.Vector(2), x.Vector(3));
        var (angle, number, size) = (x.Number(0), x.Number(1), x.Number(2));
        void Check(string operation, double[] actual, params Step[] steps) => Measure($"PGA, {operation}", actual, x.X, x.DX, 3, random, steps);
        double[] Moved(dynamic versor) => Numbers((object)g.DecodePoint(versor.MapSubspace(g.Point(y))));
        var position = new Step(v => Scale(v[..3], One / v[3]));

        var plane = g.DecodeHyperPlane(g.HyperPlane(d, number, size));
        Check("plane", Numbers((object)plane.Normal, (object)plane.OriginDistance), new Step(p => Scale([.. D(p), p[13]], p[14])),
            new Step(v => Scale(v, One / Float128.Sqrt(Dot(v[..3], v[..3])))));

        var line = g.DecodeLine3D(g.Line(c, d));
        Check("line", Numbers((object)line.Direction, (object)line.Moment), new Step(p => [.. C(p), .. D(p)]), new Step(v =>
        {
            var (a, b) = (v[..3], v[3..]);
            var s = One / Float128.Sqrt(Dot(b, b));

            return Scale([.. b, a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], s);
        }));

        static Float128Matrix Homogeneous(Float128Matrix r, Float128[] t)
        {
            var s = Float128Matrix.Identity(4);
            for (var i = 0; i < 3; i++)
            {
                for (var j = 0; j < 3; j++) s[i, j] = r[i, j];
                s[i, 3] = t[i];
            }

            return s;
        }

        static Float128Matrix Motor(Float128[] p)
        {
            var (r, t) = Screw(p);

            return Homogeneous(r, t);
        }

        var motor = g.ScrewMotion3D(c, d, angle, number);
        Check("point moved by a screw", Moved(motor), new Step(p => [.. ToArray(Motor(p)), .. Y(p)]),
            new Step(v => Map(ToMatrix(v, 0, 4, 4), [.. v[16..], One]), 4), position);
        Check("motor interpolation", Moved(g.MotorInterpolate(motor, g.Translation(u), size / 3)), new Step(p =>
        {
            var a = Motor(p);
            var b = Homogeneous(Float128Matrix.Identity(3), U(p));

            return [.. ToArray(a), .. ToArray(p[14] / 3 * Float128Matrix.PrincipalLog(b * a.Inverse())), .. Y(p)];
        }), new Step(v => Map(Float128Matrix.Exp(ToMatrix(v, 16, 4, 4)) * ToMatrix(v, 0, 4, 4), [.. v[32..], One])), position);
    }

    // ---------------------------------------------------------------------------------- geodesics and sensitivity

    private void AddGeodesics(Random random, int stratum)
    {
        const int n = 4;
        double Next() => 2 * random.NextDouble() - 1;
        RealMatrix Matrix(int k) => DenseMatrix.Create(n, k, (_, _) => Next());
        var (a, b, da, db, y, w) = (Matrix(2), Matrix(2), Matrix(2), Matrix(2), Matrix(n), Matrix(n));
        if (stratum is 1 or 3) b = a + (stratum == 1 ? 1e-2 : 1e-5) * b;
        if (stratum == 4) a.SetColumn(1, a.Column(0) + 1e-3 * a.Column(1));
        var size = stratum switch { 2 => 2, 3 => 1e-5, _ => 0.4 };

        var euclidean = DenseMatrix.CreateIdentity(n);
        var q = DenseMatrix.Create(n, n, (i, j) => 0.1 * ((i * 3 + j * 5) % 7) - 0.3);
        RealMatrix dense = euclidean + q * q.Transpose();
        AddFamily("Euclidean", EuclideanQuadraticSpace.Euclidean(n), euclidean, true);
        AddFamily("Canonical", CanonicalQuadraticSpace.Euclidean(n), euclidean, true);
        AddFamily("Sylvester", SylvesterQuadraticSpace.Sylvester(dense), dense, false);

        void AddFamily<TSpace, TSubspace, TBivector, TSimilitude>(
            string name, QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space, RealMatrix metric, bool isEuclidean)
            where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
            where TSubspace : QuadraticSpaces.Subspaces.QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
            where TBivector : QuadraticSpaces.Bivectors.QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
            where TSimilitude : QuadraticSpaces.Similitudes.QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        {
            var calculus = space.GetCalculus();
            var m = Float128Matrix.FromReal(metric);
            var inverse = m.Inverse();
            var one = Float128Matrix.Identity(n);

            // The blades need similar orientations.
            var (b1, db1) = (a.Transpose() * metric * b).Determinant() < 0 ? (b.Clone(), db.Clone()) : (b, db);
            if (!ReferenceEquals(b1, b))
            {
                b1.SetColumn(0, -b1.Column(0));
                db1.SetColumn(0, -db1.Column(0));
            }

            SubspaceTangent<TSubspace, TBivector, TSimilitude> Blade(RealMatrix value, RealMatrix rate)
                => SubspaceTangent<TSubspace, TBivector, TSimilitude>.FromVectors(
                    Enumerable.Range(0, 2).Select(j => calculus.Variable(value.Column(j)).WithRates(rate.Column(j))).ToArray());
            Float128Matrix Projection(Float128Matrix z) => z * (z.Transpose() * m * z).Solve(z.Transpose() * m);

            // The product of the reflections in both blades is the exponential of twice the generator.
            Float128Matrix Generator(Float128[] v)
                => (Float128)0.5 * Float128Matrix.PrincipalLog(
                    ((Float128)2 * Projection(ToMatrix(v, 2 * n, n, 2)) - one) * ((Float128)2 * Projection(ToMatrix(v, 0, n, 2)) - one));

            var (first, second) = (Blade(a, da), Blade(b1, db1));
            var cosines = (a.QR().Q.SubMatrix(0, n, 0, 2).Transpose() * b1.QR().Q.SubMatrix(0, n, 0, 2)).Svd(false).S;
            if (cosines[1] > 1e-3)
            {
                Float128[] x = [.. ToArray(Float128Matrix.FromReal(a)), .. ToArray(Float128Matrix.FromReal(b1))];
                Float128[] dx = [.. ToArray(Float128Matrix.FromReal(da)), .. ToArray(Float128Matrix.FromReal(db1))];
                var start = new Step(v => [.. Orthonormal(v, 0, n, 2), .. Orthonormal(v, 2 * n, n, 2)]);
                Measure($"{name}, logarithm", calculus.GeodesicLogarithm(first, second).Derivative().CoefficientsMatrix.ToRowMajorArray(),
                    x, dx, 2 * n, random, start, new Step(v => ToArray(Generator(v) * inverse)));
                Measure($"{name}, distance", [first.GetGeodesicDistance(second).Derivative()], x, dx, 2 * n, random, start, new Step(v =>
                {
                    var z = Generator(v);

                    // The mean of the squared angles.
                    return [Float128.Sqrt(-Enumerable.Range(0, n).Aggregate(Float128.Zero, (s, i) => s + (z * z)[i, i])) * 0.5];
                }));
                if (isEuclidean) // the interpolation uses the Euclidean metric
                {
                    var middle = first.Slerp(second, 0.3);
                    var half = middle.Derivative().BasisRate * middle.Value.GetBasisMatrix().Transpose();
                    Measure($"{name}, slerp", (half + half.Transpose()).ToRowMajorArray(), x, dx, 2 * n, random, start,
                        new Step(v => ToArray(Span(Float128Matrix.Exp((Float128)0.3 * Generator(v)) * ToMatrix(v, 0, n, 2)))));
                }
            }

            // The adjoint derivative is the inner product of Y with the derivative in each direction.
            var target = Float128Matrix.FromReal(y);
            Float128[] Adjoint(Float128Matrix c)
            {
                var result = new List<Float128>();
                for (var i = 0; i < n; i++)
                    for (var j = i + 1; j < n; j++)
                    {
                        var e = new Float128Matrix(n, n);
                        (e[i, j], e[j, i]) = (One, -One);
                        var rate = Difference(v => ToArray(Float128Matrix.Exp(ToMatrix(v, 0, n, n) * m)), ToArray(c), ToArray(e));
                        result.Add(Dot(ToArray(target), rate) * 0.5);
                    }

                return result.ToArray();
            }

            var skew = size * (w - w.Transpose());
            var coefficients = Float128Matrix.FromReal(skew);
            var truth = Adjoint(coefficients);
            var kappa = 1d;
            for (var k = 0; k < 3; k++)
            {
                var z = ToMatrix(Changed(ToArray(coefficients), random), 0, n, n);
                kappa = Math.Max(kappa, Norm(Adjoint((Float128)0.5 * (z - z.Transpose())).Zip(truth, (s, t) => s - t)) / Norm(truth) / Change);
            }

            var actual = calculus.ExponentialAdjoint(space.BivectorFromCoefficientsMatrix(skew), y);
            Add($"{name}, adjoint of the exponential", Error(
                Enumerable.Range(0, n).SelectMany(i => Enumerable.Range(i + 1, n - i - 1).Select(j => actual[i, j])).ToArray(), truth, kappa));
        }
    }

    // ------------------------------------------------------------------------------------------------------- surfaces

    /// <summary>The curvature of quadrics xᵀAx = c, and the Laplacian of b·x + x₀² on them.</summary>
    private void AddQuadrics(Random random, int trial)
    {
        const int n = 4;
        var q = trial % 2; // the second metric has one negative square
        var algebra = XGaFloat64Processor.Create(q, 0);
        var m = Diagonal(q == 1 ? -1 : 1, 1, 1, 1);
        double Next() => 2 * random.NextDouble() - 1;
        RealMatrix a = DenseMatrix.Create(n, n, (_, _) => Next());
        a = 0.5 * (a + a.Transpose()) + 1.5 * DenseMatrix.CreateIdentity(n);
        var size = trial % 4 < 2 ? 1 : Math.Pow(10, 2 * Next());
        var (x, b) = (size * DenseVector.Create(n, _ => Next()), size * DenseVector.Create(n, _ => Next()));

        Float128[] Geometry(Float128[] v)
        {
            var (h, x0, b0) = ((Float128)2 * ToMatrix(v, 0, n, n), v[(n * n)..(n * n + n)], v[(n * n + n)..]);
            var gradient = Map(h, x0);
            var up = Map(m, gradient);
            var square = Dot(gradient, up);
            var p = Float128Matrix.Identity(n) - One / square * Outer(up, gradient);
            var form = -(p.Transpose() * h * p); // N·II times the size of the gradient
            var shape = m * form;
            Float128 Trace(Float128Matrix z) => Enumerable.Range(0, n).Aggregate(Float128.Zero, (s, i) => s + z[i, i]);
            var trace = Trace(shape);
            var tangent = Map(p, b0);
            var slope = b0.ToArray();
            slope[0] += (Float128)2 * x0[0];
            var second = new Float128Matrix(n, n);
            second[0, 0] = (Float128)2;

            return
            [
                Dot(tangent, Map(trace * form - form * shape, tangent)) / square,
                (trace * trace - Trace(shape * shape)) / square,
                Trace(m * p.Transpose() * second * p) + trace * Dot(slope, up) / square
            ];
        }

        var point = XGaFloat64VectorManifold.FromEquations(algebra, n, y =>
        {
            var total = y[0] * 0;
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++) total += a[i, j] * y[i] * y[j];

            return total;
        }).At(algebra.Vector(x.ToArray()));
        double[] actual =
        [
            point.RicciCurvature(algebra.Vector(b.ToArray())), point.ScalarCurvature(),
            point.Laplacian(y => Enumerable.Range(0, n).Select(i => b[i] * y[i]).Aggregate((s, t) => s + t) + y[0] * y[0])
        ];

        Float128[][] parts = [ToArray(Float128Matrix.FromReal(a)), ToArray(x), ToArray(b)];
        var truth = Geometry(parts.SelectMany(v => v).ToArray());
        var changes = Enumerable.Range(0, 5).Select(_ => Geometry(parts.SelectMany(v => Changed(v, random)).ToArray())).ToArray();
        foreach (var (i, name) in new[] { (0, "Ricci curvature"), (1, "scalar curvature"), (2, "Laplacian") })
        {
            var scale = Math.Abs(truth[i].ToDouble());
            var kappa = Math.Max(1, changes.Max(c => Math.Abs((c[i] - truth[i]).ToDouble())) / scale / Change);
            Add($"Quadric, {name}", Error([actual[i]], [truth[i]], kappa));
        }
    }
}

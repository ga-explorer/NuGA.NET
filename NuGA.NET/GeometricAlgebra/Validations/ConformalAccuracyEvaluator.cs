// ReSharper disable InconsistentNaming

using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.GeometricAlgebra.Spaces.Conformal;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Validations;
using Float128 = NuGA.NET.Scalars.Float128;
using Float128Matrix = NuGA.NET.Scalars.Float128Matrix;

namespace NuGA.NET.GeometricAlgebra.Validations;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// Compares the conformal space of the GeometricAlgebra classes with <see cref="CanonicalCGaGeometricSpace"/> on the
/// same geometric problems. Results are compared as Euclidean data (positions, centres, squared radii and directions),
/// which do not depend on the weights and dualities that each implementation chooses. The truth comes from linear
/// systems solved in 128-bit arithmetic, without conformal algebra.
/// <para>
/// Both implementations store a null vector on the basis e₊, e₋ with the coefficients (|x|² ± 1)/2. Rounding these
/// changes |x|² by about eps·(1 + |x|²), whatever the algorithm. The errors of spheres are therefore measured against
/// 1 + |c|² + r² (in units of squared length for squared radii, and relative to the centre for centres), so that the
/// report shows the errors of the algorithms and not the known limit of this basis.
/// </para>
/// </summary>
public sealed class ConformalAccuracyEvaluator
    : AccuracyEvaluatorBase<ConformalAccuracyEvaluator.Input, ConformalAccuracyEvaluator.Problem>
{
    /// <summary>The doubles of one trial: d + 1 points in the columns of a matrix, and a sphere.</summary>
    public sealed record Input(RealMatrix Points, RealVector Center, double RadiusSquared);

    /// <summary>The same data in 128-bit arithmetic.</summary>
    public sealed record Problem(Float128Matrix Points, Float128Matrix Center, Float128 RadiusSquared);

    /// <summary>Runs the given Euclidean dimensions.</summary>
    /// <param name="dimensionsList">The Euclidean dimensions, each at least 2.</param>
    /// <param name="trials">The number of trials for each dimension.</param>
    /// <param name="seed">The seed of the random problems.</param>
    /// <param name="csvPath">A file that receives the statistics, or null.</param>
    public static void RunFullBenchmarks(int[] dimensionsList, int trials = 200, int seed = 42, string? csvPath = null)
    {
        foreach (var d in dimensionsList)
            new ConformalAccuracyEvaluator(d, trials, seed) { CsvPath = csvPath }.Run();
    }

    private readonly EuclideanQuadraticSpace _euclidean;

    /// <summary>Creates the evaluator of one Euclidean dimension d. The conformal spaces have dimension d + 2.</summary>
    /// <param name="dimensions">The Euclidean dimension.</param>
    /// <param name="trials">The number of trials.</param>
    /// <param name="seed">The seed of the random problems.</param>
    public ConformalAccuracyEvaluator(int dimensions, int trials = 200, int seed = 42)
        : base("Conformal GeometricAlgebra vs QuadraticSpaces", $"E({dimensions})", dimensions, trials, seed)
    {
        _euclidean = EuclideanQuadraticSpace.Euclidean(dimensions);

        var identity = Float128Matrix.Identity(dimensions);
        var frame = new OracleFrame("Euclidean", identity, identity);
        HomeFrames = [frame];
        Contestants =
        [
            new Contestant("GeometricAlgebra", "GA", frame, XGaFloat64ConformalSpace.Create(dimensions + 2)),
            new Contestant("QuadraticSpaces (canonical)", "QS", frame, CanonicalCGaGeometricSpace.Create(dimensions)),
            new Contestant("QuadraticSpaces (Witt)", "QW", frame, WittCGaGeometricSpace.Create(dimensions))
        ];
        Catalog = BuildCatalog();
    }

    /// <inheritdoc />
    protected override IReadOnlyList<Contestant> Contestants { get; }

    /// <inheritdoc />
    protected override IReadOnlyList<OracleFrame> HomeFrames { get; }

    /// <inheritdoc />
    protected override IReadOnlyList<string> Strata { get; } = ["unit box", "far from the origin", "small", "nearly coplanar"];

    /// <inheritdoc />
    protected override IReadOnlyList<Operation<Input, Problem>> Catalog { get; }

    /// <inheritdoc />
    protected override IEnumerable<Type> CoveredApiTypes => [typeof(XGaFloat64ConformalSpace)];

    /// <inheritdoc />
    protected override Input Generate(Random random, OracleFrame home, int stratum)
    {
        double Value() => 2d * random.NextDouble() - 1d;

        var points = DenseMatrix.Create(Dimensions, Dimensions + 1, (_, _) => Value());
        var center = DenseVector.Create(Dimensions, _ => Value());
        var scale = 1d;

        switch (stratum)
        {
            case 1:
                for (var i = 0; i < Dimensions; i++)
                    for (var j = 0; j <= Dimensions; j++)
                        points[i, j] += 50d * center[i];
                center *= 50d;
                break;
            case 2:
                scale = 1e-2;
                break;
            case 3:
                for (var j = 0; j <= Dimensions; j++) points[Dimensions - 1, j] = points[Dimensions - 1, j] * 1e-3 + 0.3;
                break;
        }

        return new Input(points * scale, center * scale, scale * scale * (0.1 + random.NextDouble()));
    }

    /// <inheritdoc />
    protected override Problem ToProblem(Input x, OracleFrame frame)
        => new(Float128Matrix.FromReal(x.Points), Float128Matrix.FromVector(x.Center), x.RadiusSquared);

    /// <inheritdoc />
    protected override Problem Transport(Problem problem, OracleFrame from, OracleFrame to) => problem;

    /// <inheritdoc />
    protected override Input Round(Problem p) => new(p.Points.ToReal(), p.Center.ToRealVector(), p.RadiusSquared.ToDouble());

    /// <inheritdoc />
    protected override Problem Perturb(Problem p, Random random, double delta)
    {
        Float128 Factor() => Float128.One + delta * (2d * random.NextDouble() - 1d);
        return new Problem(p.Points.Map(x => x * Factor()), p.Center.Map(x => x * Factor()), p.RadiusSquared * Factor());
    }

    private List<Operation<Input, Problem>> BuildCatalog()
    {
        var catalog = new List<Operation<Input, Problem>>();
        var n = Dimensions;

        void Add(string name, string[] covers, Func<XGaFloat64ConformalSpace, Input, OracleValue> ga,
            Func<CanonicalCGaGeometricSpace, Input, OracleValue> qs, Func<WittCGaGeometricSpace, Input, OracleValue> qw,
            Func<Problem, OracleValue?> oracle)
            => catalog.Add(new Operation<Input, Problem>
            {
                Group = "Conformal geometry", Name = name, Covers = covers, Oracle = oracle,
                Invoke = (k, x) => k.Space switch
                {
                    XGaFloat64ConformalSpace space => ga(space, x),
                    CanonicalCGaGeometricSpace space => qs(space, x),
                    _ => qw((WittCGaGeometricSpace)k.Space, x)
                }
            });

        static OracleValue Value(RealVector x) => new MatrixValue(Float128Matrix.FromVector(x));
        OracleValue VectorValue(XGaFloat64Vector x) => Value(DenseVector.OfArray(x.VectorToArray1D(n)));
        static XGaFloat64Vector Vector(RealVector x) => XGaFloat64Processor.Euclidean.Vector(x.ToArray());
        static XGaFloat64Vector[] Vectors(RealMatrix x) => x.EnumerateColumns().Select(Vector).ToArray();

        Add("Position of an encoded point", ["CreateIpnsPoint"],
            (s, x) => VectorValue(s.CreateIpnsPoint(Vector(x.Center)).GetPosition()),
            (s, x) => Value(s.DecodeOpnsTangent(s.Point(x.Center)).Center),
            (s, x) => Value(s.DecodeOpnsTangent(s.Point(x.Center)).Center),
            p => new MatrixValue(p.Center));

        Add("Centre of an encoded sphere", ["CreateIpnsHyperSphere"],
            (s, x) => VectorValue(s.CreateIpnsHyperSphere(Vector(x.Center), x.RadiusSquared).ToOpnsHyperSphere().ToIpnsHyperSphere().GetCenter()),
            (s, x) => Value(s.DecodeOpnsRound(s.OpnsRound(x.Center, _euclidean.Pseudoscalar(), x.RadiusSquared)).Center),
            (s, x) => Value(s.DecodeOpnsRound(s.OpnsRound(x.Center, _euclidean.Pseudoscalar(), x.RadiusSquared)).Center),
            p => new MatrixValue(p.Center, p.Center.Norm * Scale(p.Center, p.RadiusSquared)));

        static double Scale(Float128Matrix center, Float128 radiusSquared)
            => 1d + center.FrobeniusNormSquared().ToDouble() + radiusSquared.ToDouble();

        Add("Squared radius of an encoded sphere", ["CreateIpnsHyperSphere"],
            (s, x) => new ScalarValue(s.CreateIpnsHyperSphere(Vector(x.Center), x.RadiusSquared).ToOpnsHyperSphere().ToIpnsHyperSphere().GetRadiusSquared()),
            (s, x) => new ScalarValue(s.DecodeOpnsRound(s.OpnsRound(x.Center, _euclidean.Pseudoscalar(), x.RadiusSquared)).SquaredRadius),
            (s, x) => new ScalarValue(s.DecodeOpnsRound(s.OpnsRound(x.Center, _euclidean.Pseudoscalar(), x.RadiusSquared)).SquaredRadius),
            p => new ScalarValue(p.RadiusSquared, Scale(p.Center, p.RadiusSquared)));

        Add("Centre of the sphere through points", ["CreateOpnsHyperSphere"],
            (s, x) => VectorValue(s.CreateOpnsHyperSphere(Vectors(x.Points)).ToIpnsHyperSphere().GetCenter()),
            (s, x) => Value(s.DecodeOpnsRound(s.OpnsRealRound(_euclidean, x.Points.EnumerateColumns().ToArray())).Center),
            (s, x) => Value(s.DecodeOpnsRound(s.OpnsRealRound(_euclidean, x.Points.EnumerateColumns().ToArray())).Center),
            p =>
            {
                var center = Circumcenter(p.Points);
                var radiusSquared = (p.Points.Column(0) - center).FrobeniusNormSquared();
                return new MatrixValue(center, center.Norm * Scale(center, radiusSquared));
            });

        Add("Squared radius of the sphere through points", ["CreateOpnsHyperSphere"],
            (s, x) => new ScalarValue(s.CreateOpnsHyperSphere(Vectors(x.Points)).ToIpnsHyperSphere().GetRadiusSquared()),
            (s, x) => new ScalarValue(s.DecodeOpnsRound(s.OpnsRealRound(_euclidean, x.Points.EnumerateColumns().ToArray())).SquaredRadius),
            (s, x) => new ScalarValue(s.DecodeOpnsRound(s.OpnsRealRound(_euclidean, x.Points.EnumerateColumns().ToArray())).SquaredRadius),
            p =>
            {
                var center = Circumcenter(p.Points);
                var radiusSquared = (p.Points.Column(0) - center).FrobeniusNormSquared();
                var scale = Scale(center, radiusSquared);

                // The weight of the blade is itself a difference of rounded e₊, e₋ coefficients, so its relative
                // error eps·scale multiplies |c|².
                return new ScalarValue(radiusSquared, scale * (1d + center.FrobeniusNormSquared().ToDouble()));
            });

        // Compared as the projector n nᵀ/|n|², which depends neither on the length nor on the sign of n.
        static OracleValue Projector(Float128Matrix normal)
            => new MatrixValue((Float128.One / normal.FrobeniusNormSquared()) * (normal * normal.Transpose()));

        Add("Normal of the hyperplane through points", ["CreateOpnsHyperPlane"],
            (s, x) => Projector(((MatrixValue)VectorValue(s.CreateOpnsHyperPlane(Vectors(x.Points.SubMatrix(0, n, 0, n))).ToIpnsHyperPlane().GetNormal())).Matrix),
            (s, x) => Projector(Float128Matrix.FromVector(
                s.DecodeOpnsFlat(s.OpnsFlat(_euclidean, x.Points.SubMatrix(0, n, 0, n).EnumerateColumns().ToArray())).GetVGaNormal().ToVector())),
            (s, x) => Projector(Float128Matrix.FromVector(
                s.DecodeOpnsFlat(s.OpnsFlat(_euclidean, x.Points.SubMatrix(0, n, 0, n).EnumerateColumns().ToArray())).GetVGaNormal().ToVector())),
            p => Projector(HyperplaneNormal(p.Points)));

        return catalog;
    }

    /// <summary>The point at the same distance from all columns: 2(pⱼ − p₀)·c = |pⱼ|² − |p₀|².</summary>
    private static Float128Matrix Circumcenter(Float128Matrix points)
    {
        var n = points.Rows;
        var a = new Float128Matrix(n, n);
        var b = new Float128Matrix(n, 1);
        for (var i = 0; i < n; i++)
            for (var k = 0; k < n; k++)
            {
                a[i, k] = 2d * (points[k, i + 1] - points[k, 0]);
                b[i, 0] += (points[k, i + 1] - points[k, 0]) * (points[k, i + 1] + points[k, 0]);
            }

        return a.Solve(b);
    }

    /// <summary>The generalized cross product of the edges from the first of n points.</summary>
    private static Float128Matrix HyperplaneNormal(Float128Matrix points)
    {
        var n = points.Rows;
        var edges = new Float128Matrix(n, n - 1);
        for (var j = 0; j < n - 1; j++)
            for (var i = 0; i < n; i++)
                edges[i, j] = points[i, j + 1] - points[i, 0];

        var normal = new Float128Matrix(n, 1);
        for (var i = 0; i < n; i++)
        {
            var rows = Enumerable.Range(0, n).Where(r => r != i).ToArray();
            var minor = OracleKernels.Minor(edges, rows, Enumerable.Range(0, n - 1).ToArray());
            normal[i, 0] = (i & 1) == 0 ? minor : -minor;
        }

        return normal;
    }
}

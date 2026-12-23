using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Validations;

namespace NuGA.NET.LinearAlgebra.Validations;

using RealMatrix = Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// Compares the fixed-size vectors of LinearAlgebra (2D, 3D and 4D) with <see cref="LinFloat64Vector"/> and with
/// <see cref="EuclideanQuadraticSpace"/> on the same computations.
/// </summary>
public sealed class FixedSizeVectorAccuracyEvaluator : VectorProblemAccuracyEvaluator
{
    /// <summary>Runs the comparison in several dimensions.</summary>
    /// <param name="dimensionsList">The dimensions (2, 3 or 4).</param>
    /// <param name="trials">The number of random problems in each dimension.</param>
    /// <param name="seed">The seed of the random generator.</param>
    /// <param name="csvPath">An optional file that receives the raw results.</param>
    public static void RunFullBenchmarks(int[] dimensionsList, int trials = 200, int seed = 42, string? csvPath = null)
    {
        foreach (var n in dimensionsList)
            new FixedSizeVectorAccuracyEvaluator(n, trials, seed) { CsvPath = csvPath }.Run();
    }

    private readonly EuclideanQuadraticSpace _space;

    /// <summary>Creates the evaluator.</summary>
    /// <param name="dimensions">The dimension of the space (2, 3 or 4).</param>
    /// <param name="trials">The number of random problems.</param>
    /// <param name="seed">The seed of the random generator.</param>
    public FixedSizeVectorAccuracyEvaluator(int dimensions, int trials = 200, int seed = 42)
        : base("LinearAlgebra vs QuadraticSpaces: 2D, 3D and 4D vectors", dimensions, trials, seed)
    {
        if (dimensions is < 2 or > 4)
            throw new ArgumentOutOfRangeException(nameof(dimensions));

        _space = EuclideanQuadraticSpace.Euclidean(dimensions);

        var frame = CreateFrame(dimensions);
        Contestants =
        [
            new Contestant($"LinearAlgebra {dimensions}D types", $"{dimensions}D", frame, dimensions),
            new Contestant("LinearAlgebra n-D types", "ND", frame, typeof(LinFloat64Vector)),
            new Contestant("QuadraticSpaces", "QS", frame, _space)
        ];
        Catalog = BuildCatalog();
    }

    /// <inheritdoc />
    protected override IReadOnlyList<Contestant> Contestants { get; }

    /// <inheritdoc />
    protected override IReadOnlyList<Operation<Input, Problem>> Catalog { get; }

    /// <inheritdoc />
    protected override IEnumerable<Type> CoveredApiTypes => Dimensions switch
    {
        2 => [typeof(LinFloat64Vector2D), typeof(LinFloat64Vector2DAffineUtils)],
        3 => [typeof(LinFloat64Vector3D), typeof(LinFloat64Vector3DAffineUtils)],
        _ => [typeof(LinFloat64Vector4D), typeof(LinFloat64Vector4DAffineUtils)]
    };

    private static LinFloat64Vector2D V2(RealVector x) => LinFloat64Vector2D.Create(x[0], x[1]);

    private static LinFloat64Vector3D V3(RealVector x) => LinFloat64Vector3D.Create(x[0], x[1], x[2]);

    private static LinFloat64Vector4D V4(RealVector x) => LinFloat64Vector4D.Create(x[0], x[1], x[2], x[3]);

    private static LinFloat64Vector Vn(RealVector x) => LinFloat64Vector.Create(x.ToArray());

    private static OracleValue Value(LinFloat64Vector2D x) => Value(x.X, x.Y);

    private static OracleValue Value(LinFloat64Vector3D x) => Value(x.X, x.Y, x.Z);

    private static OracleValue Value(LinFloat64Vector4D x) => Value(x.X, x.Y, x.Z, x.W);

    private static RealMatrix Column(RealVector x) => x.ToColumnMatrix();

    private List<Operation<Input, Problem>> BuildCatalog()
    {
        var s = _space;
        var catalog = new List<Operation<Input, Problem>>();

        void Add(string group, string name, string[] covers,
            Func<Input, OracleValue> f2, Func<Input, OracleValue> f3, Func<Input, OracleValue> f4,
            Func<Input, OracleValue> nd, Func<Input, OracleValue> quadratic, Func<Problem, OracleValue?> oracle)
            => catalog.Add(new Operation<Input, Problem>
            {
                Group = group, Name = name, Covers = covers, Oracle = oracle,
                Invoke = (contestant, x) => contestant.Space switch
                {
                    EuclideanQuadraticSpace => quadratic(x),
                    2 => f2(x),
                    3 => f3(x),
                    4 => f4(x),
                    _ => nd(x)
                }
            });

        Add("Vectors", "Inner product", ["VectorDot"],
            x => Number(V2(x.U).VectorDot(V2(x.V))), x => Number(V3(x.U).VectorDot(V3(x.V))), x => Number(V4(x.U).VectorDot(V4(x.V))),
            x => Number(Vn(x.U).VectorDot(Vn(x.V))),
            x => Number(s.InnerProduct(x.U, x.V)),
            p => new ScalarValue(Dot(p.U, p.V)));

        Add("Vectors", "Norm", ["L2Norm"],
            x => Number(V2(x.U).L2Norm()), x => Number(V3(x.U).L2Norm()), x => Number(V4(x.U).L2Norm()),
            x => Number(Vn(x.U).L2Norm()),
            x => Number(Math.Sqrt(s.NormSquared(x.U))),
            p => new ScalarValue(p.U.FrobeniusNorm()));

        Add("Vectors", "Distance between points", ["GetDistanceToPoint"],
            x => Number(V2(x.U).GetDistanceToPoint(V2(x.V))),
            x => Number(LinFloat64Vector3DAffineUtils.GetDistanceToPoint(V3(x.U), V3(x.V))),
            x => Number(LinFloat64Vector4DAffineUtils.GetDistanceToPoint(V4(x.U), V4(x.V))),
            x => Number(Vn(x.U).GetDistanceToPoint(Vn(x.V))),
            x => Number(Math.Sqrt(s.DistanceSquared(x.U, x.V))),
            p => new ScalarValue((p.U - p.V).FrobeniusNorm()));

        Add("Vectors", "Angle between vectors", ["GetAngle"],
            x => Number(V2(x.U).GetAngle(V2(x.V)).RadiansValue), x => Number(V3(x.U).GetAngle(V3(x.V)).RadiansValue), x => Number(V4(x.U).GetAngle(V4(x.V)).RadiansValue),
            x => Number(Vn(x.U).GetAngle(Vn(x.V)).RadiansValue),
            x =>
            {
                var angle = s.Subspace(Column(x.U)).GetMaxPrincipalAngle(s.Subspace(Column(x.V)));
                return Number(s.InnerProduct(x.U, x.V) < 0d ? Math.PI - angle : angle);
            },
            p => new ScalarValue(AngleBetween(p.U, p.V)));

        Add("Projections", "Project on a vector", ["ProjectOnVector"],
            x => Value(V2(x.X).ProjectOnVector(V2(x.U))), x => Value(V3(x.X).ProjectOnVector(V3(x.U))), x => Value(V4(x.X).ProjectOnVector(V4(x.U))),
            x => Value(Vn(x.X).ProjectOnVector(Vn(x.U))),
            x => Value(s.Subspace(Column(x.U)).ProjectVector(x.X)),
            p => new MatrixValue(Project(p.X, p.U)));

        if (Dimensions > 2)
            Add("Projections", "Reject from a vector", ["RejectOnVector"],
                x => Value(V2(x.X)), x => Value(V3(x.X).RejectOnVector(V3(x.U))), x => Value(V4(x.X).RejectOnVector(V4(x.U))),
                x => Value(Vn(x.X).RejectOnVector(Vn(x.U))),
                x => Value(s.Subspace(Column(x.U)).RejectVector(x.X)),
                p => new MatrixValue(p.X - Project(p.X, p.U)));

        // ReflectVectorOnVector reflects in the hyperplane whose normal is the given vector.
        Add("Projections", "Reflect in the hyperplane of a normal", ["ReflectVectorOnVector"],
            x => Value(V2(x.U).ReflectVectorOnVector(V2(x.X))), x => Value(V3(x.U).ReflectVectorOnVector(V3(x.X))), x => Value(V4(x.U).ReflectVectorOnVector(V4(x.X))),
            x => Value(Vn(x.X).ReflectOnUnitNormalHyperPlane(Vn(x.U).ToUnitLinVector())),
            x => Value(s.Similitude(Column(x.U)).MapVector(x.X)),
            p => new MatrixValue(Reflect(p.X, p.U)));

        return catalog;
    }
}

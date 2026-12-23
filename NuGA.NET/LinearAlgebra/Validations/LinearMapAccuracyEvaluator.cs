using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Composers;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Reflection;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Rotation;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Scaling;
using NuGA.NET.LinearAlgebra.SubSpaces.SpaceND;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Validations;
using Float128 = NuGA.NET.Scalars.Float128;
using Float128Matrix = NuGA.NET.Scalars.Float128Matrix;

namespace NuGA.NET.LinearAlgebra.Validations;

using RealMatrix = Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// Compares the n-dimensional vectors, subspaces and orthogonal maps of LinearAlgebra with
/// <see cref="EuclideanQuadraticSpace"/> on the same computations. The truth is computed in 128-bit arithmetic from
/// the same rounded inputs, and errors are reported in units of κ·eps, where κ is the condition number of the problem.
/// </summary>
public sealed class LinearMapAccuracyEvaluator : VectorProblemAccuracyEvaluator
{
    /// <summary>Runs the comparison in several dimensions.</summary>
    /// <param name="dimensionsList">The dimensions (2 or more).</param>
    /// <param name="trials">The number of random problems in each dimension.</param>
    /// <param name="seed">The seed of the random generator.</param>
    /// <param name="csvPath">An optional file that receives the raw results.</param>
    public static void RunFullBenchmarks(int[] dimensionsList, int trials = 200, int seed = 42, string? csvPath = null)
    {
        foreach (var n in dimensionsList)
            new LinearMapAccuracyEvaluator(n, trials, seed) { CsvPath = csvPath }.Run();
    }

    private readonly EuclideanQuadraticSpace _space;

    /// <summary>Creates the evaluator.</summary>
    /// <param name="dimensions">The dimension of the space (2 or more).</param>
    /// <param name="trials">The number of random problems.</param>
    /// <param name="seed">The seed of the random generator.</param>
    public LinearMapAccuracyEvaluator(int dimensions, int trials = 200, int seed = 42)
        : base("LinearAlgebra vs QuadraticSpaces: vectors and linear maps", dimensions, trials, seed)
    {
        _space = EuclideanQuadraticSpace.Euclidean(dimensions);

        var frame = CreateFrame(dimensions);
        Contestants =
        [
            new Contestant("LinearAlgebra", "LA", frame, typeof(LinFloat64Vector)),
            new Contestant("QuadraticSpaces", "QS", frame, _space)
        ];
        Catalog = BuildCatalog();
    }

    /// <inheritdoc />
    protected override IReadOnlyList<Contestant> Contestants { get; }

    /// <inheritdoc />
    protected override IReadOnlyList<Operation<Input, Problem>> Catalog { get; }

    /// <inheritdoc />
    protected override IEnumerable<Type> CoveredApiTypes =>
    [
        typeof(LinFloat64Vector), typeof(LinFloat64HyperPlaneNormalReflection), typeof(LinFloat64HyperPlaneNormalReflectionSequence),
        typeof(LinFloat64VectorToVectorRotation), typeof(LinFloat64PlanarRotationSequence), typeof(LinFloat64PlaneSubspace)
    ];

    private static LinFloat64Vector Lin(RealVector x) => LinFloat64Vector.Create(x.ToArray());

    private static RealMatrix Columns(params RealVector[] x) => DenseMatrix.OfColumnVectors(x);

    /// <summary>The reflections in u, then in the bisector of the two directions, rotate u to v.</summary>
    private static RealMatrix BisectorNormals(RealVector u, RealVector v)
    {
        var a = u.Normalize(2);
        return Columns(a + v.Normalize(2), a);
    }

    private List<Operation<Input, Problem>> BuildCatalog()
    {
        var s = _space;
        var n = Dimensions;
        var catalog = new List<Operation<Input, Problem>>();

        void Add(string group, string name, string[] covers, Func<Input, OracleValue> linear, Func<Input, OracleValue> quadratic, Func<Problem, OracleValue?> oracle)
            => catalog.Add(new Operation<Input, Problem>
            {
                Group = group, Name = name, Covers = covers, Oracle = oracle,
                Invoke = (contestant, x) => contestant.Space is EuclideanQuadraticSpace ? quadratic(x) : linear(x)
            });

        // ---- Vectors ---------------------------------------------------------------------------------------------------

        Add("Vectors", "Inner product", ["VectorDot"],
            x => Number(Lin(x.U).VectorDot(Lin(x.V))),
            x => Number(s.InnerProduct(x.U, x.V)),
            p => new ScalarValue(Dot(p.U, p.V)));

        Add("Vectors", "Squared norm", ["L2NormSquared"],
            x => Number(Lin(x.U).L2NormSquared()),
            x => Number(s.NormSquared(x.U)),
            p => new ScalarValue(Dot(p.U, p.U)));

        Add("Vectors", "Squared distance", ["GetDistanceSquaredToPoint"],
            x => Number(Lin(x.U).GetDistanceSquaredToPoint(Lin(x.V))),
            x => Number(s.DistanceSquared(x.U, x.V)),
            p => new ScalarValue((p.U - p.V).FrobeniusNormSquared()));

        Add("Vectors", "Angle between vectors", ["GetAngle"],
            x => Number(Lin(x.U).GetAngle(Lin(x.V)).RadiansValue),
            x =>
            {
                // The principal angle of two lines is acute, and the inner product tells which side it is on.
                var angle = s.Subspace(Columns(x.U)).GetMaxPrincipalAngle(s.Subspace(Columns(x.V)));
                return Number(s.InnerProduct(x.U, x.V) < 0d ? Math.PI - angle : angle);
            },
            p => new ScalarValue(AngleBetween(p.U, p.V)));

        // ---- Subspaces -------------------------------------------------------------------------------------------------

        Add("Subspaces", "Project on a line", ["ProjectOnVector"],
            x => Value(Lin(x.X).ProjectOnVector(Lin(x.U))),
            x => Value(s.Subspace(Columns(x.U)).ProjectVector(x.X)),
            p => new MatrixValue(Project(p.X, p.U)));

        Add("Subspaces", "Reject from a line", ["RejectOnVector"],
            x => Value(Lin(x.X).RejectOnVector(Lin(x.U))),
            x => Value(s.Subspace(Columns(x.U)).RejectVector(x.X)),
            p => new MatrixValue(p.X - Project(p.X, p.U)));

        Float128Matrix ProjectOnPlane(Problem p)
        {
            var e1 = Unit(p.U);
            return Project(p.X, e1) + Project(p.X, p.V - Project(p.V, e1));
        }

        Add("Subspaces", "Project on a plane", ["GetVectorProjection"],
            x => Value(LinFloat64PlaneSubspace.CreateFromSpanningVectors(Lin(x.U), Lin(x.V)).GetVectorProjection(Lin(x.X))),
            x => Value(s.Subspace(Columns(x.U, x.V)).ProjectVector(x.X)),
            p => new MatrixValue(ProjectOnPlane(p)));

        if (n > 2)
            Add("Subspaces", "Reject from a plane", ["GetVectorRejection"],
                x => Value(LinFloat64PlaneSubspace.CreateFromSpanningVectors(Lin(x.U), Lin(x.V)).GetVectorRejection(Lin(x.X))),
                x => Value(s.Subspace(Columns(x.U, x.V)).RejectVector(x.X)),
                p => new MatrixValue(p.X - ProjectOnPlane(p)));

        Add("Subspaces", "Scale along a direction", ["MapVector"],
            x => Value(LinFloat64VectorDirectionalScaling.Create(1d + x.T, Lin(x.U)).MapVector(Lin(x.X))),
            x => Value(x.X + x.T * s.Subspace(Columns(x.U)).ProjectVector(x.X)),
            p => new MatrixValue(p.X + p.T * Project(p.X, p.U)));

        // ---- Reflections -----------------------------------------------------------------------------------------------

        Add("Reflections", "Reflect in a hyperplane", ["MapVector"],
            x => Value(LinFloat64HyperPlaneNormalReflection.Create(Lin(x.U)).MapVector(Lin(x.X))),
            x => Value(s.Similitude(Columns(x.U)).MapVector(x.X)),
            p => new MatrixValue(Reflect(p.X, p.U)));

        LinFloat64HyperPlaneNormalReflectionSequence Sequence(Input x)
        {
            var sequence = LinFloat64HyperPlaneNormalReflectionSequence.Create(n);
            for (var j = x.Normals.ColumnCount - 1; j >= 0; j--)
                sequence.AppendMap(Lin(x.Normals.Column(j)));

            return sequence;
        }

        Add("Reflections", "Map by a sequence of reflections", ["AppendMap", "MapVector"],
            x => Value(Sequence(x).MapVector(Lin(x.X))),
            x => Value(s.Similitude(x.Normals).MapVector(x.X)),
            p => new MatrixValue(ReflectAll(p.X, p.Normals)));

        Add("Reflections", "Map by the inverse sequence", ["GetHyperPlaneReflectionSequenceInverse"],
            x => Value(Sequence(x).GetHyperPlaneReflectionSequenceInverse().MapVector(Lin(x.X))),
            x => Value(s.Similitude(x.Normals).GetInverse().MapVector(x.X)),
            p => new MatrixValue(ReflectAll(p.X, p.Normals.ReverseColumns())));

        Add("Reflections", "Matrix of a sequence of reflections", ["ToMatrix"],
            x => Value(Sequence(x).ToMatrix(n, n)),
            x => Value(s.Similitude(x.Normals).GetIsometryMatrix()),
            p => new MatrixValue(ReflectAll(Float128Matrix.Identity(n), p.Normals)));

        // ---- Rotations -------------------------------------------------------------------------------------------------

        Add("Rotations", "Rotate one vector to another", ["CreateFromRotatedVector", "MapVector"],
            x => Value(LinFloat64VectorToVectorRotation.CreateFromRotatedVector(Lin(x.U), Lin(x.V)).MapVector(Lin(x.X))),
            x => Value(s.Similitude(BisectorNormals(x.U, x.V)).MapVector(x.X)),
            p => new MatrixValue(RotateTo(p.X, p.U, p.V)));

        Add("Rotations", "Rotate by an angle in a plane", ["CreateFromSpanningVectors", "MapVector"],
            x => Value(LinFloat64VectorToVectorRotation.CreateFromSpanningVectors(Lin(x.U), Lin(x.V), LinFloat64PolarAngle.FromRadians(x.Angle)).MapVector(Lin(x.X))),
            x => Value(s.Rotation(s.Subspace(Columns(x.U, x.V)), LinFloat64PolarAngle.FromRadians(x.Angle)).MapVector(x.X)),
            p => new MatrixValue(Rotate(p.X, p.U, p.V, p.Angle)));

        Add("Rotations", "Map by a sequence of rotations", ["AppendMap", "MapVector"],
            x => Value(
                LinFloat64PlanarRotationSequence.Create(n)
                    .AppendMap(LinFloat64VectorToVectorRotation.CreateFromSpanningVectors(Lin(x.U), Lin(x.V), LinFloat64PolarAngle.FromRadians(x.Angle)))
                    .AppendMap(LinFloat64VectorToVectorRotation.CreateFromSpanningVectors(Lin(x.V), Lin(x.W), LinFloat64PolarAngle.FromRadians(x.Angle2)))
                    .MapVector(Lin(x.X))
            ),
            x => Value(
                s.CompositeRotation(
                    (s.Subspace(Columns(x.U, x.V)), LinFloat64PolarAngle.FromRadians(x.Angle)),
                    (s.Subspace(Columns(x.V, x.W)), LinFloat64PolarAngle.FromRadians(x.Angle2))
                ).MapVector(x.X)
            ),
            p => new MatrixValue(Rotate(Rotate(p.X, p.U, p.V, p.Angle), p.V, p.W, p.Angle2)));

        // ---- Orthogonal matrices ---------------------------------------------------------------------------------------

        bool IsRotation(Float128Matrix m) => m.Determinant() > Float128.Zero;

        Add("Orthogonal matrices", "Factor a rotation into planar rotations", ["CreateFromRotationMatrix"],
            x => Value(LinFloat64PlanarRotationSequence.CreateFromRotationMatrix(x.Orthogonal).ToMatrix(n, n)),
            x => Value(s.SimilitudeFromIsometryMatrix(x.Orthogonal, 1d).GetIsometryMatrix()),
            p => IsRotation(p.Orthogonal) ? new MatrixValue(p.Orthogonal) : null);

        Add("Orthogonal matrices", "Factor into reflections", ["CreateFromReflectionMatrix"],
            x => Value(LinFloat64HyperPlaneNormalReflectionSequence.CreateFromReflectionMatrix(x.Orthogonal).ToMatrix(n, n)),
            x => Value(s.SimilitudeFromIsometryMatrix(x.Orthogonal, 1d).GetIsometryMatrix()),
            p => new MatrixValue(p.Orthogonal));

        return catalog;
    }
}

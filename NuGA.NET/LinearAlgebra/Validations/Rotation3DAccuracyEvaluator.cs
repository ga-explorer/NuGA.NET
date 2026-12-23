using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Rotation;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Validations;
using Float128 = NuGA.NET.Scalars.Float128;
using Float128Matrix = NuGA.NET.Scalars.Float128Matrix;

namespace NuGA.NET.LinearAlgebra.Validations;

using RealMatrix = Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// Compares the 3D products, quaternions and rotations of LinearAlgebra with <see cref="EuclideanQuadraticSpace"/>
/// on the same computations. Rotations are compared by their action, so the sign of a quaternion does not matter.
/// </summary>
public sealed class Rotation3DAccuracyEvaluator : VectorProblemAccuracyEvaluator
{
    /// <summary>Runs the comparison.</summary>
    /// <param name="trials">The number of random problems.</param>
    /// <param name="seed">The seed of the random generator.</param>
    /// <param name="csvPath">An optional file that receives the raw results.</param>
    public static void RunFullBenchmarks(int trials = 200, int seed = 42, string? csvPath = null)
        => new Rotation3DAccuracyEvaluator(trials, seed) { CsvPath = csvPath }.Run();

    private readonly EuclideanQuadraticSpace _space = EuclideanQuadraticSpace.Euclidean(3);

    /// <summary>Creates the evaluator.</summary>
    /// <param name="trials">The number of random problems.</param>
    /// <param name="seed">The seed of the random generator.</param>
    public Rotation3DAccuracyEvaluator(int trials = 200, int seed = 42)
        : base("LinearAlgebra vs QuadraticSpaces: 3D products and rotations", 3, trials, seed)
    {
        var frame = CreateFrame(3);
        Contestants =
        [
            new Contestant("LinearAlgebra", "LA", frame, typeof(LinFloat64Quaternion)),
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
        [typeof(LinFloat64Quaternion), typeof(LinFloat64RotationUtils), typeof(LinFloat64PlanarRotation3D), typeof(LinFloat64Vector3DUtils)];

    private static LinFloat64Vector3D V(RealVector x) => LinFloat64Vector3D.Create(x[0], x[1], x[2]);

    private static OracleValue Value(LinFloat64Vector3D x) => Value(x.X, x.Y, x.Z);

    private static RealMatrix Columns(params RealVector[] x) => DenseMatrix.OfColumnVectors(x);

    /// <summary>The matrix of x ↦ r × x.</summary>
    private static RealMatrix Skew(RealVector r)
        => DenseMatrix.OfArray(new[,] { { 0d, -r[2], r[1] }, { r[2], 0d, -r[0] }, { -r[1], r[0], 0d } });

    private static Float128Matrix Skew(Float128Matrix r)
    {
        var result = new Float128Matrix(3, 3);
        result[2, 1] = r[0, 0]; result[1, 2] = -r[0, 0];
        result[0, 2] = r[1, 0]; result[2, 0] = -r[1, 0];
        result[1, 0] = r[2, 0]; result[0, 1] = -r[2, 0];
        return result;
    }

    /// <summary>The rotation of x around the direction of an axis.</summary>
    internal static Float128Matrix RotateAround(Float128Matrix x, Float128Matrix axis, Float128 angle)
    {
        // Rodrigues' formula: x + sin·(e × x) + (1 - cos)·(e × (e × x))
        var k = Skew(Unit(axis));
        var kx = k * x;
        var half = Float128.Sin(0.5 * angle);

        return x + Float128.Sin(angle) * kx + ((Float128)2d * half * half) * (k * kx);
    }

    private List<Operation<Input, Problem>> BuildCatalog()
    {
        var s = _space;
        var catalog = new List<Operation<Input, Problem>>();

        void Add(string group, string name, string[] covers, Func<Input, OracleValue> linear, Func<Input, OracleValue> quadratic, Func<Problem, OracleValue?> oracle)
            => catalog.Add(new Operation<Input, Problem>
            {
                Group = group, Name = name, Covers = covers, Oracle = oracle,
                Invoke = (contestant, x) => contestant.Space is EuclideanQuadraticSpace ? quadratic(x) : linear(x)
            });

        LinFloat64Quaternion Quaternion(RealVector axis, double angle)
            => LinFloat64Quaternion.CreateFromAxisAngle(V(axis), LinFloat64PolarAngle.FromRadians(angle));

        RealVector RotationVector(RealVector axis, double angle) => axis.Normalize(2) * angle;

        EuclideanSimilitude Similitude(RealVector axis, double angle)
            => s.SimilitudeFromBivectorCoefficientsMatrix(Skew(RotationVector(axis, angle)));

        Float128Matrix Cross(Float128Matrix a, Float128Matrix b) => Skew(a) * b;

        // ---- Products --------------------------------------------------------------------------------------------------

        Add("Products", "Cross product", ["VectorCross"],
            x => Value(V(x.U).VectorCross(V(x.V))),
            x =>
            {
                var normal = s.Subspace(Columns(x.U, x.V)).GaDual();
                return Value(normal.Weight * normal.GetBasisMatrix().Column(0));
            },
            p => new MatrixValue(Cross(p.U, p.V)));

        Add("Products", "Oriented volume of three vectors", ["Op"],
            x => Number(V(x.U).Op(V(x.V)).Op(V(x.W)).Scalar123),
            x =>
            {
                var volume = s.Subspace(Columns(x.U, x.V, x.W));
                return Number(volume.SubspaceDimensions < 3 ? 0d : volume.Weight * volume.GetBasisMatrix().Determinant());
            },
            p => new ScalarValue(Dot(Cross(p.U, p.V), p.W), (p.U.Norm * p.V.Norm * p.W.Norm)));

        // Conventions of the library: q1.Times(q2) applies the rotation of q1 first, and the length of a rotation vector
        // is the angle as a fraction of a full turn.

        // ---- Quaternions -----------------------------------------------------------------------------------------------

        Add("Quaternions", "Rotate around an axis", ["CreateFromAxisAngle", "RotateVector"],
            x => Value(Quaternion(x.U, x.Angle).RotateVector(V(x.X))),
            x => Value(Similitude(x.U, x.Angle).MapVector(x.X)),
            p => new MatrixValue(RotateAround(p.X, p.U, p.Angle)));

        Add("Quaternions", "Rotate by a rotation vector", ["RotationVectorToQuaternion"],
            x => Value(V(RotationVector(x.U, x.Angle / Math.Tau)).RotationVectorToQuaternion().RotateVector(V(x.X))),
            x => Value(Similitude(x.U, x.Angle).MapVector(x.X)),
            p => new MatrixValue(RotateAround(p.X, p.U, p.Angle)));

        Add("Quaternions", "Compose two rotations", ["Times"],
            x => Value(Quaternion(x.U, x.Angle).Times(Quaternion(x.V, x.Angle2)).RotateVector(V(x.X))),
            x => Value(Similitude(x.V, x.Angle2).MapVector(Similitude(x.U, x.Angle).MapVector(x.X))),
            p => new MatrixValue(RotateAround(RotateAround(p.X, p.U, p.Angle), p.V, p.Angle2)));

        Add("Quaternions", "Inverse rotation", ["Inverse"],
            x => Value(Quaternion(x.U, x.Angle).Inverse().RotateVector(V(x.X))),
            x => Value(Similitude(x.U, x.Angle).GetInverse().MapVector(x.X)),
            p => new MatrixValue(RotateAround(p.X, p.U, -p.Angle)));

        Add("Quaternions", "Rotation matrix", ["ToSquareMatrix3"],
            x => Value((RealMatrix)DenseMatrix.OfArray(Quaternion(x.U, x.Angle).ToSquareMatrix3().GetArray2D())),
            x => Value(Similitude(x.U, x.Angle).GetIsometryMatrix()),
            p => new MatrixValue(RotateAround(Float128Matrix.Identity(3), p.U, p.Angle)));

        Add("Quaternions", "Rotation vector of a rotation", ["ToRotationVector"],
            x => Value(Quaternion(x.U, x.Angle).ToRotationVector() * Math.Tau),
            x =>
            {
                var m = Similitude(x.U, x.Angle).GetLogarithmMatrix();
                return Value(0.5 * (m[2, 1] - m[1, 2]), 0.5 * (m[0, 2] - m[2, 0]), 0.5 * (m[1, 0] - m[0, 1]));
            },
            p => new MatrixValue(p.Angle * Unit(p.U)));

        RealMatrix RotationMatrix(RealMatrix m) => m.Determinant() < 0d ? -m : m;

        Add("Quaternions", "Quaternion of a rotation matrix", ["CreateFromRotationMatrix"],
            x =>
            {
                var m = RotationMatrix(x.Orthogonal);
                var rotation = new SquareMatrix3().SetRow(0, V(m.Row(0))).SetRow(1, V(m.Row(1))).SetRow(2, V(m.Row(2)));
                return Value(LinFloat64Quaternion.CreateFromRotationMatrix(rotation).RotateVector(V(x.X)));
            },
            x => Value(s.SimilitudeFromIsometryMatrix(RotationMatrix(x.Orthogonal), 1d).MapVector(x.X)),
            p => new MatrixValue(p.Orthogonal.Determinant() < Float128.Zero ? -(p.Orthogonal * p.X) : p.Orthogonal * p.X));

        Add("Quaternions", "Rotate one vector to another", ["VectorToVectorRotationQuaternion"],
            x => Value(V(x.U).VectorToVectorRotationQuaternion(V(x.V)).RotateVector(V(x.X))),
            x =>
            {
                var u = x.U.Normalize(2);
                return Value(s.Similitude(Columns(u + x.V.Normalize(2), u)).MapVector(x.X));
            },
            p => new MatrixValue(RotateTo(p.X, p.U, p.V)));

        Add("Quaternions", "Interpolate between two rotations", ["Slerp"],
            x => Value(Quaternion(x.V, x.Angle2).Slerp(Quaternion(x.U, x.Angle).Times(Quaternion(x.V, x.Angle2)), x.T).RotateVector(V(x.X))),
            x => Value(Similitude(x.V, x.Angle2).MapVector(Similitude(x.U, x.T * x.Angle).MapVector(x.X))),
            p => new MatrixValue(RotateAround(RotateAround(p.X, p.U, p.T * p.Angle), p.V, p.Angle2)));

        // ---- Planes ----------------------------------------------------------------------------------------------------

        Add("Planes", "Project on a plane", ["ProjectVector"],
            x => Value(V(x.U).Op(V(x.V)).ProjectVector(V(x.X))),
            x => Value(s.Subspace(Columns(x.U, x.V)).ProjectVector(x.X)),
            p =>
            {
                var normal = Cross(Unit(p.U), Unit(p.V));
                return new MatrixValue(p.X - Project(p.X, normal));
            });

        Add("Planes", "Rotate by an angle in a plane", ["CreateFromSpanningVectors", "MapVector"],
            x => Value(LinFloat64PlanarRotation3D.CreateFromSpanningVectors(V(x.U), V(x.V), LinFloat64PolarAngle.FromRadians(x.Angle)).MapVector(V(x.X))),
            x => Value(s.Rotation(s.Subspace(Columns(x.U, x.V)), LinFloat64PolarAngle.FromRadians(x.Angle)).MapVector(x.X)),
            p => new MatrixValue(Rotate(p.X, p.U, p.V, p.Angle)));

        return catalog;
    }
}

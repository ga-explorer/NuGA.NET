using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.QuadraticSpaces.Validations;
using Float128 = NuGA.NET.Scalars.Float128;
using Float128Matrix = NuGA.NET.Scalars.Float128Matrix;

namespace NuGA.NET.LinearAlgebra.Validations;

using RealMatrix = Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// The common part of the accuracy evaluators of the LinearAlgebra classes: random problems made of a few vectors, two
/// angles, a list of reflection normals and an orthogonal matrix, and their reference solutions in 128-bit arithmetic.
/// The derived classes list the operations and the implementations (contestants) that they compare.
/// </summary>
/// <param name="title">The title of the report.</param>
/// <param name="dimensions">The dimension of the Euclidean space.</param>
/// <param name="trials">The number of random problems.</param>
/// <param name="seed">The seed of the random generator.</param>
public abstract class VectorProblemAccuracyEvaluator(string title, int dimensions, int trials, int seed)
    : AccuracyEvaluatorBase<VectorProblemAccuracyEvaluator.Input, VectorProblemAccuracyEvaluator.Problem>(
        title, $"E{dimensions}", dimensions, trials, seed)
{
    /// <summary>One random problem in double precision.</summary>
    public sealed record Input(
        RealVector U, RealVector V, RealVector W, RealVector X,
        double Angle, double Angle2, double T, RealMatrix Normals, RealMatrix Orthogonal);

    /// <summary>The same problem in 128-bit precision.</summary>
    public sealed record Problem(
        Float128Matrix U, Float128Matrix V, Float128Matrix W, Float128Matrix X,
        Float128 Angle, Float128 Angle2, Float128 T, Float128Matrix Normals, Float128Matrix Orthogonal);

    /// <summary>The coordinate frame shared by all contestants.</summary>
    protected static OracleFrame CreateFrame(int dimensions)
        => new("Euclidean", Float128Matrix.Identity(dimensions), Float128Matrix.Identity(dimensions));

    /// <inheritdoc />
    protected override IReadOnlyList<OracleFrame> HomeFrames => [Contestants[0].Frame];

    /// <inheritdoc />
    protected override IReadOnlyList<string> Strata { get; } =
        ["generic", "nearly equal vectors", "nearly opposite vectors", "scales 1e±6", "small angles", "angles near π"];

    /// <inheritdoc />
    protected override Input Generate(Random random, OracleFrame home, int stratum)
    {
        var n = Dimensions;
        double Value() => 2d * random.NextDouble() - 1d;
        RealVector Vector() => DenseVector.Create(n, _ => Value());
        double Scale() => stratum == 3 ? Math.Pow(10d, 12d * random.NextDouble() - 6d) : 1d;

        var u = Vector();
        var v = Vector();
        var small = Math.Pow(10d, -2d - 6d * random.NextDouble());

        if (stratum == 1) v = u + small * v;
        if (stratum == 2) v = small * v - u;

        var angle = Math.PI * random.NextDouble();
        if (stratum == 4) angle = small;
        if (stratum == 5) angle = Math.PI - small;

        return new Input(
            Scale() * u, Scale() * v, Scale() * Vector(), Scale() * Vector(),
            angle, Math.PI * random.NextDouble(), random.NextDouble(),
            DenseMatrix.Create(n, random.Next(1, n + 1), (_, _) => Value()),
            DenseMatrix.Create(n, n, (_, _) => Value()).QR().Q
        );
    }

    /// <inheritdoc />
    protected override Problem ToProblem(Input x, OracleFrame frame)
        => new(
            Float128Matrix.FromVector(x.U), Float128Matrix.FromVector(x.V), Float128Matrix.FromVector(x.W), Float128Matrix.FromVector(x.X),
            x.Angle, x.Angle2, x.T, Float128Matrix.FromReal(x.Normals), Float128Matrix.FromReal(x.Orthogonal)
        );

    /// <inheritdoc />
    protected override Problem Transport(Problem problem, OracleFrame from, OracleFrame to) => problem;

    /// <inheritdoc />
    protected override Input Round(Problem p)
        => new(
            p.U.ToRealVector(), p.V.ToRealVector(), p.W.ToRealVector(), p.X.ToRealVector(),
            p.Angle.ToDouble(), p.Angle2.ToDouble(), p.T.ToDouble(), p.Normals.ToReal(), p.Orthogonal.ToReal()
        );

    /// <inheritdoc />
    protected override Problem Perturb(Problem p, Random random, double delta)
    {
        Float128 Factor() => Float128.One + delta * (2d * random.NextDouble() - 1d);
        Float128Matrix M(Float128Matrix x) => x.Map(value => value * Factor());

        return new Problem(
            M(p.U), M(p.V), M(p.W), M(p.X),
            p.Angle * Factor(), p.Angle2 * Factor(), p.T * Factor(), M(p.Normals), M(p.Orthogonal)
        );
    }

    // -----------------------------------------------------------------------------------------------------------------
    // Values
    // -----------------------------------------------------------------------------------------------------------------

    /// <summary>Converts a vector to a value of the harness.</summary>
    protected static OracleValue Value(RealVector x) => new MatrixValue(Float128Matrix.FromVector(x));

    /// <summary>Converts a matrix to a value of the harness.</summary>
    protected static OracleValue Value(RealMatrix x) => new MatrixValue(Float128Matrix.FromReal(x));

    /// <summary>Converts a list of coordinates to a value of the harness.</summary>
    protected static OracleValue Value(params double[] x) => Value((RealVector)DenseVector.OfArray(x));

    /// <summary>Converts a sparse vector to a value of the harness.</summary>
    protected OracleValue Value(LinFloat64Vector x) => Value(x.ToArray(Dimensions));

    /// <summary>Converts a number to a value of the harness.</summary>
    protected static OracleValue Number(double x) => new ScalarValue(x);

    // -----------------------------------------------------------------------------------------------------------------
    // Reference solutions
    // -----------------------------------------------------------------------------------------------------------------

    /// <summary>The Euclidean inner product.</summary>
    protected static Float128 Dot(Float128Matrix a, Float128Matrix b) => (a.Transpose() * b)[0, 0];

    /// <summary>The unit vector in the direction of a vector.</summary>
    protected static Float128Matrix Unit(Float128Matrix a) => (Float128.One / a.FrobeniusNorm()) * a;

    /// <summary>The orthogonal projection of x on the line of a.</summary>
    protected static Float128Matrix Project(Float128Matrix x, Float128Matrix a) => (Dot(x, a) / Dot(a, a)) * a;

    /// <summary>The reflection of x, or of its columns, in the hyperplane with normal a.</summary>
    protected static Float128Matrix Reflect(Float128Matrix x, Float128Matrix a) => x - ((Float128)2d / Dot(a, a)) * (a * (a.Transpose() * x));

    /// <summary>The product H(h₀)H(h₁)⋯ of hyperplane reflections, applied to x.</summary>
    protected static Float128Matrix ReflectAll(Float128Matrix x, Float128Matrix normals)
    {
        for (var j = normals.Columns - 1; j >= 0; j--)
            x = Reflect(x, normals.Column(j));

        return x;
    }

    /// <summary>The rotation of x by an angle in the oriented plane u∧v, from u towards v.</summary>
    protected static Float128Matrix Rotate(Float128Matrix x, Float128Matrix u, Float128Matrix v, Float128 angle)
    {
        var e1 = Unit(u);
        var e2 = Unit(v - Project(v, e1));
        var x1 = Dot(x, e1);
        var x2 = Dot(x, e2);
        var (sin, cos) = Float128.SinCos(angle);
        var half = Float128.Sin(0.5 * angle);
        var versine = (Float128)2d * half * half;

        return x + (-(versine * x1) - sin * x2) * e1 + (sin * x1 - versine * x2) * e2;
    }

    /// <summary>The angle between two vectors in [0, π].</summary>
    protected static Float128 AngleBetween(Float128Matrix a, Float128Matrix b)
    {
        // Kahan's formula, accurate for all angles
        var p = Unit(a);
        var q = Unit(b);

        return (Float128)2d * Float128.Atan2((p - q).FrobeniusNorm(), (p + q).FrobeniusNorm());
    }

    /// <summary>The rotation in the plane of u and v that takes the direction of u to that of v, applied to x.</summary>
    protected static Float128Matrix RotateTo(Float128Matrix x, Float128Matrix u, Float128Matrix v)
        => Rotate(x, u, v, AngleBetween(u, v));
}

using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.GeometricAlgebra.Spaces.Conformal;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.Scalars;
using Xunit;

namespace NuGA.NET.Tests.Calculus;

using EuclideanTangents = QuadraticSpaceCalculus<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;

/// <summary>Rates through the CGA and PGA classes against differences, and the new PGA decoders.</summary>
/// <remarks>
/// The functions take dynamic arguments, so the same expression runs once with plain arguments and once with rates.
/// </remarks>
public class GeometryCalculusTests
{
    [Theory]
    [InlineData(0d), InlineData(1d), InlineData(100d), InlineData(1000d)]
    public void ScalingAboutAFarCentre(double distance)
    {
        Vector<double> center = DenseVector.OfArray([2, -1, 2]) * (distance / 3);
        var x = center + DenseVector.OfArray([0.3, -1.1, 0.7]);
        foreach (var g in new dynamic[] { CanonicalCGaGeometricSpace.Create(3), WittCGaGeometricSpace.Create(3) })
            foreach (var factor in new[] { 0.02, 0.5, 1.7, 40 })
                foreach (var versor in new[] { g.Scaling(center, factor), g.Dilation(factor, center) })
                {
                    Vector<double> y = g.DecodeIpnsHyperSphereCenter(versor.MapSubspace(g.Point(x)));
                    var expected = center + factor * (x - center);
                    // The square of the distance is a coordinate of a conformal point.
                    var size = 1 + center.L2Norm() + expected.L2Norm();
                    Assert.InRange((y - expected).L2Norm(), 0, 2e-12 * size * size);
                }
    }

    // ------------------------------------------------------------------------------ numbers that describe a result

    private static Matrix<double> Form(int rows, int columns)
    {
        var random = new Random(5);

        return DenseMatrix.Create(rows, columns, (_, _) => 2 * random.NextDouble() - 1);
    }

    private static object[] Parts(object x) => x switch
    {
        object[] list => list,
        CanonicalCGaBladeComponents c => [c.GetVGaAttitude(), c.GetVGaNormal(), c.Center, c.SquaredRadius, c.GetWeight()],
        WittCGaBladeComponents c => [c.GetVGaAttitude(), c.GetVGaNormal(), c.Center, c.SquaredRadius, c.GetWeight()],
        CGaBladeComponentsTangent c => [c.Attitude, c.Normal, c.Center, c.SquaredRadius, c.Weight],
        PGaPlane p => [p.Normal, p.OriginDistance, p.Weight],
        PGaPlaneTangent p => [p.Normal, p.OriginDistance, p.Weight],
        PGaLine p => [p.Direction, p.Moment, p.Weight],
        PGaLineTangent p => [p.Direction, p.Moment, p.Weight],
        PGaFlat p => [p.Attitude, p.Center],
        PGaFlatTangent p => [p.Attitude, p.Center],
        _ => []
    };

    /// <summary>Numbers that do not depend on the basis that a blade stores.</summary>
    private static double[] NumbersOf(object x)
    {
        var parts = Parts(x);
        if (parts.Length > 0) return parts.SelectMany(NumbersOf).ToArray();

        switch (x)
        {
            case double s: return [s];
            case Vector<double> v: return v.ToArray();
            case EuclideanSubspace or CanonicalSubspace or WittSubspace:
                Matrix<double> q = ((dynamic)x).GetBasisMatrix();
                double w = ((dynamic)x).Weight;
                var volume = q.ColumnCount == 0 ? 1 : (Form(q.RowCount, q.ColumnCount).Transpose() * q).Determinant();

                return [.. (q * q.Transpose()).ToColumnMajorArray(), w * volume];
            case CanonicalSimilitude or WittSimilitude: return ((Matrix<double>)((dynamic)x).GetSimilarityMatrix()).ToColumnMajorArray();
            default: return NumbersOf(((dynamic)x).Value);
        }
    }

    /// <summary>The rates of <see cref="NumbersOf"/>.</summary>
    private static double[] RatesOf(object x)
    {
        var parts = Parts(x);
        if (parts.Length > 0) return parts.SelectMany(RatesOf).ToArray();

        object rate = ((dynamic)x).Derivative(1);
        switch (rate)
        {
            case double s: return [s];
            case Vector<double> v: return v.ToArray();
            case QuadraticSubspaceRate r:
                Matrix<double> q = ((dynamic)x).Value.GetBasisMatrix();
                var (volume, relative) = (1d, r.RelativeWeightRate);
                if (q.ColumnCount > 0)
                {
                    var form = Form(q.RowCount, q.ColumnCount).Transpose();
                    volume = (form * q).Determinant();
                    relative += (form * q).Solve(form * r.BasisRate).Trace();
                }

                return [.. (r.BasisRate * q.Transpose() + q * r.BasisRate.Transpose()).ToColumnMajorArray(), r.Weight * volume * relative];
            case QuadraticSimilitudeRate:
                var tangent = (dynamic)x;
                Matrix<double> s0 = tangent.Value.GetSimilarityMatrix();
                var columns = Enumerable.Range(0, s0.ColumnCount).Select(j =>
                    (Vector<double>)tangent.MapVector(DenseVector.Create(s0.ColumnCount, i => i == j ? 1 : 0)).Derivative(1));

                return columns.SelectMany(c => c).ToArray();
            default: throw new NotSupportedException();
        }
    }

    private static Vector<double> V(IEnumerable<double> x) => DenseVector.OfEnumerable(x);

    /// <summary>The rates of f against differences with two steps of extrapolation.</summary>
    private static void Check(Func<dynamic[], object> f, params Argument[] arguments)
    {
        var plain = V(NumbersOf(f(arguments.Select(a => a.Move(0)).ToArray())));
        var result = f(arguments.Select(a => a.Tangent).ToArray());
        Assert.True((V(NumbersOf(result)) - plain).InfinityNorm() <= 2e-13 * (1 + plain.InfinityNorm()));

        Vector<double> Difference(double h) =>
            (V(NumbersOf(f(arguments.Select(a => a.Move(h)).ToArray()))) - V(NumbersOf(f(arguments.Select(a => a.Move(-h)).ToArray())))) / (2 * h);

        var (x, y, z) = (Difference(3e-3), Difference(1.5e-3), Difference(7.5e-4));
        var difference = (16 * (4 * z - y) / 3 - (4 * y - x) / 3) / 15;
        var error = (V(RatesOf(result)) - difference).InfinityNorm();
        Assert.True(error <= 3e-8 * (1 + difference.InfinityNorm()), $"error {error}");
    }

    private sealed record Argument(Func<double, object> Move, object Tangent);

    // ------------------------------------------------------------------------------------------------- arguments

    /// <summary>Random arguments with random rates.</summary>
    private sealed class Inputs(int n, int seed = 1)
    {
        private readonly Random _random = new(100 * seed + n);

        public EuclideanQuadraticSpace Space { get; } = EuclideanQuadraticSpace.Euclidean(n);

        private EuclideanTangents Calculus => Space.GetCalculus();

        public double Next() => 2 * _random.NextDouble() - 1;

        public Vector<double> Numbers(int count) => DenseVector.Create(count, _ => Next());

        public Argument Vector(double scale = 1)
        {
            var (x, d) = (scale * Numbers(n), Numbers(n));

            return new Argument(t => x + t * d, Calculus.Variable(x).WithRates(d));
        }

        public Argument Number(double start = 0)
        {
            var (x, d) = (start == 0 ? Next() : start + Math.Abs(Next()), Next());

            return new Argument(t => x + t * d, Float64ScalarJet.FromRates(x, [d]));
        }

        public Argument Blade(int k)
        {
            if (k == 0)
            {
                var scalar = Calculus.Variable(Space.Scalar(1.3));

                return new Argument(t => Space.Scalar(1.3 * (1 + 0.4 * t)), scalar.WithRates(scalar.GetRate(V([0.4]))));
            }

            var a = Space.Subspace(DenseMatrix.Create(n, k, (_, _) => Next()), 1.5);
            var variable = Calculus.Variable(a);
            var tangent = variable.WithRates(variable.GetRate(Numbers(variable.Dimensions)));
            var rate = tangent.Derivative();

            return new Argument(t => Space.Subspace(a.GetBasisMatrix() + t * rate.BasisRate, a.Weight * (1 + t * rate.RelativeWeightRate)), tangent);
        }
    }

    /// <summary>A constant vector in the form that the plain methods need.</summary>
    private static dynamic V3(object x) => x is Vector<double> v ? LinFloat64Vector3D.Create(v[0], v[1], v[2]) : x;

    private static dynamic V2(object x) => x is Vector<double> v ? LinFloat64Vector2D.Create(v[0], v[1]) : x;

    private static dynamic Angle(object x) => x is double t ? t.RadiansToPolarAngle() : x;

    public static TheoryData<string, int> Cga()
    {
        var data = new TheoryData<string, int>();
        foreach (var name in new[] { "canonical", "witt" })
            foreach (var n in new[] { 2, 3, 4 })
                data.Add(name, n);

        return data;
    }

    private static dynamic Geometry(string name, int n) => name switch
    {
        "canonical" => CanonicalCGaGeometricSpace.Create(n),
        "witt" => WittCGaGeometricSpace.Create(n),
        _ => PGaGeometricSpace.Create(n)
    };

    // --------------------------------------------------------------------------------------------------- versors

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    public void PgaMotions(int n)
    {
        var (g, r) = (PGaGeometricSpace.Create(n), new Inputs(n));
        var (x, y, z, s, w) = (r.Vector(), r.Vector(), r.Vector(), r.Number(), r.Number(1.5));
        Check(a => g.Translation(a[0]), x);
        Check(a => g.TranslationFromPoints(a[0], a[1]), x, y);
        Check(a => g.HyperPlaneReflection(a[0], a[1]), x, s);
        Check(a => g.PointReflection(a[0]), x);
        Check(a => g.MotorToAlignPlanes(Unit(a[0]), a[1], Unit(a[2]), a[3]), x, s, y, w);
        Check(a => g.GlideReflection(a[0], a[1], Across(a[2], a[0])), x, s, y);
        if (n == 2) Check(a => g.EuclideanRotationAroundPoint2D(V2(a[0]), Angle(a[1])), x, s);
        if (n != 3) return;

        Check(a => g.EuclideanRotationAroundAxis3D(V3(a[0]), V3(a[1]), Angle(a[2])), x, y, s);
        Check(a => g.ScrewMotion3D(V3(a[0]), V3(a[1]), Angle(a[2]), a[3]), x, y, s, w);
        Check(a => g.LineReflection3D(V3(a[0]), V3(a[1])), x, y);
        Check(a => g.MotorLookAt3D(V3(a[0]), V3(a[1]), V3(a[2])), x, y, z);
        Check(a => g.MotorInterpolate(g.ScrewMotion3D(V3(a[0]), V3(a[1]), Angle(a[2]), 1.0), g.Translation(a[3]), 0.4), x, y, s, z);
        var (first, second) = (g.Translation((Vector<double>)x.Move(0)), g.HyperPlaneReflection((Vector<double>)y.Move(0), 0.3));
        second = second.Compose(second).Compose(g.LineReflection3D(V3(z.Move(0)), V3(y.Move(0)))).Compose(first);
        second = g.MotorInterpolate(first, second, 0.7);
        Check(a => g.MotorInterpolate(first, second, a[0]), new Argument(t => 0.4 + t, Float64ScalarJet.FromRates(0.4, [1])));
    }

    private static dynamic Unit(dynamic x) => x is Vector<double> v ? v / v.L2Norm() : x / x.Norm();

    private static dynamic Across(dynamic t, dynamic normal) => t - normal * (t.DotProduct(normal) / normal.DotProduct(normal));

    [Theory]
    [MemberData(nameof(Cga))]
    public void ConformalMaps(string name, int n)
    {
        var (g, r) = (Geometry(name, n), new Inputs(n));
        var (x, y, s, w, plane) = (r.Vector(), r.Vector(), r.Number(), r.Number(1.5), r.Blade(2));
        Check(a => g.Translation(a[0]), x);
        Check(a => g.PGaTranslationFromPoints(a[0], a[1]), x, y);
        Check(a => g.HyperPlaneReflection(a[0], a[1]), x, s);
        Check(a => g.OriginHyperPlaneReflection(a[0]), x);
        Check(a => g.PointReflection(a[0]), x);
        Check(a => g.PGaMotorToAlignPlanes(a[0], a[1], a[2], a[3]), x, s, y, w);
        Check(a => g.PGaGlideReflection(a[0], a[1], Across(a[2], a[0])), x, s, y);
        Check(a => g.Transversion(a[0]), x);
        Check(a => g.Scaling(a[0]), w);
        Check(a => g.Scaling(a[0], a[1]), x, w);
        Check(a => g.Dilation(a[0], a[1]), w, x);
        Check(a => g.SphericalInversion(a[0], a[1]), x, w);
        Check(a => g.LoxodromicTransformation(a[0], a[1], a[2]), x, y, s);
        Check(a => g.LoxodromicTransformation(a[0], a[1], a[2]), x, s, w);
        Check(a => g.EuclideanRotationFromPlaneAngle(a[0], a[1], Angle(a[2])), x, y, s);
        Check(a => g.EuclideanRotationFromPlaneAngle(a[0], Angle(a[1])), plane, s);
        Check(a => g.ScaledRigidBodyMotion(a[0], a[1], a[2], 0.0, Angle(a[3])), w, x, plane, s);
        var fixedPlane = (EuclideanSubspace)plane.Move(0);
        Check(a => g.ScaledRigidBodyMotion(a[0], a[1], fixedPlane, a[2], Angle(a[3])), w, x, s, s);
        Check(a => g.CircularRotation(a[0], a[1], a[2], Angle(a[3])), x, w, y, s);
        Check(a => g.CircleReflection(a[0], a[1], a[2], a[3]), x, w, r.Blade(1), s);
        if (n == 2)
        {
            Check(a => g.EuclideanRotation2D(Angle(a[0])), s);
            Check(a => g.EuclideanRotationAroundPoint2D(V2(a[0]), Angle(a[1])), x, s);
        }

        if (n != 3) return;

        Check(a => g.EuclideanRotation3D(V3(a[0]), Angle(a[1])), x, s);
        Check(a => g.EuclideanRotationAroundAxis3D(V3(a[0]), V3(a[1]), Angle(a[2])), x, y, s);
        Check(a => g.ScrewMotion3D(V3(a[0]), V3(a[1]), Angle(a[2]), a[3]), x, y, s, w);
        Check(a => g.PGaLineReflection3D(V3(a[0]), V3(a[1])), x, y);
    }

    // ----------------------------------------------------------------------------------------- encoders, decoders

    [Theory]
    [MemberData(nameof(Cga))]
    public void CgaBlades(string name, int n)
    {
        var (g, r) = (Geometry(name, n), new Inputs(n));
        for (var k = 0; k <= n; k++)
        {
            var (x, far, w, s, b) = (r.Vector(), r.Vector(10), r.Number(1.5), r.Number(1.5), r.Blade(k));
            Check(a => new object[] { g.OpnsDirection(a[0], a[1]), g.DecodeOpnsDirection(g.OpnsDirection(a[0], a[1])) }, b, w);
            Check(a => new object[] { g.IpnsDirection(a[0], a[1]), g.DecodeIpnsDirection(g.IpnsDirection(a[0], a[1])) }, b, w);
            Check(a => new object[] { g.OpnsFlat(a[0], a[1], a[2]), g.DecodeOpnsFlat(g.OpnsFlat(a[0], a[1], a[2]), a[3]) }, x, b, w, far);
            Check(a => new object[] { g.OpnsTangent(a[0], a[1], a[2]), g.DecodeOpnsTangent(g.OpnsTangent(a[0], a[1], a[2])) }, x, b, w);
            Check(a => new object[] { g.IpnsTangent(a[0], a[1], a[2]), g.DecodeIpnsTangent(g.IpnsTangent(a[0], a[1], a[2])) }, x, b, w);
            Check(a => new object[] { g.OpnsRound(a[0], a[1], a[2], a[3]), g.DecodeOpnsRound(g.OpnsRound(a[0], a[1], a[2], a[3])) }, x, b, s, w);
            Check(a => new object[] { g.IpnsRound(a[0], a[1], a[2], a[3]), g.DecodeIpnsRound(g.IpnsRound(a[0], a[1], a[2], a[3])) }, x, b, s, w);
            Check(a => g.OpnsTangentDistanceToPoint(g.OpnsTangent(a[0], a[1]), a[2]), x, b, far);
            Check(a => g.EuclideanSubspace(a[0]), b);
            if (k > 0)
            {
                Check(a => g.OpnsRoundDistanceToPoint(g.OpnsRound(a[0], a[1], a[2]), a[3]), x, b, s, far);
                Check(a => g.IpnsRoundDistanceToPoint(g.IpnsRound(a[0], a[1], a[2]), a[3]), x, b, s, far);
            }

            if (k == n) continue;

            Check(a => new object[] { g.IpnsFlat(a[0], a[1], a[2]), g.DecodeIpnsFlat(g.IpnsFlat(a[0], a[1], a[2]), a[3]) }, x, b, w, far);
            Check(a => g.OpnsFlatDistanceToPoint(g.OpnsFlat(a[0], a[1]), a[2]), x, b, far);
            Check(a => g.IpnsFlatDistanceToPoint(g.IpnsFlat(a[0], a[1]), a[2]), x, b, far);
        }
    }

    [Theory]
    [MemberData(nameof(Cga))]
    public void CgaVectors(string name, int n)
    {
        var (g, r) = (Geometry(name, n), new Inputs(n));
        var (x, s, w) = (r.Vector(), r.Number(), r.Number(1.5));
        Check(a => g.Point(a[0], a[1]), x, w);
        Check(a => g.OpnsRoundSeed(a[0], a[1], a[2]), x, s, w);
        Check(a => g.IpnsFlat(a[0], a[1], a[2]), s, r.Blade(1), w);
        Check(a => new object[] { g.IpnsHyperSphere(a[0], a[1], a[2]), g.DecodeIpnsHyperSphere(g.IpnsHyperSphere(a[0], a[1], a[2])) }, x, w, w);
        Check(a => new object[] { g.IpnsHyperPlane(a[0], a[1], a[2]), g.DecodeIpnsHyperPlane(g.IpnsHyperPlane(a[0], a[1], a[2])) }, x, s, w);
        Check(a => g.DecodeOpnsHyperPlane(g.IpnsHyperPlane(a[0], a[1]).GaUndual()), x, s);
        Check(a => g.DecodeOpnsHyperSphere(g.IpnsHyperSphere(a[0], a[1]).GaUndual()), x, w);
    }

    [Theory]
    [InlineData("pga", 3)]
    [InlineData("canonical", 3)]
    [InlineData("witt", 3)]
    [InlineData("canonical", 4)]
    public void FlatsAndRoundsThroughPoints(string name, int n)
    {
        var (g, r) = (Geometry(name, n), new Inputs(n));
        Vector<double>[]? plain = null;
        for (var k = 1; k < n; k++)
        {
            var points = Enumerable.Range(0, k + 1).Select(_ => r.Vector()).ToArray();
            void CheckPoints(Func<Vector<double>[], object> f, Func<VectorArgument[], object> h) => Check(a =>
                a[0] is Vector<double> ? f(plain = a.Select(x => (Vector<double>)x).ToArray()) : h(a.Select(x => (VectorArgument)x).ToArray()), points);

            if (name == "pga")
            {
                CheckPoints(p => g.Flat(r.Space, p), p => g.Flat(r.Space, p));
                continue;
            }

            CheckPoints(p => g.OpnsFlat(r.Space, p), p => g.OpnsFlat(r.Space, p));
            CheckPoints(p => g.IpnsFlat(r.Space, p), p => g.IpnsFlat(r.Space, p));
            CheckPoints(p => g.OpnsRealRound(r.Space, p), p => g.OpnsRealRound(r.Space, p));
            CheckPoints(p => g.IpnsRealRound(r.Space, p), p => g.IpnsRealRound(r.Space, p));
            CheckPoints(p => g.IpnsImaginaryRound(r.Space, p), p => g.IpnsImaginaryRound(r.Space, p));
        }

        Assert.NotNull(plain);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    public void PgaBlades(int n)
    {
        var (g, r) = (PGaGeometricSpace.Create(n), new Inputs(n));
        var (x, y, s, w) = (r.Vector(), r.Vector(), r.Number(), r.Number(1.5));
        Check(a => new object[] { g.Point(a[0], a[1]), g.DualPoint(a[0], a[1]), g.DecodePoint(g.Point(a[0], a[1])) }, x, w);
        Check(a => new object[] { g.HyperPlane(a[0], a[1], a[2]), g.DecodeHyperPlane(g.HyperPlane(a[0], a[1], a[2])) }, x, s, w);
        Check(a => new object[] { g.Direction(a[0], a[1]), g.DualDirection(a[0], a[1]), g.DecodeDirection(g.Direction(a[0], a[1])) }, x, w);
        Check(a => new object[] { g.Line(a[0], a[1], a[2]), g.DualLine(a[0], a[1], a[2]) }, x, y, w);
        Check(a => g.IdealLine(a[0], a[1]), x, w);
        for (var k = 0; k <= n; k++)
        {
            var b = r.Blade(k);
            Check(a => new object[] { g.Flat(a[0], a[1], a[2]), g.DualFlat(a[0], a[1], a[2]) }, x, b, w);
            Check(a => g.EuclideanSubspace(a[0]), b);
            if (k == n) continue;

            Check(a => g.DecodeFlat(g.Flat(a[0], a[1], a[2]), a[3]), x, b, w, y);
            Check(a => g.Reflection(g.Flat(a[0], a[1])), x, b);
        }

        if (n != 3) return;

        Check(a => g.DecodeLine3D(g.Line(a[0], a[1], a[2])), x, y, w);
        Check(a => a[0] is Vector<double> ? g.Line((ILinFloat64Vector3D)V3(a[0]), (ILinFloat64Vector3D)V3(a[1]), (double)a[2]) : g.LineFromPlucker(a[0], a[1], a[2]), x, y, w);
    }

    // -------------------------------------------------------------------------------------------- plain decoders

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    public void PgaDecodersInvertTheEncoders(int n)
    {
        var (g, r) = (PGaGeometricSpace.Create(n), new Inputs(n));
        var x = r.Numbers(n);
        for (var k = 0; k <= n; k++)
        {
            var a = (EuclideanSubspace)r.Blade(k).Move(0);
            var flat = g.Flat(x, a, -0.7);
            var (attitude, center) = g.DecodeFlat(flat, x);
            AssertClose(NumbersOf(a.WithWeight(-0.7 * a.Weight)), NumbersOf(attitude), 1e-13);
            AssertClose(x, center, 1e-13);
            Assert.False(g.IsIdeal(flat));
            if (k == n) continue;

            var s = g.Reflection(flat);
            AssertClose(DenseMatrix.CreateIdentity(n + 1).ToColumnMajorArray(), s.Compose(s).GetSimilarityMatrix().ToColumnMajorArray(), 1e-12);
            var p = r.Numbers(n);
            var q = a.GetBasisMatrix();
            AssertClose(2 * (x + q * (q.Transpose() * (p - x))) - p, g.DecodePoint(s.MapSubspace(g.Point(p))), 1e-12);
        }

        AssertClose(x, g.DecodePoint(g.Point(x, 3)), 1e-13);
        AssertClose(3 * x, g.DecodeDirection(g.Direction(x, 3)), 1e-13);
        var plane = g.DecodeHyperPlane(g.HyperPlane(x, 0.4, 2));
        AssertClose(2 * x, plane.Weight * plane.Normal, 1e-13);
        Assert.Equal(0.8, plane.Weight * plane.OriginDistance, 13);
        Assert.True(g.IsIdeal(g.Direction(x)) && g.IsIdeal(g.IdealLine(x)) && g.IsIdeal(g.E0()));
        Assert.Throws<ArgumentException>(() => g.DecodeCenter(g.IdealLine(x)));
        Assert.Throws<ArgumentException>(() => g.DecodeDirection(g.Point(x)));
    }

    private static void AssertClose(IEnumerable<double> expected, IEnumerable<double> actual, double tolerance)
        => Assert.All(expected.Zip(actual), p => Assert.True(Math.Abs(p.First - p.Second) <= tolerance, $"{p.First} and {p.Second}"));

    // ------------------------------------------------------------------------------------------------- velocities

    [Fact]
    public void VelocitiesAgreeInAllGeometries()
    {
        double[]? first = null;
        foreach (var name in new[] { "pga", "canonical", "witt" })
        {
            var (g, r) = (Geometry(name, 3), new Inputs(3));
            dynamic motor = g.ScrewMotion3D((dynamic)r.Vector().Tangent, (dynamic)r.Vector().Tangent, (dynamic)r.Number().Tangent, (dynamic)r.Number().Tangent);
            EuclideanMotion position = g.DecodeMotion(motor.Value);
            RigidVelocity velocity = g.GetVelocity(motor), body = g.GetVelocity(motor, 1, true);
            var y = r.Numbers(3);
            var image = position.MapPoint(y);
            var point = name == "pga"
                ? g.DecodePoint(motor.MapSubspace(g.Point(y)))
                : g.DecodeIpnsHyperSphere(motor.MapSubspace(g.Point(y))).Center;
            AssertClose(image, point.Value, 1e-13);
            AssertClose(velocity.At(image), point.Derivative(1), 1e-13);
            AssertClose(velocity.At(image), position.Rotation * body.At(y), 1e-13);
            // The points of the axis move along the axis.
            AssertClose(velocity.Pitch * velocity.AngularVelocity, velocity.At(velocity.AxisPoint), 1e-13);
            double[] numbers = [.. velocity.Linear, .. velocity.Angular.ToColumnMajorArray(), .. body.Linear];
            AssertClose(first ??= numbers, numbers, 1e-13);
        }
    }

    [Theory]
    [InlineData("canonical")]
    [InlineData("witt")]
    public void VelocityOfASimilarity(string name)
    {
        var (g, r) = (Geometry(name, 3), new Inputs(3));
        var x = r.Vector();
        var (p, dp, y) = ((Vector<double>)x.Move(0), (Vector<double>)x.Move(1) - (Vector<double>)x.Move(0), r.Numbers(3));
        var motor = g.Scaling((dynamic)x.Tangent, Float64ScalarJet.FromRates(2, [0.5]));
        RigidVelocity velocity = g.GetVelocity(motor);
        Assert.Equal(2, ((EuclideanMotion)g.DecodeMotion(motor.Value)).ScalingFactor, 13);
        AssertClose(0.5 * (y - p) - dp, velocity.At(2 * y - p), 1e-13);
        Assert.Throws<ArgumentException>(() => { g.GetVelocity(g.Transversion((dynamic)x.Tangent)); });
    }

    // --------------------------------------------------------------------------------------------- accuracy, limits

    [Theory]
    [InlineData("canonical")]
    [InlineData("witt")]
    public void RatesFarFromTheOrigin(string name)
    {
        // The rates of a round lose no more digits than its centre and radius.
        var (g, r) = (Geometry(name, 3), new Inputs(3));
        for (var k = 1; k < 4; k++)
        {
            var (center, blade) = (r.Vector(100), (dynamic)r.Blade(k).Tangent);
            var rate = ((dynamic)center.Tangent).Derivative(1);
            var square = Float64ScalarJet.FromRates(1.5, [0.5]);
            foreach (CGaBladeComponentsTangent z in new[]
                     {
                         g.DecodeOpnsRound(g.OpnsRound((dynamic)center.Tangent, blade, square)),
                         g.DecodeIpnsRound(g.IpnsRound((dynamic)center.Tangent, blade, square))
                     })
            {
                AssertClose(rate, z.Center.Derivative(), 1e-7);
                Assert.Equal(0.5, z.SquaredRadius.Derivative(), 1e-7);
            }
        }
    }

    [Fact]
    public void Limits()
    {
        var (g, r) = (CanonicalCGaGeometricSpace.Create(3), new Inputs(3));
        var x = r.Vector();
        var (p, t) = ((Vector<double>)x.Move(0), (VectorTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>)x.Tangent);
        var flat = g.OpnsFlat(t, (EuclideanSubspace)r.Blade(1).Move(0));
        Assert.Throws<ArgumentException>(() => g.OpnsFlatDistanceToPoint(flat, p));
        Assert.Throws<ArgumentException>(() => g.PGaMotorToAlignPlanes(t, 0, -t, 1));
        Assert.Throws<ArgumentException>(() => g.Point((VectorArgument)p));
        var pga = PGaGeometricSpace.Create(3);
        Assert.Throws<ArgumentException>(() => pga.DecodePoint(pga.Direction(t)));
    }

    [Fact]
    public void OperatorsAcceptGeometry()
    {
        var (g, r) = (WittCGaGeometricSpace.Create(3), new Inputs(3));
        var (a, b, x) = (r.Numbers(3), r.Numbers(3), r.Numbers(3));
        var gradient = r.Space.GetCalculus().Variable(x)
            .Gradient(p => g.DecodeOpnsRound(g.OpnsRealRound(r.Space, p, a, b)).RealRadius);
        for (var i = 0; i < 3; i++)
        {
            var e = DenseVector.Create(3, j => i == j ? 1e-5 : 0);
            double Radius(Vector<double> p) => g.DecodeOpnsRound(g.OpnsRealRound(r.Space, p, a, b)).RealRadius;
            Assert.Equal((Radius(x + e) - Radius(x - e)) / 2e-5, gradient[i], 1e-7);
        }
    }

    [Fact]
    public void MultivectorConformalSpace()
    {
        var space = XGaFloat64ConformalSpace.Create(5);
        var euclidean = XGaFloat64Processor.Euclidean;
        var r = new Inputs(3);
        XGaFloat64Multivector Next() => euclidean.Vector(r.Numbers(3).ToArray());
        var (p, q, u, v, a) = (Next(), Next(), Next(), Next(), Next());
        XGaFloat64MultivectorJet C(XGaFloat64MultivectorJet x, XGaFloat64Multivector y) => XGaFloat64MultivectorJet.Constant(x.Truncation, y);
        XGaFloat64MultivectorJet S(Float64ScalarJet s) => XGaFloat64MultivectorJet.FromScalar(euclidean, s);
        Func<XGaFloat64MultivectorJet, XGaFloat64MultivectorJet>[] functions =
        [
            x => S(space.GetRadius(space.ToIpns(space.CreateOpnsRound(x, C(x, p), C(x, u), C(x, v))))),
            x => space.GetCenter(space.ToIpns(space.CreateOpnsRound(C(x, p), x, C(x, u), C(x, v)))),
            x => S(space.GetOriginDistance(space.ToIpns(space.CreateOpnsFlat(x, C(x, p), C(x, u))))),
            x => S(space.GetOriginDistance(space.ToIpns(space.CreateOpnsFlatWithDirection(x, x.Op(p))))),
            x => S(space.GetDistanceSquared(space.CreateIpnsPoint(x), space.CreateIpnsPoint(C(x, p)))),
            x => S(space.GetRadiusSquared(space.CreateIpnsHyperSphere(x, x[0] * x[1]))),
            x => space.GetNormal(space.CreateIpnsHyperPlane(x, x[0]))
        ];
        foreach (var f in functions)
        {
            var exact = f(XGaFloat64MultivectorJet.Variable(q, a)).Derivative();
            XGaFloat64Multivector Difference(double h) => (f(XGaFloat64MultivectorJet.Variable(q + a * h, a)).Value
                                                          - f(XGaFloat64MultivectorJet.Variable(q - a * h, a)).Value) / (2 * h);
            var error = exact - (Difference(5e-4) * 4 - Difference(1e-3)) / 3;
            Assert.True(Math.Sqrt(error.ESp(error.Reverse())) <= 1e-8 * (1 + Math.Sqrt(exact.ESp(exact.Reverse()))));
        }

        // The same round in the classes of the quadratic spaces.
        var g = CanonicalCGaGeometricSpace.Create(3);
        var points = new[] { p, q, u, v }.Select(x => (Vector<double>)DenseVector.Create(3, i => x.GetVectorPart()[i])).ToArray();
        var sphere = space.ToIpns(space.CreateOpnsRound(new[] { p, q, u, v }.Select(x => XGaFloat64MultivectorJet.Variable(x, a)).ToArray()));
        var rate = DenseVector.Create(3, i => a.GetVectorPart()[i]);
        var parts = g.DecodeOpnsRound(g.OpnsRealRound(r.Space, points.Select(x => (VectorArgument)r.Space.GetCalculus().Variable(x).WithRates(rate)).ToArray()));
        Assert.Equal(space.GetRadiusSquared(sphere).Value, parts.SquaredRadius.Value, 1e-11 * (1 + parts.SquaredRadius.Value));
        Assert.Equal(0, parts.SquaredRadius.Derivative(), 1e-10 * (1 + parts.SquaredRadius.Value));
        Assert.Equal(0, space.GetRadiusSquared(sphere).Derivative(), 1e-10 * (1 + parts.SquaredRadius.Value));
    }
}

using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Spaces;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.Scalars;
using Xunit;

namespace NuGA.NET.Tests.Calculus;

/// <summary>
/// Checks the derivatives of functions of vectors, bivectors, blades and similitudes with finite differences and with the
/// derivatives of multivectors. Each family of spaces has a derived class.
/// </summary>
public abstract class SpaceCalculusTests<TSubspace, TBivector, TSimilitude>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    protected const int N = 5;

    private readonly Random _random = new(11);

    protected abstract QuadraticSpaceCalculus<TSubspace, TBivector, TSimilitude> Calculus { get; }

    protected abstract Matrix<double> Metric { get; }

    protected abstract TSubspace Subspace(Matrix<double> basis, double weight);

    protected abstract TSubspace Scalar(double weight);

    protected abstract TBivector Bivector(Matrix<double> c);

    protected abstract Matrix<double> Coefficients(TBivector b);

    protected abstract TSimilitude Similitude(TBivector b, double scale);

    /// <summary>The algebra of the space, or null for the Grassmann classes.</summary>
    protected virtual XGaQuadraticSpaceAlgebra? Algebra => null;

    protected bool IsDegenerate => Math.Abs(Metric.Determinant()) < 1e-9;

    private bool IsEuclidean => (Metric - DenseMatrix.CreateIdentity(N)).FrobeniusNorm() < 1e-12;

    // ---------------------------------------------------------------------------------------------- random objects

    protected double Number() => 2 * _random.NextDouble() - 1;

    protected Vector<double> Vector() => DenseVector.Create(N, _ => Number());

    protected Matrix<double> Matrix(int columns) => DenseMatrix.Create(N, columns, (_, _) => Number());

    private TSubspace Blade(int k, double weight = 1.3) => k == 0 ? Scalar(weight) : Subspace(Matrix(k), weight);

    private TBivector Bivector(double size = 0.7)
    {
        var c = size * Matrix(N);

        return Bivector(c - c.Transpose());
    }

    private TSimilitude Similitude() => Similitude(Bivector(0.3), 1.4);

    private static TRate Direction<TValue, TRate, TTangent>(QuadraticVariable<TValue, TRate, TTangent> x, Func<double> number)
        => x.GetRate(DenseVector.Create(x.Dimensions, _ => number()));

    // ------------------------------------------------------------------------------------------------- comparisons

    private static double[] Flat(object rate) => rate switch
    {
        double x => [x],
        Vector<double> v => v.ToArray(),
        QuadraticSubspaceRate r => [r.RelativeWeightRate, .. r.BasisRate.ToColumnMajorArray()],
        QuadraticSimilitudeRate r => r.ToCoordinates().ToArray(),
        _ => throw new NotSupportedException()
    };

    private static void Near(double[] expected, double[] actual, double tolerance, string name)
    {
        Assert.Equal(expected.Length, actual.Length);
        if (expected.Length == 0) return;
        var size = Math.Max(1, expected.Max(Math.Abs));
        var error = expected.Zip(actual, (a, b) => Math.Abs(a - b)).Max();
        Assert.True(error <= tolerance * size, $"{name}: error {error:E2}, size {size:E2}");
    }

    private static void Near(Matrix<double> expected, Matrix<double> actual, double tolerance = 1e-11)
        => Near(expected.ToColumnMajorArray(), actual.ToColumnMajorArray(), tolerance, "matrix");

    /// <summary>
    /// Compares a derivative with finite differences of the values. The values of tangents come from the library, so the
    /// differences test the rules against the library.
    /// </summary>
    private void Check<TValue, TRate, TTangent, TResult>(string name,
        Func<TTangent, IQuadraticTangent<TResult>> f, QuadraticVariable<TValue, TRate, TTangent> x, double tolerance = 2e-7)
    {
        var rate = Direction(x, Number);
        var exact = x.Differential(f, rate);
        const double step = 0.002;

        object At(TValue y)
        {
            var variable = x.At(y);

            return f(variable.WithRates(variable.GetRate(new DenseVector(variable.Dimensions))));
        }

        var start = At(x.Value);
        object numeric = start switch
        {
            Float64ScalarJet => Calculus.FiniteDifference(y => ((Float64ScalarJet)At(y)).Value, x, rate, step).Value,
            VectorTangent<TSubspace, TBivector, TSimilitude> => Calculus.FiniteDifference(
                y => ((VectorTangent<TSubspace, TBivector, TSimilitude>)At(y)).Value, x, rate, step).Value,
            BivectorTangent<TSubspace, TBivector, TSimilitude> => Calculus.FiniteDifference(
                y => ((BivectorTangent<TSubspace, TBivector, TSimilitude>)At(y)).Value, x, rate, step).Value,
            SimilitudeTangent<TSubspace, TBivector, TSimilitude> => Calculus.FiniteDifference(
                y => ((SimilitudeTangent<TSubspace, TBivector, TSimilitude>)At(y)).Value, x, rate, step).Value,
            SubspaceTangent<TSubspace, TBivector, TSimilitude> s => Calculus.FiniteDifference(y =>
            {
                // The library chooses the orientation of a meet or a complement freely.
                var a = (SubspaceTangent<TSubspace, TBivector, TSimilitude>)At(y);
                var isFlipped = Basis(a.Value).TransposeThisAndMultiply(Basis(s.Value)) is { RowCount: > 0 } cross
                    && cross.Determinant() < 0 && Math.Abs(a.Weight.Value).Equals(Math.Abs(s.Weight.Value));

                return isFlipped ? (-a).Value : a.Value;
            }, x, rate, step).Value,
            _ => throw new NotSupportedException()
        };

        if (exact is TBivector b) Near(Coefficients((TBivector)numeric).ToColumnMajorArray(), Coefficients(b).ToColumnMajorArray(), tolerance, name);
        else Near(Flat(numeric), Flat(exact!), tolerance, name);
    }

    protected abstract Matrix<double> Basis(TSubspace a);

    private QuadraticVariable<TSubspace, QuadraticSubspaceRate, SubspaceTangent<TSubspace, TBivector, TSimilitude>> Var(TSubspace a) => Calculus.Variable(a);

    // ------------------------------------------------------------------------------------------------------- tests

    [Fact]
    public void OneBlade()
    {
        var map = DenseMatrix.Create(N, N, (i, j) => (3 * i + j) % 7 + (i == j ? 1 : 0));
        for (var k = 0; k <= N; k++)
        {
            var a = Var(Blade(k));
            Check($"times {k}", x => x.Times(-2.5) / 3, a);
            Check($"negative {k}", x => -x, a);
            Check($"reverse {k}", x => x.GaReverse(), a);
            Check($"involution {k}", x => x.GaGradeInvolution(), a);
            Check($"conjugate {k}", x => x.GaCliffordConjugate(), a);
            Check($"hodge {k}", x => x.HodgeDual(), a);
            Check($"unhodge {k}", x => x.HodgeUndual(), a);
            Check($"map {k}", x => x.MapUsing(map), a);
            Check($"weight {k}", x => x.WithWeight(x.Weight * x.Weight), a);
            Check($"inner {k}", x => x.InnerProduct(x), a);
            Check($"magnitude squared {k}", x => x.MagnitudeSquared(), a);
            Check($"squared {k}", x => x.Squared(), a);
            if (IsDegenerate && k == N) continue;
            Check($"undual {k}", x => x.GaUndual(), a);
            Check($"complement {k}", x => x.Complement(), a);
            Check($"inverse {k}", x => x.GaInverse(), a, 1e-6);
            Check($"magnitude {k}", x => x.Magnitude(), a);
            Check($"unit {k}", x => x.DivideByMagnitude(), a);
            if (!IsDegenerate) Check($"dual {k}", x => x.GaDual(), a);
        }
    }

    [Fact]
    public void TwoBlades()
    {
        void Pairs(string name, Func<SubspaceTangent<TSubspace, TBivector, TSimilitude>, SubspaceTangent<TSubspace, TBivector, TSimilitude>,
            SubspaceTangent<TSubspace, TBivector, TSimilitude>> f, params (int, int)[] grades)
        {
            foreach (var (ka, kb) in grades)
            {
                if (IsDegenerate && N == Math.Max(ka, kb) && name.EndsWith("contraction")) continue;
                var (a, b) = (Blade(ka), Blade(kb, 0.31));
                Check($"{name} {ka} {kb}", x => f(x.Item1, x.Item2), Var(a).And(Var(b)), 1e-6);
                Check($"{name} {ka} {kb} constant", x => f(x, x.Constant(b)), Var(a), 1e-6);
            }
        }

        Pairs("op", (a, b) => a.GaOp(b), (0, 2), (2, 0), (1, 1), (1, 2), (2, 3), (1, 4));
        Pairs("left contraction", (a, b) => a.LeftContraction(b), (0, 2), (1, 2), (1, 3), (2, 3), (2, 4), (3, 4), (1, 5), (2, 2));
        Pairs("right contraction", (a, b) => a.RightContraction(b), (2, 0), (2, 1), (3, 1), (3, 2), (4, 2), (4, 3), (5, 2), (3, 3));
        Pairs("project", (a, b) => a.ProjectSubspace(b), (3, 1), (3, 2), (4, 3), (2, 2), (5, 2));
        Pairs("reject", (a, b) => a.RejectSubspace(b), (1, 2), (2, 2), (2, 3), (3, 2), (0, 2));
        Pairs("reflect", (a, b) => a.ReflectSubspace(b), (1, 2), (2, 2), (2, 3), (3, 2), (4, 4));
        Pairs("oo", (a, b) => a.OpnsReflectInOpnsSubspace(b), (3, 2));
        Pairs("oi", (a, b) => a.OpnsReflectInIpnsSubspace(b), (3, 2));
        Pairs("io", (a, b) => a.IpnsReflectInOpnsSubspace(b), (3, 2));
        Pairs("ii", (a, b) => a.IpnsReflectInIpnsSubspace(b), (3, 2));
        Pairs("add", (a, b) => a.AddSubspace(b), (0, 0), (1, 1), (4, 4), (5, 5));
        Pairs("subtract", (a, b) => a.SubtractSubspace(b), (0, 0), (1, 1), (4, 4), (5, 5));
        Pairs("join", (a, b) => a.Join(b), (1, 1), (1, 2), (0, 2), (2, 2), (3, 4));
        Pairs("meet", (a, b) => a.Meet(b), (4, 4), (3, 3), (4, 2), (5, 2), (2, 5));
        foreach (var (ka, kb) in new[] { (0, 0), (1, 1), (2, 2), (3, 3), (4, 4), (5, 5), (1, 2) })
            Check($"inner {ka}", x => x.Item1.InnerProduct(x.Item2), Var(Blade(ka)).And(Var(Blade(kb))));
    }

    /// <summary>The sign of the reflections by grade agrees with the library.</summary>
    protected abstract (TSubspace, TSubspace, TSubspace, TSubspace) Reflections(TSubspace a, TSubspace mirror);

    [Fact]
    public void ReflectionValues()
    {
        for (var ka = 1; ka < N; ka++)
            for (var kb = 1; kb < N; kb++)
            {
                var (a, m) = (Blade(ka), Blade(kb));
                var x = Var(a).WithRates(Direction(Var(a), Number));
                var mirror = x.Constant(m);
                var (oo, oi, io, ii) = Reflections(a, m);
                foreach (var (expected, actual) in new[]
                         {
                             (oo, x.OpnsReflectInOpnsSubspace(mirror)), (oi, x.OpnsReflectInIpnsSubspace(mirror)),
                             (io, x.IpnsReflectInOpnsSubspace(mirror)), (ii, x.IpnsReflectInIpnsSubspace(mirror))
                         })
                {
                    var e = x.Constant(expected);
                    Assert.Equal(e.Weight.Value, actual.Weight.Value
                        * Basis(expected).TransposeThisAndMultiply(Basis(actual.Value)).Determinant(), 1e-10);
                }
            }
    }

    [Fact]
    public void Vectors()
    {
        var (x, y, dx, dy, m, a) = (Vector(), Vector(), Vector(), Vector(), Metric, Matrix(N));
        Assert.Equal(dx * m * y + x * m * dy, Calculus.Variable(x).And(Calculus.Variable(y)).Differential(v => v.Item1.InnerProduct(v.Item2), (dx, dy)), 1e-12);
        Assert.Equal(2 * (x * m * dx), Calculus.Differential(v => v.NormSquared(), x, dx), 1e-12);
        Assert.True((a * dx - Calculus.Differential(v => a * v, x, dx)).L2Norm() < 1e-13);
        Check("field", v => (3 * v - y) * v[2] + v / (v[0] + 9), Calculus.Variable(x));
        Check("norm", v => v.Norm() + v.DotProduct(y), Calculus.Variable(x));
        Check("outer", v => v.Item1.OuterProduct(v.Item2), Calculus.Variable(x).And(Calculus.Variable(y)));
        Check("blade", v => SubspaceTangent<TSubspace, TBivector, TSimilitude>.FromVectors([v.Item1, v.Item2, v.Item1.Constant(dx)], v.Item1[0] + 3),
            Calculus.Variable(x).And(Calculus.Variable(y)));
        Check("to vector", v => v.ToVector(), Var(Blade(1)));
        Check("to bivector", v => v.ToBivector(), Var(Blade(2)));
    }

    [Fact]
    public void VectorsAndBlades()
    {
        for (var k = 0; k <= N; k++)
        {
            var x = Var(Blade(k)).And(Calculus.Variable(Vector()));
            Check($"project {k}", v => v.Item1.ProjectVector(v.Item2), x);
            Check($"reject {k}", v => v.Item1.RejectVector(v.Item2), x);
            Check($"reflect {k}", v => v.Item1.ReflectVector(v.Item2), x);
            if (k == 0 || IsDegenerate && k == N) continue;
            Check($"hyperplane reflection {k}", v => v.Item1.ReflectInHyperPlane(v.Item2), x, 1e-6);
            Check($"left {k}", v => v.Item1.VectorLeftContraction(v.Item2), x);
            Check($"right {k}", v => v.Item1.VectorRightContraction(v.Item2), x);
            if (k < N) Check($"hyperplane projection {k}", v => v.Item1.ProjectOnHyperPlane(v.Item2), x, 1e-5);
        }
    }

    [Fact]
    public void Bivectors()
    {
        var (b, c, a) = (Calculus.Variable(Bivector(0.3)), Calculus.Variable(Bivector(0.3)), Matrix(N));
        var x = Calculus.Variable(Vector());
        Check("linear", u => 2 * u - u / 3 + c.Value, b);
        Check("sum", u => u.Item1 + u.Item2 * u.Item1[0, 1], b.And(c));
        Check("commutator", u => u.Item1.Commutator(u.Item2), b.And(c));
        Check("inner", u => u.Item1.InnerProduct(u.Item2), b.And(c));
        Check("norm", u => u.NormSquared(), b);
        Check("magnitude", u => u.Magnitude(), b);
        Check("map", u => u.MapUsing(a), b);
        Check("apply", u => u.Item1.ApplyMatrix(u.Item2), b.And(x));
        Check("left", u => u.Item1.LeftContractionWithVector(u.Item2), b.And(x));
        Check("right", u => u.Item1.RightContractionWithVector(u.Item2), b.And(x));
        Check("exp", u => u.Exp(), b);
        Check("cayley", u => u.Cayley(), b);
        if (IsEuclidean) Check("plane", u => u.GetInvariantSubspaces()[0], b);
        else Assert.Throws<ArgumentException>(() => Calculus.Differential(u => u.GetInvariantSubspaces()[0], b.Value, c.Value));
    }

    [Fact]
    public void Similitudes()
    {
        var (s, t) = (Calculus.Variable(Similitude()), Calculus.Variable(Similitude()));
        Check("compose", u => u.Item1.Compose(u.Item2), s.And(t));
        Check("compose constant", u => t.Value * u * t.Value, s);
        Check("inverse", u => u.GetInverse(), s);
        Check("scale", u => u.WithScalingFactor(u.ScalingFactor * 3), s);
        Check("map similitude", u => u.Item1.MapSimilitude(u.Item2), s.And(t), 1e-6);
        Check("vector", u => u.Item1.MapVector(u.Item2), s.And(Calculus.Variable(Vector())));
        Check("bivector", u => u.Item1.MapBivector(u.Item2), s.And(Calculus.Variable(Bivector())));
        for (var k = 0; k <= N; k++) Check($"blade {k}", u => u.Item1.MapSubspace(u.Item2), s.And(Var(Blade(k))));
        Check("logarithm", u => u.GetLogarithmBivector(), s);

        // The normals: compare the similarity matrices, because W is not unique in a degenerate metric.
        var x = Calculus.Variable(Vector()).And(Calculus.Variable(Vector()));
        var rate = Direction(x, Number);
        var exact = x.Differential(
            v => SimilitudeTangent<TSubspace, TBivector, TSimilitude>.FromNormals([v.Item1, v.Item2, v.Item1.Constant(rate.Item1)], v.Item1[0] + 3), rate);
        var numeric = Calculus.FiniteDifference(v => Calculus.Variable(v.Item1).And(Calculus.Variable(v.Item2)).WithRates(rate) is var w
            ? SimilitudeTangent<TSubspace, TBivector, TSimilitude>.FromNormals([w.Item1, w.Item2, w.Item1.Constant(rate.Item1)], w.Item1[0] + 3).Value
            : null!, x, rate, 0.002).Value;
        Near(Calculus.GetSimilarityMatrixRate(numeric), Calculus.GetSimilarityMatrixRate(exact), 1e-6);
    }

    [Fact]
    public void LogarithmInvertsExponential()
    {
        for (var i = 0; i < 5; i++)
        {
            var (b, d) = (Bivector(0.3), Bivector());
            Near(Coefficients(d), Coefficients(Calculus.Differential(u => u.Exp().GetLogarithmBivector(), b, d)));
        }
    }

    private bool IsPositiveDefinite => Metric.Evd(Symmetricity.Symmetric).EigenValues.All(x => x.Real > 0);

    [Fact]
    public void Geodesics()
    {
        if (!IsPositiveDefinite)
        {
            Assert.Throws<InvalidOperationException>(() => Calculus.GeodesicLogarithm(Blade(2), Blade(2)));

            return;
        }

        for (var k = 0; k <= N; k++)
        {
            var a = Blade(k);
            var b = Calculus.GeodesicExponential(a, Bivector(0.4));
            var w = Calculus.GeodesicLogarithm(a, b);
            var end = Calculus.GeodesicExponential(a, w);
            var cross = Basis(b).TransposeThisAndMultiply(Basis(end));
            Assert.True(k == 0 || (Basis(end) - Basis(b) * cross).FrobeniusNorm() < 1e-13);
            Near(Coefficients(w), Coefficients(Calculus.TangentBivector(a, w)), 1e-13);
            var pair = Var(a).And(Var(b));
            var (u, v) = (Calculus.Variable(Bivector(0.3)), Calculus.Variable(Bivector()));
            Check($"tangent {k}", x => Calculus.TangentBivector(x.Item1, x.Item2), Var(a).And(u));
            Check($"logarithm {k}", x => Calculus.GeodesicLogarithm(x.Item1, x.Item2), pair);
            Check($"exponential {k}", x => Calculus.GeodesicExponential(x.Item1, x.Item2), Var(a).And(u));
            Check($"transport {k}", x => Calculus.ParallelTransport(x.Item1.Item1, x.Item1.Item2, x.Item2), Var(a).And(u).And(v));
            Check($"slerp {k}", x => x.Item1.Slerp(x.Item2, 0.3), pair);
            Check($"slerp parameter {k}", x => x.Item1.Slerp(x.Item2, 0.5 + 0.2 * x.Item1.Weight), Var(a).And(Var(b)));
            var c = Calculus.GeodesicExponential(a, Bivector(0.3));
            Check($"mean {k}", x => x.Item1.GetKarcherMean([x.Item1, x.Item2, x.Item1.Constant(c)]), pair);
            if (k is 0 or N) continue;

            Check($"distance {k}", x => x.Item1.GetGeodesicDistance(x.Item2), pair);
            Check($"curvature {k}", x => Calculus.SectionalCurvature(x.Item1.Item1, x.Item1.Item2, x.Item2), Var(a).And(u).And(v));
            var rate = Direction(Var(a), Number);
            Near(Coefficients(Calculus.TangentBivector(rate)),
                Coefficients(Calculus.Differential(x => Calculus.GeodesicLogarithm(x.Constant(a), x), a, rate)));
            Assert.Throws<ArgumentException>(() => Calculus.GeodesicLogarithm(a, Calculus.Variable(a).WithRates(rate).Negative().Value));
        }

        Check("distance 1 3", x => x.Item1.GetGeodesicDistance(x.Item2), Var(Blade(1)).And(Var(Blade(3))));
    }

    [Fact]
    public void Sensitivity()
    {
        for (var i = 0; i < 5; i++)
        {
            var (b, d, y) = (Bivector(0.4), Bivector(), Matrix(N));
            var s = Calculus.Differential(u => u.Exp(), b, d);
            var forward = Calculus.GetSimilarityMatrixRate(s).PointwiseMultiply(y).RowSums().Sum();
            var back = Calculus.ExponentialAdjoint(b, y);
            Assert.InRange(Math.Abs(forward - back.PointwiseMultiply(Coefficients(d)).RowSums().Sum()), 0, 1e-12 * back.FrobeniusNorm());

            var similitude = Similitude(b, 1);
            var rate = Calculus.Rate(similitude, 0, d);
            var skew = y - y.Transpose();
            forward = Coefficients(Calculus.Differential(u => u.GetLogarithmBivector(), similitude, rate)).PointwiseMultiply(skew).RowSums().Sum();
            back = Calculus.LogarithmAdjoint(similitude, skew);
            Assert.InRange(Math.Abs(forward - back.PointwiseMultiply(Coefficients(d)).RowSums().Sum()), 0, 1e-12 * back.FrobeniusNorm());

            // The matrix of the derivative for all directions gives the exact condition numbers.
            var columns = new List<Vector<double>>();
            for (var j = 0; j < N; j++)
                for (var k = j + 1; k < N; k++)
                {
                    var unit = new DenseMatrix(N, N) { [j, k] = Math.Sqrt(0.5), [k, j] = -Math.Sqrt(0.5) };
                    columns.Add(DenseVector.OfArray(Calculus.GetSimilarityMatrixRate(
                        Calculus.Differential(u => u.Exp(), b, Bivector(unit))).ToColumnMajorArray()));
                }

            var singular = DenseMatrix.OfColumnVectors(columns).Svd(false).S;
            var ratio = Coefficients(b).FrobeniusNorm() / Calculus.GetSimilarityMatrixRate(Calculus.Rate(similitude, 1)).FrobeniusNorm();
            Assert.InRange(Calculus.ExponentialCondition(b), 0.97 * singular[0] * ratio, (1 + 1e-10) * singular[0] * ratio);
            if (IsDegenerate) Assert.Throws<InvalidOperationException>(() => Calculus.LogarithmCondition(similitude));
            else Assert.InRange(Calculus.LogarithmCondition(similitude), 0.97 / (singular[^1] * ratio), (1 + 1e-8) / (singular[^1] * ratio));
        }

        var zero = Bivector(new DenseMatrix(N, N));
        Assert.Equal(0, Calculus.ExponentialCondition(zero));
        Assert.True(Calculus.LogarithmCondition(Similitude(zero, 1)) > 1e14);
    }

    [Fact]
    public void Fields()
    {
        var (x, a, m) = (Vector(), Matrix(N), Metric);
        VectorTangent<TSubspace, TBivector, TSimilitude> F(VectorTangent<TSubspace, TBivector, TSimilitude> v) => a * v * v.NormSquared();
        var jacobian = a * (x * m * x) + (a * x).OuterProduct(2 * m * x);
        Near(jacobian, Calculus.Variable(x).Jacobian(F));
        Assert.Equal(jacobian.Trace(), Calculus.Divergence(F, x), 1e-11);
        if (IsDegenerate)
        {
            Assert.Throws<InvalidOperationException>(() => Calculus.Variable(x).Gradient(v => v.NormSquared()));
            Near((2 * m * x).ToColumnMatrix(), Calculus.Variable(x).Gradient(v => v.NormSquared(), true).ToColumnMatrix());

            return;
        }

        Near((2 * x).ToColumnMatrix(), Calculus.Variable(x).Gradient(v => v.NormSquared()).ToColumnMatrix());
        var curl = m.Inverse() * jacobian.Transpose();
        Near(curl - curl.Transpose(), Coefficients(Calculus.Curl(F, x)));

        // The gradient of a blade and of a similitude represents the differential.
        var (blade, other) = (Var(Blade(3)), Blade(3));
        var rate = Direction(blade, Number);
        Assert.Equal(blade.Differential(u => u.InnerProduct(other), rate), blade.Gradient(u => u.InnerProduct(other)).InnerProduct(rate), 1e-10);
        var s = Calculus.Variable(Similitude());
        var turn = Direction(s, Number);
        Assert.Equal(s.Differential(u => u.MapVector(x).InnerProduct(x), turn), s.Gradient(u => u.MapVector(x).InnerProduct(x)).InnerProduct(turn), 1e-10);
    }

    [Fact]
    public void SecondDerivatives()
    {
        var (x, d, e, m) = (Vector(), Vector(), Vector(), Metric);
        var (q, l, r) = (x * m * x, x * m * d, d * m * d);
        Assert.Equal(8 * l * l + 4 * q * r, Calculus.Variable(x).SecondDifferential(v => v.NormSquared() * v.NormSquared(), d).Value, 1e-8);
        Assert.Equal(2 * (d * m * e), Calculus.Variable(x).MixedDifferential(v => v.NormSquared(), d, e).Value, 1e-9);
        var s = Calculus.Variable(Similitude());
        var rate = Direction(s, Number);
        var h = rate.RelativeScaleRate * DenseMatrix.CreateIdentity(N) + rate.BivectorRate * m;
        var y = s.WithRates(rate).MapVector(x).Value;
        var second = s.SecondDifferential(u => u.MapVector(x), rate).Value;
        Assert.True((h * h * y - second).L2Norm() <= 1e-8 * Math.Max(1, second.L2Norm()));

        // A weight e^(ρt) alone gives ρ² times the value.
        var (a, b) = (Var(Blade(2)), Blade(2));
        var weightOnly = Calculus.Rate(a.Value, 0.7);
        var value = a.WithRates(weightOnly).InnerProduct(b).Value;
        Assert.Equal(0.49 * value, a.SecondDifferential(u => u.InnerProduct(b), weightOnly).Value, 1e-9);
        Assert.Throws<NotSupportedException>(() => a.SecondDifferential(u => u.HodgeDual(), weightOnly));
    }

    [Fact]
    public void MatchesMultivectors()
    {
        if (Algebra is not { } ga || !HasBlades) return;

        void Same(SubspaceTangent<TSubspace, TBivector, TSimilitude> actual, XGaFloat64MultivectorJet expected, double tolerance = 1e-10)
        {
            var (e, a) = (expected.Derivative(), ga.FromSubspaceRate(actual.Derivative()));
            Assert.True((e - a).EMagnitude() <= tolerance * Math.Max(1, e.EMagnitude()), $"error {(e - a).EMagnitude():E2}");
        }

        foreach (var (ka, kb) in new[] { (1, 1), (1, 2), (2, 3), (2, 2), (1, 4), (3, 4) })
        {
            var (a, b) = (Var(Blade(ka)), Var(Blade(kb)));
            var (ta, tb) = (a.WithRates(Direction(a, Number)), b.WithRates(Direction(b, Number)));
            var ja = XGaFloat64MultivectorJet.Variable(ToMultivector(ta.Value), ga.FromSubspaceRate(ta.Derivative()));
            var jb = XGaFloat64MultivectorJet.Variable(ToMultivector(tb.Value), ga.FromSubspaceRate(tb.Derivative()));
            if (ka + kb <= N) Same(ta.GaOp(tb), ja.Op(jb));
            Same(ta.LeftContraction(tb), ja.Lcp(jb));
            Same(tb.RightContraction(ta), jb.Rcp(ja));
        }
    }

    protected virtual bool HasBlades => true;

    protected abstract XGaFloat64Multivector ToMultivector(TSubspace a);

    [Fact]
    public void RatesAndErrors()
    {
        var a = Var(Blade(2));
        var (p, q) = (Direction(a, Number), Direction(a, Number));
        var sum = 2 * p - q * 0.25 + -p;
        Near(a.GetCoordinates(sum).ToArray(), (a.GetCoordinates(p) - 0.25 * a.GetCoordinates(q)).ToArray(), 1e-13, "rate");
        Assert.Equal(p.ToCoordinates() * q.ToCoordinates(), p.InnerProduct(q), 1e-12);
        Assert.Equal(p.ToCoordinates().L2Norm(), p.Norm(), 1e-12);
        var s = Calculus.Variable(Similitude());
        var (u, v) = (Direction(s, Number), Direction(s, Number));
        Near(s.GetCoordinates(u - 3 * v).ToArray(), (s.GetCoordinates(u) - 3 * s.GetCoordinates(v)).ToArray(), 1e-13, "rate");
        Assert.Equal(u.ToCoordinates() * v.ToCoordinates(), u.InnerProduct(v), 1e-12);
        Assert.Throws<ArgumentException>(() => p + Direction(Var(Blade(2)), Number));
        Assert.Throws<ArgumentException>(() => Calculus.Differential(x => x, Blade(2), p));

        var e = DenseMatrix.CreateIdentity(N);
        var plane = Var(Subspace(e.SubMatrix(0, N, 0, 2), 1));
        var leave = Calculus.Rate(plane.Value, 0, DenseMatrix.OfColumnVectors(e.Column(2), e.Column(3)));
        Assert.Throws<ArgumentException>(() => plane.Differential(x => x.GaOp(Subspace(e.SubMatrix(0, N, 1, 2), 1)), leave));
        Assert.Throws<ArgumentException>(() => plane.Differential(x => x.AddSubspace(plane.Value), leave));
        Assert.Throws<ArgumentException>(() => plane.Differential(x => x.Join(plane.Value), leave));
    }

    [Fact]
    public void PrincipalAngles()
    {
        if (IsDegenerate || !IsDefinite) return;
        foreach (var (ka, kb) in new[] { (1, 1), (2, 2), (2, 3), (3, 2), (3, 4), (1, 4) })
            for (var i = 0; i < Math.Min(ka, kb); i++)
                Check($"angle {i} of {ka} {kb}", x => x.Item1.GetPrincipalAngles(x.Item2)[i], Var(Blade(ka)).And(Var(Blade(kb))), 1e-5);
    }

    private bool IsDefinite => Metric.Evd(Symmetricity.Symmetric).EigenValues.All(z => z.Real > 1e-9);
}

public abstract class QuadraticSpaceCalculusTests<TSpace, TSubspace, TBivector, TSimilitude>(TSpace space)
    : SpaceCalculusTests<TSubspace, TBivector, TSimilitude>
    where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
    where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
    where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
    where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
{
    protected static Matrix<double> General(params double[] signs)
    {
        var random = new Random(5);
        var q = DenseMatrix.Create(N, N, (_, _) => random.NextDouble() - 0.5).QR().Q;
        var m = q * DenseMatrix.CreateDiagonal(N, N, i => signs[i] * (0.6 + 0.275 * i)) * q.Transpose();

        return (m + m.Transpose()) / 2;
    }

    protected override QuadraticSpaceCalculus<TSubspace, TBivector, TSimilitude> Calculus { get; } = space.GetCalculus();

    protected override Matrix<double> Metric => space.GetMetricMatrix();

    protected override TSubspace Subspace(Matrix<double> basis, double weight) => space.Subspace(basis, weight);

    protected override TSubspace Scalar(double weight) => space.Scalar(weight);

    protected override TBivector Bivector(Matrix<double> c) => space.BivectorFromCoefficientsMatrix(c);

    protected override Matrix<double> Coefficients(TBivector b) => b.CoefficientsMatrix;

    protected override TSimilitude Similitude(TBivector b, double scale) => b.Exp().WithScalingFactor(scale);

    protected override Matrix<double> Basis(TSubspace a) => a.GetBasisMatrix();

    protected override XGaQuadraticSpaceAlgebra Algebra => space.CreateGeometricAlgebra();

    protected override XGaFloat64Multivector ToMultivector(TSubspace a) => Algebra.FromSubspace(a);

    protected override (TSubspace, TSubspace, TSubspace, TSubspace) Reflections(TSubspace a, TSubspace m)
        => (a.OpnsReflectInOpnsSubspace(m), a.OpnsReflectInIpnsSubspace(m), a.IpnsReflectInOpnsSubspace(m), a.IpnsReflectInIpnsSubspace(m));
}

public class EuclideanCalculusTests() : QuadraticSpaceCalculusTests<EuclideanQuadraticSpace, EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>(
    EuclideanQuadraticSpace.Euclidean(N));

public class MinkowskiCalculusTests() : QuadraticSpaceCalculusTests<CanonicalQuadraticSpace, CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>(
    CanonicalQuadraticSpace.Minkowski(N));

public class GalileanCalculusTests() : QuadraticSpaceCalculusTests<CanonicalQuadraticSpace, CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>(
    CanonicalQuadraticSpace.Galilean(N))
{
    [Fact]
    public void NullBlades()
    {
        var space = CanonicalQuadraticSpace.Galilean(4);
        var calculus = space.GetCalculus();
        var k = Enumerable.Range(0, 4).Single(i => space.GetMetricMatrix()[i, i] == 0);
        var e = Vector<double>.Build.Dense(4, i => i == k ? 1 : 0);
        var (x, dx, y) = (DenseVector.OfArray([0.3, -0.8, 0.5, 0.9]), DenseVector.OfArray([0.2, 0.7, -0.4, 0.1]), DenseVector.OfArray([1, 2, -1, 0.5]));

        // A curve of planes that all contain the null direction.
        var exact = calculus.Differential(v => v.Constant(e).ToSubspace().GaOp(v).ProjectVector(y), x, dx);
        var numeric = calculus.FiniteDifference(v => space.Subspace([e, v]).ProjectVector(y), calculus.Variable(x), dx).Value;
        Assert.True((exact - numeric).L2Norm() < 1e-8);
        var plane = space.Subspace([e, x]);
        var away = calculus.Rate(plane, 0, DenseMatrix.OfArray(new[,] { { 0.1, 0.5 }, { -0.7, 0.2 }, { 0.3, 0.8 }, { 0.4, -0.6 } }));
        Assert.Throws<ArgumentException>(() => calculus.Differential(p => p.ProjectVector(y), plane, away));
    }
}

public class SylvesterCalculusTests() : QuadraticSpaceCalculusTests<SylvesterQuadraticSpace, SylvesterSubspace, SylvesterBivector, SylvesterSimilitude>(
    SylvesterQuadraticSpace.Sylvester(General(1, 1, -1, 1, -1)));

public class DefiniteCalculusTests() : QuadraticSpaceCalculusTests<SylvesterQuadraticSpace, SylvesterSubspace, SylvesterBivector, SylvesterSimilitude>(
    SylvesterQuadraticSpace.Sylvester(General(1, 1, 1, 1, 1)));

public class WittCalculusTests() : QuadraticSpaceCalculusTests<WittQuadraticSpace, WittSubspace, WittBivector, WittSimilitude>(
    WittQuadraticSpace.Witt(4, 1));

public class GrassmannCalculusTests : SpaceCalculusTests<GrassmannSubspace, GrassmannBivector, GrassmannSimilitude>
{
    private static readonly GrassmannSpace Space = GrassmannSpace.Grassmann(N);

    protected override QuadraticSpaceCalculus<GrassmannSubspace, GrassmannBivector, GrassmannSimilitude> Calculus { get; } = Space.GetCalculus();

    protected override Matrix<double> Metric => Space.GetMetricMatrix();

    protected override GrassmannSubspace Subspace(Matrix<double> basis, double weight) => Space.Subspace(basis, weight);

    protected override GrassmannSubspace Scalar(double weight) => Space.Scalar(weight);

    protected override GrassmannBivector Bivector(Matrix<double> c) => Space.Bivector(c);

    protected override Matrix<double> Coefficients(GrassmannBivector b) => b.CoefficientsMatrix;

    protected override GrassmannSimilitude Similitude(GrassmannBivector b, double scale) => b.Exp().WithScalingFactor(scale);

    protected override Matrix<double> Basis(GrassmannSubspace a) => a.GetBasisMatrix();

    protected override XGaFloat64Multivector ToMultivector(GrassmannSubspace a) => throw new NotSupportedException();

    protected override (GrassmannSubspace, GrassmannSubspace, GrassmannSubspace, GrassmannSubspace) Reflections(GrassmannSubspace a, GrassmannSubspace m)
        => (a.OpnsReflectInOpnsSubspace(m), a.OpnsReflectInIpnsSubspace(m), a.IpnsReflectInOpnsSubspace(m), a.IpnsReflectInIpnsSubspace(m));
}

/// <summary>Large dimensions, and the exact derivatives of the matrix exponential and logarithm.</summary>
public class SpaceCalculusLargeTests
{
    [Theory, InlineData(32), InlineData(256)]
    public void LargeDimensions(int n)
    {
        var random = new Random(3);
        var space = EuclideanQuadraticSpace.Euclidean(n);
        var calculus = space.GetCalculus();

        EuclideanBivector Skew()
        {
            var c = DenseMatrix.Create(n, n, (_, _) => (random.NextDouble() - 0.5) * 3 / Math.Sqrt(n));

            return space.BivectorFromCoefficientsMatrix(c - c.Transpose());
        }

        var (b, d) = (Skew(), Skew());
        var back = calculus.Differential(u => (0.5 * u).Exp().GetLogarithmBivector(), b, d);
        Assert.True((back.CoefficientsMatrix - 0.5 * d.CoefficientsMatrix).ToRowMajorArray().Max(Math.Abs) < 1e-11);
        var a = space.Subspace(DenseMatrix.Create(n, n / 4, (_, _) => random.NextDouble() - 0.5));
        var rate = calculus.Rate(a, 0, DenseMatrix.Create(n, n / 4, (_, _) => random.NextDouble() - 0.5));
        var x = DenseVector.Create(n, _ => random.NextDouble());
        var (q, m) = (a.GetBasisMatrix(), rate.BasisRate);
        var want = m * q.TransposeThisAndMultiply(x) + q * m.TransposeThisAndMultiply(x);
        Assert.True((want - calculus.Differential(u => u.ProjectVector(x), a, rate)).L2Norm() < 1e-10);
    }

    [Fact]
    public void MatrixExponentialAndLogarithm()
    {
        var random = new Random(9);
        for (var size = 0.1; size < 3; size *= 2)
        {
            var a = DenseMatrix.Create(6, 6, (_, _) => size * (random.NextDouble() - 0.5));
            var e = DenseMatrix.Create(6, 6, (_, _) => random.NextDouble() - 0.5);

            // The derivative of exp is the upper right block of the exponential of [[A, E], [0, A]].
            var block = new DenseMatrix(12, 12);
            block.SetSubMatrix(0, 0, a);
            block.SetSubMatrix(6, 6, a);
            block.SetSubMatrix(0, 6, e);
            var want = NuGA.NET.Matrices.MatrixFunctions.PadeMatrixFunctions.ExpViaPade(block).Result.SubMatrix(0, 6, 6, 6);
            var derivative = NuGA.NET.Matrices.MatrixFunctions.MatrixFunctionDerivatives.FrechetDerivativeOfExp(a, e);
            Assert.True((want - derivative).FrobeniusNorm() <= 1e-13 * want.FrobeniusNorm());
            var back = NuGA.NET.Matrices.MatrixFunctions.MatrixFunctionDerivatives.FrechetDerivativeOfLog(a, derivative);
            Assert.True((back - e).FrobeniusNorm() <= 1e-12 * e.FrobeniusNorm(), $"{(back - e).FrobeniusNorm():E2}");
        }
    }
}

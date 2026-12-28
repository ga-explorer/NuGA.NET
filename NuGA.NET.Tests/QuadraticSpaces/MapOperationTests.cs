using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Spaces;
using Xunit;

namespace NuGA.NET.Tests.QuadraticSpaceClasses;

/// <summary>Equations, means, distances, observers, time-dependent flows and covariances of outermorphisms.</summary>
public class MapOperationTests
{
    private readonly Random _random = new(23);

    private double Normal() => MathNet.Numerics.Distributions.Normal.Sample(_random, 0, 1);

    private Matrix<double> Draw(int m, int n) => DenseMatrix.Create(m, n, (_, _) => Normal());

    private Vector<double> Draw(int n) => DenseVector.Create(n, _ => Normal());

    private static void Near(Matrix<double> a, Matrix<double> b, double tolerance = 1e-10)
        => Assert.True((a - b).FrobeniusNorm() <= tolerance * Math.Max(1e-300, Math.Max(a.FrobeniusNorm(), b.FrobeniusNorm())), $"{a}{b}");

    private static void Near(Vector<double> a, Vector<double> b, double tolerance = 1e-10) => Near(a.ToColumnMatrix(), b.ToColumnMatrix(), tolerance);

    private static void Near(double a, double b, double tolerance = 1e-10)
        => Assert.True(Math.Abs(a - b) <= tolerance * Math.Max(1, Math.Max(Math.Abs(a), Math.Abs(b))), $"{a} {b}");

    private SylvesterQuadraticSpace Definite(int n)
    {
        var a = Draw(n, n);
        var m = a.TransposeAndMultiply(a) + DenseMatrix.CreateIdentity(n);

        return SylvesterQuadraticSpace.Sylvester(0.5 * (m + m.Transpose()));
    }

    private OuterDerivation<TSpace> Derivation<TSpace>(TSpace space, double size = 0.3) where TSpace : QuadraticSpaceBase
        => OuterDerivation.FromMatrix(space, size * Draw(space.Dimensions, space.Dimensions));

    // ------------------------------------------------------------------------------------------------ linear equations

    [Theory]
    [InlineData(1e2)]
    [InlineData(1e8)]
    public void SolveHasASmallResidual(double condition)
    {
        var space = EuclideanQuadraticSpace.Euclidean(5);
        var f = Outermorphism.RandomWithSingularValues(_random, space, Enumerable.Range(0, 5).Select(i => Math.Pow(condition, -i / 4.0)).ToArray());
        var (a, y) = (f.GetMatrix(), Draw(5));
        var x = f.Solve(y);
        Assert.True((a * x - y).InfinityNorm() <= 50 * 2.3e-16 * (a.Map(Math.Abs) * x.Map(Math.Abs)).InfinityNorm());
        Near(f.SolveMany(DenseMatrix.OfColumnVectors(y, 2 * y)).Column(1), 2 * x);
        Near(f.Inverse().Solve(x), y, 1e-6);
        Assert.Throws<InvalidOperationException>(() => Outermorphism.SubspaceProjection(space.Subspace(Draw(5, 2))).Solve(y));
        Assert.Throws<ArgumentException>(() => f.Solve(Draw(4)));
    }

    [Theory]
    [InlineData(6, 3, 3)]
    [InlineData(3, 6, 3)]
    [InlineData(5, 5, 3)]
    public void LeastSquaresUsesBothMetrics(int m, int n, int rank)
    {
        var (x, y) = (Definite(n), Definite(m));
        var f = Outermorphism.FromMatrix(x, y, Draw(m, rank) * Draw(rank, n));
        var b = Draw(m);
        var v = f.SolveLeastSquares(b);
        Near(v, f.Pseudoinverse().MapVector(b));
        Assert.True((f.GetMatrix().Transpose() * y.GetMetricMatrix() * (f.MapVector(v) - b)).L2Norm() < 1e-10);
        Near(f.SolveLeastSquares(DenseMatrix.OfColumnVectors(b, -b)).Column(1), -v);
    }

    // ------------------------------------------------------------------------------------------ gains, distances, parts

    [Fact]
    public void GainsAndDistances()
    {
        var (x, y) = (Definite(4), Definite(6));
        var f = Outermorphism.RandomWithSingularValues(_random, x, y, 5, 3, 2, 0.5);
        var svd = f.SingularValueDecomposition();
        double[] smallest = [1, 0.5, 1, 3, 15], condition = [1, 10, 15, 10, 1];
        for (var k = 0; k <= 4; k++)
        {
            Near(svd.SmallestGain(k), smallest[k]);
            Near(f.ConditionNumber(k), condition[k]);
        }

        var back = f.Adjoint();
        Assert.Equal(0, back.SingularValueDecomposition().SmallestGain());
        Assert.Equal(double.PositiveInfinity, back.ConditionNumber(2));
        Assert.Throws<ArgumentOutOfRangeException>(() => f.ConditionNumber(5));

        var g = Outermorphism.RandomWithSingularValues(_random, x, 4, 2, 1, 0.25);
        Near(g.DistanceToIsometry(), 3 * Math.Log(2));
        Near(g.Inverse().DistanceToIsometry(), 3 * Math.Log(2));
        Assert.True(Outermorphism.RandomWithSingularValues(_random, x, 1, 1, 1, 1).DistanceToIsometry() < 1e-12);
        Assert.Equal(double.PositiveInfinity, back.DistanceToIsometry());
        Near(Math.Abs(g.VolumePreservingPart().Determinant()), 1);
        Near(g.VolumePreservingPart().GetMatrix() * Math.Pow(Math.Abs(g.Determinant()), 0.25), g.GetMatrix());
    }

    [Fact]
    public void OrdersAndConjugates()
    {
        var space = EuclideanQuadraticSpace.Euclidean(4);
        var shift = Outermorphism.FromMatrix(space, DenseMatrix.Create(4, 4, (i, j) => (i + 1) % 4 == j ? 1 : 0));
        var change = Outermorphism.FromMatrix(space, WittQuadraticSpace.Witt(3, 1), Draw(4, 4));
        Assert.Equal(4, shift.GetOrder());
        Assert.Equal(2, shift.Power(2).GetOrder());
        Assert.Equal(4, shift.ConjugateBy(change).GetOrder());
        Assert.Null(shift.GetOrder(3));
        // The only eigenvalue of a shear is 1.
        Assert.False(Outermorphism.FromMatrix(EuclideanQuadraticSpace.Euclidean(2), DenseMatrix.OfArray(new double[,] { { 1, 1 }, { 0, 1 } })).IsFiniteOrder());
        var (f, v) = (Derivation(space).Exp(), Draw(4));
        Near(f.ConjugateBy(change).MapVector(change.MapVector(v)), change.MapVector(f.MapVector(v)));
    }

    // ----------------------------------------------------------------------------------------------------------- means

    [Fact]
    public void MeansFollowACompositionOnBothSides()
    {
        void Check<TSpace>(TSpace space, Func<double, Outermorphism<TSpace>> draw) where TSpace : QuadraticSpaceBase
        {
            double[] w = [1, 2, 0.5, 1.5];
            var maps = w.Select(_ => draw(0.15)).ToArray();
            var change = draw(0.4);
            var m = Outermorphism.GetMean(maps, w);
            var sum = maps.Select((f, i) => w[i] * (m.Inverse() * f).Log().GetMatrix()).Aggregate((a, b) => a + b);
            Assert.True(sum.FrobeniusNorm() < 1e-10);
            Assert.Equal(maps[0].IsSimilitude(), m.IsSimilitude());
            Near(Outermorphism.GetMean(maps.Reverse().ToArray(), w.Reverse().ToArray()).GetMatrix(), m.GetMatrix());
            Near(Outermorphism.GetMean(maps.Select(f => change * f).ToArray(), w).GetMatrix(), (change * m).GetMatrix());
            Near(Outermorphism.GetMean(maps.Select(f => f * change).ToArray(), w).GetMatrix(), (m * change).GetMatrix());
        }

        var (witt, pga, dense) = (WittQuadraticSpace.Witt(3, 1), CanonicalQuadraticSpace.Galilean(4), Definite(4));
        Check(witt, s => Derivation(witt, s).Exp());
        Check(pga, s => Derivation(pga, s).Exp());
        Check(dense, s => Outermorphism.Scaling(dense, 1 + s * _random.NextDouble()) * OuterDerivation.FromBivector(Derivation(dense, s).SkewBivector()).Exp());
        Check(witt, s => Outermorphism.Scaling(witt, 1 + s * _random.NextDouble()) * OuterDerivation.FromBivector(Derivation(witt, s).SkewBivector()).Exp());
        var plane = EuclideanQuadraticSpace.Euclidean(2);
        Near(Outermorphism.GetMean([Outermorphism.Scaling(plane, 1), Outermorphism.Scaling(plane, 8)], [2, 1]).GetMatrix(), 2 * DenseMatrix.CreateIdentity(2));
        Assert.Throws<InvalidOperationException>(() => Outermorphism.GetMean(
            [Outermorphism.Identity(plane), Outermorphism.HyperplaneReflection(plane, DenseVector.OfArray([1, 0]))]));
        Assert.Throws<ArgumentException>(() => Outermorphism.GetMean([Outermorphism.Identity(plane)], [1, 1]));
    }

    // ------------------------------------------------------------------------------------------------------- observers

    [Theory]
    [InlineData(3, 1)]
    [InlineData(1, 3)]
    public void BoostAndRotation(int p, int q)
    {
        var space = CanonicalQuadraticSpace.FromSignature(p, q, 0);
        var time = Enumerable.Range(0, 4).Single(i => space.MetricMatrixDiagonalItem(i) * (p - q) < 0);
        var sign = space.MetricMatrixDiagonalItem(time);
        var f = OuterDerivation.FromBivector(Derivation(space).SkewBivector()).Exp();
        var observer = 0.3 * Draw(4);
        observer[time] = 2;
        var parts = f.BoostAndRotation(observer);
        var u = parts.Observer;
        Near((parts.Boost * parts.Rotation).GetMatrix(), f.GetMatrix());
        Near(parts.Rotation.MapVector(u), u);
        Near(parts.Boost.MapVector(u), f.MapVector(u));
        Near(parts.Generator.Exp().GetMatrix(), parts.Boost.GetMatrix());
        Assert.True(parts.Boost.IsRotation() && parts.Rotation.IsIsometry());
        Near(sign * space.InnerProduct(u, f.MapVector(u)), Math.Cosh(parts.Rapidity));
        Near(-sign * space.InnerProduct(parts.Velocity, parts.Velocity), Math.Pow(Math.Tanh(parts.Rapidity), 2));
        Assert.True(Math.Abs(space.InnerProduct(parts.Velocity, u)) < 1e-12);
        observer = new DenseVector(4) { [(time + 1) % 4] = 1 };
        Assert.Throws<ArgumentException>(() => f.BoostAndRotation(observer));
        Assert.Throws<InvalidOperationException>(() => Outermorphism.Scaling(space, -1).BoostAndRotation(u));
        Assert.Equal(0, Outermorphism.Identity(space).BoostAndRotation(u).Rapidity);
    }

    // --------------------------------------------------------------------------------------------- time-dependent flows

    [Fact]
    public void TheMagnusExpansionHasFourthOrder()
    {
        var space = CanonicalQuadraticSpace.Galilean(3);
        var (a, b, c) = (Derivation(space, 1), Derivation(space, 1), Derivation(space, 1));
        OuterDerivation<CanonicalQuadraticSpace> At(double t) => Math.Sin(2 * t) * a + Math.Cos(t) * b + t * t * c;
        var exact = OuterDerivation.MagnusExp(At, 0, 1, 1024).GetMatrix();
        double Error(int n) => (OuterDerivation.MagnusExp(At, 0, 1, n).GetMatrix() - exact).FrobeniusNorm();
        double ErrorOfSamples(int n)
        {
            var t = Enumerable.Range(0, n + 1).Select(i => (double)i / n).ToArray();

            return (OuterDerivation.MagnusExp(t, t.Select(At).ToArray()).GetMatrix() - exact).FrobeniusNorm();
        }

        Assert.True(Error(16) > 13 * Error(32) && Error(32) > 13 * Error(64) && Error(64) < 1e-5);
        Assert.True(ErrorOfSamples(32) > 10 * ErrorOfSamples(64) && ErrorOfSamples(64) < 1e-4);
        Near(OuterDerivation.MagnusExp(_ => a, 1, 3).GetMatrix(), a.Exp(2).GetMatrix());
        var turn = OuterDerivation.FromBivector(WittQuadraticSpace.Witt(3, 1).BivectorFromCoefficientsMatrix(Draw(4, 4) is var m ? m - m.Transpose() : m));
        Assert.True(OuterDerivation.MagnusExp(t => Math.Sin(9 * t) * turn, 0, 1, 2).IsRotation());
    }

    [Fact]
    public void TheConingCorrectionLowersTheDrift()
    {
        const double rate = 2 * Math.PI * 5;
        var gravity = DenseVector.OfArray([0, 0, 9.80665]);
        var space = EuclideanQuadraticSpace.Euclidean(3);
        Matrix<double> Hat(double x, double y, double z) => DenseMatrix.OfArray(new[,] { { 0, -z, y }, { z, 0, -x }, { -y, x, 0 } });
        Matrix<double> Attitude(double t) => OuterDerivation.FromMatrix(space, 0.1 * Hat(Math.Cos(rate * t), Math.Sin(rate * t), 0)).Exp().GetMatrix();
        double Drift(int steps, bool corrects)
        {
            var (h, s) = (4.0 / steps, new ExtendedPoseStates());
            var f = new InertialFilter(s.CreateGaussian(s.Encode(Attitude(0), [new DenseVector(3), new DenseVector(3)]), Covariance.FromVariance(9, 1e-6)),
                hasConingCorrection: corrects);
            for (var k = 0; k < steps; k++)
            {
                // Simpson's rule for the mean of the angular velocity over the step
                Vector<double> w = new DenseVector(3);
                for (var i = 0; i <= 8; i++)
                {
                    var t = (k + i / 8.0) * h;
                    var d = Attitude(t - 1e-5).Transpose() * Attitude(t + 1e-5) / 2e-5;
                    w += (i is 0 or 8 ? 1 : i % 2 == 1 ? 4 : 2) / 24.0 * 0.5 * DenseVector.OfArray([d[2, 1] - d[1, 2], d[0, 2] - d[2, 0], d[1, 0] - d[0, 1]]);
                }

                f.PredictInertial(w, Attitude((k + 0.5) * h).Transpose() * gravity, h);
            }

            return (f.Rotation - Attitude(4)).FrobeniusNorm();
        }

        Assert.True(Drift(400, true) < 0.05 * Drift(400, false));
    }

    // ---------------------------------------------------------------------------------------------------- covariances

    [Fact]
    public void TheCovarianceOfTheImageOfABlade()
    {
        var (x, y) = (Definite(4), Definite(3));
        var (matrix, source) = (Draw(3, 4), Draw(30, 4));
        var (map, blade) = (Outermorphism.FromMatrix(x, y, matrix), x.Subspace(Draw(4, 2), 1.3));
        var states = SubspaceStates.Create(x, 2);
        var root = 0.004 * Draw(4, 4);
        double sum = 0, alone = 0;
        const int count = 2000;
        for (var i = 0; i < count; i++)
        {
            var target = source * matrix.Transpose() + 0.01 * Draw(30, 3);
            var fit = OutermorphismFit.Fit(x, y, [.. source.EnumerateRows()], [.. target.EnumerateRows()], options: new MapFitOptions(StandardDeviation: 0.01));
            var seen = states.Move(blade, root * Draw(4));
            sum += fit.GetSubspaceCovariance(seen, root * root.Transpose()).GetNormalizedErrorSquared(map.MapSubspace(blade)) / 2;
            alone += fit.GetSubspaceCovariance(blade).GetNormalizedErrorSquared(map.MapSubspace(blade)) / 2;
        }

        Assert.InRange(sum / count, 0.9, 1.1);
        Assert.InRange(alone / count, 0.9, 1.1);
    }

    [Fact]
    public void TheCovarianceOfTheImageOfALineOfACamera()
    {
        var p = PGaGeometricSpace.Create(3);
        var camera = p.PinholeCamera(DenseMatrix.OfArray(new double[,] { { 800, 0, 320 }, { 0, 780, 240 }, { 0, 0, 1 } }), null, DenseVector.OfArray([0.1, -0.2, 7]));
        var x = Draw(20, 3);
        var y = x.EnumerateRows().Select(r => camera.MapPoint(r) + 0.5 * Draw(2)).ToArray();
        var fit = new ProjectiveMapFit(p, camera.OutputSpace).Fit([.. x.EnumerateRows()], y);
        var line = EuclideanQuadraticSpace.Euclidean(4).Subspace(x.SubMatrix(0, 2, 0, 3).Append(DenseMatrix.Create(2, 1, 1)).Transpose());
        var image = fit.GetSubspaceCovariance(line);
        var ends = DenseMatrix.OfRowVectors(camera.MapPoint(x.Row(0)), camera.MapPoint(x.Row(1))).Append(DenseMatrix.Create(2, 1, 1)).Transpose();
        Assert.Equal(2, image.Dimension);
        Assert.InRange(image.GetNormalizedErrorSquared(EuclideanQuadraticSpace.Euclidean(3).Subspace(ends)), 0, 20);
    }
}

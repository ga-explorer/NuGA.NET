using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Spaces;
using Xunit;

namespace NuGA.NET.Tests.Estimation;

/// <summary>Fitted flats, rounds and subspaces, and their derivatives by the data points.</summary>
public class FittedObjectsTests
{
    private readonly Random _random = new(7);

    private double Normal() => MathNet.Numerics.Distributions.Normal.Sample(_random, 0, 1);

    private Vector<double>[] Vectors(int count, int n) => Enumerable.Range(0, count)
        .Select(_ => (Vector<double>)DenseVector.Create(n, _ => Normal())).ToArray();

    private double[] Weights(int count) => Enumerable.Range(0, count).Select(_ => 0.5 + _random.NextDouble()).ToArray();

    private Matrix<double> Rotation(int n) => DenseMatrix.Create(n, n, (_, _) => Normal()).QR().Q;

    private Vector<double>[] Flat(int n, int k, int count = 15)
    {
        var q = Rotation(n);

        return Vectors(count, n).Select(v => q * DenseVector.Create(n, i => (i < k ? 1 + 0.5 * i : 0.05) * v[i])).ToArray();
    }

    /// <summary>Points near a round with centre (1, …, 1) and radius 2.</summary>
    private (Vector<double>[] Points, Matrix<double> Basis) Ring(int n, int k, double noise, int count = 15)
    {
        var q = Rotation(n).SubMatrix(0, n, 0, k);

        return (Vectors(count, k).Zip(Vectors(count, n), (a, e) => 1 + q * (2 * a / a.L2Norm()) + noise * e).ToArray(), q);
    }

    /// <summary>Compares the rates of numbers with extrapolated differences.</summary>
    private void Check(Vector<double>[] points, Func<IReadOnlyList<VectorTangent<QuadraticSpaces.Subspaces.EuclideanSubspace,
        QuadraticSpaces.Bivectors.EuclideanBivector, QuadraticSpaces.Similitudes.EuclideanSimilitude>>, IEnumerable<(double Value, double Rate)>> f)
    {
        var rates = Vectors(points.Length, points[0].Count);
        var exact = f(FittedObjects.WithRates(points, rates)).Select(x => x.Rate).ToArray();
        double[] At(double t) => f(FittedObjects.WithRates(points.Zip(rates, (x, v) => x + t * v).ToArray(), rates)).Select(x => x.Value).ToArray();
        const double h = 2e-3;
        var (a, b, c, d) = (At(h), At(-h), At(2 * h), At(-2 * h));
        var (a2, b2, c2, d2) = (At(h / 2), At(-h / 2), At(h), At(-h));
        for (var i = 0; i < exact.Length; i++)
        {
            var coarse = (8 * (a[i] - b[i]) - (c[i] - d[i])) / (12 * h);
            var fine = (8 * (a2[i] - b2[i]) - (c2[i] - d2[i])) / (6 * h);
            var numeric = (16 * fine - coarse) / 15;
            Assert.InRange(Math.Abs(exact[i] - numeric), 0, 1e-7 * (1 + Math.Abs(numeric)) + 3 * Math.Abs(fine - coarse));
        }
    }

    private static IEnumerable<(double, double)> Numbers(object x)
    {
        dynamic t = x;
        if (x is Scalars.Float64ScalarJet s) return [(s.Value, s.Derivative(1))];
        if (t.Value is Vector<double> v) return v.Zip((Vector<double>)t.Derivative(1), (a, b) => (a, b)).ToArray();

        // The projection onto a blade does not depend on its basis.
        Matrix<double> q = t.Value.GetBasisMatrix();
        if (q.ColumnCount == 0) return [];
        Matrix<double> n = t.Derivative(1).BasisRate;
        var rate = n.TransposeAndMultiply(q);
        rate += rate.Transpose();

        return q.TransposeAndMultiply(q).ToColumnMajorArray().Zip(rate.ToColumnMajorArray()).ToArray();
    }

    [Theory]
    [InlineData(2, 1), InlineData(3, 1), InlineData(3, 2), InlineData(5, 2), InlineData(3, 0), InlineData(3, 3)]
    public void Flats(int n, int k)
    {
        var points = Flat(n, k);
        var weights = Weights(points.Length);
        var fit = FittedObjects.FitFlat(points, k, weights);
        var error = points.Select((x, i) => weights[i] * Math.Pow((x - fit.Center - fit.Attitude.ProjectVector(x - fit.Center)).L2Norm(), 2)).Sum();
        Assert.Equal(error, fit.SquaredError, 1e-13);
        Check(points, x => FittedObjects.FitFlat(x, k, weights) is var f ? [.. Numbers(f.Center), .. Numbers(f.Attitude), .. Numbers(f.SquaredError)] : []);
    }

    [Fact]
    public void EqualValuesInTheKeptPart()
    {
        double[][] rows = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 0.1], [0, 0, -0.1]];
        var points = rows.Select(r => (Vector<double>)DenseVector.OfArray(r)).ToArray();
        Check(points, x => FittedObjects.FitFlat(x, 2) is var f ? [.. Numbers(f.Center), .. Numbers(f.Attitude), .. Numbers(f.SquaredError)] : []);
        Assert.Throws<ArgumentException>(() => FittedObjects.FitFlat(points, 1));
    }

    [Theory]
    [InlineData(8, 4, 2), InlineData(3, 6, 2), InlineData(3, 6, 3)]
    public void PrincipalSubspaces(int m, int n, int k)
        => Check(Vectors(m, n), x => FittedObjects.GetPrincipalSubspace(x, k) is var f ? [.. Numbers(f.Subspace), .. Numbers(f.SquaredError)] : []);

    [Theory]
    [InlineData(2, 2, 0), InlineData(3, 3, 0), InlineData(3, 2, 0), InlineData(4, 3, 0), InlineData(3, 1, 0)]
    [InlineData(2, 2, 0.03), InlineData(3, 3, 0.03), InlineData(3, 2, 0.03), InlineData(4, 2, 0.03), InlineData(4, 3, 0.03), InlineData(3, 1, 0.03)]
    public void Rounds(int n, int k, double noise)
    {
        var (points, basis) = Ring(n, k, noise);
        var weights = Weights(points.Length);
        var fit = FittedObjects.FitRound(points, k, weights);
        Assert.True(fit.IsConverged);
        if (noise == 0)
        {
            Assert.True((fit.Center - 1).L2Norm() < 1e-13 && Math.Abs(fit.Radius - 2) < 1e-13 && fit.SquaredError < 1e-26);
            var q = fit.Attitude.GetBasisMatrix();
            Assert.True((q - basis * basis.TransposeThisAndMultiply(q)).FrobeniusNorm() < 1e-13);
        }

        Check(points, x => FittedObjects.FitRound(x, k, weights) is var f
            ? [.. Numbers(f.Center), .. Numbers(f.Attitude), .. Numbers(f.Radius), .. Numbers(f.SquaredError)] : []);
    }

    [Fact]
    public void ResultGoesToTheEncoders()
    {
        var space = CanonicalCGaGeometricSpace.Create(3);
        Check(Ring(3, 2, 0.03).Points, x =>
        {
            var f = FittedObjects.FitRound(x, 2);

            return Numbers(space.OpnsRound(f.Center, f.Attitude, f.Radius * f.Radius));
        });
    }

    [Fact]
    public void AllRates()
    {
        var points = Flat(3, 2, 4);
        var all = FittedObjects.FitFlat(FittedObjects.WithAllRates(points), 2);
        var one = points.Select((_, i) => (Vector<double>)DenseVector.Create(3, j => i == 2 && j == 1 ? 1 : 0)).ToArray();
        var fit = FittedObjects.FitFlat(FittedObjects.WithRates(points, one), 2);
        Assert.Equal(12, all.Center.Count);
        Assert.True((fit.Attitude.Derivative().BasisRate - all.Attitude.Derivative(8).BasisRate).FrobeniusNorm() < 1e-14);
    }

    [Fact]
    public void Errors()
    {
        var line = Enumerable.Range(0, 5).Select(i => (Vector<double>)DenseVector.OfArray([i, 2 * i, 3 * i])).ToArray();
        Assert.Throws<ArgumentException>(() => FittedObjects.FitFlat(line, 2));
        Assert.Throws<ArgumentException>(() => FittedObjects.FitRound(line, 2));
        Assert.Throws<ArgumentException>(() => FittedObjects.FitRound(line.Select(x => x.SubVector(0, 2)).ToArray()));
        Assert.Throws<ArgumentException>(() => FittedObjects.FitFlat(line, 1, [1]));
    }
}

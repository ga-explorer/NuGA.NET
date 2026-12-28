using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Forms;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Spaces;
using Xunit;

namespace NuGA.NET.Tests.QuadraticSpaceClasses;

/// <summary>Bilinear forms in regular and degenerate metrics.</summary>
public class BilinearFormTests
{
    private readonly Random _random = new(3);

    private Matrix<double> Draw(int m, int n) => DenseMatrix.Create(m, n, (_, _) => MathNet.Numerics.Distributions.Normal.Sample(_random, 0, 1));

    private Vector<double> Draw(int n) => Draw(n, 1).Column(0);

    private Matrix<double> Definite(int n) => Draw(n, n) is var a ? a * a.Transpose() + 0.1 * DenseMatrix.CreateIdentity(n) : a;

    private static void Near(Matrix<double> a, Matrix<double> b, double tolerance = 1e-10)
        => Assert.True((a - b).FrobeniusNorm() <= tolerance * Math.Max(1e-300, Math.Max(a.FrobeniusNorm(), b.FrobeniusNorm())), $"{a}{b}");

    private static void Near(double a, double b, double tolerance = 1e-10)
        => Assert.True(Math.Abs(a - b) <= tolerance * Math.Max(1, Math.Max(Math.Abs(a), Math.Abs(b))), $"{a} {b}");

    [Fact]
    public void ValuesPartsAndMaps()
    {
        var space = CanonicalQuadraticSpace.Galilean(4);
        var small = EuclideanQuadraticSpace.Euclidean(3);
        var (a, b) = (BilinearForm.FromMatrix(space, Draw(4, 4)), BilinearForm.FromMatrix(space, Draw(4, 4)));
        var (x, y) = (Draw(4), Draw(4));
        Near(a.Evaluate(x, y), x * (a.GetMatrix() * y));
        Near(a.Transpose().Evaluate(x, y), a.Evaluate(y, x));
        Near(a.EvaluateQuadratic(x), a.SymmetricPart().Evaluate(x, x));
        Near((2 * a - b / 4 + -a).Evaluate(x, y), a.Evaluate(x, y) - b.Evaluate(x, y) / 4);
        Near((a.SymmetricPart() + a.SkewPart()).GetMatrix(), a.GetMatrix());
        Assert.True(a.SymmetricPart().IsSymmetric() && a.SkewPart().IsSkew() && !a.IsSymmetric() && !a.IsSkew());
        Near(BilinearForm.FromMetric(space).Evaluate(x, y), space.InnerProduct(x, y));

        var f = Outermorphism.FromMatrix(small, space, Draw(4, 3));
        var (u, v) = (small.Subspace(Draw(3, 2), 1.5), small.Subspace(Draw(3, 2)));
        Near(a.PullBack(f).Evaluate(x.SubVector(0, 3), y.SubVector(0, 3)), a.Evaluate(f.MapVector(x.SubVector(0, 3)), f.MapVector(y.SubVector(0, 3))));
        Near(a.PullBack(f).EvaluateBlades(u, v), a.EvaluateBlades(f.MapSubspace(u), f.MapSubspace(v)));
        // The metric gives the scalar product with the reverse of one blade.
        Near(BilinearForm.FromMetric(small).EvaluateBlades(u, v), -u.InnerProduct(v));
        Assert.Equal(0, a.EvaluateBlades(space.Subspace(Draw(4, 1)), space.Subspace(Draw(4, 2))));
        Assert.Throws<InvalidOperationException>(() => a.ToOperator());
        Assert.Throws<ArgumentException>(() => BilinearForm.FromMatrix(space, Draw(3, 4)));
    }

    [Fact]
    public void OperatorsAndBivectors()
    {
        var space = WittQuadraticSpace.Witt(3, 1);
        var form = BilinearForm.FromMatrix(space, Draw(4, 4));
        var (f, x, y) = (form.ToOperator(), Draw(4), Draw(4));
        Near(space.InnerProduct(x, f.MapVector(y)), form.Evaluate(x, y));
        Near(BilinearForm.FromOperator(f).GetMatrix(), form.GetMatrix());
        Near(BilinearForm.FromBivector(form.ToBivector()).GetMatrix(), form.SkewPart().GetMatrix());
        Assert.True(form.SymmetricPart().ToOperator().IsSelfAdjoint());
        Near(form.ToQuadraticSpace().InnerProduct(x, y), form.SymmetricPart().Evaluate(x, y));
    }

    [Theory]
    [InlineData(1.0)]
    [InlineData(1e6)]
    public void RankSignatureAndRadical(double scale)
    {
        var space = EuclideanQuadraticSpace.Euclidean(5);
        var units = DenseMatrix.OfDiagonalArray([1, scale, 1 / scale, 1, scale]);
        var p = Draw(5, 5);
        var s = BilinearForm.FromMatrix(space, units * p * DenseMatrix.OfDiagonalArray([2, 1, -3, 0, 0]) * p.Transpose() * units);
        Assert.Equal((2, 1, 2), s.Signature);
        Assert.Equal(3, s.Rank);
        Assert.True(s.IsDegenerate && s.IsIndefinite());
        var n = s.Radical();
        Assert.Equal(2, n.SubspaceDimensions);
        Assert.True((units * s.GetMatrix() * n.GetBasisMatrix()).FrobeniusNorm() < 1e-8 * (units * s.GetMatrix()).FrobeniusNorm());
        var skew = BilinearForm.FromMatrix(space, Draw(5, 5)).SkewPart();
        Assert.Equal(4, skew.Rank);
        Assert.Equal(1, skew.Radical().SubspaceDimensions);
        var positive = BilinearForm.FromMatrix(space, units * Definite(5) * units);
        Assert.True(positive.IsPositiveDefinite() && positive.IsPositiveSemidefinite() && !(-positive).IsPositiveSemidefinite());
        Assert.Equal(0, positive.Radical().SubspaceDimensions);
        Assert.Equal((0, 0, 5), BilinearForm.FromMatrix(space, new DenseMatrix(5, 5)).Signature);
        var (form, u) = (BilinearForm.FromMatrix(space, Draw(5, 5)), space.Subspace(Draw(5, 2)));
        var complement = form.OrthogonalComplement(u);
        Assert.Equal(3, complement.SubspaceDimensions);
        Assert.True(form.EvaluateMany(u.GetBasisMatrix(), complement.GetBasisMatrix()).FrobeniusNorm() < 1e-12);
    }

    [Fact]
    public void PrincipalAxesAndModes()
    {
        var space = SylvesterQuadraticSpace.Sylvester(Definite(4));
        var (k, m) = (BilinearForm.FromMatrix(space, Definite(4)), BilinearForm.FromMatrix(space, Definite(4)));
        foreach (var second in new[] { null, m })
        {
            var axes = k.GetPrincipalAxes(second);
            var (v, n) = (axes.Vectors, second?.GetMatrix() ?? space.GetMetricMatrix());
            Near(v.Transpose() * n * v, DenseMatrix.CreateIdentity(4));
            Near(v.Transpose() * k.GetMatrix() * v, DenseMatrix.OfDiagonalArray(axes.Values.ToArray()));
            Near(axes.ToForm().GetMatrix(), k.GetMatrix());
            Assert.True(axes.Values.Zip(axes.Values.Skip(1)).All(p => p.First <= p.Second));
        }

        Near(BilinearForm.FromMetric(space).EvaluateBlades(k.GetPrincipalAxes().Subspace(1, 2), k.GetPrincipalAxes().Subspace(1, 2)), 1);
        Assert.Throws<InvalidOperationException>(() => BilinearForm.FromMatrix(space, Draw(4, 4)).GetPrincipalAxes());
        Assert.Throws<InvalidOperationException>(() => k.GetPrincipalAxes(-m));
        Assert.Throws<InvalidOperationException>(() => BilinearForm.FromMetric(CanonicalQuadraticSpace.FromSignature(3, 1, 0)).GetPrincipalAxes());
    }

    [Fact]
    public void NearestPositive()
    {
        var space = SylvesterQuadraticSpace.Sylvester(Definite(4));
        var form = BilinearForm.FromMatrix(space, Draw(4, 4));
        var root = space.GetMetricMatrix().Cholesky().Factor.Inverse();
        double Distance(BilinearForm<SylvesterQuadraticSpace> b) => (root * (b.GetMatrix() - form.GetMatrix()) * root.Transpose()).FrobeniusNorm();
        var near = form.NearestPositive();
        Assert.True(near.IsPositiveSemidefinite());
        for (var i = 0; i < 100; i++)
        {
            var a = 0.3 * _random.NextDouble() * Draw(4, 4);
            Assert.True(Distance(BilinearForm.FromMatrix(space, near.GetMatrix() + a + a.Transpose()).NearestPositive()) >= Distance(near) - 1e-12);
        }

        Near(form.NearestPositive(0.5).GetPrincipalAxes().Values[0], 0.5);
        var positive = BilinearForm.FromMatrix(space, Definite(4));
        Near(positive.NearestPositive().GetMatrix(), positive.GetMatrix());
    }
}

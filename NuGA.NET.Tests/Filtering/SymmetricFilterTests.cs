using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.SymmetryOperators.Filtering;
using NuGA.NET.SymmetryOperators.Symmetry;
using Xunit;
using static NuGA.NET.Tests.Filtering.FilterTesting;

namespace NuGA.NET.Tests.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

/// <summary>The filters of the modes of a symmetry against the full filter.</summary>
public class SymmetricFilterTests
{
    public static readonly ISymmetryGroup[] Groups =
    [
        new FiniteMatrixGroup("a ring of 9 channels with 3 states", [SymmetryGroups.TimeShiftMatrix(9).KroneckerProduct(Eye(3))]),
        DihedralSymmetry.OnCopies(5, 2), DualPolarizationSymmetry.SpecialUnitary(3), SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(4),
        new FiniteMatrixGroup("a ring of 3 channels with 4 states", [Eye(4).KroneckerProduct(SymmetryGroups.TimeShiftMatrix(3))]),
        SymmetryGroups.SpecialOrthogonal(4)
    ];

    public static IEnumerable<object[]> Cases => from i in Enumerable.Range(0, Groups.Length)
        from kind in new[] { "finite", "unknown", "exact" }
        select new object[] { i, kind };

    private static RealMatrix Eye(int n) => DenseMatrix.CreateIdentity(n);

    /// <summary>A random system with the symmetry whose measurement space carries the same representation twice.</summary>
    private static (RealMatrix F, RealMatrix H, Covariance Q, Covariance R) MakeSystem(ISymmetryGroup group, Random random)
    {
        var n = group.Dimension;
        RealMatrix Next() => group.Average(random.Matrix(n, n));
        var (f, a, b, q) = (Next(), Next(), Next(), Next());
        var noise = b * b.Transpose();
        var r = Eye(2).KroneckerProduct(Eye(n)) + 0.2 * DenseMatrix.Create(2, 2, 1).KroneckerProduct(noise / noise.L2Norm());

        return (0.97 * f / f.Evd().EigenValues.Max(x => x.Magnitude), a.Stack(b), new Covariance(0.3 * q), r);
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void EveryTypeOfMode(int index, string kind)
    {
        var (group, random) = (Groups[index], new Random(6));
        var n = group.Dimension;
        var (f, h, q, r) = MakeSystem(group, random);
        var start = kind switch { "finite" => new Covariance(group.Average(random.Matrix(n, n))), "unknown" => Covariance.UnknownIn(n), _ => Covariance.Zero(n) };
        var x = random.Vector(n);
        var (full, small) = (new LinearKalmanFilter(x, start), new SymmetricKalmanFilter(group, x, start));
        for (var k = 0; k < 4; k++)
        {
            full.Predict(f, q, x);
            small.Predict(f, q, x);
            var z = random.Vector(2 * n);
            var (a, b) = (full.Update(z, h, r), small.Update(z, h, r));
            Assert.Equal(a.LogLikelihood, b.LogLikelihood, 1e-9 * Math.Abs(a.LogLikelihood));
            Assert.Equal(a.NormalizedInnovationSquared, b.NormalizedInnovationSquared, 1e-9 * a.NormalizedInnovationSquared);
            Assert.Equal(a.DegreesOfFreedom, b.DegreesOfFreedom);
            Near(full.Mean, small.Mean, 1e-10);
            Near(full.Covariance.Matrix, small.Covariance.Matrix, 1e-11);
        }

        foreach (var (a, b) in full.Smooth().Zip(small.Smooth()))
        {
            Near(a.Mean, b.Mean, 1e-9);
            Near(a.Covariance.Matrix, b.Covariance.Matrix, 1e-9);
        }

        var (filters, covariances) = (small.Filters, small.GetModeCovariances());
        Assert.Equal(small.Bases.Count, filters.Count);
        Near(small.Mean, small.Bases.Zip(filters, (v, s) => v * s.Mean).Aggregate((a, b) => a + b), 1e-12);
        Near(small.Covariance.Matrix, small.Bases.Zip(filters, (v, s) => v * s.Covariance.Matrix * v.Transpose()).Aggregate((a, b) => a + b), 1e-12);
        Near(small.Covariance.Matrix, small.Modes.GetOperator(covariances), 1e-12);
        Assert.Equal(small.LogLikelihood, full.LogLikelihood, 1e-9 * Math.Abs(full.LogLikelihood));
    }

    [Theory]
    [InlineData(0)]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void SteadyStateOfEveryMode(int index)
    {
        var (f, h, q, r) = MakeSystem(Groups[index], new Random(7));
        var modes = new ModeDecomposition(Groups[index]);
        var (full, small) = (new FilterStep(f, q, h, r).GetSteadyState(), SymmetricFiltering.GetSteadyState(modes, f, q, h, r));
        Assert.True(full.IsStable && small.IsStable);
        Near(full.Prediction.Matrix, small.Prediction.Matrix, 1e-10);
        Near(full.Estimate.Matrix, small.Estimate.Matrix, 1e-10);
        Near(full.Gain, small.Gain, 1e-10);
        Near(full.ClosedLoop, small.ClosedLoop, 1e-10);
        Assert.True(modes.GetDefect(small.Gain * h) < 1e-12);
        Near(full.Prediction.Matrix, modes.GetOperator(small.Modes.Select(m => m.Prediction!)), 1e-10);
        Near(full.Estimate.Matrix, modes.GetOperator(small.Modes.Select(m => m.Estimate!)), 1e-10);
        Near(full.ClosedLoop, modes.GetOperator(small.Modes.Select(m => m.ClosedLoop)), 1e-10);
    }

    [Fact]
    public void APartlyUnknownStart()
    {
        var group = DihedralSymmetry.OnCopies(4, 2);
        var direction = DenseMatrix.OfArray(new[,] { { 1 }, { 0.5 } }).KroneckerProduct(Eye(4));
        var start = new Covariance(Eye(8), direction);
        var (full, small) = (new LinearKalmanFilter(new DenseVector(8), start), new SymmetricKalmanFilter(group, new DenseVector(8), start));
        var h = DenseMatrix.OfArray(new[,] { { 1, 0.2 } }).KroneckerProduct(Eye(4));
        var (z, r) = (V(1, 2, 0, -1), Covariance.FromVariance(4, 0.1));
        Assert.Equal(full.Update(z, h, r).LogLikelihood, small.Update(z, h, r).LogLikelihood, 1e-12);
        Near(full.Mean, small.Mean, 1e-13);
        Near(full.Covariance.Matrix, small.Covariance.Matrix, 1e-13);
        Assert.Throws<ArgumentException>(() => new SymmetricKalmanFilter(group, new DenseVector(8), new Covariance(Eye(8), direction.SubMatrix(0, 8, 0, 1))));
    }
}

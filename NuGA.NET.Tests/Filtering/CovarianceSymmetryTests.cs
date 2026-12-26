using MathNet.Numerics;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.SymmetryOperators.Filtering;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Symmetry;
using Xunit;
using static NuGA.NET.Tests.Filtering.FilterTesting;

namespace NuGA.NET.Tests.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

/// <summary>Distances, tests and estimates for covariances with a symmetry.</summary>
public class CovarianceSymmetryTests
{
    private static RealMatrix Eye(int n) => DenseMatrix.CreateIdentity(n);

    private static RealMatrix MakeCovariance(int n, Random random)
    {
        var a = random.Matrix(n, n);

        return a * a.Transpose() / n + 0.1 * Eye(n);
    }

    [Fact]
    public void SharesOfAChainOfSymmetries()
    {
        var p = MakeCovariance(6, new Random(1));
        var (small, large) = (SymmetryGroups.CyclicPhaseShift(3), SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(3));
        var shares = CovarianceSymmetry.GetShares(p, small, large);
        Assert.Equal(1, shares.Sum(), 1e-13);
        Assert.Equal((p - small.Average(p)).FrobeniusNorm() / p.FrobeniusNorm(), Math.Sqrt(shares[0]), 1e-13);
        Assert.Equal((p - large.Average(p)).FrobeniusNorm() / p.FrobeniusNorm(), Math.Sqrt(shares[0] + shares[1]), 1e-13);
    }

    [Fact]
    public void Circularity()
    {
        var random = new Random(2);
        var p = MakeCovariance(8, random);
        Assert.All(CovarianceSymmetry.GetCircularityCoefficients(SymmetryGroups.QuarterTurn(4).Average(p)), c => Assert.Equal(0, c, 1e-13));
        Assert.Equal(0.8, CovarianceSymmetry.GetCircularityCoefficients(Covariance.FromDeviations(3, 1)).Single(), 1e-13);
        Assert.Equal(1, CovarianceSymmetry.GetCircularityCoefficients(Covariance.FromDeviations(1, 0)).Single(), 1e-13);
        // A complex change of the coordinates changes nothing.
        var m = SymmetryGroups.QuarterTurn(4).Average(random.Matrix(8, 8));
        foreach (var (a, b) in CovarianceSymmetry.GetCircularityCoefficients(p).Zip(CovarianceSymmetry.GetCircularityCoefficients(m * p * m.Transpose())))
            Assert.Equal(a, b, 1e-10);
    }

    [Fact]
    public void LikelihoodRatio()
    {
        foreach (var (group, conditions) in new (ISymmetryGroup, int)[]
                 {
                     (SymmetryGroups.CyclicChannelShift(4), 7), (SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(3), 18),
                     (DualPolarizationSymmetry.SpecialUnitary(1), 9), (DihedralSymmetry.OnCopies(3, 2), 15)
                 })
        {
            var (n, random, modes) = (group.Dimension, new Random(3), new ModeDecomposition(group));
            var root = group.Average(MakeCovariance(n, random)).Cholesky().Factor;
            double[] Run(int count, int runs, Func<SymmetryTestResult, double> read)
                => Enumerable.Range(0, runs).Select(_ => read(CovarianceSymmetry.Test(random.Matrix(count, n) * root.Transpose(), modes))).ToArray();

            Assert.Equal(conditions, CovarianceSymmetry.Test(random.Matrix(n + 4, n), modes).DegreesOfFreedom);
            // The mean is right for few samples, and the χ² distribution is good for more of them.
            var values = Run(n + 4, 1500, t => t.Statistic);
            var spread = Math.Sqrt(values.Select(v => Math.Pow(v - values.Average(), 2)).Average() / values.Length);
            Assert.InRange((values.Average() - conditions) / spread, -4, 4);
            var p = Run(20 * n, 400, t => t.PValue).Order().ToArray();
            Assert.True(p.Select((x, i) => Math.Abs(x - (i + 0.5) / 400)).Max() < 0.1);
        }
    }

    [Fact]
    public void SimulatedPValuesAndWrongSymmetries()
    {
        var (random, modes) = (new Random(4), new ModeDecomposition(SymmetryGroups.CyclicChannelShift(3)));
        var p = Enumerable.Range(0, 300).Select(_ => CovarianceSymmetry.Test(random.Matrix(5, 3), modes, null, 99, random).PValue).Order().ToArray();
        Assert.True(p.Select((x, i) => Math.Abs(x - (i + 0.5) / 300)).Max() < 0.115);
        var uneven = random.Matrix(200, 3) * DenseMatrix.CreateDiagonal(3, 3, i => i == 2 ? 1.5 : 1);
        Assert.True(CovarianceSymmetry.Test(uneven, modes).PValue < 1e-3);
        Assert.Throws<ArgumentException>(() => CovarianceSymmetry.Test(random.Matrix(3, 3), modes));
    }

    [Fact]
    public void SymmetryReducesTheErrorOfAnEstimate()
    {
        var (random, group) = (new Random(5), SymmetryGroups.Dihedral(6));
        var p = group.Average(MakeCovariance(6, random));
        var (plain, symmetric, root) = (0d, 0d, p.Cholesky().Factor);
        for (var k = 0; k < 300; k++)
        {
            var x = random.Matrix(12, 6) * root.Transpose();
            plain += Math.Pow((x.TransposeThisAndMultiply(x) / 12 - p).FrobeniusNorm(), 2);
            var estimate = CovarianceSymmetry.Estimate(x, group, new DenseVector(6)).Matrix;
            symmetric += Math.Pow((estimate - p).FrobeniusNorm(), 2);
            Near(group.Average(x.TransposeThisAndMultiply(x) / 12), estimate, 1e-12);
        }

        Assert.True(Math.Sqrt(symmetric / plain) < 0.55);
    }

    [Fact]
    public void FiltersWithAveragedNoise()
    {
        var random = new Random(6);
        RealMatrix[] channels = [PhasorVector.CyclicShift(6), DihedralSymmetry.Reversal(6)];
        var measured = new FiniteMatrixGroup("D6", channels);
        var group = new FiniteMatrixGroup("D6 with two states", channels.Select(g => g.KroneckerProduct(Eye(2))));
        var f = group.Average(random.Matrix(12, 12));
        f *= 1.02 / f.Evd().EigenValues.Max(x => x.Magnitude);
        var h = Eye(6).KroneckerProduct(DenseMatrix.OfArray(new[,] { { 1d, 0 } }));
        var (q, r) = (MakeCovariance(12, random), MakeCovariance(6, random));
        q[0, 0] += 4;
        r[0, 0] += 5;
        var report = CovarianceSymmetry.GetAveragedFilterReport(group, measured, new FilterStep(f, q, h, r));
        Near(report.Averaged.Prediction.Matrix, group.Average(report.Actual.Matrix), 1e-11 * report.TotalVariance);
        Assert.Equal(report.Averaged.Prediction.Matrix.Trace(), report.TotalVariance, 1e-9 * report.TotalVariance);
        Assert.InRange(report.Loss, 1e-6, 1);
        Assert.Throws<ArgumentException>(() => CovarianceSymmetry.GetAveragedFilterReport(group, measured, new FilterStep(q, q, h, r)));
    }
}

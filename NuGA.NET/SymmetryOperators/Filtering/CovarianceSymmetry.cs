using MathNet.Numerics;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.SymmetryOperators.Symmetry;
using Complex = System.Numerics.Complex;
using static NuGA.NET.QuadraticSpaces.Filtering.FilterMatrices;

namespace NuGA.NET.SymmetryOperators.Filtering;

using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<Complex>;
using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The likelihood-ratio test of the statement that the distribution of some samples has a symmetry.</summary>
/// <param name="Statistic">
/// Twice the logarithm of the likelihood ratio, scaled so that its mean is right for few samples too.
/// </param>
/// <param name="DegreesOfFreedom">The number of independent conditions that the symmetry puts on a covariance.</param>
/// <param name="PValue">
/// The probability of a value at least as large if the symmetry is true. A small one speaks against the symmetry.
/// </param>
public sealed record SymmetryTestResult(double Statistic, int DegreesOfFreedom, double PValue);

/// <summary>What a filter loses if it uses averaged noise covariances to get a symmetry.</summary>
/// <param name="Averaged">The steady state that the filter with the averaged noise computes.</param>
/// <param name="Optimal">The steady state of the filter with the true noise.</param>
/// <param name="Actual">
/// The covariance of the prediction error that the averaged filter really has with the true noise. Its average over the group is the
/// prediction of <paramref name="Averaged"/>, so the total error that the filter reports is right.
/// </param>
public sealed record AveragedFilterReport(SteadyState Averaged, SteadyState Optimal, Covariance Actual)
{
    /// <summary>The sum of the variances of the prediction error. The averaged filter reports the same number.</summary>
    public double TotalVariance => Actual.Matrix.Trace();

    /// <summary>The relative increase of the sum of the variances against the optimal filter.</summary>
    public double Loss => TotalVariance / Optimal.Prediction.Matrix.Trace() - 1;
}

/// <summary>
/// The symmetry of covariances: distances, a statistical test, estimation from samples, and filters with averaged noise.
/// </summary>
public static class CovarianceSymmetry
{
    /// <summary>The parts of ‖P‖² that the layers of a chain of symmetries explain. Their sum is 1.</summary>
    /// <param name="covariance">The covariance P.</param>
    /// <param name="groups">A chain in which each group contains the one before it.</param>
    /// <returns>
    /// One number more than the chain has groups. The first is the share that breaks even the smallest symmetry. Number i is the share
    /// that has the symmetry i − 1 and breaks the symmetry i. The last one has all symmetries.
    /// </returns>
    public static double[] GetShares(Covariance covariance, params IReadOnlyList<ISymmetryGroup> groups)
    {
        var p = covariance.Matrix;
        RealMatrix[] parts = [p, .. groups.Select(g => g.Average(p)), new DenseMatrix(p.RowCount, p.ColumnCount)];
        var size = LinearAlgebraKernels.FrobeniusInner(p, p);
        if (size == 0) throw new ArgumentException("The covariance is zero.");

        return Enumerable.Range(0, parts.Length - 1).Select(i => parts[i] - parts[i + 1]).Select(d => LinearAlgebraKernels.FrobeniusInner(d, d) / size).ToArray();
    }

    /// <summary>How far an uncertain phasor vector is from a proper one: n numbers between 0 and 1, largest first.</summary>
    /// <remarks>
    /// The covariance belongs to (Re z, Im z) of z in ℂⁿ. If all numbers are zero, the errors of z and e^{iφ}·z have the same
    /// distribution, and a complex filter loses nothing. The number 1 means that some complex combination of z is real.
    /// </remarks>
    public static double[] GetCircularityCoefficients(Covariance covariance)
    {
        var (n, root) = (covariance.Dimension / 2, covariance.IsFinite ? covariance.Root : throw new ArgumentException("The covariance must be finite."));
        if (covariance.Dimension != 2 * n) throw new ArgumentException("The covariance needs an even number of coordinates.");
        if (root.ColumnCount == 0) return new double[n];

        // With whitened z = A·u, the pseudo-covariance A⁻¹·E[z·zᵀ]·A⁻ᵀ has these singular values.
        var z = ComplexMatrix.Build.Dense(n, root.ColumnCount, (i, j) => new Complex(root[i, j], root[n + i, j]));
        var evd = (z * z.ConjugateTranspose()).Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Hermitian);
        var values = evd.EigenValues.Select(x => x.Real).ToArray();
        var used = Enumerable.Range(0, n).Where(i => values[i] > 1e-15 * n * values.Max()).ToArray();
        var white = ComplexMatrix.Build.Dense(used.Length, root.ColumnCount,
            (i, j) => evd.EigenVectors.Column(used[i]).ConjugateDotProduct(z.Column(j)) / Math.Sqrt(values[used[i]]));
        var result = (white * white.Transpose()).Svd(false).S.Select(s => Math.Clamp(s.Real, 0, 1)).OrderDescending();

        return [.. result, .. new double[n - used.Length]];
    }

    private static (RealMatrix Root, int Count) Center(RealMatrix samples, RealVector? mean)
    {
        var count = mean is null ? samples.RowCount - 1 : samples.RowCount;
        if (count < 1) throw new ArgumentException("There are not enough samples.");

        mean ??= samples.ColumnSums() / samples.RowCount;
        if (mean.Count != samples.ColumnCount) throw new ArgumentException("The mean needs one number for each coordinate.");

        return (DenseMatrix.Create(samples.ColumnCount, samples.RowCount, (i, j) => (samples[j, i] - mean[i]) / Math.Sqrt(count)), count);
    }

    /// <summary>The most likely covariance with a symmetry for normal samples.</summary>
    /// <remarks>The symmetry reduces the error, so that fewer samples suffice.</remarks>
    /// <param name="samples">The samples as rows.</param>
    /// <param name="group">The symmetry.</param>
    /// <param name="mean">The mean, or null to use the one of the samples.</param>
    public static Covariance Estimate(RealMatrix samples, ISymmetryGroup group, RealVector? mean = null)
        => SymmetricFiltering.Average(new Covariance(Center(samples, mean).Root), group);

    /// <summary>Tests if the covariance of normal samples commutes with a group.</summary>
    /// <remarks>
    /// The p-value uses the χ² distribution. With simulations it comes from this number of random data sets, which is exact also for few
    /// samples, because the statistic has the same distribution for every covariance with the symmetry.
    /// </remarks>
    /// <param name="samples">The samples as rows. There must be more of them than coordinates.</param>
    /// <param name="modes">The modes of the symmetry.</param>
    /// <param name="mean">The mean, or null to use the one of the samples.</param>
    /// <param name="simulations">The number of random data sets, or zero for the χ² distribution.</param>
    /// <param name="random">The source of the random data sets.</param>
    public static SymmetryTestResult Test(
        RealMatrix samples, ModeDecomposition modes, RealVector? mean = null, int simulations = 0, Random? random = null)
    {
        var n = modes.Group.Dimension;
        if (samples.ColumnCount != n) throw new ArgumentException("The samples need the dimension of the space of the group.");

        var (root, count) = Center(samples, mean);
        if (count < n) throw new ArgumentException("The test needs more samples than coordinates.");

        // The number of real parameters of a self-adjoint block is m + d·m·(m − 1)/2.
        var dof = n * (n + 1) / 2 - modes.Modes.Sum(m => m.Multiplicity + (int)m.Type * m.Multiplicity * (m.Multiplicity - 1) / 2);
        if (dof == 0) return new SymmetryTestResult(0, 0, 1);

        // The mean of the logarithm of the determinant of a Wishart matrix is known. This makes the mean of the statistic exact.
        var expected = count * (modes.Modes.Sum(m => m.IrrepDimension * GetMeanLogDeterminant(m.Multiplicity, count * m.Repetitions, (int)m.Type))
                                - GetMeanLogDeterminant(n, count, 1));
        double GetStatistic(RealMatrix x)
        {
            var s = x.TransposeAndMultiply(x);

            return count * (GetLogDeterminant(modes.Group.Average(s)) - GetLogDeterminant(s)) * dof / expected;
        }

        var value = GetStatistic(root);
        if (simulations == 0) return new SymmetryTestResult(value, dof, SpecialFunctions.GammaUpperRegularized(0.5 * dof, 0.5 * Math.Max(value, 0)));

        random ??= new Random(0);
        var larger = Enumerable.Range(0, simulations)
            .Count(_ => GetStatistic(DenseMatrix.Create(n, count, (_, _) => MathNet.Numerics.Distributions.Normal.Sample(random, 0, 1 / Math.Sqrt(count)))) >= value);

        return new SymmetryTestResult(value, dof, (1.0 + larger) / (simulations + 1));
    }

    private static double GetLogDeterminant(RealMatrix a) => 2 * a.Cholesky().Factor.Diagonal().Sum(Math.Log);

    /// <summary>
    /// The mean of log det of the sample covariance of <paramref name="count"/> vectors with m entries in ℝ, ℂ or ℍ of the variance 1.
    /// </summary>
    private static double GetMeanLogDeterminant(int m, int count, int d)
        => Enumerable.Range(0, m).Sum(j => SpecialFunctions.DiGamma(0.5 * d * (count - j))) - m * Math.Log(0.5 * d * count);

    /// <summary>Compares the filter with averaged noise covariances with the best one.</summary>
    /// <param name="group">The symmetry of the state. The matrix F must commute with it.</param>
    /// <param name="measurementGroup">
    /// The symmetry of the measurement, with the generators in the same order. H must turn the action on the states into this one.
    /// </param>
    /// <param name="step">The system. Only its noise can break the symmetry.</param>
    /// <exception cref="ArgumentException">F or H does not have the symmetry, or the filter has no stable steady state.</exception>
    public static AveragedFilterReport GetAveragedFilterReport(ISymmetryGroup group, ISymmetryGroup measurementGroup, FilterStep step)
    {
        var (f, h) = (step.Matrix, step.MeasurementMatrix);
        if (group.Generators.Count != measurementGroup.Generators.Count) throw new ArgumentException("The two groups need the same number of generators.");
        if (group.Dimension != f.RowCount || measurementGroup.Dimension != h.RowCount) throw new ArgumentException("The groups need the dimensions of the system.");
        foreach (var (g, k) in group.Generators.Zip(measurementGroup.Generators))
            if (GetMax(f * g - g * f) > 1e-9 * GetMax(f) || GetMax(h * g - k * h) > 1e-9 * GetMax(h))
                throw new ArgumentException("F or H does not have the symmetry.");

        var averaged = new FilterStep(f, SymmetricFiltering.Average(step.Noise, group), h, SymmetricFiltering.Average(step.MeasurementNoise, measurementGroup))
            .GetSteadyState();
        var optimal = step.GetSteadyState();
        if (!averaged.IsStable || !optimal.IsStable) throw new ArgumentException("The filter has no stable steady state.");

        return new AveragedFilterReport(averaged, optimal,
            FilterStep.Accumulate(averaged.ClosedLoop, Beside(step.Noise.Root, Times(f * averaged.Gain, step.MeasurementNoise.Root))));

        static double GetMax(RealMatrix a) => a.Enumerate().Max(Math.Abs);
    }
}

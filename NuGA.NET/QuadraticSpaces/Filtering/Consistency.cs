using MathNet.Numerics.Distributions;

namespace NuGA.NET.QuadraticSpaces.Filtering;

/// <summary>The test of normalised squared errors against the χ² distribution.</summary>
/// <param name="Mean">
/// The mean of the normalised squares divided by the degrees of freedom. A correct filter has a value near 1, and a filter that
/// trusts its estimate too much has a larger one.
/// </param>
/// <param name="Lower">The lower limit for the mean of a correct filter.</param>
/// <param name="Upper">The upper limit for the mean of a correct filter.</param>
/// <param name="PValue">The probability that a correct filter has a mean at least as far from the centre of the distribution.</param>
public sealed record ConsistencyResult(double Mean, double Lower, double Upper, double PValue)
{
    /// <summary>True if the mean is between the limits.</summary>
    public bool IsConsistent => Lower <= Mean && Mean <= Upper;
}

/// <summary>The normalised squared errors of many runs.</summary>
/// <param name="NormalizedErrors">One array for each run, with one number for each time.</param>
/// <param name="DegreesOfFreedom">The number of coordinates of the state.</param>
public sealed record SimulationResult(double[][] NormalizedErrors, int DegreesOfFreedom)
{
    /// <summary>The test of the estimates of all runs at one time.</summary>
    public ConsistencyResult At(int time, double probability = 0.95)
        => Consistency.Check(NormalizedErrors.Select(r => r[time]), DegreesOfFreedom, probability);

    /// <summary>The mean normalised square at each time, divided by the degrees of freedom.</summary>
    public double[] Means => Enumerable.Range(0, NormalizedErrors[0].Length)
        .Select(t => NormalizedErrors.Average(r => r[t]) / DegreesOfFreedom).ToArray();
}

/// <summary>Tests that tell whether the covariance of a filter agrees with its errors.</summary>
public static class Consistency
{
    /// <summary>The number that a sample of the χ² distribution does not exceed with a probability.</summary>
    public static double GetChiSquaredQuantile(double probability, int degreesOfFreedom)
    {
        if (!(probability >= 0 && probability < 1)) throw new ArgumentOutOfRangeException(nameof(probability));

        return probability == 0 ? 0 : 2 * Gamma.InvCDF(0.5 * degreesOfFreedom, 1, probability);
    }

    /// <summary>The test of independent normalised squares that all have the same degrees of freedom.</summary>
    /// <remarks>
    /// The squares are normalised estimation errors of different runs, or normalised innovations, also of the same run. The errors
    /// of one run at different times depend on each other, so they need <see cref="Simulate"/>, which tests each time alone.
    /// </remarks>
    public static ConsistencyResult Check(IEnumerable<double> normalizedSquares, int degreesOfFreedom, double probability = 0.95)
        => Check(normalizedSquares.Select(x => (x, degreesOfFreedom)), probability);

    /// <summary>The test of independent normalised squares with their degrees of freedom.</summary>
    public static ConsistencyResult Check(IEnumerable<(double Square, int DegreesOfFreedom)> normalizedSquares, double probability = 0.95)
    {
        var (sum, total) = (0d, 0);
        foreach (var (square, k) in normalizedSquares) (sum, total) = (sum + square, total + k);
        if (total == 0) throw new ArgumentException("The test needs at least one degree of freedom.");

        var side = 0.5 * (1 - probability);
        var below = double.IsFinite(sum) ? ChiSquared.CDF(total, sum) : 1;

        return new ConsistencyResult(sum / total, GetChiSquaredQuantile(side, total) / total,
            GetChiSquaredQuantile(1 - side, total) / total, 2 * Math.Min(below, 1 - below));
    }

    /// <summary>Runs a filter many times with random data.</summary>
    /// <param name="run">
    /// Makes the true states and the measurements, runs the filter, and returns the estimate and the true state for each time that
    /// should be tested. It runs in several threads, so it must not change shared objects.
    /// </param>
    /// <param name="count">The number of runs.</param>
    /// <param name="seed">The seed of the random numbers.</param>
    public static SimulationResult Simulate<TValue, TTangent>(
        Func<Random, IEnumerable<(Gaussian<TValue, TTangent> Estimate, TValue Truth)>> run, int count, int seed = 0)
    {
        var rows = new double[count][];
        var dimension = 0;
        Parallel.For(0, count, k =>
        {
            var pairs = run(new Random(HashCode(seed, k))).ToArray();
            rows[k] = pairs.Select(p => p.Estimate.GetNormalizedErrorSquared(p.Truth)).ToArray();
            if (k == 0) dimension = pairs[0].Estimate.Dimension;
        });

        return new SimulationResult(rows, dimension);
    }

    private static int HashCode(int seed, int k) => unchecked((seed * 486187739 + k) * 16777619);
}

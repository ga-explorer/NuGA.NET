using System.Collections.Concurrent;
using MathNet.Numerics;
using MathNet.Numerics.LinearAlgebra.Double;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>A distribution of the measurement errors with heavier tails than the normal one.</summary>
/// <remarks>
/// The numbers of a measurement form groups, such as the coordinates of one point. For a group of m numbers with the residual v and the
/// noise R, s = vᵀ·R⁻¹·v is the squared distance in standard deviations. The update looks for the state with the largest probability, and
/// it uses R/w instead of R, with a weight w(s) that is small for a distant group. A gate keeps or drops a measurement. A loss lowers its
/// influence gradually.
/// </remarks>
public abstract class RobustLoss
{
    /// <summary>The weight w(s) of a group.</summary>
    /// <param name="square">The squared distance s.</param>
    /// <param name="size">The number m of measured numbers in the group.</param>
    public abstract double GetWeight(double square, int size);

    /// <summary>The loss ρ(s), which is s for normal errors. Its derivative is the weight.</summary>
    public abstract double GetCost(double square, int size);

    /// <summary>The logarithm of the density of the residual in units of its standard deviations.</summary>
    public abstract double GetLogDensity(double square, int size);

    /// <summary>The mean of w·s/m for errors that agree with R. The estimation of R divides by it.</summary>
    public virtual double GetMeanShare(int size) => 1;

    internal double[] GetWeights(double[] squares, int[] sizes) => squares.Zip(sizes, GetWeight).ToArray();

    /// <summary>The sum of the losses of all groups.</summary>
    internal double GetTotal(double[] squares, int[] sizes) => squares.Zip(sizes, GetCost).Sum();

    /// <summary>The difference between the logarithm of the density and the one of normal errors with the noise R/w.</summary>
    internal double GetCorrection(double[] squares, double[] weights, int[] sizes)
    {
        var sum = 0d;
        for (var i = 0; i < squares.Length; i++)
            sum += GetLogDensity(squares[i], sizes[i]) + 0.5 * weights[i] * squares[i] + 0.5 * sizes[i] * Math.Log(2 * Math.PI / weights[i]);

        return sum;
    }
}

/// <summary>
/// Normal errors up to a distance of some standard deviations, the threshold. A more distant group pulls with a constant force.
/// </summary>
/// <remarks>
/// There is one best state for a linear model. Without a threshold, 17.9 % of the correct groups are beyond it. For a single number, this
/// is the common threshold 1.345, which loses 5 % of the accuracy if all errors are normal.
/// </remarks>
public sealed class HuberLoss : RobustLoss
{
    /// <summary>The probability that one normal number is within 1.345 standard deviations.</summary>
    private const double Probability = 0.8213747654313257;

    private static readonly ConcurrentDictionary<int, double> Defaults = new();

    /// <summary>A loss with a threshold, or null for the default one of each group size.</summary>
    public HuberLoss(double? threshold = null)
    {
        if (threshold is { } k && !(k > 0)) throw new ArgumentOutOfRangeException(nameof(threshold), "The threshold must be positive.");

        Threshold = threshold;
    }

    /// <summary>The threshold, or null for the default one of each group size.</summary>
    public double? Threshold { get; }

    /// <summary>The threshold for a group with this number of measured numbers.</summary>
    public double GetThreshold(int size)
        => Threshold ?? Defaults.GetOrAdd(size, n => Math.Sqrt(Consistency.GetChiSquaredQuantile(Probability, n)));

    /// <inheritdoc />
    public override double GetWeight(double square, int size)
    {
        var k = GetThreshold(size);

        return square <= k * k ? 1 : k / Math.Sqrt(square);
    }

    /// <inheritdoc />
    public override double GetCost(double square, int size)
    {
        var k = GetThreshold(size);

        return square <= k * k ? square : 2 * k * Math.Sqrt(square) - k * k;
    }

    /// <inheritdoc />
    public override double GetLogDensity(double square, int size)
    {
        // The integral of exp(−ρ/2) inside and outside of the threshold. The second one is an incomplete gamma function.
        var k = GetThreshold(size);
        var (term, sum) = (1d, 1d);
        for (var j = 1; j < size; j++) sum += term *= k * k / j;
        var outside = Math.Log(2 * sum) + 0.5 * size * Math.Log(Math.PI) - SpecialFunctions.GammaLn(0.5 * size) + SpecialFunctions.GammaLn(size)
            - 0.5 * k * k - size * Math.Log(k);
        var inside = 0.5 * size * Math.Log(2 * Math.PI) + Math.Log(SpecialFunctions.GammaLowerRegularized(0.5 * size, 0.5 * k * k));
        var larger = Math.Max(inside, outside);

        return -0.5 * GetCost(square, size) - larger - Math.Log(Math.Exp(inside - larger) + Math.Exp(outside - larger));
    }

    /// <inheritdoc />
    public override double GetMeanShare(int size)
    {
        var k = GetThreshold(size);
        var beyond = Math.Exp(SpecialFunctions.GammaLn(0.5 * (size + 1)) - SpecialFunctions.GammaLn(0.5 * size)) * Math.Sqrt(2) * k / size;

        return SpecialFunctions.GammaLowerRegularized(0.5 * size + 1, 0.5 * k * k)
            + beyond * SpecialFunctions.GammaUpperRegularized(0.5 * (size + 1), 0.5 * k * k);
    }

    /// <inheritdoc />
    public override string ToString() => $"HuberLoss({Threshold})";
}

/// <summary>Errors with Student's t distribution. A very distant group has almost no influence.</summary>
/// <remarks>
/// R is the scale matrix of the distribution. The covariance of the errors is larger by the factor ν/(ν − 2). There can be more than one
/// best state, and the update finds the one near the prediction.
/// </remarks>
public sealed class StudentTLoss : RobustLoss
{
    /// <summary>A loss with ν degrees of freedom. A small number means heavy tails, and a very large one gives the normal distribution.</summary>
    public StudentTLoss(double degreesOfFreedom = 4)
    {
        if (!(degreesOfFreedom > 0))
            throw new ArgumentOutOfRangeException(nameof(degreesOfFreedom), "The degrees of freedom must be positive.");

        DegreesOfFreedom = degreesOfFreedom;
    }

    /// <summary>The number ν.</summary>
    public double DegreesOfFreedom { get; }

    /// <inheritdoc />
    public override double GetWeight(double square, int size) => (DegreesOfFreedom + size) / (DegreesOfFreedom + square);

    /// <inheritdoc />
    public override double GetCost(double square, int size) => (DegreesOfFreedom + size) * SpecialFunctions.Log1p(square / DegreesOfFreedom);

    /// <inheritdoc />
    public override double GetLogDensity(double square, int size)
        => SpecialFunctions.GammaLn(0.5 * (DegreesOfFreedom + size)) - SpecialFunctions.GammaLn(0.5 * DegreesOfFreedom)
            - 0.5 * size * Math.Log(DegreesOfFreedom * Math.PI) - 0.5 * GetCost(square, size);

    /// <inheritdoc />
    public override string ToString() => $"StudentTLoss({DegreesOfFreedom})";
}

/// <summary>The units of the residuals of each group. The errors of different groups must be independent.</summary>
internal sealed class GroupWhitening
{
    private readonly RealMatrix[] _factors;

    public GroupWhitening(Covariance noise, IReadOnlyList<int>? groups)
    {
        var n = noise.Dimension;
        if (groups is not null && groups.Count != n) throw new ArgumentException("Each measured number needs a group.");

        Rows = groups is null ? [Enumerable.Range(0, n).ToArray()]
            : Enumerable.Range(0, n).GroupBy(i => groups[i]).OrderBy(g => g.Key).Select(g => g.ToArray()).ToArray();
        Sizes = Rows.Select(r => r.Length).ToArray();
        if (Rows.Length > 1)
        {
            var p = noise.Matrix;
            for (var i = 0; i < n; i++)
                for (var j = 0; j < i; j++)
                    if (groups![i] != groups[j] && Math.Abs(p[i, j]) > 1e-10 * Math.Sqrt(p[i, i] * p[j, j]))
                        throw new ArgumentException("The errors of different groups must be independent.");
        }

        try
        {
            _factors = Rows.Select(r => noise.Rows(r).GetWhitening()).ToArray();
        }
        catch (InvalidOperationException e)
        {
            throw new ArgumentException("A robust loss needs a noise without exact directions.", e);
        }
    }

    /// <summary>The indices of the numbers of each group.</summary>
    public int[][] Rows { get; }

    public int[] Sizes { get; }

    /// <summary>The squared distance s of each group.</summary>
    public double[] GetSquares(RealVector residual) => Rows.Select((r, k) =>
    {
        var y = _factors[k] * DenseVector.Create(r.Length, i => residual[r[i]]);

        return y.DotProduct(y);
    }).ToArray();

    /// <summary>The noise R/w.</summary>
    public Covariance Divide(Covariance noise, double[] weights)
    {
        var factors = new double[noise.Dimension];
        for (var k = 0; k < Rows.Length; k++)
            foreach (var i in Rows[k]) factors[i] = 1 / Math.Sqrt(weights[k]);

        return noise.ScaleRows(factors);
    }

    /// <summary>The group of each number if a fixed number of them in a row belongs together, or null for a single group.</summary>
    public static int[]? GetLabels(int count, int? size) => size is not { } n ? null
        : n < 1 || count % n != 0 ? throw new ArgumentException("The size of the groups must divide the number of values.")
        : Enumerable.Range(0, count).Select(i => i / n).ToArray();
}

/// <summary>The conditioning with the noise R/w at the weights that agree with the solution.</summary>
internal sealed record RobustSolution(
    Conditioning Conditioning, Covariance Noise, double[] Weights, double[] Squares, RobustLoss Loss, GroupWhitening Units, bool IsConverged)
{
    /// <summary>What the loss adds to the logarithm of the likelihood.</summary>
    public double Correction => Loss.GetCorrection(Squares, Weights, Units.Sizes);

    /// <summary>Repeats the solution with new weights until they do not change. Each step reduces the cost.</summary>
    /// <remarks>With a residual that is already known from later measurements, the weights are the ones that belong to it.</remarks>
    public static RobustSolution Find(
        Func<Covariance, Conditioning> create, RealVector innovation, Covariance noise, RobustLoss loss, IReadOnlyList<int>? groups, bool isFinite,
        RealVector? residual = null)
    {
        var units = new GroupWhitening(noise, groups);
        if (residual is not null)
        {
            var known = units.GetSquares(residual);
            var fixedWeights = loss.GetWeights(known, units.Sizes);
            var used = units.Divide(noise, fixedWeights);

            return new RobustSolution(create(used), used, fixedWeights, known, loss, units, true);
        }

        // With unknown directions the innovation says nothing yet, so all groups start with the same weight.
        var weights = isFinite ? loss.GetWeights(units.GetSquares(innovation), units.Sizes) : Enumerable.Repeat(1d, units.Sizes.Length).ToArray();
        for (var iteration = 1;; iteration++)
        {
            var r = units.Divide(noise, weights);
            var c = create(r);
            // The expected error of the measurement, R·S⁻¹·e.
            var y = c.Whiten(innovation, innovation.PointwiseAbs());
            RealVector rest = c.Rank == 0 ? new DenseVector(innovation.Count)
                : r.Root * r.Root.TransposeThisAndMultiply(c.GetWhiteningMatrix().TransposeThisAndMultiply(y));
            var squares = units.GetSquares(rest);
            var next = loss.GetWeights(squares, units.Sizes);
            var change = next.Zip(weights, (a, b) => Math.Abs(a - b) / Math.Max(a, b)).Max();
            if (change <= 1e-11 || iteration == 500) return new RobustSolution(c, r, weights, squares, loss, units, change <= 1e-11);

            weights = next;
        }
    }
}

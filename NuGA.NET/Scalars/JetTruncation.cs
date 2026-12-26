using System.Collections.Concurrent;
using System.Numerics;

namespace NuGA.NET.Scalars;

/// <summary>
/// Which derivatives a jet stores, and how the coefficients of two jets combine in a product. The coefficients belong to
/// a truncated power series, and coefficient 0 is the value. Two jets can be combined if they use the same truncation.
/// </summary>
public sealed class JetTruncation
{
    /// <summary>The highest order of <see cref="Taylor"/>. Factorials beyond it are not exact.</summary>
    public const int MaxTaylorOrder = 18;

    private static readonly ConcurrentDictionary<(int Kind, int Count), JetTruncation> Cache = new();

    /// <summary>The coefficients of 1, t, …, t^order: the value and the higher derivatives along one direction.</summary>
    /// <param name="order">The highest order, from 0 to <see cref="MaxTaylorOrder"/>.</param>
    public static JetTruncation Taylor(int order)
    {
        if (order is < 0 or > MaxTaylorOrder)
            throw new ArgumentOutOfRangeException(nameof(order), $"The order must be between 0 and {MaxTaylorOrder}.");

        return Cache.GetOrAdd((0, order), _ =>
        {
            var factors = new double[order + 1];
            factors[0] = 1;
            for (var k = 1; k <= order; k++) factors[k] = factors[k - 1] * k;

            return new JetTruncation(
                Enumerable.Range(0, order + 1).ToArray(),
                Enumerable.Range(0, order + 1).Select(k => Enumerable.Range(0, k + 1).Select(i => (i, k - i)).ToArray()).ToArray(),
                factors);
        });
    }

    /// <summary>The value and the first derivatives along several directions at once.</summary>
    /// <param name="count">The number of directions.</param>
    public static JetTruncation Directions(int count)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(count);

        return Cache.GetOrAdd((1, count), _ => new JetTruncation(
            Enumerable.Range(0, count + 1).Select(k => k == 0 ? 0 : 1).ToArray(),
            Enumerable.Range(0, count + 1).Select(k => k == 0 ? new[] { (0, 0) } : [(0, k), (k, 0)]).ToArray(),
            Enumerable.Repeat(1d, count + 1).ToArray()));
    }

    /// <summary>
    /// The coefficients of every product of different t_1, …, t_count, where t_i² = 0. The index of a coefficient is a
    /// bit mask, and the last coefficient is the mixed derivative along all directions.
    /// </summary>
    /// <param name="count">The number of directions, at most 12.</param>
    public static JetTruncation Multilinear(int count)
    {
        if (count is < 0 or > 12)
            throw new ArgumentOutOfRangeException(nameof(count), "The number of directions must be between 0 and 12.");

        return Cache.GetOrAdd((2, count), _ =>
        {
            var size = 1 << count;

            return new JetTruncation(
                Enumerable.Range(0, size).Select(k => BitOperations.PopCount((uint)k)).ToArray(),
                Enumerable.Range(0, size)
                    .Select(k => Enumerable.Range(0, k + 1).Where(i => (i & k) == i).Select(i => (i, k ^ i)).ToArray())
                    .ToArray(),
                Enumerable.Repeat(1d, size).ToArray());
        });
    }

    private JetTruncation(int[] degrees, (int, int)[][] pairs, double[] factors)
    {
        Degrees = degrees;
        Pairs = pairs;
        Factors = factors;
        Order = degrees.Max();
    }

    /// <summary>The total degree of each coefficient.</summary>
    public IReadOnlyList<int> Degrees { get; }

    /// <summary>For each coefficient of a product, the pairs of coefficients of the factors that contribute to it.</summary>
    internal (int First, int Second)[][] Pairs { get; }

    /// <summary>The factor from each coefficient to its derivative.</summary>
    public IReadOnlyList<double> Factors { get; }

    /// <summary>The number of coefficients, with the value.</summary>
    public int Size => Pairs.Length;

    /// <summary>The highest total degree.</summary>
    public int Order { get; }
}

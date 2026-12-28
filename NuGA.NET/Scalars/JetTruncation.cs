using System.Collections.Concurrent;
using System.Numerics;

namespace NuGA.NET.Scalars;

/// <summary>
/// Which derivatives a jet stores, and how the coefficients of two jets combine in a product. The coefficients belong to
/// a truncated power series, and coefficient 0 is the value. Two jets can be combined if they use the same truncation, or if one
/// truncation is a <see cref="Product"/> that begins with the other.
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

    private static readonly ConcurrentDictionary<(JetTruncation Outer, JetTruncation Inner), JetTruncation> Products = new();

    /// <summary>
    /// Series in the variables of <paramref name="inner"/>, whose coefficients are series in the variables of
    /// <paramref name="outer"/>. A derivative of a function that contains a derivative needs it. Coefficient
    /// i·inner.Size + j belongs to coefficient i of the outer and j of the inner series.
    /// </summary>
    public static JetTruncation Product(JetTruncation outer, JetTruncation inner)
    {
        var m = inner.Size;
        if ((long)outer.Size * m > 1 << 14)
            throw new ArgumentException("The nested derivatives need too many coefficients.");

        return Products.GetOrAdd((outer, inner), _ => new JetTruncation(
            outer.Degrees.SelectMany(a => inner.Degrees.Select(b => a + b)).ToArray(),
            outer.Pairs.SelectMany(p => inner.Pairs.Select(q => p
                .SelectMany(x => q.Select(y => (x.First * m + y.First, x.Second * m + y.Second))).ToArray())).ToArray(),
            outer.Factors.SelectMany(a => inner.Factors.Select(b => a * b)).ToArray(), outer, inner));
    }

    /// <summary>
    /// The distance in another truncation between the coefficients of this one, or 0 if the other one is not a product that
    /// begins with it. It is 1 for the same truncation.
    /// </summary>
    internal int StrideIn(JetTruncation other)
    {
        var stride = 1;
        while (!ReferenceEquals(other, this))
        {
            if (other.Outer is null) return 0;
            stride *= other.Inner!.Size;
            other = other.Outer;
        }

        return stride;
    }

    /// <summary>The larger of two truncations, which must begin with the smaller one.</summary>
    internal static JetTruncation Common(JetTruncation a, JetTruncation b)
    {
        if (b.StrideIn(a) > 0) return a;
        if (a.StrideIn(b) > 0) return b;

        throw new ArgumentException("The jets have different truncations.");
    }

    private JetTruncation(int[] degrees, (int, int)[][] pairs, double[] factors, JetTruncation? outer = null, JetTruncation? inner = null)
    {
        Outer = outer;
        Inner = inner;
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

    /// <summary>The outer factor of a <see cref="Product"/>, or null.</summary>
    public JetTruncation? Outer { get; }

    /// <summary>The inner factor of a <see cref="Product"/>, or null.</summary>
    public JetTruncation? Inner { get; }

    /// <summary>The number of coefficients, with the value.</summary>
    public int Size => Pairs.Length;

    /// <summary>The highest total degree.</summary>
    public int Order { get; }
}

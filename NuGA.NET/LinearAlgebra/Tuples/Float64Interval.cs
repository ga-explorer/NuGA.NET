using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

// ReSharper disable CompareOfFloatsByEqualityOperator

namespace NuGA.NET.LinearAlgebra.Tuples;

/// <summary>
/// Represents a real interval
/// </summary>
public readonly record struct Float64Interval :
    IPair<double>,
    IAlgebraicElement
{
    /// <summary>
    /// The empty interval
    /// </summary>
    public static Float64Interval EmptyInterval { get; }
        = new Float64Interval(
            0d,
            0d,
            true,
            true
        );

    /// <summary>
    /// The full real interval from -Infinity to +Infinity
    /// </summary>
    public static Float64Interval FullInterval { get; }
        = new Float64Interval(
            double.NegativeInfinity,
            double.PositiveInfinity,
            true,
            true
        );

    /// <summary>
    /// Create an interval
    /// </summary>
    /// <param name="minValue">The min value.</param>
    /// <param name="maxValue">The max value.</param>
    /// <param name="excludeMinValue">The exclude min value.</param>
    /// <param name="excludeMaxValue">The exclude max value.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float64Interval Create(double minValue, double maxValue, bool excludeMinValue = false, bool excludeMaxValue = false)
    {
        return new Float64Interval(
            minValue,
            maxValue,
            excludeMinValue,
            excludeMaxValue
        );
    }

    /// <summary>
    /// Create an interval (-Infinity, maxValue)
    /// </summary>
    /// <param name="maxValue">The max value.</param>
    /// <param name="excludeMaxValue">The exclude max value.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float64Interval CreateFromInfinity(double maxValue, bool excludeMaxValue = false)
    {
        return new Float64Interval(
            double.NegativeInfinity,
            maxValue,
            true,
            excludeMaxValue
        );
    }

    /// <summary>
    /// Create an interval (minValue, +Infinity)
    /// </summary>
    /// <param name="minValue">The min value.</param>
    /// <param name="excludeMinValue">The exclude min value.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float64Interval CreateToInfinity(double minValue, bool excludeMinValue = false)
    {
        return new Float64Interval(
            minValue,
            double.PositiveInfinity,
            excludeMinValue,
            true
        );
    }


    /// <summary>
    /// Gets a value indicating whether exclude min value.
    /// </summary>
    public bool ExcludeMinValue { get; }

    /// <summary>
    /// Gets a value indicating whether exclude max value.
    /// </summary>
    public bool ExcludeMaxValue { get; }

    /// <summary>
    /// Gets the min value.
    /// </summary>
    public double MinValue { get; }

    /// <summary>
    /// Gets the max value.
    /// </summary>
    public double MaxValue { get; }

    /// <summary>
    /// Gets the first item.
    /// </summary>
    public double Item1 => MinValue;

    /// <summary>
    /// Gets the second item.
    /// </summary>
    public double Item2 => MaxValue;

    /// <summary>
    /// Gets the length.
    /// </summary>
    public double Length
        => Math.Max(0, MaxValue - MinValue);

    /// <summary>
    /// Gets a value indicating whether this object is full interval.
    /// </summary>
    public bool IsFullInterval
        => double.IsNegativeInfinity(MinValue) &&
           double.IsPositiveInfinity(MaxValue);

    /// <summary>
    /// Gets a value indicating whether this object is empty interval.
    /// </summary>
    public bool IsEmptyInterval
        => MinValue > MaxValue || MinValue == MaxValue && (ExcludeMinValue || ExcludeMaxValue);


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private Float64Interval(double minValue, double maxValue, bool excludeMinValue = false, bool excludeMaxValue = false)
    {
        // The canonical empty interval: a single point with both ends excluded
        // (this is what IsEmptyInterval detects)
        if (minValue == maxValue && (excludeMinValue || excludeMaxValue))
        {
            MinValue = minValue;
            MaxValue = maxValue;
            ExcludeMinValue = true;
            ExcludeMaxValue = true;

            return;
        }

        // A reversed range is an error, not an empty interval. Previously it
        // was silently rewritten (only MinValue was assigned, MaxValue and the
        // exclusion flags kept their defaults), so e.g. Create(-5, -2) became
        // the valid-looking interval [-2, 0], and even the EmptyInterval
        // sentinel ended up as the closed interval [0, 0] containing 0.
        if (minValue > maxValue)
            throw new ArgumentOutOfRangeException(nameof(minValue), "Invalid interval: minValue must be <= maxValue");

        ExcludeMinValue = double.IsFinite(minValue) && excludeMinValue;
        ExcludeMaxValue = double.IsFinite(maxValue) && excludeMaxValue;

        MinValue = minValue;
        MaxValue = maxValue;

        IsValid();
    }


    /// <summary>
    /// Determines whether this object contains the given element.
    /// </summary>
    /// <param name="value">The value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Contains(double value)
    {
        Debug.Assert(!double.IsNaN(value));

        return double.IsFinite(value) &&
               (ExcludeMinValue ? value > MinValue : value >= MinValue) &&
               (ExcludeMaxValue ? value < MaxValue : value <= MaxValue);
    }

    /// <summary>
    /// Computes the intersect.
    /// </summary>
    /// <param name="interval2">The second interval.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Interval Intersect(Float64Interval interval2)
    {
        if (IsEmptyInterval || interval2.IsEmptyInterval)
            return EmptyInterval;

        // The larger lower end and the smaller upper end. If two ends are equal, the
        // intersection excludes that end when either interval excludes it.
        var minValue = Math.Max(MinValue, interval2.MinValue);
        var maxValue = Math.Min(MaxValue, interval2.MaxValue);

        var excludeMinValue =
            MinValue == minValue && ExcludeMinValue ||
            interval2.MinValue == minValue && interval2.ExcludeMinValue;

        var excludeMaxValue =
            MaxValue == maxValue && ExcludeMaxValue ||
            interval2.MaxValue == maxValue && interval2.ExcludeMaxValue;

        return minValue > maxValue || minValue == maxValue && (excludeMinValue || excludeMaxValue)
            ? EmptyInterval
            : new Float64Interval(minValue, maxValue, excludeMinValue, excludeMaxValue);
    }

    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return MinValue.IsValid() && MaxValue.IsValid();
    }
}
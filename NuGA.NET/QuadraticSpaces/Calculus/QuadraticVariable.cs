using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Scalars;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>A derivative from differences, with an estimate of its absolute error.</summary>
public readonly record struct DifferenceResult<T>(T Value, double Error);

/// <summary>
/// A point at which a function is differentiated: a vector, a bivector, a blade, a similitude, or several of them.
/// </summary>
/// <remarks>
/// Create a variable with the methods Variable of <see cref="QuadraticSpaceCalculus{TSubspace,TBivector,TSimilitude}"/>, and
/// join two variables with <see cref="And"/>. The derivatives are exact up to rounding, and the functions given to the
/// methods receive tangents, which have the methods of the library objects.
/// </remarks>
/// <typeparam name="TValue">The type of the point.</typeparam>
/// <typeparam name="TRate">The type of a direction.</typeparam>
/// <typeparam name="TTangent">The type of the argument of the functions.</typeparam>
public sealed class QuadraticVariable<TValue, TRate, TTangent>
{
    internal QuadraticVariable()
    {
    }

    /// <summary>The point.</summary>
    public TValue Value { get; internal init; } = default!;

    /// <summary>The number of independent coordinates of a direction.</summary>
    public int Dimensions { get; internal init; }

    internal Func<IReadOnlyList<TRate>, TTangent> Tangent { get; init; } = default!;

    internal Func<RealVector, TRate> FromCoordinates { get; init; } = default!;

    internal Func<TRate, RealVector> ToCoordinates { get; init; } = default!;

    internal Func<RealVector, bool, TRate> GradientFromCoordinates { get; init; } = default!;

    /// <summary>The same kind of variable at another point.</summary>
    public Func<TValue, QuadraticVariable<TValue, TRate, TTangent>> At { get; internal init; } = default!;

    /// <summary>The point after the time t on the standard curve with a given rate, and the rate of the curve there.</summary>
    internal Func<TRate, double, (QuadraticVariable<TValue, TRate, TTangent> Point, TRate Rate)> Move { get; init; } = default!;

    /// <summary>A step along the curve that changes the variable by a moderate part of its size.</summary>
    internal Func<TRate, double> Step { get; init; } = default!;

    /// <summary>The point with its rates along one or more directions, as an argument for a function of tangents.</summary>
    public TTangent WithRates(params TRate[] rates)
        => rates.Length == 0 ? throw new ArgumentException("At least one rate is needed.") : Tangent(rates);

    /// <summary>The direction with the given coordinates.</summary>
    public TRate GetRate(RealVector coordinates)
        => coordinates.Count == Dimensions
            ? FromCoordinates(coordinates)
            : throw new ArgumentException($"Expected {Dimensions} coordinates, got {coordinates.Count}.");

    /// <summary>The coordinates of a direction.</summary>
    public RealVector GetCoordinates(TRate rate) => ToCoordinates(rate);

    /// <summary>A variable that consists of this one and another one. The functions receive a tuple of tangents.</summary>
    public QuadraticVariable<(TValue, TValue2), (TRate, TRate2), (TTangent, TTangent2)> And<TValue2, TRate2, TTangent2>(
        QuadraticVariable<TValue2, TRate2, TTangent2> other)
    {
        var n = Dimensions;

        return new QuadraticVariable<(TValue, TValue2), (TRate, TRate2), (TTangent, TTangent2)>
        {
            Value = (Value, other.Value),
            Dimensions = n + other.Dimensions,
            Tangent = r => (Tangent(r.Select(x => x.Item1).ToArray()), other.Tangent(r.Select(x => x.Item2).ToArray())),
            FromCoordinates = c => (FromCoordinates(c.SubVector(0, n)), other.FromCoordinates(c.SubVector(n, c.Count - n))),
            ToCoordinates = r => DenseVector.OfArray([.. ToCoordinates(r.Item1), .. other.ToCoordinates(r.Item2)]),
            GradientFromCoordinates = (c, e) => (
                GradientFromCoordinates(c.SubVector(0, n), e), other.GradientFromCoordinates(c.SubVector(n, c.Count - n), e)),
            Move = (r, t) =>
            {
                var ((x, dx), (y, dy)) = (Move(r.Item1, t), other.Move(r.Item2, t));

                return (x.And(y), (dx, dy));
            },
            At = y => At(y.Item1).And(other.At(y.Item2)),
            Step = r => Math.Min(Step(r.Item1), other.Step(r.Item2))
        };
    }

    /// <summary>The derivative of f along a direction.</summary>
    public TResult Differential<TResult>(Func<TTangent, IQuadraticTangent<TResult>> f, TRate rate) => f(Tangent([rate])).Derivative();

    private IQuadraticTangent<TResult> AlongAll<TResult>(Func<TTangent, IQuadraticTangent<TResult>> f)
    {
        if (Dimensions == 0) throw new InvalidOperationException("The variable has no directions.");

        return f(Tangent(Enumerable.Range(0, Dimensions)
            .Select(i => FromCoordinates(DenseVector.Create(Dimensions, j => i == j ? 1 : 0))).ToArray()));
    }

    /// <summary>
    /// The matrix of the differential. Column j has the coordinates of the derivative along the direction whose coordinate j is
    /// 1 and whose other coordinates are 0.
    /// </summary>
    public RealMatrix Jacobian<TResult>(Func<TTangent, IQuadraticTangent<TResult>> f)
    {
        var result = AlongAll(f);

        return DenseMatrix.OfColumnVectors(Enumerable.Range(1, Dimensions).Select(result.GetCoordinates));
    }

    /// <summary>The gradient of a function with real values.</summary>
    /// <remarks>
    /// For a vector it is the vector derivative ∂φ, and for a bivector the derivative ∂φ by a bivector. Both use the reciprocal
    /// vectors of the metric, or those of the Euclidean metric on request. For a blade or a similitude it is the rate G for
    /// which the derivative along every rate A is the inner product of G and A. This inner product is Euclidean, so G is the
    /// direction of steepest ascent for each metric.
    /// </remarks>
    /// <param name="f">The function.</param>
    /// <param name="isEuclidean">True for the pairing by the Euclidean metric.</param>
    /// <exception cref="InvalidOperationException">The metric is degenerate, so it has no reciprocal vectors.</exception>
    public TRate Gradient(Func<TTangent, Float64ScalarJet> f, bool isEuclidean = false)
    {
        var result = AlongAll<double>(f);

        return GradientFromCoordinates(DenseVector.Create(Dimensions, j => result.Derivative(j + 1)), isEuclidean);
    }

    /// <summary>
    /// The second derivative of f along the curve through the point with a given rate. The result of f must be a number, a
    /// vector or a bivector.
    /// </summary>
    /// <remarks>
    /// The curve is a straight line for vectors and bivectors, a uniform turn with an exponential weight for blades, and
    /// exp(t(σ + W·M))·S for similitudes. The first derivatives are exact, and the second one comes from differences of them.
    /// </remarks>
    /// <param name="f">The function.</param>
    /// <param name="rate">The rate.</param>
    /// <param name="step">The largest distance along the curve.</param>
    public DifferenceResult<TResult> SecondDifferential<TResult>(
        Func<TTangent, IQuadraticTangent<TResult>> f, TRate rate, double? step = null)
    {
        var h = step ?? Step(rate);
        var start = f(Tangent([rate]));
        var (value, error) = Differences.Extrapolate(t =>
        {
            var (point, velocity) = Move(rate, t);

            return f(point.Tangent([velocity])).GetCoordinates();
        }, double.IsInfinity(h) ? 1 : h);

        return new DifferenceResult<TResult>(start.FromCoordinates(value), error);
    }

    /// <summary>The symmetric second derivative of f in two rates.</summary>
    /// <param name="f">The function, with a number, a vector or a bivector as the result.</param>
    /// <param name="rate1">The first rate.</param>
    /// <param name="rate2">The second rate.</param>
    /// <param name="step">The largest distance along the curves.</param>
    public DifferenceResult<TResult> MixedDifferential<TResult>(
        Func<TTangent, IQuadraticTangent<TResult>> f, TRate rate1, TRate rate2, double? step = null)
    {
        var (a, b) = (ToCoordinates(rate1), ToCoordinates(rate2));
        var start = f(Tangent([rate1]));

        (RealVector Value, double Error) Along(RealVector c)
        {
            var rate = FromCoordinates(c);
            var h = step ?? Step(rate);

            return Differences.Extrapolate(t =>
            {
                var (point, velocity) = Move(rate, t);

                return f(point.Tangent([velocity])).GetCoordinates();
            }, double.IsInfinity(h) ? 1 : h);
        }

        var (plus, minus) = (Along(a + b), Along(a - b));

        return new DifferenceResult<TResult>(
            start.FromCoordinates((plus.Value - minus.Value) / 4), (plus.Error + minus.Error) / 4);
    }
}

/// <summary>Central differences with Ridders' extrapolation.</summary>
internal static class Differences
{
    /// <summary>The derivative of g at zero and an estimate of its error.</summary>
    public static (RealVector Value, double Error) Extrapolate(Func<double, RealVector> g, double step, int levels = 8)
    {
        const double ratio = 1.6;
        RealVector? best = null;
        var bestError = double.PositiveInfinity;
        var previous = new List<RealVector>();
        for (var i = 0; i < levels; i++, step /= ratio)
        {
            List<RealVector> row = [(g(step) - g(-step)) / (2 * step)];
            var factor = ratio * ratio;
            for (var j = 0; j < i; j++, factor *= ratio * ratio)
            {
                row.Add((row[j] * factor - previous[j]) / (factor - 1));
                var error = Math.Max((row[j + 1] - row[j]).InfinityNorm(), (row[j + 1] - previous[j]).InfinityNorm());
                if (error <= bestError) (best, bestError) = (row[j + 1], error);
            }

            if (i > 0 && (row[i] - previous[i - 1]).InfinityNorm() >= 2 * bestError) break;
            previous = row;
        }

        return best is null
            ? throw new ArithmeticException("The function has no finite values near the point.")
            : (best, bestError);
    }
}

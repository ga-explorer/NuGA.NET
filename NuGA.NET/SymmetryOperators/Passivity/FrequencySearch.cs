using MathNet.Numerics.LinearAlgebra;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.SymmetryOperators.Passivity;

using ComplexMatrix = Matrix<Complex>;

/// <summary>The minimum of a function over all frequencies without a frequency grid.</summary>
/// <remarks>
/// The frequencies where such a function has a given value are eigenvalues of a matrix. Between two of them, the function is below the
/// value, so the next value comes from a point between them.
/// </remarks>
internal static class FrequencySearch
{
    /// <summary>The minimum of a function on the unit circle, and its angle.</summary>
    /// <param name="getValue">The function.</param>
    /// <param name="getCrossings">
    /// Returns numbers for a level and a start. The points of the circle where the function has this level are among them, if it is
    /// larger at the start.
    /// </param>
    /// <param name="angles">The first points. If the function has the same value at all of them, it must be constant.</param>
    public static (double Value, double Angle) Minimize(
        Func<Complex, double> getValue, Func<double, Complex, IEnumerable<Complex>> getCrossings, IEnumerable<double> angles)
    {
        (double Value, double Angle) At(double angle) => (getValue(Complex.FromPolarCoordinates(1, angle)), angle);

        var points = angles.Select(At).ToArray();
        var (best, top) = (points.MinBy(p => p.Value), points.MaxBy(p => p.Value));
        var size = points.Max(p => Math.Abs(p.Value));
        for (var i = 0; i < 50 && top.Value - best.Value > 1e-13 * size; i++)
        {
            var a = getCrossings(best.Value, Complex.FromPolarCoordinates(1, top.Angle))
                .Where(z => Complex.IsFinite(z) && z != Complex.Zero).Select(z => z.Phase).Order().ToArray();
            if (a.Length == 0) break;

            var next = a.Concat(a.Select((x, k) => 0.5 * (x + (k + 1 < a.Length ? a[k + 1] : a[0] + 2 * Math.PI)))).Select(At).MinBy(p => p.Value);
            var gain = best.Value - next.Value;
            if (gain > 0) best = next;
            if (gain <= 1e-14 * size) break;
        }

        return (best.Value, Math.IEEERemainder(best.Angle, 2 * Math.PI));
    }

    /// <summary>The finite numbers z for which z·E − F is singular. It must be regular at the start.</summary>
    public static IEnumerable<Complex> GetPencilValues(ComplexMatrix e, ComplexMatrix f, Complex start)
        => (start * e - f).Solve(e).Evd().EigenValues.Where(x => x.Magnitude > 1e-300).Select(x => start - 1 / x);

    /// <summary>The minimum of a function on the imaginary axis, and its frequency.</summary>
    /// <param name="getValue">The function of the frequency.</param>
    /// <param name="getCrossings">Returns numbers that contain the frequencies where the function has a level.</param>
    /// <param name="frequencies">The first points.</param>
    public static (double Value, double Frequency) MinimizeOnAxis(
        Func<double, double> getValue, Func<double, IEnumerable<double>> getCrossings, IEnumerable<double> frequencies)
    {
        var best = frequencies.Select(w => (Value: getValue(w), Frequency: w)).MinBy(p => p.Value);
        for (var i = 0; i < 50; i++)
        {
            var w = getCrossings(best.Value).Order().ToArray();
            var next = w.Concat(w.Skip(1).Zip(w, (a, b) => 0.5 * (a + b))).Select(x => (Value: getValue(x), Frequency: x)).MinBy(p => p.Value);
            var gain = best.Value - next.Value;
            if (gain > 0) best = next;
            if (gain <= 1e-14 * best.Value) break;
        }

        return best;
    }
}

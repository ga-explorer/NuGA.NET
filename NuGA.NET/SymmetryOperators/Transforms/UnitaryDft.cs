using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.QuadraticSpaces.Signals;

namespace NuGA.NET.SymmetryOperators.Transforms;

/// <summary>
/// The unitary one-dimensional DFT on ℂᴸ: X(m) = (1/√L) Σ_t x(t) e^{−j2πmt/L}, and its inverse.
/// <para>
/// <b>Role in the theory.</b> The DFT is the Fourier transform of the ASP signal model of the cyclic group ℤ_L: it
/// decomposes ℂᴸ into the L one-dimensional characters of ℤ_L. Being unitary, it satisfies Parseval with no
/// factor, which keeps every energy statement of the paper (Theorems 3, 6, 9) free of normalization constants.
/// </para>
/// <para>
/// The engine is the existing <see cref="SignalFft"/> (radix-2 or Bluestein, numpy sign convention, unscaled
/// forward); this class only adds the 1/√L scaling.
/// </para>
/// </summary>
public static class UnitaryDft
{
    /// <summary>Forward unitary DFT.</summary>
    public static Complex[] Forward(IReadOnlyList<Complex> x) => Run(x, inverse: false);

    /// <summary>Inverse unitary DFT.</summary>
    public static Complex[] Inverse(IReadOnlyList<Complex> x) => Run(x, inverse: true);

    /// <summary>Forward unitary DFT of a real sequence.</summary>
    public static Complex[] Forward(IReadOnlyList<double> x) => Forward(x.Select(v => new Complex(v, 0)).ToArray());

    /// <summary>
    /// The L × L unitary DFT matrix F_{mt} = e^{−j2πmt/L}/√L (used by <see cref="RealifiedDftRotor"/> and tests).
    /// </summary>
    public static Matrix<Complex> Matrix(int length)
    {
        var scale = 1 / Math.Sqrt(length);
        return Matrix<Complex>.Build.Dense(length, length,
            (m, t) => Complex.FromPolarCoordinates(scale, -2 * Math.PI * ((long)m * t % length) / length));
    }

    private static Complex[] Run(IReadOnlyList<Complex> x, bool inverse)
    {
        var n = x.Count;
        var re = x.Select(z => z.Real).ToArray();
        var im = x.Select(z => z.Imaginary).ToArray();
        SignalFft.Transform(re, im, inverse);

        // SignalFft: forward unscaled, inverse divided by n. Rescale both to 1/√n.
        var scale = inverse ? Math.Sqrt(n) : 1 / Math.Sqrt(n);
        var result = new Complex[n];
        for (var k = 0; k < n; k++) result[k] = new Complex(re[k] * scale, im[k] * scale);
        return result;
    }
}

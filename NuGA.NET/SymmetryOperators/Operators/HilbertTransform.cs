using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Operators;

/// <summary>
/// The channel-wise discrete periodic Hilbert transform on 𝒮 = L²(ℤ_T; ℝᴺ): Fourier multiplier −j·sign(m) for
/// m ∈ (−T/2, T/2), zero at DC and (T even) at Nyquist.
/// <para>
/// <b>Theorem 4 (Hilbert structure), §10.</b> Let 𝒮₀ be the signals with no DC (and, for even T, no Nyquist)
/// component. Then
/// (a) H² = −I on 𝒮₀, so J := H is a complex structure on 𝒮₀; on a single harmonic H maps cos(ωt + θ) to
/// sin(ωt + θ) and coincides with the quarter-turn J of the phasor embedding;
/// (b) every real-linear time-invariant operator commutes with H, hence its conjugate-linear part
/// A₋ = ½(A + HAH) vanishes: time-invariant operators are complex-linear;
/// (c) contrapositive: a real operator with A₋ ≠ 0 is not time-invariant — the conjugate part of [4] can only come
/// from time variation (e.g. a rotating frame, <see cref="RotatingFrameOperator"/>).
/// </para>
/// <para>
/// This is the "bridge" of the paper: it identifies the time-signal space with a complex space so that phasor
/// theory and time-signal theory become one theory (Cor. 4.1, <see cref="AnalyticMap"/>).
/// </para>
/// </summary>
public static class HilbertTransform
{
    /// <summary>The multiplier −j·sign(m) of bin m ∈ ℤ_T (0 at DC and at Nyquist for even T).</summary>
    public static Complex Multiplier(int m, int period)
    {
        m = LinearAlgebraKernels.Mod(m, period);
        if (m == 0 || 2 * m == period) return Complex.Zero;
        return 2 * m < period ? -Complex.ImaginaryOne : Complex.ImaginaryOne;
    }

    /// <summary>The real T × T Hilbert matrix on one channel: F⁻¹ diag(−j sign) F.</summary>
    public static Matrix<double> ScalarMatrix(int period)
    {
        var f = UnitaryDft.Matrix(period);
        var d = Matrix<Complex>.Build.DenseOfDiagonalArray(
            Enumerable.Range(0, period).Select(m => Multiplier(m, period)).ToArray());
        var h = f.ConjugateTranspose() * d * f;
        return h.Real();
    }

    /// <summary>The channel-wise Hilbert matrix on 𝒮 (flattening t·N + i): H_T ⊗ I_N.</summary>
    public static Matrix<double> Matrix(int period, int channels) =>
        ScalarMatrix(period).KroneckerProduct(Matrix<double>.Build.DenseIdentity(channels));

    /// <summary>
    /// P₀, the orthogonal projection of 𝒮 onto 𝒮₀ (removes DC and, for even T, Nyquist). Theorem 4(a): H² = −P₀.
    /// </summary>
    public static Matrix<double> ZeroMeanProjector(int period, int channels)
    {
        var f = UnitaryDft.Matrix(period);
        var d = Matrix<Complex>.Build.DenseOfDiagonalArray(
            Enumerable.Range(0, period).Select(m => Multiplier(m, period) == Complex.Zero ? Complex.Zero : Complex.One)
                .ToArray());
        var p = (f.ConjugateTranspose() * d * f).Real();
        return p.KroneckerProduct(Matrix<double>.Build.DenseIdentity(channels));
    }

    /// <summary>Apply H to a signal.</summary>
    public static PeriodicVectorSignal Apply(PeriodicVectorSignal x) =>
        PeriodicVectorSignal.FromVector(Matrix(x.Period, x.Channels) * x.ToVector(), x.Period, x.Channels);

    /// <summary>
    /// The conjugate-linear part of A relative to H, restricted to 𝒮₀: A₋ = ½(P₀AP₀ + HAH). Theorem 4(b) says it is
    /// zero for every time-invariant A. (On the DC/Nyquist sectors H is not a complex structure, Thm 9(c).)
    /// </summary>
    public static Matrix<double> ConjugatePartOnZeroMean(Matrix<double> a, int period, int channels)
    {
        var h = Matrix(period, channels);
        var p0 = ZeroMeanProjector(period, channels);
        return 0.5 * (p0 * a * p0 + h * a * h);
    }
}

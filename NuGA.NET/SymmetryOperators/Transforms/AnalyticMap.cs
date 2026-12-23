using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Signals;

namespace NuGA.NET.SymmetryOperators.Transforms;

/// <summary>
/// Corollary 4.1 (direct sum = tensor product), §10. The analytic map
/// x ↦ (x̂(m))_{m=1}^{M}, M = ⌈T/2⌉ − 1, x̂(m) = (2/T) Σ_t x(t) e^{−j2πmt/T} ∈ ℂⁿ,
/// sends a real n-channel T-periodic signal with no DC (and, for even T, no Nyquist) component onto the harmonic
/// direct sum ⊕_m ℂⁿ of [4], and ‖x‖ = √(T/2)·‖(x̂(m))_m‖: up to that factor it is an isometry.
/// <para>
/// The normalization 2/T makes x̂(m) the ordinary <i>amplitude phasor</i>: x(t) = Σ_m Re(x̂(m) e^{j2πmt/T}).
/// Under this map time-invariant operators become block-diagonal (one ℂⁿ block per harmonic, no coupling between
/// harmonics); operators with blocks between harmonics are time-varying. So the "direct-sum" and "tensor-product"
/// designs are one signal space seen two ways; only the operator class differs.
/// </para>
/// </summary>
public static class AnalyticMap
{
    /// <summary>The number of positive harmonics M = ⌈T/2⌉ − 1 (m = 1..M) that excludes DC and Nyquist.</summary>
    public static int HarmonicCount(int period) => (period + 1) / 2 - 1;

    /// <summary>The amplitude phasor x̂(m) = (2/T) Σ_t x(t) e^{−j2πmt/T} of one harmonic (any m).</summary>
    public static Vector<Complex> Phasor(PeriodicVectorSignal x, int harmonic)
    {
        var result = Vector<Complex>.Build.Dense(x.Channels);
        for (var t = 0; t < x.Period; t++)
        {
            var w = Complex.FromPolarCoordinates(2.0 / x.Period, -2 * Math.PI * ((long)harmonic * t % x.Period) / x.Period);
            for (var i = 0; i < x.Channels; i++) result[i] += w * x[t, i];
        }

        return result;
    }

    /// <summary>The analytic map: the list of amplitude phasors x̂(1), …, x̂(M).</summary>
    public static IReadOnlyList<Vector<Complex>> Forward(PeriodicVectorSignal x) =>
        Enumerable.Range(1, HarmonicCount(x.Period)).Select(m => Phasor(x, m)).ToList();

    /// <summary>The inverse map: x(t) = Σ_{m=1}^{M} Re(x̂(m) e^{j2πmt/T}).</summary>
    public static PeriodicVectorSignal Inverse(IReadOnlyList<Vector<Complex>> phasors, int period)
    {
        var channels = phasors[0].Count;
        var flat = new double[period * channels];
        for (var m = 1; m <= phasors.Count; m++)
        for (var t = 0; t < period; t++)
        {
            var e = Complex.FromPolarCoordinates(1, 2 * Math.PI * ((long)m * t % period) / period);
            for (var i = 0; i < channels; i++) flat[t * channels + i] += (phasors[m - 1][i] * e).Real;
        }

        return new PeriodicVectorSignal(period, channels, flat);
    }

    /// <summary>The direct-sum norm ‖(x̂(m))_m‖ = √(Σ_m ‖x̂(m)‖²).</summary>
    public static double DirectSumNorm(IReadOnlyList<Vector<Complex>> phasors) =>
        Math.Sqrt(phasors.Sum(v => v.L2Norm() * v.L2Norm()));

    /// <summary>The real dimension of the direct sum ⊕_{m=1}^{M} ℂⁿ: 2nM (66 for n = 3, T = 24).</summary>
    public static int DirectSumRealDimension(int channels, int period) => 2 * channels * HarmonicCount(period);
}

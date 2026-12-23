using Complex = System.Numerics.Complex;
using NuGA.NET.SymmetryOperators.Signals;

namespace NuGA.NET.SymmetryOperators.Transforms;

/// <summary>
/// The two-dimensional DFT over ℤₙ × ℤ_T (sequence × harmonic) of a real n-channel periodic signal — the analysis
/// operator of Theorem 3 (joint spectral theorem) for Γ = ℤₙ:
/// X(k, m) = (1/√(nT)) Σᵢ Σ_t xᵢ(t) α^{−ik} ω^{−mt},  α = e^{j2π/n}, ω = e^{j2π/T}.
/// <para>
/// The channel factor α^{−ik}/√n is exactly the sequence analysis q = Sₙᴴu of <see cref="SequenceTransform"/>, and
/// the time factor is the unitary DFT, so X(k, ·) is the spectrum of the k-th sequence phasor and X(·, m) is the
/// sequence decomposition of the m-th harmonic. Theorem 9(a,b): Parseval over (k, m) and the real-signal pairing
/// X(−k, −m) = conj X(k, m) — "negative sequence and negative frequency are one conjugation viewed from two sides".
/// </para>
/// </summary>
public static class JointDft
{
    /// <summary>X[k, m] for k ∈ ℤₙ (n = channels) and m ∈ ℤ_T.</summary>
    public static Complex[,] Forward(PeriodicVectorSignal x)
    {
        int n = x.Channels, period = x.Period;
        var seq = new SequenceTransform(n);

        // Channel transform at every t (q(t) = Sₙᴴ x(t)), then a unitary DFT along time for every k.
        var q = new Complex[n, period];
        for (var t = 0; t < period; t++)
        {
            var qt = seq.Analyze(MathNet.Numerics.LinearAlgebra.Vector<Complex>.Build.DenseOfEnumerable(
                x.Sample(t).Select(v => new Complex(v, 0))));
            for (var k = 0; k < n; k++) q[k, t] = qt[k];
        }

        var result = new Complex[n, period];
        for (var k = 0; k < n; k++)
        {
            var row = UnitaryDft.Forward(Enumerable.Range(0, period).Select(t => q[k, t]).ToArray());
            for (var m = 0; m < period; m++) result[k, m] = row[m];
        }

        return result;
    }

    /// <summary>
    /// The inverse 2-D DFT. The result must be real for a spectrum with the real-signal pairing; the imaginary part
    /// is discarded (callers can check it with <see cref="Operators.SpectralInvariants.RealPairingDefect"/>).
    /// </summary>
    public static PeriodicVectorSignal Inverse(Complex[,] spectrum)
    {
        int n = spectrum.GetLength(0), period = spectrum.GetLength(1);
        var seq = new SequenceTransform(n);

        var q = new Complex[n, period];
        for (var k = 0; k < n; k++)
        {
            var row = UnitaryDft.Inverse(Enumerable.Range(0, period).Select(m => spectrum[k, m]).ToArray());
            for (var t = 0; t < period; t++) q[k, t] = row[t];
        }

        var flat = new double[period * n];
        for (var t = 0; t < period; t++)
        {
            var qt = MathNet.Numerics.LinearAlgebra.Vector<Complex>.Build.Dense(n, k => q[k, t]);
            var u = seq.Synthesize(qt);
            for (var i = 0; i < n; i++) flat[t * n + i] = u[i].Real;
        }

        return new PeriodicVectorSignal(period, n, flat);
    }

    /// <summary>Σ_{k,m} |X(k, m)|² — equal to the signal energy by Parseval (Theorem 9(a)).</summary>
    public static double Energy(Complex[,] spectrum)
    {
        var sum = 0d;
        foreach (var z in spectrum) sum += z.Real * z.Real + z.Imaginary * z.Imaginary;
        return sum;
    }
}

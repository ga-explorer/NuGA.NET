using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Symmetry;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Operators;

/// <summary>
/// A multichannel periodic convolution y(t) = Σ_s h(s) x(t − s) with real N × N taps h(s), s ∈ ℤ_T.
/// <para>
/// <b>Theorem 3 (joint spectral theorem), §9.</b> Let G = Γ × {plain time shifts}. An operator belongs to 𝒜(G) iff
/// it is such a convolution whose Fourier multiplier Ĥ(m) = Σ_s h(s) e^{−j2πms/T} ∈ End(ℂᴺ) satisfies
/// Ĥ(m) ∈ End_Γ(ℂᴺ) for every m and Ĥ(−m) = conj Ĥ(m). Combined with Theorem 1 the transfer object is one matrix
/// over ℝ, ℂ or ℍ per isotypic block per frequency.
/// </para>
/// <para>
/// For Γ = ℤₙ (circulant taps) every Ĥ(m) is diagonalized by Sₙ, and the operator is multiplication by a transfer
/// <i>surface</i> H(k, m) on the (sequence, harmonic) grid: Y(k, m) = H(k, m) X(k, m) under the 2-D DFT
/// (<see cref="TransferSurface"/>). These are the balanced LTI periodic systems of Table 4.
/// </para>
/// <para>
/// <b>ASP view.</b> This is the classical "filtering is multiplication in the spectral domain", with scalar
/// frequency responses generalized to matrices that respect the channel symmetry.
/// </para>
/// </summary>
public sealed class ConvolutionOperator
{
    private readonly Matrix<double>[] _taps;

    /// <summary>Create from the T taps h(0), …, h(T−1) (each N × N).</summary>
    public ConvolutionOperator(IReadOnlyList<Matrix<double>> taps)
    {
        if (taps.Count == 0) throw new ArgumentException("At least one tap is required.");
        Channels = taps[0].RowCount;
        _taps = taps.Select(h => h.Clone()).ToArray();
    }

    /// <summary>
    /// A balanced (ℤₙ-equivariant) convolution from a real 2-D kernel c[i, s] (n × T): tap h(s) is the circulant
    /// with first column c[·, s], i.e. y_i(t) = Σ_{j,s} c[(i−j) mod n, s] x_j(t − s) — a 2-D circular convolution on
    /// ℤₙ × ℤ_T.
    /// </summary>
    public static ConvolutionOperator FromCirculantKernel(double[,] kernel)
    {
        int n = kernel.GetLength(0), period = kernel.GetLength(1);
        var taps = new Matrix<double>[period];
        for (var s = 0; s < period; s++)
        {
            var col = s;
            taps[s] = Matrix<double>.Build.Dense(n, n, (i, j) => kernel[LinearAlgebraKernels.Mod(i - j, n), col]);
        }

        return new ConvolutionOperator(taps);
    }

    /// <summary>A random convolution whose taps are averaged over a channel group (so it lies in 𝒜(Γ × ℤ_T)).</summary>
    public static ConvolutionOperator RandomEquivariant(ISymmetryGroup channelGroup, int period, Random rng)
    {
        var n = channelGroup.Dimension;
        var taps = Enumerable.Range(0, period).Select(_ =>
                channelGroup.Average(Matrix<double>.Build.Dense(n, n, (_, _) => PeriodicVectorSignal.NextGaussian(rng))))
            .ToArray();
        return new ConvolutionOperator(taps);
    }

    /// <summary>The number of channels N.</summary>
    public int Channels { get; }

    /// <summary>The period T.</summary>
    public int Period => _taps.Length;

    /// <summary>The tap h(s).</summary>
    public Matrix<double> Tap(int s) => _taps[LinearAlgebraKernels.Mod(s, Period)];

    /// <summary>y(t) = Σ_s h(s) x(t − s) (direct evaluation).</summary>
    public PeriodicVectorSignal Apply(PeriodicVectorSignal x)
    {
        var flat = new double[x.Dimension];
        for (var t = 0; t < Period; t++)
        for (var s = 0; s < Period; s++)
        {
            var h = _taps[s];
            var xs = x.Sample(t - s);
            for (var i = 0; i < Channels; i++)
            {
                var sum = 0d;
                for (var j = 0; j < Channels; j++) sum += h[i, j] * xs[j];
                flat[t * Channels + i] += sum;
            }
        }

        return new PeriodicVectorSignal(Period, Channels, flat);
    }

    /// <summary>The Fourier multiplier Ĥ(m) = Σ_s h(s) e^{−j2πms/T} (N × N complex) for every m ∈ ℤ_T.</summary>
    public Matrix<Complex>[] TransferMatrices()
    {
        var result = new Matrix<Complex>[Period];
        for (var m = 0; m < Period; m++)
        {
            var sum = Matrix<Complex>.Build.Dense(Channels, Channels);
            for (var s = 0; s < Period; s++)
                sum += Complex.FromPolarCoordinates(1, -2 * Math.PI * ((long)m * s % Period) / Period) * _taps[s].ToComplex();
            result[m] = sum;
        }

        return result;
    }

    /// <summary>
    /// The transfer surface H(k, m) = sₖᴴ Ĥ(m) sₖ (n × T) for circulant taps; then Y(k, m) = H(k, m) X(k, m) under
    /// <see cref="JointDft"/> (Theorem 3 for Γ = ℤₙ).
    /// </summary>
    public Complex[,] TransferSurface()
    {
        var seq = new SequenceTransform(Channels);
        var hHat = TransferMatrices();
        var surface = new Complex[Channels, Period];
        for (var m = 0; m < Period; m++)
        for (var k = 0; k < Channels; k++)
        {
            var s = seq.BalancedSet(k);
            surface[k, m] = LinearAlgebraKernels.HermitianInner(s, hHat[m] * s);
        }

        return surface;
    }

    /// <summary>The operator as a real (T·N) × (T·N) matrix on the flattened signal space: block (t, t′) = h(t − t′).</summary>
    public Matrix<double> ToMatrix()
    {
        var m = Matrix<double>.Build.Dense(Period * Channels, Period * Channels);
        for (var t = 0; t < Period; t++)
        for (var tp = 0; tp < Period; tp++)
            m.SetSubMatrix(t * Channels, tp * Channels, Tap(t - tp));

        return m;
    }
}

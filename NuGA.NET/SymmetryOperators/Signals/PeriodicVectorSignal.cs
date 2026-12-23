using MathNet.Numerics.LinearAlgebra;

namespace NuGA.NET.SymmetryOperators.Signals;

/// <summary>
/// A real, sampled, periodic, vector-valued signal x : ℤ_T → ℝᴺ — an element of the signal space
/// 𝒮 = L²(ℤ_T; V), V = ℝᴺ, of §6 ("Setting and axiom") of the paper.
/// <para>
/// <b>Algebraic Signal Processing view.</b> In the signal model (𝒜, ℳ, Φ) of Püschel and Moura, this class is
/// the coordinate side of the module ℳ: a signal is just an array of T·N real numbers, and Φ is the identity
/// map from that array into the module. What turns the array into a <i>module</i> is the group that acts on it
/// (time shifts, channel permutations, …, see <see cref="Symmetry.ISymmetryGroup"/>) and the operators that
/// commute with that group (the filter algebra 𝒜(G), see <see cref="Operators.OperatorClass"/>).
/// </para>
/// <para>
/// <b>Storage convention.</b> Samples are stored flat and row-major, index t·N + i for channel i at time t
/// (the same layout as <c>QuadraticSpaces.Signals.VectorSignals</c>). Every operator matrix in this library that
/// acts on signals uses the same flattening, so a channel matrix g acts on a signal as I_T ⊗ g and a
/// time-domain matrix τ acts as τ ⊗ I_N (Kronecker product with the time index outermost).
/// </para>
/// </summary>
public sealed class PeriodicVectorSignal
{
    private readonly double[] _samples;

    /// <summary>Wrap (by copy) a flat row-major sample array of length T·N.</summary>
    public PeriodicVectorSignal(int period, int channels, double[] flatSamples)
    {
        if (period < 1) throw new ArgumentOutOfRangeException(nameof(period));
        if (channels < 1) throw new ArgumentOutOfRangeException(nameof(channels));
        if (flatSamples.Length != period * channels)
            throw new ArgumentException("Sample array length must equal period × channels.", nameof(flatSamples));

        Period = period;
        Channels = channels;
        _samples = (double[])flatSamples.Clone();
    }

    /// <summary>The period T (the order of the time group ℤ_T).</summary>
    public int Period { get; }

    /// <summary>The number of channels N (the dimension of the channel space V = ℝᴺ).</summary>
    public int Channels { get; }

    /// <summary>The real dimension T·N of the signal space 𝒮.</summary>
    public int Dimension => Period * Channels;

    /// <summary>The sample xᵢ(t); the time index is taken modulo T, because the time group is ℤ_T.</summary>
    public double this[int t, int i] => _samples[LinearAlgebraKernels.Mod(t, Period) * Channels + i];

    /// <summary>The vector sample x(t) ∈ ℝᴺ.</summary>
    public double[] Sample(int t)
    {
        var start = LinearAlgebraKernels.Mod(t, Period) * Channels;
        return _samples[start..(start + Channels)];
    }

    /// <summary>A copy of the flat row-major samples.</summary>
    public double[] ToArray() => (double[])_samples.Clone();

    /// <summary>The signal as a coordinate vector of ℝ^{T·N} (same flattening).</summary>
    public Vector<double> ToVector() => Vector<double>.Build.DenseOfArray(_samples);

    /// <summary>Build a signal from a coordinate vector of ℝ^{T·N}.</summary>
    public static PeriodicVectorSignal FromVector(Vector<double> v, int period, int channels) =>
        new(period, channels, v.ToArray());

    /// <summary>Build a signal from a T × N array (row t is the sample x(t)).</summary>
    public static PeriodicVectorSignal FromSamples(double[,] samples)
    {
        var period = samples.GetLength(0);
        var channels = samples.GetLength(1);
        var flat = new double[period * channels];
        for (var t = 0; t < period; t++)
        for (var i = 0; i < channels; i++)
            flat[t * channels + i] = samples[t, i];

        return new PeriodicVectorSignal(period, channels, flat);
    }

    /// <summary>
    /// The plain time shift (T_s x)(t) = x(t − s) of §6. The group {T_s} ≅ ℤ_T is the "time symmetry"; operators
    /// that commute with it are the time-invariant ones (Theorem 3).
    /// </summary>
    public PeriodicVectorSignal Shift(int s)
    {
        var flat = new double[Dimension];
        for (var t = 0; t < Period; t++)
        for (var i = 0; i < Channels; i++)
            flat[t * Channels + i] = this[t - s, i];

        return new PeriodicVectorSignal(Period, Channels, flat);
    }

    /// <summary>
    /// The channel action (g x)(t) = g · x(t) of an N × N matrix g (for example an element of the channel
    /// symmetry group Γ of §6).
    /// </summary>
    public PeriodicVectorSignal ApplyChannelMatrix(Matrix<double> g)
    {
        if (g.RowCount != Channels || g.ColumnCount != Channels)
            throw new ArgumentException("Channel matrix must be N × N.", nameof(g));

        var flat = new double[Dimension];
        for (var t = 0; t < Period; t++)
        for (var i = 0; i < Channels; i++)
        {
            var sum = 0d;
            for (var j = 0; j < Channels; j++) sum += g[i, j] * _samples[t * Channels + j];
            flat[t * Channels + i] = sum;
        }

        return new PeriodicVectorSignal(Period, Channels, flat);
    }

    /// <summary>The L² inner product ⟨x, y⟩ = Σ_t x(t)·y(t) of 𝒮 (§6: "real-valued, Euclidean inner product").</summary>
    public double InnerProduct(PeriodicVectorSignal y)
    {
        CheckCompatible(y);
        var sum = 0d;
        for (var k = 0; k < _samples.Length; k++) sum += _samples[k] * y._samples[k];
        return sum;
    }

    /// <summary>The energy ‖x‖² = ⟨x, x⟩. Parseval statements (Theorems 3, 6, 9) are about this number.</summary>
    public double Energy => InnerProduct(this);

    /// <summary>Signal addition (the module ℳ is in particular a real vector space).</summary>
    public static PeriodicVectorSignal operator +(PeriodicVectorSignal x, PeriodicVectorSignal y)
    {
        x.CheckCompatible(y);
        return new PeriodicVectorSignal(x.Period, x.Channels, x._samples.Zip(y._samples, (a, b) => a + b).ToArray());
    }

    /// <summary>Signal subtraction.</summary>
    public static PeriodicVectorSignal operator -(PeriodicVectorSignal x, PeriodicVectorSignal y)
    {
        x.CheckCompatible(y);
        return new PeriodicVectorSignal(x.Period, x.Channels, x._samples.Zip(y._samples, (a, b) => a - b).ToArray());
    }

    /// <summary>Real scalar multiple.</summary>
    public static PeriodicVectorSignal operator *(double c, PeriodicVectorSignal x) =>
        new(x.Period, x.Channels, x._samples.Select(v => c * v).ToArray());

    /// <summary>The largest absolute sample difference to another signal.</summary>
    public double MaxAbsDifference(PeriodicVectorSignal y)
    {
        CheckCompatible(y);
        return _samples.Zip(y._samples, (a, b) => Math.Abs(a - b)).Max();
    }

    /// <summary>
    /// A single real harmonic xᵢ(t) = aᵢ cos(2π m t / T + φᵢ): the time-domain picture of one phasor vector
    /// (aᵢ e^{jφᵢ})ᵢ ∈ ℂᴺ at harmonic m (§2: "the phasor space is ℂⁿ at one frequency").
    /// </summary>
    public static PeriodicVectorSignal Sinusoid(int period, int harmonic, double[] amplitudes, double[] phases)
    {
        var channels = amplitudes.Length;
        var flat = new double[period * channels];
        for (var t = 0; t < period; t++)
        for (var i = 0; i < channels; i++)
            flat[t * channels + i] = amplitudes[i] * Math.Cos(2 * Math.PI * harmonic * t / period + phases[i]);

        return new PeriodicVectorSignal(period, channels, flat);
    }

    /// <summary>A signal with independent standard normal samples (for tests and walkthroughs).</summary>
    public static PeriodicVectorSignal Random(int period, int channels, Random rng)
    {
        var flat = new double[period * channels];
        for (var k = 0; k < flat.Length; k++) flat[k] = NextGaussian(rng);
        return new PeriodicVectorSignal(period, channels, flat);
    }

    /// <summary>A standard normal sample (Box–Muller), used by the random constructors of the library.</summary>
    public static double NextGaussian(Random rng)
    {
        // Box–Muller transform.
        var u1 = 1.0 - rng.NextDouble();
        var u2 = rng.NextDouble();
        return Math.Sqrt(-2.0 * Math.Log(u1)) * Math.Cos(2.0 * Math.PI * u2);
    }

    private void CheckCompatible(PeriodicVectorSignal y)
    {
        if (y.Period != Period || y.Channels != Channels)
            throw new ArgumentException("Signals must have the same period and number of channels.");
    }
}

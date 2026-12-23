using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.TimeFrequency;

/// <summary>
/// Theorem 14 (channel symmetry commutes with channel-uniform time–frequency analysis), §20 of v5.
/// <para>
/// Let W be any linear map on scalar signals (a window, a filter bank, the STFT, a wavelet transform, the analytic
/// map x ↦ x + jHx, a grouping of DFT bins) and apply it channel-wise as I_N ⊗ W. Then for every channel map g, and in
/// particular for every isotypic projector Π_ρ of a channel group, (I_N ⊗ W)(g ⊗ I) = (g ⊗ I)(I_N ⊗ W): the two
/// act on different tensor factors.
/// </para>
/// <para>
/// Consequences: (a) the symmetrical components of a windowed or filtered signal are the windowed or filtered
/// symmetrical components, exactly, with no condition on leakage, periodicity or stationarity; (b) if W is a tight
/// frame, energy splits exactly over (piece ρ × time–frequency tile); (c) Theorem 10 holds tile by tile: the ℤₙ
/// components with 2k ≢ 0 (mod n) are circles in every tile; (d) any grouping of bins can be applied piece by piece,
/// and the grouped energies add over pieces.
/// </para>
/// <para>
/// Layout: a multichannel signal is an N × T matrix (row = channel). The output of W on one channel is a flat complex
/// array; for the STFT its index is frame · L + bin.
/// </para>
/// </summary>
public sealed class ChannelUniformAnalysis
{
    private readonly Func<Complex[], Complex[]> _scalarMap;

    /// <summary>Wrap a scalar linear map W (the caller guarantees linearity).</summary>
    public ChannelUniformAnalysis(string name, int inputLength, Func<Complex[], Complex[]> scalarMap)
    {
        Name = name;
        InputLength = inputLength;
        _scalarMap = scalarMap;
    }

    /// <summary>Display name.</summary>
    public string Name { get; }

    /// <summary>T, the length of each channel's input.</summary>
    public int InputLength { get; }

    /// <summary>W applied to one scalar signal.</summary>
    public Complex[] ApplyScalar(IReadOnlyList<Complex> x)
    {
        if (x.Count != InputLength) throw new ArgumentException($"Expected {InputLength} samples.", nameof(x));
        return _scalarMap(x.ToArray());
    }

    /// <summary>(I_N ⊗ W) x: W on every channel (row) of an N × T signal.</summary>
    public Matrix<Complex> Apply(Matrix<Complex> x)
    {
        var rows = Enumerable.Range(0, x.RowCount).Select(i => ApplyScalar(x.Row(i).ToArray())).ToArray();
        return Matrix<Complex>.Build.DenseOfRowArrays(rows);
    }

    /// <summary>(I_N ⊗ W) x for a real signal.</summary>
    public Matrix<Complex> Apply(Matrix<double> x) => Apply(x.ToComplex());

    /// <summary>
    /// max |(I ⊗ W)(g x) − g (I ⊗ W)x|, which Theorem 14 says is zero up to rounding for every channel map g.
    /// </summary>
    public double CommutationDefect(Matrix<Complex> g, Matrix<Complex> x)
    {
        var lhs = Apply(g * x);
        var rhs = g * Apply(x);
        return (lhs - rhs).Enumerate().Max(z => z.Magnitude);
    }

    /// <summary>
    /// The STFT with window w of length L and hop H on signals of length T, with unitary DFT per frame.
    /// <paramref name="circular"/> = true wraps the frames around (s = 0, H, …, T − H), which makes the transform a
    /// frame on ℂᵀ with bounds given by <see cref="CircularStftFrameBounds"/>; false keeps only the frames that fit,
    /// as the paper's check V3 does.
    /// </summary>
    public static ChannelUniformAnalysis Stft(IReadOnlyList<double> window, int hop, int length, bool circular = true)
    {
        var l = window.Count;
        if (hop < 1 || l > length) throw new ArgumentException("Need 1 ≤ hop and window length ≤ signal length.");
        var starts = circular
            ? Enumerable.Range(0, length / hop).Select(f => f * hop).ToArray()
            : Enumerable.Range(0, (length - l) / hop + 1).Select(f => f * hop).ToArray();
        return new ChannelUniformAnalysis($"STFT (L = {l}, hop {hop}{(circular ? ", circular" : "")})", length, x =>
        {
            var output = new Complex[starts.Length * l];
            var frame = new Complex[l];
            for (var f = 0; f < starts.Length; f++)
            {
                for (var n = 0; n < l; n++) frame[n] = window[n] * x[(starts[f] + n) % length];
                var spectrum = UnitaryDft.Forward(frame);
                Array.Copy(spectrum, 0, output, f * l, l);
            }

            return output;
        });
    }

    /// <summary>
    /// The frame bounds (A, B) of the circular STFT: ‖STFT x‖² lies in [A‖x‖², B‖x‖²], with A, B the extremes over t
    /// of Σ_frames w(t − s)². A = B (a tight frame) for a periodic Hann window and hop L/4, for example.
    /// </summary>
    public static (double Lower, double Upper) CircularStftFrameBounds(IReadOnlyList<double> window, int hop, int length)
    {
        var sum = new double[length];
        for (var s = 0; s + hop <= length; s += hop)
            for (var n = 0; n < window.Count; n++)
                sum[(s + n) % length] += window[n] * window[n];
        return (sum.Min(), sum.Max());
    }

    /// <summary>The symmetric Hann window 0.5 − 0.5 cos(2πn/(L − 1)) (numpy's hanning).</summary>
    public static double[] Hann(int length) =>
        Enumerable.Range(0, length).Select(n => 0.5 - 0.5 * Math.Cos(2 * Math.PI * n / (length - 1))).ToArray();

    /// <summary>The periodic Hann window sin²(πn/L), which with hop L/4 gives a tight circular STFT.</summary>
    public static double[] PeriodicHann(int length) =>
        Enumerable.Range(0, length).Select(n => Math.Pow(Math.Sin(Math.PI * n / length), 2)).ToArray();

    /// <summary>The analytic map x ↦ x + jHx on length-T signals (<see cref="InstantaneousPolarization.AnalyticSignal(Complex[])"/>).</summary>
    public static ChannelUniformAnalysis Analytic(int length) =>
        new("analytic map", length, InstantaneousPolarization.AnalyticSignal);

    /// <summary>
    /// Energy per (isotypic piece, output coefficient): E[ρ][c] = Σ_channels |(Π_ρ X)_{i,c}|². By Theorem 14(b) and (d),
    /// Σ_ρ E[ρ][c] = Σ_i |X_{i,c}|² for every coefficient c, so grouped energies add over pieces.
    /// </summary>
    public static double[][] PieceEnergies(Matrix<Complex> analysis, IReadOnlyList<Matrix<Complex>> projectors) =>
        projectors.Select(p =>
        {
            var projected = p * analysis;
            return Enumerable.Range(0, analysis.ColumnCount)
                .Select(c => projected.Column(c).Sum(z => z.Magnitude * z.Magnitude)).ToArray();
        }).ToArray();

    /// <summary>The rank-one sequence projectors Πₖ = sₖsₖᴴ of ℤₙ on ℂⁿ.</summary>
    public static IReadOnlyList<Matrix<Complex>> SequenceProjectors(int n)
    {
        var s = new SequenceTransform(n);
        return Enumerable.Range(0, n).Select(k => s.BalancedSet(k).OuterProduct(s.BalancedSet(k).Conjugate())).ToList();
    }
}

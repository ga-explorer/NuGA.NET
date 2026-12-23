using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Transforms;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.SymmetryOperators.Polarization;

/// <summary>Which planes Step 3 of the unified framework uses (Proposition 10.2).</summary>
public enum PlaneMode
{
    /// <summary>Planes fixed by the channel symmetry ℤₙ (the sequence planes): the analysis is linear.</summary>
    SymmetryFixed,

    /// <summary>The polarization plane of each coefficient (Theorem 6 without symmetry): exact but not additive.</summary>
    SignalAdaptive,
}

/// <summary>The geometric shape traced by a spectral component.</summary>
public enum ComponentShape
{
    /// <summary>An isotropic component: a circle (bivector exponential).</summary>
    Circle,

    /// <summary>A self-conjugate (real-type) component: an oscillation along a line (DC and Nyquist included).</summary>
    Line,
}

/// <summary>
/// One coefficient of the polarized harmonic spectrum: harmonic m, symmetry piece, rotation sense.
/// The time-domain contribution is Re(w e^{j2πmt/T}) with w = <paramref name="Phasor"/>.
/// </summary>
/// <param name="Harmonic">m (0 = DC; T/2 = Nyquist for even T).</param>
/// <param name="Piece">The symmetry piece: sequence index k (SymmetryFixed) or 0 for the whole coefficient (SignalAdaptive); −1 for DC/Nyquist.</param>
/// <param name="Shape">Circle or line.</param>
/// <param name="Phasor">The complex vector w ∈ ℂⁿ.</param>
/// <param name="Circle">The circular component, for circles.</param>
public sealed record SpectrumComponent(int Harmonic, int Piece, ComponentShape Shape, Vector<Complex> Phasor, CircularComponent? Circle)
{
    /// <summary>The circle radius |c|/√2, or for a line the half-length ‖w‖ of the segment.</summary>
    public double Size => Circle?.Radius ?? Phasor.L2Norm();
}

/// <summary>
/// The polarized harmonic spectrum of §16 ("A unified framework for periodic vector-valued signals").
/// <para>
/// <b>Definition.</b> The analysis of a real periodic signal x is the composition of three linear, energy-preserving
/// steps:
/// 1. <i>Time</i>: x̂(m) ∈ ℂᴺ, the channel-wise Fourier coefficient at harmonic m ≥ 1 (the analytic signal, Thm 4);
/// 2. <i>Channels</i>: x̂(m) = Σ_ρ Π_ρ x̂(m), the isotypic projections of Γ (Thm 1); for Γ = ℤₙ the sequence
///    components qₖ(m)sₖ with qₖ(m) = sₖᴴ x̂(m);
/// 3. <i>Geometry</i>: inside each piece, the split into circular components of opposite sense (Thms 6, 10).
/// The output is a coefficient per (harmonic m, piece ρ, sense ±).
/// </para>
/// <para>
/// <b>Theorem 10 in action.</b> For Γ = ℤₙ and k not self-conjugate, sₖ = (pₖ + jqₖ)/√2 with pₖ = √2 Re sₖ,
/// qₖ = √2 Im sₖ orthonormal, i.e. sₖ <i>is</i> the isotropic vector e₊ of the plane (pₖ, qₖ), and
/// s_{n−k} = conj sₖ is its e₋. So the sequence pair (k, n−k) is the pair of counter-rotating circles of Theorem 6
/// in a plane fixed by the symmetry (Cor. 10.1: Fortescue = Dalal bivector exponentials with symmetry-fixed planes).
/// The zero and alternating sequences are lines.
/// </para>
/// <para>
/// <b>ASP view.</b> This is the "spectrum" of the signal model ℤₙ × ℤ_T refined by geometry: ASP stops at the
/// isotypic pieces (Steps 1–2); Step 3 is the extra geometric layer that vector-valued signals carry.
/// </para>
/// </summary>
public sealed class PolarizedHarmonicSpectrum
{
    private PolarizedHarmonicSpectrum(int period, int channels, PlaneMode mode, List<SpectrumComponent> components)
    {
        Period = period;
        Channels = channels;
        Mode = mode;
        Components = components;
    }

    /// <summary>The period T.</summary>
    public int Period { get; }

    /// <summary>The number of channels n.</summary>
    public int Channels { get; }

    /// <summary>The plane mode used in Step 3.</summary>
    public PlaneMode Mode { get; }

    /// <summary>All components, ordered by harmonic, then piece, then sense.</summary>
    public IReadOnlyList<SpectrumComponent> Components { get; }

    /// <summary>Run the three-step analysis (channel group ℤₙ acting on the n channels by cyclic shift).</summary>
    public static PolarizedHarmonicSpectrum Analyze(PeriodicVectorSignal x, PlaneMode mode = PlaneMode.SymmetryFixed)
    {
        int n = x.Channels, period = x.Period;
        var seq = new SequenceTransform(n);
        var list = new List<SpectrumComponent>();

        // DC (and Nyquist): real-type time sectors, H undefined there (Thm 9(c)). Their phasors are real vectors.
        list.Add(new SpectrumComponent(0, -1, ComponentShape.Line, AnalyticMap.Phasor(x, 0) / 2, null));

        for (var m = 1; m <= AnalyticMap.HarmonicCount(period); m++)
        {
            // Step 1: time.
            var z = AnalyticMap.Phasor(x, m);

            if (mode == PlaneMode.SignalAdaptive)
            {
                // Step 3 directly on the whole coefficient, in its own polarization plane (Theorem 6).
                var pol = PolarizationDecomposition.Decompose(z);
                list.Add(new SpectrumComponent(m, 0, ComponentShape.Circle, pol.Plus.Phasor, pol.Plus));
                list.Add(new SpectrumComponent(m, 0, ComponentShape.Circle, pol.Minus.Phasor, pol.Minus));
                continue;
            }

            // Step 2: channels (sequence components), then Step 3 with symmetry-fixed planes (Theorem 10).
            var q = seq.Analyze(z);
            for (var k = 0; k < n; k++)
            {
                var s = seq.BalancedSet(k);
                var w = q[k] * s;
                if (Operators.SpectralInvariants.IsSelfConjugateSequence(n, k))
                {
                    list.Add(new SpectrumComponent(m, k, ComponentShape.Line, w, null));
                    continue;
                }

                // k < n/2 carries e₊ of the plane (p_k, q_k); k > n/2 is the e₋ of the plane of n − k.
                var kk = 2 * k < n ? k : n - k;
                var (pk, qk) = SequencePlane(seq, kk);
                list.Add(new SpectrumComponent(m, k, ComponentShape.Circle, w,
                    new CircularComponent(q[k], 2 * k < n, pk, qk)));
            }
        }

        if (period % 2 == 0)
            list.Add(new SpectrumComponent(period / 2, -1, ComponentShape.Line, AnalyticMap.Phasor(x, period / 2) / 2, null));

        return new PolarizedHarmonicSpectrum(period, n, mode, list);
    }

    /// <summary>
    /// The oriented orthonormal plane (pₖ, qₖ) = √2 (Re sₖ, Im sₖ) of the sequence pair (k, n − k), 0 &lt; k &lt; n/2.
    /// </summary>
    public static (Vector<double> P, Vector<double> Q) SequencePlane(SequenceTransform seq, int k)
    {
        var s = seq.BalancedSet(k);
        var p = Vector<double>.Build.Dense(s.Count, i => Math.Sqrt(2) * s[i].Real);
        var q = Vector<double>.Build.Dense(s.Count, i => Math.Sqrt(2) * s[i].Imaginary);
        return (p, q);
    }

    /// <summary>Resynthesize x(t) = Σ_components Re(w e^{j2πmt/T}).</summary>
    public PeriodicVectorSignal Reconstruct()
    {
        var flat = new double[Period * Channels];
        foreach (var c in Components)
        for (var t = 0; t < Period; t++)
        {
            var e = Complex.FromPolarCoordinates(1, 2 * Math.PI * ((long)c.Harmonic * t % Period) / Period);
            for (var i = 0; i < Channels; i++) flat[t * Channels + i] += (c.Phasor[i] * e).Real;
        }

        return new PeriodicVectorSignal(Period, Channels, flat);
    }

    /// <summary>
    /// The energy carried by the components: Σ_c weight(m)·‖w_c‖², weight T for DC/Nyquist (where w is real and the
    /// trajectory is w·(±1)^t), T/2 for the other harmonics. Equal to ‖x‖² because each step is energy-preserving.
    /// </summary>
    public double Energy => Components.Sum(c =>
    {
        var weight = c.Harmonic == 0 || 2 * c.Harmonic == Period ? Period : Period / 2.0;
        var norm = c.Phasor.L2Norm();
        return weight * norm * norm;
    });
}

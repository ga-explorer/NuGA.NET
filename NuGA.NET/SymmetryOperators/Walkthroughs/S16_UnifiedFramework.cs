using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.QuadraticSpaces.Signals;
using NuGA.NET.SymmetryOperators.Polarization;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §16 — the unified framework: the polarized harmonic spectrum, Theorem 10 (isotropy of symmetrical
/// components) and Proposition 10.2 (where linearity ends), with check D1 on Dalal's rotor convolution using the
/// existing NuGA.NET implementation (QuadraticSpaces.Signals.VectorSignals.VVConvolve).
///
/// The three-step analysis of a real periodic vector signal x:
///   1. Time      — x̂(m) ∈ ℂⁿ, the channel-wise Fourier coefficient at harmonic m;
///   2. Channels  — the isotypic pieces of Γ; for Γ = ℤₙ the sequence components q_k(m) s_k, q_k(m) = s_kᴴ x̂(m);
///   3. Geometry  — split each piece into circles of opposite sense. For ℤₙ, Theorem 10 says step 2 already did it:
///                  every s_k except the zero and alternating ones is isotropic, i.e. a circle.
///
/// Library types used: <see cref="Isotropy"/>, <see cref="SequenceTransform"/>, <see cref="PolarizedHarmonicSpectrum"/>
/// (Analyze, Components, Energy, Reconstruct), <see cref="PlaneMode"/> and <see cref="PeriodicVectorSignal"/>.
/// </summary>
public static class S16_UnifiedFramework
{
    public static void Run()
    {
        Fmt.Chapter("16", "Harmonics -> symmetry pieces -> circles: the unified framework (Theorem 10, Prop. 10.2)");

        Fmt.Section("Theorem 10: s_k . s_k = 1 if 2k = 0 (mod n), else 0   (Isotropy.SequenceSelfProduct)");
        int mismatches = 0;
        double maxIso = 0, minSelf = double.MaxValue;
        for (var n = 3; n <= 12; n++)
        for (var k = 0; k < n; k++)
        {
            var p = Isotropy.SequenceSelfProduct(n, k);
            var predicted = Isotropy.PredictedSequenceSelfProduct(n, k);
            if (predicted == 1) minSelf = Math.Min(minSelf, p.Magnitude);
            else maxIso = Math.Max(maxIso, p.Magnitude);
            if ((p - predicted).Magnitude > 1e-12) mismatches++;
        }
        Fmt.Line($"n = 3..12, every k: mismatches {mismatches};  max |s_k.s_k| when isotropic {Fmt.E(maxIso)};  min when self-conjugate {Fmt.F(minSelf)}");

        Fmt.Section("So each sequence component traces a circle (or, for k = 0 and k = n/2, a line)");
        var q = new Complex(1.3, -0.4);
        foreach (var n in new[] { 3, 4 })
        {
            var seq = new SequenceTransform(n);
            for (var k = 0; k < n; k++)
            {
                var w = q * seq.BalancedSet(k);
                var spread = Isotropy.RadiusSpread(w);
                Fmt.Line($"n = {n}, k = {k}: " + (spread < 1e-12
                    ? $"circle, radius |q|/sqrt2 = {Fmt.F(q.Magnitude / Math.Sqrt(2))}   (radius spread {Fmt.E(spread)})"
                    : $"line through the origin (oscillates, does not rotate), half-length |q| = {Fmt.F(q.Magnitude)}"));
            }
        }
        Fmt.Line("=> Fortescue's components ARE Dalal's bivector exponentials, with planes fixed by the symmetry.");

        Fmt.Section("The three-step analysis of a random periodic signal (PolarizedHarmonicSpectrum, T = 24)");
        foreach (var n in new[] { 3, 4 })
        {
            const int t = 24;
            var x = PeriodicVectorSignal.Random(t, n, new Random(160 + n));
            var spec = PolarizedHarmonicSpectrum.Analyze(x);
            Fmt.Check($"n = {n}: | ||x||^2 - energy over (harmonic, piece, sense) |", Math.Abs(x.Energy - spec.Energy));
            Fmt.Check($"n = {n}: max |x - Reconstruct()|", spec.Reconstruct().MaxAbsDifference(x));
            if (n != 4) continue;
            Fmt.Line("the components of harmonic 1 for n = 4:");
            foreach (var c in spec.Components.Where(c => c.Harmonic == 1))
                Fmt.Line($"  piece k = {c.Piece}: {c.Shape,-6} size {Fmt.F(c.Size)}" + (c.Circle is null ? "" : $", sense {c.Circle.Sense:+0;-0} in the plane of the pair ({Math.Min(c.Piece, n - c.Piece)}, {n - Math.Min(c.Piece, n - c.Piece)})"));
        }

        Fmt.Section("Prop. 10.2: symmetry-fixed planes are linear, signal-adaptive planes are not (200 random pairs)");
        var rng = new Random(102);
        var fixedErr = new List<double>();
        var adaptiveErr = new List<double>();
        for (var trial = 0; trial < 200; trial++)
        {
            var x1 = PeriodicVectorSignal.Random(24, 3, rng);
            var x2 = PeriodicVectorSignal.Random(24, 3, rng);
            fixedErr.Add(Additivity(PlaneMode.SymmetryFixed, x1, x2));
            adaptiveErr.Add(Additivity(PlaneMode.SignalAdaptive, x1, x2));
        }
        Fmt.Check("PlaneMode.SymmetryFixed:  max relative additivity error", fixedErr.Max());
        Fmt.Value("PlaneMode.SignalAdaptive: median relative additivity error", Fmt.F(Fmt.Median(adaptiveErr), 2));

        Fmt.Section("Check D1: Dalal's rotor convolution (existing NuGA.NET VectorSignals.VVConvolve) is additive only if h is along e1");
        var rd = new Random(41);
        var general = new List<double>();
        var alongE1 = new List<double>();
        for (var trial = 0; trial < 20; trial++)
        {
            const int len = 16, dims = 3;
            var x1 = PeriodicVectorSignal.Random(len, dims, rd).ToArray();
            var x2 = PeriodicVectorSignal.Random(len, dims, rd).ToArray();
            var x12 = x1.Zip(x2, (a, b) => a + b).ToArray();
            var hGeneral = PeriodicVectorSignal.Random(8, dims, rd).ToArray();
            var hE1 = new double[8 * dims];
            for (var s = 0; s < 8; s++) hE1[s * dims] = PeriodicVectorSignal.NextGaussian(rd);   // h(t) = scalar(t) · e1
            general.Add(VvAdditivity(x1, x2, x12, hGeneral, dims));
            alongE1.Add(VvAdditivity(x1, x2, x12, hE1, dims));
        }
        Fmt.Value("general h:  median / min relative additivity error", $"{Fmt.F(Fmt.Median(general), 2)} / {Fmt.F(general.Min(), 2)}");
        Fmt.Check("h along e1: max relative additivity error", alongE1.Max());
        Fmt.Line("=> the rotor convolution with general h is input-adaptive (nonlinear) and outside every class A(G).");
    }

    /// <summary>
    /// Relative additivity error of the spectrum map x ↦ (component phasors): ‖f(x₁ + x₂) − f(x₁) − f(x₂)‖ / ‖f(x₁ + x₂)‖.
    /// </summary>
    private static double Additivity(PlaneMode mode, PeriodicVectorSignal x1, PeriodicVectorSignal x2)
    {
        Vector<Complex> F(PeriodicVectorSignal x) =>
            Vector<Complex>.Build.DenseOfEnumerable(PolarizedHarmonicSpectrum.Analyze(x, mode).Components.SelectMany(c => c.Phasor));
        var f12 = F(x1 + x2);
        return (f12 - F(x1) - F(x2)).L2Norm() / f12.L2Norm();
    }

    private static double VvAdditivity(double[] x1, double[] x2, double[] x12, double[] h, int dims)
    {
        var y12 = VectorSignals.VVConvolve(x12, h, dims).Y;
        var y1 = VectorSignals.VVConvolve(x1, h, dims).Y;
        var y2 = VectorSignals.VVConvolve(x2, h, dims).Y;
        var diff = y12.Select((v, i) => v - y1[i] - y2[i]).ToArray();
        return Math.Sqrt(diff.Sum(v => v * v)) / Math.Sqrt(y12.Sum(v => v * v));
    }
}

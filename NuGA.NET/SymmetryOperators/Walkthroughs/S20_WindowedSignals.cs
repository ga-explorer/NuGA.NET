using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Polarization;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.TimeFrequency;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §20 (v5) — windowed and nonstationary signals: Theorem 14 (channel symmetry commutes with any
/// channel-uniform time–frequency analysis) and Theorem 15 (instantaneous polarization).
///
/// Library types used: <see cref="ChannelUniformAnalysis"/> (STFT, analytic map, piece energies) and
/// <see cref="InstantaneousPolarization"/> (analytic signal, instantaneous ellipse, Lyon's instantaneous symmetrical
/// components, major-axis precession).
///
/// What to take away: Step 2 of the framework (the symmetry split) needs no stationarity at all. Step 3 (the
/// ellipse) is exact for one band-separated component and reports a single precessing ellipse for two unresolved
/// ones.
/// </summary>
public static class S20_WindowedSignals
{
    public static void Run()
    {
        Fmt.Chapter("20", "Windowed and nonstationary signals (Theorems 14 and 15)");
        const int T = 4096;
        var rng = new Random(20);

        Fmt.Section("Theorem 14: sequence projection before or after the STFT / analytic map (random 3-phase signal)");
        var x = Fmt.RandomMatrix(rng, 3, T);
        var stft = ChannelUniformAnalysis.Stft(ChannelUniformAnalysis.Hann(512), 128, T, circular: false);
        var analytic = ChannelUniformAnalysis.Analytic(T);
        var projectors = ChannelUniformAnalysis.SequenceProjectors(3);
        Fmt.Check("max_k |STFT(P_k x) - P_k STFT(x)|   (Hann 512, hop 128)", projectors.Max(p => stft.CommutationDefect(p, x.ToComplex())));
        Fmt.Check("max_k |A(P_k x) - P_k A(x)|   (analytic map)", projectors.Max(p => analytic.CommutationDefect(p, x.ToComplex())));

        Fmt.Section("Theorem 14(b)-(d): a tight frame splits energy over (piece x tile); components are circles per tile");
        const int L = 64, hop = 16, Ts = 512;
        var window = ChannelUniformAnalysis.PeriodicHann(L);
        var (lower, upper) = ChannelUniformAnalysis.CircularStftFrameBounds(window, hop, Ts);
        var xs = Fmt.RandomMatrix(rng, 3, Ts).ToComplex();
        var tiles = ChannelUniformAnalysis.Stft(window, hop, Ts).Apply(xs);
        var energies = ChannelUniformAnalysis.PieceEnergies(tiles, projectors);
        var tileErr = Enumerable.Range(0, tiles.ColumnCount)
            .Max(c => Math.Abs(energies.Sum(e => e[c]) - tiles.Column(c).Sum(z => z.Magnitude * z.Magnitude)));
        Fmt.Value("frame bounds (A, B) of the circular periodic-Hann STFT, L = 64, hop 16", $"({Fmt.F(lower, 6)}, {Fmt.F(upper, 6)})");
        Fmt.Check("|sum of tile energies - A ||x||^2| / that energy",
            Math.Abs(tiles.Enumerate().Sum(z => z.Magnitude * z.Magnitude) - lower * xs.Enumerate().Sum(z => z.Magnitude * z.Magnitude)) /
            tiles.Enumerate().Sum(z => z.Magnitude * z.Magnitude));
        Fmt.Check("max over tiles |sum_k E_k(tile) - E(tile)|", tileErr);
        Fmt.Check("max over tiles |s_k . s_k| of the k = 1, 2 components   (Theorem 10, tile by tile)",
            new[] { 1, 2 }.Max(k => Enumerable.Range(0, tiles.ColumnCount).Max(c =>
            {
                var w = projectors[k] * tiles.Column(c);
                var n2 = w.L2Norm() * w.L2Norm();
                return n2 < 1e-20 ? 0 : Isotropy.BilinearSquare(w).Magnitude / n2;
            })));

        Fmt.Section("Theorem 15(b): a modulated 3-channel ellipse (envelope bandwidth 200 bins)");
        foreach (var carrier in new[] { 400, 150 })
        {
            var (xm, zTrue) = ModulatedEllipse(carrier, 200, new Random(15));
            var z = InstantaneousPolarization.AnalyticSignal(xm);
            var maxTrue = zTrue.Enumerate().Max(c => c.Magnitude);
            var errAnalytic = (z - zTrue).Enumerate().Max(c => c.Magnitude) / maxTrue;
            var errAxes = 0.0;
            for (var t = 0; t < T; t += 64)
            {
                var (a, b) = InstantaneousPolarization.SemiAxes(z.Column(t));
                var (at, bt) = InstantaneousPolarization.SemiAxes(zTrue.Column(t));
                errAxes = Math.Max(errAxes, Math.Max(Math.Abs(a - at), Math.Abs(b - bt)));
                errAxes = Math.Max(errAxes, Math.Abs(InstantaneousPolarization.At(z, t).SemiMajor - a));
            }

            var label = carrier > 200 ? "condition holds" : "condition violated";
            Fmt.Value($"carrier bin {carrier} ({label}): analytic signal vs u e^(jwt), relative", Fmt.E(errAnalytic));
            Fmt.Value($"carrier bin {carrier} ({label}): instantaneous semi-axes vs envelope", Fmt.E(errAxes));
        }

        Fmt.Section("Theorem 15(c): Lyon's instantaneous symmetrical components q(t) = S^H z(t)");
        var zr = InstantaneousPolarization.AnalyticSignal(x);
        var q = InstantaneousPolarization.SymmetricalComponents(zr);
        Fmt.Check("max_t | ||q(t)||^2 - ||z(t)||^2 |   (pointwise Parseval)",
            Enumerable.Range(0, T).Max(t => Math.Abs(Math.Pow(q.Column(t).L2Norm(), 2) - Math.Pow(zr.Column(t).L2Norm(), 2))));
        var u = Vector<Complex>.Build.DenseOfArray([1.0, Complex.FromPolarCoordinates(0.8, -2.2), Complex.FromPolarCoordinates(0.9, 2.0)]);
        var steady = Matrix<double>.Build.Dense(3, T, (i, t) => (u[i] * Complex.FromPolarCoordinates(1, 2 * Math.PI * 50 * t / T)).Real);
        var qs = InstantaneousPolarization.SymmetricalComponents(InstantaneousPolarization.AnalyticSignal(steady));
        var fortescue = new SequenceTransform(3).Analyze(u);
        Fmt.Check("steady state: max |q_k(t) - Fortescue_k e^(jwt)|", Enumerable.Range(0, T).Max(t =>
            Enumerable.Range(0, 3).Max(k => (qs[k, t] - fortescue[k] * Complex.FromPolarCoordinates(1, 2 * Math.PI * 50 * t / T)).Magnitude)));

        Fmt.Section("Theorem 15(d): two unresolved tones (unit positive sequence at bin 400, 0.3 negative at bin 420)");
        var w1 = new SequenceTransform(3).BalancedSet(2);   // abc positive sequence
        var w2 = w1.Conjugate();
        var x2 = Matrix<double>.Build.Dense(3, T, (i, t) =>
            (w1[i] * Complex.FromPolarCoordinates(1, 2 * Math.PI * 400 * t / T) + 0.3 * w2[i] * Complex.FromPolarCoordinates(1, 2 * Math.PI * 420 * t / T)).Real);
        var z2 = InstantaneousPolarization.AnalyticSignal(x2);
        var minors = Enumerable.Range(0, T / 8).Select(i => InstantaneousPolarization.SemiAxes(z2.Column(8 * i)).Minor).ToList();
        Fmt.Value("instantaneous minor semi-axis: min, max   (predicted (1 - 0.3)/sqrt2 = 0.4950)", $"{Fmt.F(minors.Min(), 4)}, {Fmt.F(minors.Max(), 4)}");
        var clarke = new ClarkeTransform(3).Matrix;
        Fmt.Value("major-axis turns over the record   (predicted -10, half the 20-bin separation)",
            Fmt.F(InstantaneousPolarization.MajorAxisTurns(z2, clarke.Row(1), clarke.Row(2)), 3));
        Fmt.Line("One ellipse with constant axes whose orientation precesses: the two components are not separated.");
    }

    private static (Matrix<double> X, Matrix<Complex> ZTrue) ModulatedEllipse(int carrier, int bandwidth, Random rng)
    {
        const int T = 4096;
        var offsets = new[] { new Complex(1, 0), new Complex(0, 0.5), new Complex(0.2, 0) };
        var zTrue = Matrix<Complex>.Build.Dense(3, T);
        for (var i = 0; i < 3; i++)
        {
            var spectrum = new Complex[T];
            for (var m = 0; m < bandwidth; m++) spectrum[m] = new Complex(PeriodicVectorSignal.NextGaussian(rng), PeriodicVectorSignal.NextGaussian(rng));
            for (var m = T - bandwidth + 1; m < T; m++) spectrum[m] = new Complex(PeriodicVectorSignal.NextGaussian(rng), PeriodicVectorSignal.NextGaussian(rng));
            var env = UnitaryDft.Inverse(spectrum);
            var scale = Math.Sqrt(T) / (8.0 * bandwidth);
            for (var t = 0; t < T; t++)
                zTrue[i, t] = (env[t] * scale + offsets[i]) * Complex.FromPolarCoordinates(1, 2 * Math.PI * carrier * t / T);
        }

        return (zTrue.Real(), zTrue);
    }
}

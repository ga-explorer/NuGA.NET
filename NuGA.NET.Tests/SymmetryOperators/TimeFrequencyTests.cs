using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators;
using NuGA.NET.SymmetryOperators.Polarization;
using NuGA.NET.SymmetryOperators.TimeFrequency;
using NuGA.NET.SymmetryOperators.Transforms;
using Xunit;
using static NuGA.NET.Tests.SymmetryOperators.TestHelpers;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.Tests.SymmetryOperators;

/// <summary>Theorems 14 and 15 (§20 of v5, check V3): windowed and nonstationary signals.</summary>
public class TimeFrequencyTests
{
    private static Matrix<double> RandomSignal(int n, int t, Random rng) => RandomMatrix(n, t, rng);

    [Fact]
    public void Thm14_STFT_and_analytic_map_commute_with_sequence_projectors()
    {
        const int T = 4096;
        var rng = Rng(11);
        var x = RandomSignal(3, T, rng).ToComplex();
        var stft = ChannelUniformAnalysis.Stft(ChannelUniformAnalysis.Hann(512), 128, T, circular: false);
        var analytic = ChannelUniformAnalysis.Analytic(T);
        foreach (var p in ChannelUniformAnalysis.SequenceProjectors(3))
        {
            Assert.True(stft.CommutationDefect(p, x) < 1e-11);       // paper: 1.2e-14
            Assert.True(analytic.CommutationDefect(p, x) < 1e-12);   // paper: 1.1e-15
        }
    }

    [Fact]
    public void Thm14b_d_tight_frame_energy_splits_over_pieces_and_tiles()
    {
        const int T = 512, L = 64, hop = 16;
        var window = ChannelUniformAnalysis.PeriodicHann(L);
        var (lower, upper) = ChannelUniformAnalysis.CircularStftFrameBounds(window, hop, T);
        Assert.True(upper - lower < 1e-12);

        var rng = Rng(12);
        var x = RandomSignal(3, T, rng).ToComplex();
        var stft = ChannelUniformAnalysis.Stft(window, hop, T);
        var xs = stft.Apply(x);
        var signalEnergy = x.Enumerate().Sum(z => z.Magnitude * z.Magnitude);
        var frameEnergy = xs.Enumerate().Sum(z => z.Magnitude * z.Magnitude);
        Assert.True(Math.Abs(frameEnergy - lower * signalEnergy) < 1e-9 * frameEnergy);

        var pieces = ChannelUniformAnalysis.PieceEnergies(xs, ChannelUniformAnalysis.SequenceProjectors(3));
        for (var c = 0; c < xs.ColumnCount; c++)
        {
            var tile = xs.Column(c).Sum(z => z.Magnitude * z.Magnitude);
            Assert.True(Math.Abs(pieces.Sum(e => e[c]) - tile) < 1e-10 * Math.Max(1, tile));
        }

        // (c) In every tile the components k = 1, 2 (2k ≢ 0 mod 3) are circles: bilinear square zero.
        var projectors = ChannelUniformAnalysis.SequenceProjectors(3);
        foreach (var k in new[] { 1, 2 })
            for (var c = 0; c < xs.ColumnCount; c += 37)
            {
                var w = projectors[k] * xs.Column(c);
                Assert.True(Isotropy.BilinearSquare(w).Magnitude < 1e-12 * Math.Max(1, w.L2Norm() * w.L2Norm()));
            }
    }

    private static (Matrix<double> X, Matrix<Complex> ZTrue) ModulatedEllipse(int carrier, int bandwidth, Random rng)
    {
        const int T = 4096;
        var offsets = new[] { new Complex(1, 0), new Complex(0, 0.5), new Complex(0.2, 0) };
        var zTrue = Matrix<Complex>.Build.Dense(3, T);
        for (var i = 0; i < 3; i++)
        {
            var spectrum = new Complex[T];
            for (var m = 0; m < bandwidth; m++) spectrum[m] = new Complex(Gaussian(rng), Gaussian(rng));
            for (var m = T - bandwidth + 1; m < T; m++) spectrum[m] = new Complex(Gaussian(rng), Gaussian(rng));
            var u = UnitaryDft.Inverse(spectrum);
            var scale = Math.Sqrt(T) / (8.0 * bandwidth);
            for (var t = 0; t < T; t++)
                zTrue[i, t] = (u[t] * scale + offsets[i]) * Complex.FromPolarCoordinates(1, 2 * Math.PI * carrier * t / T);
        }

        return (zTrue.Real(), zTrue);
    }

    [Theory]
    [InlineData(400, true)]
    [InlineData(150, false)]
    public void Thm15b_Bedrosian_condition_for_modulated_ellipses(int carrier, bool satisfied)
    {
        var (x, zTrue) = ModulatedEllipse(carrier, 200, Rng(13));
        var z = InstantaneousPolarization.AnalyticSignal(x);
        var maxTrue = zTrue.Enumerate().Max(c => c.Magnitude);
        var errAnalytic = (z - zTrue).Enumerate().Max(c => c.Magnitude) / maxTrue;

        var errAxes = 0.0;
        for (var t = 0; t < z.ColumnCount; t += 64)
        {
            var (a, b) = InstantaneousPolarization.SemiAxes(z.Column(t));
            var (at, bt) = InstantaneousPolarization.SemiAxes(zTrue.Column(t));
            errAxes = Math.Max(errAxes, Math.Max(Math.Abs(a - at), Math.Abs(b - bt)));
            var split = InstantaneousPolarization.At(z, t);
            errAxes = Math.Max(errAxes, Math.Abs(split.SemiMajor - a));
            Assert.True(Math.Abs(split.Energy - z.Column(t).L2Norm() * z.Column(t).L2Norm()) < 1e-10); // (a)
        }

        if (satisfied)
        {
            Assert.True(errAnalytic < 1e-10);   // paper: 3.3e-13
            Assert.True(errAxes < 1e-10);       // paper: 1.5e-13
        }
        else
        {
            Assert.True(errAnalytic > 1e-3);    // paper: 2.8e-2
            Assert.True(errAxes > 1e-3);        // paper: 2.1e-2
        }
    }

    [Fact]
    public void Thm15c_instantaneous_symmetrical_components()
    {
        const int T = 4096;
        var rng = Rng(14);
        var x = RandomSignal(3, T, rng);
        var z = InstantaneousPolarization.AnalyticSignal(x);
        var q = InstantaneousPolarization.SymmetricalComponents(z);
        for (var t = 0; t < T; t += 17)
            Assert.True(Math.Abs(q.Column(t).L2Norm() - z.Column(t).L2Norm()) < 1e-12 * Math.Max(1, z.Column(t).L2Norm()));

        // Steady state: Fortescue's phasors times e^{jωt}.
        var u = Vector<Complex>.Build.DenseOfArray([1.0, Complex.FromPolarCoordinates(0.8, -2.2), Complex.FromPolarCoordinates(0.9, 2.0)]);
        var xs = Matrix<double>.Build.Dense(3, T, (i, t) => (u[i] * Complex.FromPolarCoordinates(1, 2 * Math.PI * 50 * t / T)).Real);
        var qs = InstantaneousPolarization.SymmetricalComponents(InstantaneousPolarization.AnalyticSignal(xs));
        var fortescue = new SequenceTransform(3).Analyze(u);
        var err = 0.0;
        for (var t = 0; t < T; t++)
            for (var k = 0; k < 3; k++)
                err = Math.Max(err, (qs[k, t] - fortescue[k] * Complex.FromPolarCoordinates(1, 2 * Math.PI * 50 * t / T)).Magnitude);
        Assert.True(err < 1e-11); // paper: 3.1e-14
    }

    [Fact]
    public void Thm15d_two_unresolved_tones_give_one_precessing_ellipse()
    {
        const int T = 4096;
        var w1 = Vector<Complex>.Build.DenseOfArray([1, Complex.FromPolarCoordinates(1, -2 * Math.PI / 3), Complex.FromPolarCoordinates(1, 2 * Math.PI / 3)]) / Math.Sqrt(3);
        var w2 = w1.Conjugate();
        var x = Matrix<double>.Build.Dense(3, T, (i, t) =>
            (w1[i] * Complex.FromPolarCoordinates(1, 2 * Math.PI * 400 * t / T) +
             0.3 * w2[i] * Complex.FromPolarCoordinates(1, 2 * Math.PI * 420 * t / T)).Real);
        var z = InstantaneousPolarization.AnalyticSignal(x);

        var predictedMinor = (1 - 0.3) / Math.Sqrt(2);
        for (var t = 0; t < T; t += 8)
            Assert.True(Math.Abs(InstantaneousPolarization.SemiAxes(z.Column(t)).Minor - predictedMinor) < 1e-10);

        var clarke = new ClarkeTransform(3).Matrix;
        var turns = InstantaneousPolarization.MajorAxisTurns(z, clarke.Row(1), clarke.Row(2));
        Assert.True(Math.Abs(turns - -10.0) < 1e-6); // paper: −10.000 turns, half the 20-bin separation
    }
}

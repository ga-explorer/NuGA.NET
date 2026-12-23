using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Symmetry;
using NuGA.NET.SymmetryOperators.Transforms;
using Xunit;
using static NuGA.NET.Tests.SymmetryOperators.TestHelpers;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.Tests.SymmetryOperators;

/// <summary>Theorems 3, 4, 5 and Cor. 4.1: checks T3, T4, T5 of Appendix A.</summary>
public class TimeSymmetryTests
{
    [Fact]
    public void T3_two_dimensional_convolution_theorem_pairing_and_Parseval()
    {
        const int n = 3, period = 12;
        var rng = Rng(31);
        var kernel = new double[n, period];
        for (var i = 0; i < n; i++)
        for (var t = 0; t < period; t++)
            kernel[i, t] = Gaussian(rng);

        var h = ConvolutionOperator.FromCirculantKernel(kernel);
        var x = PeriodicVectorSignal.Random(period, n, rng);
        var y = h.Apply(x);

        var bigX = JointDft.Forward(x);
        var bigY = JointDft.Forward(y);
        var surface = h.TransferSurface();

        var worst = 0d;
        for (var k = 0; k < n; k++)
        for (var m = 0; m < period; m++)
            worst = Math.Max(worst, (bigY[k, m] - surface[k, m] * bigX[k, m]).Magnitude);

        Assert.True(worst < 1e-12, $"convolution theorem: {worst}"); // paper: 3.0e-14
        Assert.True(SpectralInvariants.RealPairingDefect(bigX) < 1e-13); // paper: 1.3e-15
        Assert.True(SpectralInvariants.ParsevalDefect(x) < 1e-12 * x.Energy);
        Assert.True(JointDft.Inverse(bigX).MaxAbsDifference(x) < 1e-13);
    }

    [Fact]
    public void T3_equivariant_convolutions_belong_to_the_class_with_equivariant_multipliers()
    {
        const int n = 3, period = 6;
        var rng = Rng(32);
        var channel = SymmetryGroups.CyclicChannelShift(n);
        var h = ConvolutionOperator.RandomEquivariant(channel, period, rng);

        // The convolution matrix commutes with Γ × ℤ_T (Axiom of §6).
        var model = new SymmetrySignalModel(SymmetryGroups.ChannelAndTime(channel, period), period, n);
        Assert.True(model.IsFilter(h.ToMatrix()));

        // Ĥ(m) ∈ End_Γ(ℂᴺ) and Ĥ(−m) = conj Ĥ(m).
        var hHat = h.TransferMatrices();
        var p = channel.Generators[0].ToComplex();
        for (var m = 0; m < period; m++)
        {
            Assert.True((hHat[m] * p - p * hHat[m]).FrobeniusNorm() < 1e-12);
            Assert.True((hHat[(period - m) % period] - hHat[m].Conjugate()).FrobeniusNorm() < 1e-12);
        }

        // A generic (non-equivariant) operator is not in the class, and its projection is.
        var a = RandomMatrix(n * period, n * period, rng);
        Assert.False(model.IsFilter(a));
        Assert.True(model.IsFilter(model.NearestFilter(a)));
        Assert.True(model.Rho(a) > 0.5);
    }

    [Fact]
    public void T4_Hilbert_is_a_complex_structure_on_zero_mean_signals()
    {
        const int period = 24;
        var h = HilbertTransform.Matrix(period, 1);
        var p0 = HilbertTransform.ZeroMeanProjector(period, 1);

        Assert.True(MaxAbs(h * h + p0) < 1e-14); // paper: 3.3e-16

        // H cos(ωt + θ) = sin(ωt + θ) at the fifth harmonic.
        var cos = PeriodicVectorSignal.Sinusoid(period, 5, [1.0], [0.3]);
        var sin = PeriodicVectorSignal.Sinusoid(period, 5, [1.0], [0.3 - Math.PI / 2]);
        Assert.True(HilbertTransform.Apply(cos).MaxAbsDifference(sin) < 1e-13); // paper: 4.1e-15
    }

    [Fact]
    public void T4_time_invariant_operators_commute_with_H_and_have_no_conjugate_part()
    {
        const int period = 24, channels = 2;
        var rng = Rng(41);
        var h = HilbertTransform.Matrix(period, channels);
        var worstCommutator = 0d;
        var worstShare = 0d;

        for (var trial = 0; trial < 50; trial++)
        {
            var taps = Enumerable.Range(0, period).Select(_ => RandomMatrix(channels, channels, rng)).ToArray();
            var a = new ConvolutionOperator(taps).ToMatrix();

            worstCommutator = Math.Max(worstCommutator, MaxAbs(a * h - h * a));
            var conj = HilbertTransform.ConjugatePartOnZeroMean(a, period, channels);
            worstShare = Math.Max(worstShare, conj.FrobeniusNorm() / a.FrobeniusNorm());
        }

        Assert.True(worstCommutator < 1e-12, $"[A, H]: {worstCommutator}");   // paper: 1.3e-15
        Assert.True(worstShare < 1e-13, $"conjugate share: {worstShare}");     // paper: 2.3e-16

        // Contrapositive (Thm 4(c)): a time-varying modulation has a conjugate part.
        var modulation = Matrix<double>.Build.DenseOfDiagonalArray(
            Enumerable.Range(0, period * channels).Select(i => 1 + Math.Cos(2 * Math.PI * 3 * (i / channels) / period)).ToArray());
        Assert.True(HilbertTransform.ConjugatePartOnZeroMean(modulation, period, channels).FrobeniusNorm() > 0.1);
    }

    [Fact]
    public void T4_Cor41_analytic_map_is_an_isometry_up_to_sqrt_T_over_2()
    {
        const int n = 3, period = 24;
        var rng = Rng(42);
        Assert.Equal(66, AnalyticMap.DirectSumRealDimension(n, period));

        // A random signal in 𝒮₀ (remove DC and Nyquist).
        var raw = PeriodicVectorSignal.Random(period, n, rng);
        var x = PeriodicVectorSignal.FromVector(HilbertTransform.ZeroMeanProjector(period, n) * raw.ToVector(), period, n);
        Assert.Equal(66, x.Dimension - 2 * n); // 𝒮₀ has real dimension nT − 2n = 66

        var phasors = AnalyticMap.Forward(x);
        var ratio = Math.Sqrt(x.Energy) / (Math.Sqrt(period / 2.0) * AnalyticMap.DirectSumNorm(phasors));
        Assert.Equal(1.0, ratio, 12);
        Assert.True(AnalyticMap.Inverse(phasors, period).MaxAbsDifference(x) < 1e-13);
    }

    [Fact]
    public void T5_rotating_frame_operator_couples_each_bin_to_its_mirror()
    {
        const int period = 48, baseBin = 6;
        var op = RotatingFrameOperator.FromDqGains(period, baseBin, dGain: 1.0, qGain: 0.6);
        var l = op.ToRealMatrix();

        // Commutes with twisted shifts, not with plain shifts.
        var twisted = op.TwistedShift(1);
        Assert.True(MaxAbs(l * twisted - twisted * l) < 1e-13); // paper: 6.9e-15
        var plain = SymmetryGroups.PlainShiftOnComplexSignal(period, 1);
        Assert.True((l * plain - plain * l).FrobeniusNorm() / l.FrobeniusNorm() > 0.05); // paper: 0.76 (absolute)

        // An input at bin 9 produces output only at bins 9 and 2·6 − 9 = 3, with gains 0.8 and 0.2.
        var z = Enumerable.Range(0, period)
            .Select(t => Complex.FromPolarCoordinates(1, 2 * Math.PI * 9 * t / period)).ToArray();
        var spectrum = UnitaryDft.Forward(op.Apply(z));
        var input = UnitaryDft.Forward(z);
        for (var m = 0; m < period; m++)
            if (m != 9 && m != 3) Assert.True(spectrum[m].Magnitude < 1e-12);

        Assert.Equal(0.8, (spectrum[9] / input[9]).Magnitude, 12);
        Assert.Equal(0.2, spectrum[3].Magnitude / input[9].Magnitude, 12);
        Assert.Equal(3, op.MirrorBin(9));

        // ρ of the mirror pair = |d| / √(g² + d²) = 0.242536 (the value of [4]); also the ρ_J of the whole operator.
        Assert.Equal(0.242536, op.PairRho(9), 6);
        Assert.Equal(0.242536, ComplexStructureSplit.RhoJ(l, PhasorVector.J(period)), 6);

        // Theorem 2 with the twisted-shift group: the operator is in that class (ρ = 0).
        Assert.True(EquivariantProjection.Rho(l, SymmetryGroups.TwistedTimeShift(period, baseBin)) < 1e-13);
    }
}

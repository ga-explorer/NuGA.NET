using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Polarization;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Transforms;
using Xunit;
using static NuGA.NET.Tests.SymmetryOperators.TestHelpers;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.Tests.SymmetryOperators;

/// <summary>Theorem 6, Cor. 6.1, Theorem 10, Prop. 10.2 and the §16 framework: checks T6 and T9 of Appendix A.</summary>
public class PolarizationTests
{
    [Theory]
    [InlineData(3)]
    [InlineData(5)]
    [InlineData(8)]
    public void T6_polarization_reconstruction_Parseval_circles_and_semi_axes(int n)
    {
        var rng = Rng(60 + n);
        for (var trial = 0; trial < 100; trial++)
        {
            var z = RandomComplexVector(n, rng);
            var pol = PolarizationDecomposition.Decompose(z);

            Assert.True(RelativeError(pol.Reconstruct(), z) < 1e-13);                 // paper: 3.8e-15
            Assert.Equal(z.L2Norm() * z.L2Norm(), pol.Energy, 10);                      // paper: 2.3e-14
            Assert.True(Isotropy.RadiusSpread(pol.Plus.Phasor) < 1e-13);               // paper: 3.3e-16
            Assert.True(Isotropy.RadiusSpread(pol.Minus.Phasor) < 1e-13);
            Assert.Equal(-pol.Plus.Sense, pol.Minus.Sense);

            // Semi-axes: compare the closed form with a dense angular sampling of the ellipse.
            double rMin = double.MaxValue, rMax = 0;
            for (var s = 0; s < 4001; s++)
            {
                var e = Complex.FromPolarCoordinates(1, 2 * Math.PI * s / 4001);
                var r = Math.Sqrt(z.Sum(w => Math.Pow((w * e).Real, 2)));
                rMin = Math.Min(rMin, r);
                rMax = Math.Max(rMax, r);
            }

            Assert.True(Math.Abs(pol.SemiMajor - rMax) < 2e-5 * Math.Max(1, rMax)); // paper: 1.5e-5 (grid-limited)
            Assert.True(Math.Abs(pol.SemiMinor - rMin) < 2e-5 * Math.Max(1, rMax));
        }
    }

    [Fact]
    public void T6_linear_polarization_has_equal_circles()
    {
        var a = Vector<double>.Build.DenseOfArray([1.0, -2.0, 0.5]);
        var z = Vector<Complex>.Build.Dense(3, i => new Complex(a[i], 0) * Complex.FromPolarCoordinates(1, 0.7));
        var pol = PolarizationDecomposition.Decompose(z);
        Assert.True(pol.IsLinear);
        Assert.Equal(pol.Plus.Coefficient.Magnitude, pol.Minus.Coefficient.Magnitude, 12);
        Assert.True(pol.SemiMinor < 1e-12);
    }

    [Fact]
    public void T6_Cor61_Fortescue_is_polarization_in_the_Clarke_plane()
    {
        var rng = Rng(61);
        var seq = new SequenceTransform(3);
        for (var trial = 0; trial < 100; trial++)
        {
            // A zero-sum three-phase phasor.
            var u = RandomComplexVector(3, rng);
            var mean = u.Sum() / 3;
            u -= Vector<Complex>.Build.Dense(3, mean);

            var pol = PolarizationDecomposition.Decompose(u);
            var fortescue = new[] { seq.Component(u, 1), seq.Component(u, 2) };
            var circles = new[] { pol.Plus.Phasor, pol.Minus.Phasor };

            // The two circular components are the two sequence components (in some order).
            var direct = RelativeError(circles[0], fortescue[0]) + RelativeError(circles[1], fortescue[1]);
            var swapped = RelativeError(circles[0], fortescue[1]) + RelativeError(circles[1], fortescue[0]);
            Assert.True(Math.Min(direct, swapped) < 1e-12); // paper: 2.5e-14
        }
    }

    [Fact]
    public void T9_Theorem10_isotropy_of_symmetrical_components()
    {
        for (var n = 3; n <= 12; n++)
        for (var k = 0; k < n; k++)
        {
            var computed = Isotropy.SequenceSelfProduct(n, k);
            Assert.True((computed - Isotropy.PredictedSequenceSelfProduct(n, k)).Magnitude < 1e-14);

            var s = new SequenceTransform(n).BalancedSet(k);
            if (Isotropy.PredictedSequenceSelfProduct(n, k) == 0)
                Assert.True(Isotropy.RadiusSpread(s) < 1e-14);          // circle (paper: ≤ 1.2e-15)
            else
                Assert.True(s.All(z => Math.Abs(z.Imaginary) < 1e-14)); // real vector ⇒ trajectory is a line
        }
    }

    [Theory]
    [InlineData(3)]
    [InlineData(4)]
    public void T9_three_step_analysis_preserves_energy_and_reconstructs(int n)
    {
        const int period = 24;
        var x = PeriodicVectorSignal.Random(period, n, Rng(90 + n));

        foreach (var mode in new[] { PlaneMode.SymmetryFixed, PlaneMode.SignalAdaptive })
        {
            var spectrum = PolarizedHarmonicSpectrum.Analyze(x, mode);
            Assert.Equal(x.Energy, spectrum.Energy, 10);                          // paper: 2.2e-16 (relative)
            Assert.True(spectrum.Reconstruct().MaxAbsDifference(x) < 1e-13);    // paper: 1.2e-14
        }

        // Symmetry-fixed mode: sequence pairs are counter-rotating circles in one plane; others are lines.
        var fixedSpectrum = PolarizedHarmonicSpectrum.Analyze(x);
        foreach (var c in fixedSpectrum.Components)
        {
            if (c.Shape == ComponentShape.Circle)
            {
                Assert.True(Isotropy.RadiusSpread(c.Phasor) < 1e-13);
                Assert.Equal(c.Circle!.Coefficient.Magnitude / Math.Sqrt(2), c.Size, 13);
            }
            else
            {
                Assert.True(c.Piece < 0 || 2 * c.Piece % n == 0);
            }
        }
    }

    [Fact]
    public void T9_Prop102_symmetry_fixed_split_is_additive_adaptive_split_is_not()
    {
        const int n = 3, period = 8;
        var rng = Rng(102);
        double worstFixed = 0;
        var adaptive = new List<double>();

        for (var trial = 0; trial < 200; trial++)
        {
            var x1 = PeriodicVectorSignal.Random(period, n, rng);
            var x2 = PeriodicVectorSignal.Random(period, n, rng);

            worstFixed = Math.Max(worstFixed, AdditivityError(x1, x2, PlaneMode.SymmetryFixed));
            adaptive.Add(AdditivityError(x1, x2, PlaneMode.SignalAdaptive));
        }

        Assert.True(worstFixed < 1e-13, $"fixed: {worstFixed}");                    // paper: 6.1e-16
        Assert.True(Median(adaptive) > 0.1, $"adaptive median: {Median(adaptive)}"); // paper: 0.40
    }

    private static double AdditivityError(PeriodicVectorSignal x1, PeriodicVectorSignal x2, PlaneMode mode)
    {
        var s1 = PolarizedHarmonicSpectrum.Analyze(x1, mode).Components;
        var s2 = PolarizedHarmonicSpectrum.Analyze(x2, mode).Components;
        var s12 = PolarizedHarmonicSpectrum.Analyze(x1 + x2, mode).Components;

        double num = 0, den = 0;
        for (var i = 0; i < s12.Count; i++)
        {
            var d = s12[i].Phasor - s1[i].Phasor - s2[i].Phasor;
            num += d.L2Norm() * d.L2Norm();
            den += s12[i].Phasor.L2Norm() * s12[i].Phasor.L2Norm();
        }

        return Math.Sqrt(num / den);
    }
}

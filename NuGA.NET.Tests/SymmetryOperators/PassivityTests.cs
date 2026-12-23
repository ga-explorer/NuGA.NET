using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Passivity;
using NuGA.NET.SymmetryOperators.Symmetry;
using Xunit;
using static NuGA.NET.Tests.SymmetryOperators.TestHelpers;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.Tests.SymmetryOperators;

/// <summary>Theorems 19–21 (§22 of v5, check V5): passivity and stability on the ladder.</summary>
public class PassivityTests
{
    private static readonly ISymmetryGroup Z3WithJ = SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(3);

    [Fact]
    public void Thm19b_projection_preserves_passivity_margin_and_gain()
    {
        var rng = Rng(21);
        for (var trial = 0; trial < 300; trial++)
        {
            var a = RandomMatrix(6, 6, rng);
            var lmin = PassivityAnalysis.MinSymmetricEigenvalue(a);
            if (lmin < 0) a += -lmin * (1 + 0.5 * rng.NextDouble()) * Matrix<double>.Build.DenseIdentity(6);
            var p = Z3WithJ.Average(a);
            Assert.True(PassivityAnalysis.IsPassive(p));
            Assert.True(PassivityAnalysis.MinSymmetricEigenvalue(p) >= PassivityAnalysis.MinSymmetricEigenvalue(a) - 1e-12);
            Assert.True(PassivityAnalysis.Gain(p) <= PassivityAnalysis.Gain(a) + 1e-12);
        }
    }

    [Fact]
    public void Thm19c_certificate_never_certifies_a_non_passive_operator()
    {
        var rng = Rng(22);
        int certified = 0, nonPassiveSmallRho = 0;
        for (var trial = 0; trial < 1000; trial++)
        {
            var b = Z3WithJ.Average(RandomMatrix(6, 6, rng));
            b += (0.05 - PassivityAnalysis.MinSymmetricEigenvalue(b)) * Matrix<double>.Build.DenseIdentity(6);
            var d = RandomMatrix(6, 6, rng);
            d -= Z3WithJ.Average(d);
            d *= 0.12 * rng.NextDouble() / d.L2Norm();
            var a = b + d;
            var cert = PassivityAnalysis.Certify(a, Z3WithJ);
            Assert.True(cert.LowerBound <= PassivityAnalysis.MinSymmetricEigenvalue(a) + 1e-12);   // Weyl
            if (cert.Certified)
            {
                certified++;
                Assert.True(PassivityAnalysis.IsPassive(a));
            }
            else if (!PassivityAnalysis.IsPassive(a)) nonPassiveSmallRho++;
            if (cert.FrobeniusCertified) Assert.True(cert.Certified);
        }

        Assert.True(certified > 100);         // paper: 2 095 of 5 000
        Assert.True(nonPassiveSmallRho > 0);  // the converse fails
    }

    [Fact]
    public void Thm19a_blockwise_passivity_on_the_sequence_harmonic_grid()
    {
        var rng = Rng(23);
        const int n = 3, T = 12;
        var raw = new Complex[n, T];
        for (var k = 0; k < n; k++)
        for (var m = 0; m < T; m++)
            raw[k, m] = new Complex(Gaussian(rng), Gaussian(rng));
        var h = PassivityAnalysis.Symmetrize(raw);
        var shift = -Math.Min(0, PassivityAnalysis.MinRealPart(h));
        for (var k = 0; k < n; k++)
        for (var m = 0; m < T; m++)
            h[k, m] += shift;

        var a = PassivityAnalysis.OperatorFromSurface(h);
        Assert.True(Math.Abs(PassivityAnalysis.MinSymmetricEigenvalue(a)) < 1e-12);  // paper: −2.1e-16 (min Re H = 0)

        // One conjugate pair of bins made −0.1.
        h[1, 2] -= h[1, 2].Real + 0.1;
        h[2, 10] = Complex.Conjugate(h[1, 2]);
        var bad = PassivityAnalysis.OperatorFromSurface(h);
        Assert.Equal(-0.1, PassivityAnalysis.MinSymmetricEigenvalue(bad), 10);
        Assert.Equal(-0.1, PassivityAnalysis.MinRealPart(h), 12);
    }

    [Fact]
    public void Thm20_augmented_blocks_equal_the_direct_test()
    {
        var rng = Rng(24);
        const int T = 48;
        var a = Enumerable.Range(0, T).Select(_ => new Complex(Gaussian(rng), Gaussian(rng))).ToArray();
        var b = Enumerable.Range(0, T).Select(_ => new Complex(Gaussian(rng), Gaussian(rng))).ToArray();
        foreach (var baseBin in new[] { 0, 5 })
        {
            var op = RotatingFrameOperator.FromMultipliers(baseBin, a, b);
            var direct = PassivityAnalysis.MinSymmetricEigenvalue(op.ToRealMatrix());
            Assert.True(Math.Abs(op.MinAugmentedHermitianEigenvalue() - direct) < 1e-10); // frame-independent
        }

        // Lossless, purely conjugate-linear operator: A = 0, odd B(ν) = j sin(2πν/T).
        var zero = new Complex[T];
        var odd = Enumerable.Range(0, T).Select(nu => new Complex(0, Math.Sin(2 * Math.PI * nu / T))).ToArray();
        var lossless = RotatingFrameOperator.FromMultipliers(0, zero, odd);
        Assert.True(MaxAbs(PassivityAnalysis.SymmetricPart(lossless.ToRealMatrix())) < 1e-14); // paper 8.3e-17
        Assert.True(lossless.IsPassive());
    }

    [Fact]
    public void Thm20b_memoryless_maps_and_the_dq_example()
    {
        var dq = MemorylessPassivity.FromDqGains(1.0, 0.6);
        Assert.True(dq.IsPassive);
        Assert.Equal(0.2425, dq.RhoJ, 4);
        var fromOp = RotatingFrameOperator.FromDqGains(12, 1, 1.0, 0.6);
        Assert.True(fromOp.IsPassive());

        var rng = Rng(25);
        var worst = 0.0;
        for (var trial = 0; trial < 20000; trial++)
        {
            var m = RandomMatrix(2, 2, rng);
            var split = MemorylessPassivity.FromMatrix(m);
            Assert.Equal(PassivityAnalysis.IsPassive(m, 1e-12), split.IsPassive || Math.Abs(split.R - split.ConjugateMagnitude) < 1e-9);
            if (split.IsPassive) worst = Math.Max(worst, split.RhoJ);
        }

        Assert.True(worst <= MemorylessPassivity.PassiveRhoBound + 1e-12);
        Assert.True(worst > 0.69); // paper: 0.7069 over 2e5 maps
    }

    [Fact]
    public void Thm21_balanced_loop_per_sequence_eigenvalues_and_unbalance_margin()
    {
        var loop = BalancedStability.PaperExample();
        var mu = loop.SequenceEigenvalues;
        Assert.Equal(-0.1, mu[0].Real, 12);
        Assert.Equal(-2.05, mu[1].Real, 12);
        Assert.Equal(1.4722, Math.Abs(mu[1].Imaginary), 4);
        Assert.Equal(0.1, loop.Margin, 12);
        Assert.True(loop.NormalityDefect < 1e-14);

        foreach (var z in loop.Loop.Matrix.Evd().EigenValues)
            Assert.True(mu.Min(m => (m - z).Magnitude) < 1e-12); // paper: 1.4e-15

        var rng = Rng(26);
        int certified = 0, beyondUnstable = 0;
        for (var trial = 0; trial < 4000; trial++)
        {
            var d = RandomMatrix(3, 3, rng);
            var s = 2 * loop.Margin * rng.NextDouble();
            var delta = (d * (s / d.L2Norm())).ToComplex();
            var stable = loop.SpectralAbscissa(delta) < 0;
            if (loop.Certifies(delta))
            {
                certified++;
                Assert.True(stable);
            }
            else if (!stable) beyondUnstable++;
        }

        Assert.True(certified > 1000);
        Assert.True(beyondUnstable > 0); // the bound is not vacuous
    }
}

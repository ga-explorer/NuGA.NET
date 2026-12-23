using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Passivity;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Symmetry;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §22 (v5) — passivity and stability on the ladder: Theorem 19 (blockwise tests, projection preserves
/// passivity and gain, a certificate from the symmetry residual), Theorem 20 (rotating-frame operators, augmented
/// mirror blocks) and Theorem 21 (balanced loops, per-sequence eigenvalues, an unbalance margin).
///
/// Library types used: <see cref="PassivityAnalysis"/>, <see cref="PassivityCertificate"/>,
/// <see cref="MemorylessPassivity"/>, <see cref="RotatingFrameOperator"/> (AugmentedBlock, IsPassive) and
/// <see cref="BalancedStability"/>.
/// </summary>
public static class S22_PassivityAndStability
{
    public static void Run()
    {
        Fmt.Chapter("22", "Passivity and stability on the ladder (Theorems 19-21)");
        var rng = new Random(22);
        var g = SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(3);
        var id6 = Matrix<double>.Build.DenseIdentity(6);

        Fmt.Section("Theorem 19(b): projection onto Z3 x U(1)_J preserves passivity, margin and gain (2000 random passive A)");
        int vPass = 0, vMargin = 0, vGain = 0;
        for (var trial = 0; trial < 2000; trial++)
        {
            var a = Fmt.RandomMatrix(rng, 6, 6);
            var l = PassivityAnalysis.MinSymmetricEigenvalue(a);
            if (l < 0) a += -l * (1 + 0.5 * rng.NextDouble()) * id6;
            var p = g.Average(a);
            if (!PassivityAnalysis.IsPassive(p)) vPass++;
            if (PassivityAnalysis.MinSymmetricEigenvalue(p) < PassivityAnalysis.MinSymmetricEigenvalue(a) - 1e-12) vMargin++;
            if (PassivityAnalysis.Gain(p) > PassivityAnalysis.Gain(a) + 1e-12) vGain++;
        }

        Fmt.Value("violations: passivity, margin, gain", $"{vPass}, {vMargin}, {vGain}");

        Fmt.Section("Theorem 19(c): certificate ||A - P_G A|| < lambda_min(sym P_G A) on 5000 near-symmetric operators");
        int certified = 0, failures = 0;
        double? nonPassiveRho = null;
        for (var trial = 0; trial < 5000; trial++)
        {
            var b = g.Average(Fmt.RandomMatrix(rng, 6, 6));
            b += (0.05 - PassivityAnalysis.MinSymmetricEigenvalue(b)) * id6;
            var d = Fmt.RandomMatrix(rng, 6, 6);
            d -= g.Average(d);
            d *= 0.12 * rng.NextDouble() / d.L2Norm();
            var a = b + d;
            var cert = PassivityAnalysis.Certify(a, g);
            if (cert.Certified)
            {
                certified++;
                if (!PassivityAnalysis.IsPassive(a)) failures++;
            }
            else if (!PassivityAnalysis.IsPassive(a) && nonPassiveRho is null)
                nonPassiveRho = EquivariantProjection.Rho(a, g);
        }

        Fmt.Value("certified, of which non-passive", $"{certified}, {failures}");
        Fmt.Value("a non-passive operator with a passive projection has rho_G", nonPassiveRho is { } r ? Fmt.F(r, 3) : "-");

        Fmt.Section("Theorem 19(a): a Z3 x Z12 filter is passive iff Re H(k, m) >= 0 on the grid");
        const int n = 3, T = 12;
        var raw = new Complex[n, T];
        for (var k = 0; k < n; k++)
        for (var m = 0; m < T; m++)
            raw[k, m] = new Complex(PeriodicVectorSignal.NextGaussian(rng), PeriodicVectorSignal.NextGaussian(rng));
        var h = PassivityAnalysis.Symmetrize(raw);
        var shift = -Math.Min(0, PassivityAnalysis.MinRealPart(h));
        for (var k = 0; k < n; k++)
        for (var m = 0; m < T; m++)
            h[k, m] += shift;
        Fmt.Value("min Re H = 0: lambda_min(sym A)", Fmt.E(PassivityAnalysis.MinSymmetricEigenvalue(PassivityAnalysis.OperatorFromSurface(h))));
        h[1, 2] -= h[1, 2].Real + 0.1;
        h[2, 10] = Complex.Conjugate(h[1, 2]);
        Fmt.Value("one conjugate pair of bins at Re H = -0.1: lambda_min(sym A)", Fmt.F(PassivityAnalysis.MinSymmetricEigenvalue(PassivityAnalysis.OperatorFromSurface(h)), 3));

        Fmt.Section("Theorem 20: rotating-frame operators, one augmented 2 x 2 block per mirror pair");
        const int Tr = 48;
        var am = Enumerable.Range(0, Tr).Select(_ => new Complex(PeriodicVectorSignal.NextGaussian(rng), PeriodicVectorSignal.NextGaussian(rng))).ToArray();
        var bm = Enumerable.Range(0, Tr).Select(_ => new Complex(PeriodicVectorSignal.NextGaussian(rng), PeriodicVectorSignal.NextGaussian(rng))).ToArray();
        var rf = RotatingFrameOperator.FromMultipliers(5, am, bm);
        Fmt.Value("random dynamic operator (T = 48): augmented-block min, direct min eigenvalue",
            $"{Fmt.F(rf.MinAugmentedHermitianEigenvalue(), 4)}, {Fmt.F(PassivityAnalysis.MinSymmetricEigenvalue(rf.ToRealMatrix()), 4)}");
        var odd = Enumerable.Range(0, Tr).Select(nu => new Complex(0, Math.Sin(2 * Math.PI * nu / Tr))).ToArray();
        var lossless = RotatingFrameOperator.FromMultipliers(0, new Complex[Tr], odd);
        Fmt.Check("lossless purely conjugate-linear operator (A = 0, odd B): || sym part ||",
            PassivityAnalysis.SymmetricPart(lossless.ToRealMatrix()).FrobeniusNorm());

        var dq = MemorylessPassivity.FromDqGains(1.0, 0.6);
        Fmt.Value("dq example of [4] (axis gains 1.0, 0.6): passive, rho_J", $"{dq.IsPassive}, {Fmt.F(dq.RhoJ, 4)}");
        var worst = 0.0;
        for (var trial = 0; trial < 200_000; trial++)
        {
            var split = MemorylessPassivity.FromMatrix(Fmt.RandomMatrix(rng, 2, 2));
            if (split.IsPassive) worst = Math.Max(worst, split.RhoJ);
        }

        Fmt.Value("largest rho_J among passive random 2 x 2 maps (bound 1/sqrt2 = 0.7071)", Fmt.F(worst, 4));

        Fmt.Section("Theorem 21: a balanced three-phase loop, A_cl = circ(-1, 0.6, 0.3) - circ(0.4, -0.9, 0.5)");
        var loop = BalancedStability.PaperExample();
        Fmt.Value("per-sequence eigenvalues mu_k", Fmt.V(loop.SequenceEigenvalues, 4));
        Fmt.Check("max distance from state-space eigenvalues to the mu_k",
            loop.Loop.Matrix.Evd().EigenValues.Max(z => loop.SequenceEigenvalues.Min(mu => (mu - z).Magnitude)));
        Fmt.Value("margin delta, normality defect", $"{Fmt.F(loop.Margin, 4)}, {Fmt.E(loop.NormalityDefect)}");
        int inside = 0, insideUnstable = 0, beyondUnstable = 0;
        for (var trial = 0; trial < 20000; trial++)
        {
            var d = Fmt.RandomMatrix(rng, 3, 3);
            var delta = (d * (2 * loop.Margin * rng.NextDouble() / d.L2Norm())).ToComplex();
            var stable = loop.SpectralAbscissa(delta) < 0;
            if (loop.Certifies(delta))
            {
                inside++;
                if (!stable) insideUnstable++;
            }
            else if (!stable) beyondUnstable++;
        }

        Fmt.Value("random unbalanced perturbations with ||Delta|| < delta: count, unstable", $"{inside}, {insideUnstable}");
        Fmt.Value("beyond the margin: unstable (the bound is not vacuous)", beyondUnstable.ToString());
    }
}

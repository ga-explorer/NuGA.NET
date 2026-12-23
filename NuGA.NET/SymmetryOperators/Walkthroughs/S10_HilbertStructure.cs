using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §10 — Theorem 4 (the Hilbert transform as complex structure) and Corollary 4.1.
///
/// At one frequency, "time shift" and "multiply by e^{jωτ}" are the same thing, so phasor operators that are
/// time-invariant are automatically complex-linear. Theorem 4 lifts this to whole time signals: the Hilbert
/// transform H plays the role of j (H² = −I on signals without DC and Nyquist), every time-invariant operator
/// commutes with it, and so a conjugate-linear part can only come from time variation.
///
/// Library types used: <see cref="HilbertTransform"/> (Matrix, ZeroMeanProjector, Apply, ConjugatePartOnZeroMean),
/// <see cref="ConvolutionOperator"/>, <see cref="PeriodicVectorSignal.Sinusoid"/> and <see cref="AnalyticMap"/>.
/// </summary>
public static class S10_HilbertStructure
{
    public static void Run()
    {
        Fmt.Chapter("10", "The Hilbert transform is the complex structure J on time signals (Theorem 4)");

        const int t = 24;
        var h = HilbertTransform.Matrix(t, 1);
        var p0 = HilbertTransform.ZeroMeanProjector(t, 1);

        Fmt.Section("(a) H^2 = -I on S0 (signals without DC or Nyquist)");
        Fmt.Check("|| H^2 + P0 ||", (h * h + p0).FrobeniusNorm());
        const int harmonic = 5;
        const double theta = 0.3;
        var cos = PeriodicVectorSignal.Sinusoid(t, harmonic, [1.0], [theta]);
        var sin = PeriodicVectorSignal.Sinusoid(t, harmonic, [1.0], [theta - Math.PI / 2]);   // sin(u) = cos(u − π/2)
        Fmt.Check($"max |H cos(w t + 0.3) - sin(w t + 0.3)|  at harmonic {harmonic}", HilbertTransform.Apply(cos).MaxAbsDifference(sin));
        Fmt.Line("=> on one harmonic, H is exactly the quarter-turn J of the phasor embedding.");

        Fmt.Section("(b) every time-invariant operator commutes with H, so its conjugate part is 0");
        var rng = new Random(10);
        double maxComm = 0, maxShare = 0;
        for (var trial = 0; trial < 50; trial++)
        {
            // A random scalar LTI system: a convolution with 1 x 1 taps.
            var taps = Enumerable.Range(0, t).Select(_ => Fmt.RandomMatrix(rng, 1, 1)).ToList();
            var a = new ConvolutionOperator(taps).ToMatrix();
            maxComm = Math.Max(maxComm, LinearAlgebraKernels.Commutator(a, h).FrobeniusNorm() / a.FrobeniusNorm());
            maxShare = Math.Max(maxShare, ConjugateShare(a, t, p0));
        }
        Fmt.Check("max ||[A, H]|| / ||A|| over 50 random convolutions", maxComm);
        Fmt.Check("max ||A_minus|| / ||A||  (HilbertTransform.ConjugatePartOnZeroMean)", maxShare);

        Fmt.Section("(c) contrapositive: a time-VARYING operator has a conjugate-linear part");
        // Multiplication by a time-varying gain g(t) = 1 + 0.5 cos(2π·3t/T) (amplitude modulation).
        var mod = Matrix<double>.Build.DenseOfDiagonalArray(Enumerable.Range(0, t).Select(k => 1 + 0.5 * Math.Cos(2 * Math.PI * 3 * k / t)).ToArray());
        Fmt.Value("modulator: ||A_minus|| / ||A||   (nonzero => not time-invariant)", Fmt.F(ConjugateShare(mod, t, p0)));

        Fmt.Section("Corollary 4.1: the time-signal space and the harmonic direct sum are one space (AnalyticMap)");
        const int n = 3;
        var x = PeriodicVectorSignal.Random(t, n, rng);
        var x0 = PeriodicVectorSignal.FromVector(HilbertTransform.ZeroMeanProjector(t, n) * x.ToVector(), t, n);   // remove DC, Nyquist
        var phasors = AnalyticMap.Forward(x0);
        Fmt.Line($"real dimension of S0 (n = 3, T = 24): {x.Dimension - 2 * n}     of the direct sum over m = 1..{AnalyticMap.HarmonicCount(t)}: {AnalyticMap.DirectSumRealDimension(n, t)}");
        Fmt.Value("norm ratio  sqrt(T/2) ||(x^(m))_m|| / ||x||   (an isometry up to sqrt(T/2))",
            Fmt.F(Math.Sqrt(t / 2.0) * AnalyticMap.DirectSumNorm(phasors) / Math.Sqrt(x0.Energy)));
        Fmt.Check("max |AnalyticMap.Inverse(Forward(x)) - x|", AnalyticMap.Inverse(phasors, t).MaxAbsDifference(x0));
        Fmt.Line("=> 'direct sum of harmonics' and 'tensor product' designs differ only in which operators they allow.");
    }

    /// <summary>‖A₋‖ / ‖P₀AP₀‖: H is a complex structure only on 𝒮₀, so the split is taken there.</summary>
    private static double ConjugateShare(Matrix<double> a, int t, Matrix<double> p0) =>
        HilbertTransform.ConjugatePartOnZeroMean(a, t, 1).FrobeniusNorm() / (p0 * a * p0).FrobeniusNorm();
}

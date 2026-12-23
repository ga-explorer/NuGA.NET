using Complex = System.Numerics.Complex;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Operators;

/// <summary>
/// Theorem 9 (invariants of the class), §14, as numerical checks.
/// <list type="bullet">
/// <item>(a) Parseval: energy splits additively over isotypic block × frequency; for Γ = ℤₙ over (sequence k,
/// harmonic m) — <see cref="ParsevalDefect"/>.</item>
/// <item>(b) Real-signal pairing: X(−k, −m) = conj X(k, m) — <see cref="RealPairingDefect"/>.</item>
/// <item>(c) Self-conjugate sectors: the zero sequence and (even n) the alternating sequence are real-type pieces of
/// ℤₙ; DC and Nyquist are their counterparts in time. On them J (or H) is undefined —
/// <see cref="IsSelfConjugateSequence"/>, <see cref="HilbertTransform.ZeroMeanProjector"/>.</item>
/// <item>(d) Reciprocity: Z = Zᵀ ⇒ λₖ = λ_{n−k} — <see cref="CirculantOperator.ReciprocityGap"/>.</item>
/// <item>(e) Order four: the cross-channel transform is the fixed rotor Qₙ with Qₙ⁴ = I —
/// <see cref="RealifiedDftRotor"/>.</item>
/// </list>
/// </summary>
public static class SpectralInvariants
{
    /// <summary>|‖x‖² − Σ_{k,m} |X(k, m)|²| for the 2-D DFT (Theorem 9(a)).</summary>
    public static double ParsevalDefect(PeriodicVectorSignal x) => Math.Abs(x.Energy - JointDft.Energy(JointDft.Forward(x)));

    /// <summary>max_{k,m} |X(−k, −m) − conj X(k, m)| (Theorem 9(b)).</summary>
    public static double RealPairingDefect(Complex[,] spectrum)
    {
        int n = spectrum.GetLength(0), period = spectrum.GetLength(1);
        var worst = 0d;
        for (var k = 0; k < n; k++)
        for (var m = 0; m < period; m++)
        {
            var mirror = spectrum[LinearAlgebraKernels.Mod(-k, n), LinearAlgebraKernels.Mod(-m, period)];
            worst = Math.Max(worst, (mirror - Complex.Conjugate(spectrum[k, m])).Magnitude);
        }

        return worst;
    }

    /// <summary>
    /// True for the self-conjugate sequences k ≡ −k (mod n): k = 0 and, for even n, k = n/2 (Theorem 9(c)).
    /// They are exactly the k with 2k ≡ 0 (mod n), the non-isotropic ones of Theorem 10.
    /// </summary>
    public static bool IsSelfConjugateSequence(int n, int k) => LinearAlgebraKernels.Mod(2 * k, n) == 0;
}

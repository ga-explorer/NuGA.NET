using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Symmetry;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Passivity;

/// <summary>
/// Theorem 19's certificate for one operator A and one symmetry G.
/// </summary>
/// <param name="Margin">ε = λ_min(sym 𝒫_G A), the passivity margin of the symmetric approximation.</param>
/// <param name="Residual">‖A − 𝒫_G A‖₂ (spectral norm).</param>
/// <param name="FrobeniusResidual">ρ_G(A)·‖A‖_F = ‖A − 𝒫_G A‖_F, the computable upper bound of the residual.</param>
/// <param name="LowerBound">ε − ‖A − 𝒫_G A‖₂ ≤ λ_min(sym A) (Weyl).</param>
public sealed record PassivityCertificate(double Margin, double Residual, double FrobeniusResidual, double LowerBound)
{
    /// <summary>‖A − 𝒫_G A‖₂ &lt; ε: A is strictly passive.</summary>
    public bool Certified => Residual < Margin;

    /// <summary>The sufficient computable form ρ_G(A)‖A‖_F &lt; ε.</summary>
    public bool FrobeniusCertified => FrobeniusResidual < Margin;
}

/// <summary>
/// Theorem 19 (passivity and gain on every rung), §22 of v5. A bounded real-linear operator A (an immittance) is
/// passive if ⟨x, Ax⟩ ≥ 0 for all x, i.e. its symmetric part ½(A + Aᵀ) is positive semidefinite; it has margin ε if
/// ⟨x, Ax⟩ ≥ ε‖x‖²; its L² gain is ‖A‖. These are the Fourier-domain (non-causal) notions of dissipativity.
/// <para>
/// (a) Blockwise. For A ∈ 𝒜(Γ × shifts), A is passive iff every block transfer has PSD Hermitian part, and
/// ‖A‖ = max ‖Ĥ_ρ(ω)‖. For Γ = ℤₙ: Re H(k, m) ≥ 0 on the whole (sequence, harmonic) grid
/// (<see cref="OperatorFromSurface"/>, <see cref="MinRealPart"/>).
/// </para>
/// <para>
/// (b) Projection preserves passivity and gain: λ_min(sym 𝒫_G A) ≥ λ_min(sym A) and ‖𝒫_G A‖ ≤ ‖A‖. The converse
/// fails: a non-passive operator can have a passive projection and a small ρ_G.
/// </para>
/// <para>
/// (c) Certificate: λ_min(sym A) ≥ λ_min(sym 𝒫_G A) − ‖A − 𝒫_G A‖, so A is strictly passive when the symmetric
/// approximation has margin ε and ‖A − 𝒫_G A‖ &lt; ε; ρ_G(A)‖A‖_F &lt; ε is a sufficient computable form
/// (<see cref="Certify"/>).
/// </para>
/// </summary>
public static class PassivityAnalysis
{
    /// <summary>½(A + Aᵀ).</summary>
    public static Matrix<double> SymmetricPart(Matrix<double> a) => 0.5 * (a + a.Transpose());

    /// <summary>λ_min(½(A + Aᵀ)): the passivity margin (negative when A is not passive).</summary>
    public static double MinSymmetricEigenvalue(Matrix<double> a) =>
        SymmetricPart(a).Evd(Symmetricity.Symmetric).EigenValues.Min(z => z.Real);

    /// <summary>Passive: λ_min(sym A) ≥ −tolerance.</summary>
    public static bool IsPassive(Matrix<double> a, double tolerance = 1e-12) => MinSymmetricEigenvalue(a) >= -tolerance;

    /// <summary>The L² gain ‖A‖₂ (largest singular value).</summary>
    public static double Gain(Matrix<double> a) => a.L2Norm();

    /// <summary>Theorem 19(c) for A and G.</summary>
    public static PassivityCertificate Certify(Matrix<double> a, ISymmetryGroup group)
    {
        var projected = group.Average(a);
        var margin = MinSymmetricEigenvalue(projected);
        var residual = a - projected;
        var spectral = residual.L2Norm();
        return new PassivityCertificate(margin, spectral, residual.FrobeniusNorm(), margin - spectral);
    }

    /// <summary>
    /// The real operator on ℝ^{nT} (layout t · n + i) of a ℤₙ × ℤ_T convolution with transfer surface H(k, m), i.e.
    /// W⁻¹ diag(H) W with W = F_T ⊗ F_n. It is real when H(−k, −m) = conj H(k, m) (checked).
    /// </summary>
    public static Matrix<double> OperatorFromSurface(Complex[,] surface)
    {
        var n = surface.GetLength(0);
        var period = surface.GetLength(1);
        var w = UnitaryDft.Matrix(period).KroneckerProduct(UnitaryDft.Matrix(n));
        var d = Matrix<Complex>.Build.DenseOfDiagonalArray(
            Enumerable.Range(0, n * period).Select(idx => surface[idx % n, idx / n]).ToArray());
        var a = w.ConjugateTranspose() * d * w;
        var imaginary = a.Enumerate().Max(z => Math.Abs(z.Imaginary));
        if (imaginary > 1e-9 * Math.Max(1, a.Enumerate().Max(z => z.Magnitude)))
            throw new ArgumentException("The surface must satisfy H(−k, −m) = conj H(k, m) for a real operator.", nameof(surface));
        return a.Real();
    }

    /// <summary>min over (k, m) of Re H(k, m): by Theorem 19(a) the operator is passive iff this is ≥ 0, and it equals λ_min(sym A).</summary>
    public static double MinRealPart(Complex[,] surface) => surface.Cast<Complex>().Min(z => z.Real);

    /// <summary>
    /// Make a transfer surface conjugate-symmetric, H ← ½(H + conj H(−k, −m)), so that its operator is real.
    /// </summary>
    public static Complex[,] Symmetrize(Complex[,] surface)
    {
        var n = surface.GetLength(0);
        var period = surface.GetLength(1);
        var result = new Complex[n, period];
        for (var k = 0; k < n; k++)
        for (var m = 0; m < period; m++)
            result[k, m] = 0.5 * (surface[k, m] + Complex.Conjugate(surface[LinearAlgebraKernels.Mod(-k, n), LinearAlgebraKernels.Mod(-m, period)]));
        return result;
    }
}

/// <summary>
/// Theorem 20(b), §22 of v5: a memoryless real 2 × 2 map on the dq plane, written as r I + s J (complex-linear part,
/// r + js) plus a symmetric traceless part of norm |b| (conjugate-linear part b). It is passive iff r ≥ |b|, and then
/// ρ_J = |b| / √(r² + s² + |b|²) ≤ 1/√2, with equality only if s = 0 and r = |b|.
/// </summary>
/// <param name="R">Re of the complex-linear gain, (M₀₀ + M₁₁)/2.</param>
/// <param name="S">Im of the complex-linear gain, (M₁₀ − M₀₁)/2.</param>
/// <param name="ConjugateMagnitude">|b| = |((M₀₀ − M₁₁) + j(M₀₁ + M₁₀))/2|.</param>
public sealed record MemorylessPassivity(double R, double S, double ConjugateMagnitude)
{
    /// <summary>Split a real 2 × 2 map.</summary>
    public static MemorylessPassivity FromMatrix(Matrix<double> m)
    {
        if (m.RowCount != 2 || m.ColumnCount != 2) throw new ArgumentException("A 2 × 2 map is required.", nameof(m));
        var r = 0.5 * (m[0, 0] + m[1, 1]);
        var s = 0.5 * (m[1, 0] - m[0, 1]);
        var p = 0.5 * (m[0, 0] - m[1, 1]);
        var q = 0.5 * (m[0, 1] + m[1, 0]);
        return new MemorylessPassivity(r, s, Math.Sqrt(p * p + q * q));
    }

    /// <summary>d- and q-axis gains: r = (d + q)/2, s = 0, |b| = |d − q|/2.</summary>
    public static MemorylessPassivity FromDqGains(double dGain, double qGain) =>
        new(0.5 * (dGain + qGain), 0, 0.5 * Math.Abs(dGain - qGain));

    /// <summary>Passive iff r ≥ |b|.</summary>
    public bool IsPassive => R >= ConjugateMagnitude - 1e-15;

    /// <summary>ρ_J = |b| / √(r² + s² + |b|²), the conjugate-linear share (Theorem 2 with G = U(1)_J).</summary>
    public double RhoJ
    {
        get
        {
            var d = Math.Sqrt(R * R + S * S + ConjugateMagnitude * ConjugateMagnitude);
            return d == 0 ? 0 : ConjugateMagnitude / d;
        }
    }

    /// <summary>The bound 1/√2 on ρ_J of a passive memoryless map.</summary>
    public static double PassiveRhoBound => 1 / Math.Sqrt(2);
}

/// <summary>
/// Theorem 21 (interconnection and stability), §22 of v5.
/// <para>
/// (a) 𝒜(G) is an algebra closed under inverses, so a feedback loop of G-equivariant parts is G-equivariant and
/// block diagonal; stability and invertibility factor into one test per block: n scalar tests on the sequence loop
/// gains for ℤₙ, ⌊n/2⌋ + 1 for Dₙ, one c × c test per sequence for c coupled circuits, one 2 × 2 test per mirror pair
/// in the rotating-frame class.
/// </para>
/// <para>
/// (b) Unbalance margin. If the balanced closed-loop state matrix A_G ∈ 𝒜(G) is normal (every complex circulant is),
/// with margin δ = −max_ρ Re μ_ρ, then A_G + Δ is stable for every Δ, balanced or not, with ‖Δ‖ &lt; δ (Bauer–Fike).
/// With Δ = A − 𝒫_G A this is the symmetry-residual condition ρ_G(A)‖A‖_F &lt; δ.
/// </para>
/// </summary>
public sealed class BalancedStability
{
    /// <summary>Analyze the balanced (circulant) state matrix with first column c (real or complex).</summary>
    public BalancedStability(IReadOnlyList<Complex> firstColumn)
    {
        Loop = new CirculantOperator(firstColumn);
        SequenceEigenvalues = Loop.Eigenvalues;
        Margin = -SequenceEigenvalues.Max(z => z.Real);
    }

    /// <summary>The balanced closed-loop state matrix A_G as a circulant.</summary>
    public CirculantOperator Loop { get; }

    /// <summary>The per-sequence eigenvalues μₖ (one scalar test per sequence).</summary>
    public Complex[] SequenceEigenvalues { get; }

    /// <summary>δ = −maxₖ Re μₖ; positive when the balanced loop is stable.</summary>
    public double Margin { get; }

    /// <summary>Stable: every Re μₖ &lt; 0.</summary>
    public bool IsStable => Margin > 0;

    /// <summary>‖A_G A_Gᴴ − A_Gᴴ A_G‖, zero for a circulant (normal), which Bauer–Fike needs.</summary>
    public double NormalityDefect =>
        (Loop.Matrix * Loop.Matrix.ConjugateTranspose() - Loop.Matrix.ConjugateTranspose() * Loop.Matrix).FrobeniusNorm();

    /// <summary>Theorem 21(b): ‖Δ‖₂ &lt; δ certifies that A_G + Δ is stable.</summary>
    public bool Certifies(Matrix<Complex> perturbation) => perturbation.L2Norm() < Margin;

    /// <summary>The largest real part of the eigenvalues of A_G + Δ (for checking the certificate).</summary>
    public double SpectralAbscissa(Matrix<Complex> perturbation) =>
        (Loop.Matrix + perturbation).Evd().EigenValues.Max(z => z.Real);

    /// <summary>
    /// The example of §22 (V5): plant A₀ = circ(−1, 0.6, 0.3), feedback K₀ = circ(0.4, −0.9, 0.5), closed loop
    /// A₀ − K₀ with eigenvalues −0.1 and −2.05 ± 1.4722j and margin δ = 0.1.
    /// </summary>
    public static BalancedStability PaperExample()
    {
        Complex[] a0 = [-1.0, 0.6, 0.3];
        Complex[] k0 = [0.4, -0.9, 0.5];
        return new BalancedStability(a0.Zip(k0, (a, k) => a - k).ToArray());
    }
}

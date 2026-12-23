using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Symmetry;

namespace NuGA.NET.SymmetryOperators.Operators;

/// <summary>
/// Theorem 2 (projection onto the class), §8 "Equivariant approximation".
/// <para>
/// For a compact group G with Haar measure dg, the average 𝒫_G(A) = ∫ g A g⁻¹ dg is the orthogonal projection, in
/// the Frobenius inner product, onto 𝒜(G). Hence
/// ρ_G(A) := ‖A − 𝒫_G(A)‖ / ‖A‖ = min_{B∈𝒜(G)} ‖A − B‖ / ‖A‖, with unique minimizer 𝒫_G(A).
/// If G₁ ⊂ G₂ then 𝒜(G₂) ⊂ 𝒜(G₁), 𝒫_{G₂} = 𝒫_{G₂}𝒫_{G₁}, and
/// ‖A − 𝒫_{G₂}A‖² = ‖A − 𝒫_{G₁}A‖² + ‖𝒫_{G₁}A − 𝒫_{G₂}A‖² (the nested identity).
/// </para>
/// <para>
/// <b>Why it matters.</b> Real systems are rarely exactly symmetric. ρ_G is the distance from a measured operator to
/// the class of the chosen symmetry; the nested identity attributes that distance to each layer of symmetry
/// (e.g. "how unbalanced" vs "how conjugate-coupled"). Montoya–Eid's ρ_J index is the case G = ⟨J⟩.
/// </para>
/// </summary>
public static class EquivariantProjection
{
    /// <summary>𝒫_G(A), the best approximation of A inside 𝒜(G).</summary>
    public static Matrix<double> Project(Matrix<double> a, ISymmetryGroup group) => group.Average(a);

    /// <summary>The relative distance ρ_G(A) = ‖A − 𝒫_G(A)‖ / ‖A‖ ∈ [0, 1].</summary>
    public static double Rho(Matrix<double> a, ISymmetryGroup group)
    {
        var norm = a.FrobeniusNorm();
        return norm == 0 ? 0 : (a - group.Average(a)).FrobeniusNorm() / norm;
    }

    /// <summary>
    /// The nested identity of Theorem 2 for G₁ ⊂ G₂ (so 𝒜(G₂) ⊂ 𝒜(G₁)): returns the three squared norms so that a
    /// caller can check ToLarge = ToSmall + Between.
    /// </summary>
    /// <param name="a">The operator.</param>
    /// <param name="smaller">G₁ (the smaller group, larger class).</param>
    /// <param name="larger">G₂ (the larger group, smaller class).</param>
    public static NestedResidual Nested(Matrix<double> a, ISymmetryGroup smaller, ISymmetryGroup larger)
    {
        var p1 = smaller.Average(a);
        var p2 = larger.Average(a);
        return new NestedResidual(
            ToSmall: Square((a - p1).FrobeniusNorm()),
            ToLarge: Square((a - p2).FrobeniusNorm()),
            Between: Square((p1 - p2).FrobeniusNorm()));
    }

    private static double Square(double x) => x * x;
}

/// <summary>
/// The three squared distances of the nested identity: ‖A − 𝒫₂A‖² = ‖A − 𝒫₁A‖² + ‖𝒫₁A − 𝒫₂A‖².
/// </summary>
/// <param name="ToSmall">‖A − 𝒫_{G₁}A‖², the distance to the larger class 𝒜(G₁).</param>
/// <param name="ToLarge">‖A − 𝒫_{G₂}A‖², the distance to the smaller class 𝒜(G₂).</param>
/// <param name="Between">‖𝒫_{G₁}A − 𝒫_{G₂}A‖², the extra distance due to the additional symmetry.</param>
public sealed record NestedResidual(double ToSmall, double ToLarge, double Between)
{
    /// <summary>|ToLarge − (ToSmall + Between)|, which Theorem 2 says is zero.</summary>
    public double PythagorasDefect => Math.Abs(ToLarge - (ToSmall + Between));
}

/// <summary>
/// The complex/conjugate split of a real-linear operator with respect to a complex structure J (J² = −I):
/// A = A₊ + A₋, A₊ = ½(A − JAJ) commutes with J, A₋ = ½(A + JAJ) anticommutes with J.
/// <para>
/// This is the splitting of Montoya–Eid [4] (their Proposition 6), recovered by Theorem 2 as the projection onto
/// the class of ⟨J⟩ ≅ ℤ₄. With J the quarter-turn of the phasor space it separates complex-linear from
/// conjugate-linear behaviour; with J = H (the Hilbert transform, Theorem 4) it shows that every time-invariant
/// operator is complex-linear.
/// </para>
/// </summary>
public static class ComplexStructureSplit
{
    /// <summary>A₊ = ½(A − JAJ), the complex-linear part.</summary>
    public static Matrix<double> ComplexLinearPart(Matrix<double> a, Matrix<double> j) => 0.5 * (a - j * a * j);

    /// <summary>A₋ = ½(A + JAJ), the conjugate-linear part.</summary>
    public static Matrix<double> ConjugateLinearPart(Matrix<double> a, Matrix<double> j) => 0.5 * (a + j * a * j);

    /// <summary>
    /// ρ_J = ‖[A, J]‖ / (2‖A‖) = ‖A₋‖ / ‖A‖. (Because [A, J] = 2A₋J and J is orthogonal.)
    /// </summary>
    public static double RhoJ(Matrix<double> a, Matrix<double> j)
    {
        var norm = a.FrobeniusNorm();
        return norm == 0 ? 0 : LinearAlgebraKernels.Commutator(a, j).FrobeniusNorm() / (2 * norm);
    }
}

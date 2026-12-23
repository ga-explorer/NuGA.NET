using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Symmetry;

namespace NuGA.NET.SymmetryOperators.Operators;

/// <summary>
/// The operator class 𝒜(G) of the Axiom in §6:
/// 𝒜(G) = { A : 𝒮 → 𝒮 bounded, real-linear, A g = g A for all g ∈ G } — the commutant of G.
/// <para>
/// <b>ASP view.</b> This is the filter algebra 𝒜 of the signal model (𝒜, ℳ, Φ). It is closed under sums, scalar
/// multiples and composition (if A and B commute with every g, so do A + B and AB), so it really is an algebra.
/// Unlike the shift-generated algebra of classical ASP it need not be commutative: for a channel group with a
/// repeated irreducible, Theorem 1 gives full matrix algebras M_m(𝔻).
/// </para>
/// </summary>
public sealed class OperatorClass
{
    private IReadOnlyList<Matrix<double>>? _basis;

    /// <summary>The class of operators commuting with <paramref name="symmetry"/>.</summary>
    public OperatorClass(ISymmetryGroup symmetry) => Symmetry = symmetry;

    /// <summary>The chosen symmetry G (the free parameter of the theory).</summary>
    public ISymmetryGroup Symmetry { get; }

    /// <summary>A Frobenius-orthonormal basis of 𝒜(G) (computed lazily; see <see cref="CommutantAnalysis.Basis"/>).</summary>
    public IReadOnlyList<Matrix<double>> Basis => _basis ??= CommutantAnalysis.Basis(Symmetry);

    /// <summary>dim_ℝ 𝒜(G) (Theorem 1).</summary>
    public int Dimension => Basis.Count;

    /// <summary>
    /// Membership test: ‖[A, X]‖ ≤ tol·max(1, ‖A‖) for every generator X.
    /// </summary>
    public bool Contains(Matrix<double> a, double tolerance = 1e-10)
    {
        var scale = Math.Max(1d, a.FrobeniusNorm());
        return Symmetry.Generators.All(x =>
            LinearAlgebraKernels.Commutator(a, x).FrobeniusNorm() <= tolerance * scale * Math.Max(1d, x.FrobeniusNorm()));
    }

    /// <summary>A random member of 𝒜(G): the group average of a matrix with standard normal entries.</summary>
    public Matrix<double> Random(Random rng)
    {
        var d = Symmetry.Dimension;
        var a = Matrix<double>.Build.Dense(d, d, (_, _) => PeriodicVectorSignal.NextGaussian(rng));
        return Symmetry.Average(a);
    }
}

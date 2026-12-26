using MathNet.Numerics.LinearAlgebra;

namespace NuGA.NET.SymmetryOperators.Symmetry;

/// <summary>
/// The three types of real irreducible representations (§7; Serre [17], Bröcker–tom Dieck [18]). The numeric value
/// is dim_ℝ 𝔻, the real dimension of the division algebra of operators commuting with the irreducible.
/// </summary>
public enum IrreducibleType
{
    /// <summary>Real type: End(W) = ℝ (e.g. the trivial or alternating character of ℤₙ; SO(N), N ≥ 3, on ℝᴺ).</summary>
    Real = 1,

    /// <summary>Complex type: End(W) = ℂ (e.g. a rotation plane of ℤₙ carrying the pair k, n − k; SO(2) on ℝ²).</summary>
    Complex = 2,

    /// <summary>Quaternionic type: End(W) = ℍ (e.g. the quaternion group Q₈ on ℝ⁴).</summary>
    Quaternionic = 4,
}

/// <summary>
/// One isotypic block Wᵢ^{mᵢ} of Theorem 1: an irreducible of type 𝔻ᵢ and real dimension
/// <paramref name="IrrepDimension"/>, repeated <paramref name="Multiplicity"/> times.
/// </summary>
/// <param name="Label">A description, e.g. "sequence pair (1, 2)".</param>
/// <param name="Type">The type 𝔻ᵢ ∈ {ℝ, ℂ, ℍ}.</param>
/// <param name="IrrepDimension">dim_ℝ Wᵢ.</param>
/// <param name="Multiplicity">mᵢ.</param>
public sealed record IsotypicComponent(string Label, IrreducibleType Type, int IrrepDimension, int Multiplicity)
{
    /// <summary>
    /// The real dimension of this block's share of the commutant: mᵢ² · dim_ℝ 𝔻ᵢ. An equivariant operator acts on
    /// the block as an mᵢ × mᵢ matrix with entries in 𝔻ᵢ — the "transfer object" of the block.
    /// </summary>
    public int TransferDimension => Multiplicity * Multiplicity * (int)Type;
}

/// <summary>
/// Theorem 1 (real Schur structure) and its corollaries, in computable form.
/// <para>
/// Theorem 1: if V = ⊕ᵢ Wᵢ^{mᵢ} with pairwise inequivalent irreducibles Wᵢ of type 𝔻ᵢ, then
/// End_Γ(V) ≅ ⊕ᵢ M_{mᵢ}(𝔻ᵢ) and dim_ℝ End_Γ(V) = Σᵢ mᵢ² dim_ℝ 𝔻ᵢ.
/// </para>
/// <para>
/// This class computes the left side <i>numerically</i> (null space of the commutation constraints,
/// <see cref="Basis"/>) and the right side <i>from theory</i> (<see cref="SchurPrediction"/> and the closed-form
/// decompositions below), so that a test can check Table 3 the way the paper did.
/// </para>
/// <para>
/// <b>ASP view.</b> The commutant is the filter algebra 𝒜; its isotypic blocks are the "frequencies" of the model;
/// and mᵢ × mᵢ matrices over 𝔻ᵢ are the frequency responses. For an abelian group with all mᵢ = 1 every block's
/// response is one real or complex number — exactly the classical DFT picture.
/// </para>
/// </summary>
public static class CommutantAnalysis
{
    /// <summary>
    /// A Frobenius-orthonormal basis of End_G(V) = {A : AX = XA for every generator X}.
    /// Computed as the null space of the PSD matrix Σ_X C_Xᵀ C_X, C_X = Xᵀ ⊗ I − I ⊗ X (vec form of AX − XA).
    /// Because the basis vectors are orthonormal in ℝ^{D²}, the matrices are orthonormal in the Frobenius inner
    /// product, which <see cref="ProjectOntoBasis"/> relies on.
    /// </summary>
    public static IReadOnlyList<Matrix<double>> Basis(ISymmetryGroup group, double relativeTolerance = 1e-10)
    {
        var d = group.Dimension;
        var gram = Matrix<double>.Build.Dense(d * d, d * d);
        foreach (var x in group.Generators)
        {
            var c = LinearAlgebraKernels.CommutationConstraint(x);
            gram += c.TransposeThisAndMultiply(c);
        }

        return LinearAlgebraKernels.NullSpaceOfSymmetricPsd(gram, relativeTolerance)
            .Select(v => LinearAlgebraKernels.Unvectorize(v, d))
            .ToList();
    }

    /// <summary>The numerical commutant dimension dim_ℝ End_G(V) (the "null-space dimension" column of Table 3).</summary>
    public static int Dimension(ISymmetryGroup group, double relativeTolerance = 1e-10) =>
        Basis(group, relativeTolerance).Count;

    /// <summary>
    /// The least-squares projection of A onto span(basis) for a Frobenius-orthonormal basis: Σ ⟨Bₖ, A⟩ Bₖ.
    /// Theorem 2 says this equals the group average; the T2 test checks it.
    /// </summary>
    public static Matrix<double> ProjectOntoBasis(Matrix<double> a, IReadOnlyList<Matrix<double>> basis)
    {
        var result = Matrix<double>.Build.Dense(a.RowCount, a.ColumnCount);
        foreach (var b in basis) result += LinearAlgebraKernels.FrobeniusInner(b, a) * b;
        return result;
    }

    /// <summary>Theorem 1's formula Σᵢ mᵢ² dim_ℝ 𝔻ᵢ.</summary>
    public static int SchurPrediction(IEnumerable<IsotypicComponent> components) =>
        components.Sum(c => c.TransferDimension);

    /// <summary>
    /// Classify an <i>irreducible</i> representation by its commutant dimension (Theorem 1 with a single block,
    /// m = 1): 1 → real, 2 → complex, 4 → quaternionic.
    /// </summary>
    public static IrreducibleType ClassifyIrreducible(ISymmetryGroup group) =>
        Dimension(group) switch
        {
            1 => IrreducibleType.Real,
            2 => IrreducibleType.Complex,
            4 => IrreducibleType.Quaternionic,
            var d => throw new InvalidOperationException(
                $"Commutant dimension {d}: the representation is not irreducible.")
        };

    // ---------------------------------------------------------------- closed-form decompositions (Table 3)

    /// <summary>
    /// Isotypic decomposition of ℤₙ acting on <paramref name="copies"/> copies of ℝⁿ by cyclic shift
    /// (copies = 1: ℝⁿ; copies = 2: the phasor space ℝ²ⁿ without J).
    /// <para>
    /// ℝⁿ splits into: the trivial character (zero sequence, real type); for even n the alternating character
    /// (sequence n/2, real type); and ⌊(n−1)/2⌋ rotation planes, each carrying a conjugate sequence pair (k, n−k)
    /// (complex type). Taking several copies multiplies every multiplicity.
    /// </para>
    /// </summary>
    public static IReadOnlyList<IsotypicComponent> CyclicDecomposition(int n, int copies)
    {
        var parts = new List<IsotypicComponent> { new("zero sequence", IrreducibleType.Real, 1, copies) };
        if (n % 2 == 0) parts.Add(new IsotypicComponent("alternating sequence", IrreducibleType.Real, 1, copies));
        for (var k = 1; k <= (n - 1) / 2; k++)
            parts.Add(new IsotypicComponent($"sequence pair ({k}, {n - k})", IrreducibleType.Complex, 2, copies));

        return parts;
    }

    /// <summary>
    /// U(1)_J on ℝ²ⁿ: n copies of the complex-type irreducible ℝ² (= ℂ), so dim = n²·2 = 2n² (all complex
    /// n × n matrices).
    /// </summary>
    public static IReadOnlyList<IsotypicComponent> QuarterTurnDecomposition(int n) =>
        [new IsotypicComponent("ℂ with J", IrreducibleType.Complex, 2, n)];

    /// <summary>
    /// ℤₙ × U(1)_J on ℝ²ⁿ: n pairwise inequivalent one-dimensional complex characters (one per sequence k), each of
    /// complex type: dimension 2n — one complex gain per sequence.
    /// </summary>
    public static IReadOnlyList<IsotypicComponent> CyclicWithQuarterTurnDecomposition(int n) =>
        Enumerable.Range(0, n)
            .Select(k => new IsotypicComponent($"sequence {k}", IrreducibleType.Complex, 2, 1))
            .ToList();

    /// <summary>
    /// ℤₙ × U(1)_J × ⟨K⟩ on ℝ²ⁿ, whose class is the real circulants: dimension n. K maps the sequence k to n − k, so these two
    /// form one block of complex type. The zero sequence and, for even n, the alternating sequence are of real type.
    /// </summary>
    public static IReadOnlyList<IsotypicComponent> CyclicWithQuarterTurnAndConjugationDecomposition(int n)
    {
        var parts = new List<IsotypicComponent> { new("zero sequence", IrreducibleType.Real, 2, 1) };
        if (n % 2 == 0) parts.Add(new IsotypicComponent("alternating sequence", IrreducibleType.Real, 2, 1));
        for (var k = 1; k <= (n - 1) / 2; k++)
            parts.Add(new IsotypicComponent($"sequence pair ({k}, {n - k})", IrreducibleType.Complex, 4, 1));

        return parts;
    }

    /// <summary>SO(N) on ℝᴺ (Cor. 1.1): one irreducible, real type for N ≥ 3, complex type for N = 2.</summary>
    public static IReadOnlyList<IsotypicComponent> SpecialOrthogonalDecomposition(int n) =>
        [new IsotypicComponent($"ℝ^{n}", n == 2 ? IrreducibleType.Complex : IrreducibleType.Real, n, 1)];

    /// <summary>TOPs torus SO(2)ᴹ (Cor. 1.2): M inequivalent planes of complex type, dimension 2M.</summary>
    public static IReadOnlyList<IsotypicComponent> TorusDecomposition(int planes) =>
        Enumerable.Range(0, planes)
            .Select(p => new IsotypicComponent($"plane {p}", IrreducibleType.Complex, 2, 1))
            .ToList();
}

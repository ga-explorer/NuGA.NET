using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Symmetry;

/// <summary>
/// One real isotypic piece of the dihedral group Dₙ acting on ℝⁿ: its orthonormal basis vectors (one for a
/// one-dimensional piece, two for a rotation plane).
/// </summary>
/// <param name="Label">E.g. "zero sequence", "alternating sequence", "plane of sequences (1, 2)".</param>
/// <param name="Basis">Orthonormal vectors b₀ (, b₁) of ℝⁿ spanning the irreducible.</param>
public sealed record DihedralPiece(string Label, IReadOnlyList<Vector<double>> Basis)
{
    /// <summary>The orthogonal projector Π = Σₐ bₐbₐᵀ onto the piece in ℝⁿ.</summary>
    public Matrix<double> Projector =>
        Basis.Aggregate(Matrix<double>.Build.Dense(Basis[0].Count, Basis[0].Count),
            (sum, b) => sum + b.OuterProduct(b));

    /// <summary>dim_ℝ of the irreducible (1 or 2).</summary>
    public int Dimension => Basis.Count;
}

/// <summary>
/// Theorem 12 (dihedral ladder), §19.1 of v5. Dihedral channel symmetry Dₙ = ⟨P, R⟩: cyclic phase shift P plus
/// phase-order reversal R, the first non-abelian channel group. v4 listed it as an open problem (§17 of v4); v5 states
/// it as Theorem 12 and quotes this implementation's output (walkthrough S17) as its verification.
/// <para>
/// <b>The group.</b> (P u)ᵢ = u_{i−1} (a → b → c → …) and (R u)ᵢ = u_{−i mod n} (keep phase a, swap b ↔ c, …).
/// They satisfy Pⁿ = R² = I and RPR = P⁻¹, so |Dₙ| = 2n and Dₙ is not commutative. Physically, invariance under R
/// means the device does not care about the phase <i>order</i>: positive and negative sequence look the same.
/// </para>
/// <para>
/// <b>Theorem 1 for Dₙ on ℝⁿ.</b> ℝⁿ splits into the zero sequence (real type), for even n the alternating sequence
/// (real type), and ⌊(n−1)/2⌋ rotation planes, one per conjugate pair (k, n−k). Under ℤₙ alone each plane is of
/// <i>complex</i> type (the rotation P is a complex structure on it); the reflection R anticommutes with that
/// complex structure, so under Dₙ every plane becomes <i>real</i> type. Hence
/// End_{Dₙ}(ℝⁿ) = ℝ^{⌊n/2⌋+1}: the symmetric circulants (c_l = c_{−l}).
/// </para>
/// <para>
/// <b>Matrix-valued blocks.</b> On c copies of ℝⁿ (for example the phasor space ℝ²ⁿ = ℝⁿ ⊕ ℝⁿ, Re and Im parts, without
/// J) every piece has multiplicity c, so End_{Dₙ}(ℝⁿ ⊗ ℝᶜ) ≅ ⊕_ρ M_c(ℝ), dimension c²(⌊n/2⌋+1). The commutant is now
/// a direct sum of <i>full matrix algebras</i> — non-commutative — and the transfer object of a piece is a c × c
/// real matrix (<see cref="TransferBlocks"/>), not a scalar. This is exactly the "matrix-valued blocks" of Theorem 12(b):
/// "a direct sum of full, non-commutative matrix algebras".
/// </para>
/// <para>
/// <b>With J.</b> Adding the quarter-turn J (Dₙ × U(1)_J on ℂⁿ) forces each 2 × 2 block to commute with J, i.e. to be
/// one complex gain (Theorem 12(c), c = 1): the class is the <i>balanced reciprocal circuits</i>, dimension 2(⌊n/2⌋+1), with λₖ = λ_{n−k}.
/// So reversal symmetry is the group-theoretic reason for Theorem 9(d): a reciprocal balanced device is a Dₙ-invariant
/// one, and a rotating machine (λₖ ≠ λ_{n−k}) breaks R but keeps P.
/// </para>
/// <para>
/// Layout: c copies are stacked copy-major, index copy·n + i (copy 0 = Re, copy 1 = Im for the phasor space), so a
/// channel matrix g acts as I_c ⊗ g, and an equivariant operator is Σ_ρ M_ρ ⊗ Π_ρ.
/// </para>
/// </summary>
public static class DihedralSymmetry
{
    /// <summary>The phase-order reversal R, (R u)ᵢ = u_{−i mod n}.</summary>
    public static Matrix<double> Reversal(int n)
    {
        var r = Matrix<double>.Build.Dense(n, n);
        for (var i = 0; i < n; i++) r[i, LinearAlgebraKernels.Mod(-i, n)] = 1;
        return r;
    }

    /// <summary>Dₙ acting on <paramref name="copies"/> stacked copies of ℝⁿ (index copy·n + i) as I_c ⊗ g.</summary>
    public static FiniteMatrixGroup OnCopies(int n, int copies)
    {
        if (n < 3) throw new ArgumentOutOfRangeException(nameof(n), "Dₙ is used here for n ≥ 3.");
        var identity = Matrix<double>.Build.DenseIdentity(copies);
        var space = copies == 1 ? $"ℝ^{n}" : $"ℝ^{n} ⊗ ℝ^{copies}";
        return new FiniteMatrixGroup($"D{n} on {space}",
            [identity.KroneckerProduct(PhasorVector.CyclicShift(n)), identity.KroneckerProduct(Reversal(n))]);
    }

    /// <summary>Dₙ on the channel space ℝⁿ. Commutant: symmetric circulants, dimension ⌊n/2⌋ + 1.</summary>
    public static FiniteMatrixGroup OnChannels(int n) => OnCopies(n, 1);

    /// <summary>
    /// Dₙ on the phasor space ℝ²ⁿ without J (two copies of ℝⁿ: Re and Im parts). Commutant ⊕ M₂(ℝ), dimension
    /// 4(⌊n/2⌋ + 1) — non-commutative.
    /// </summary>
    public static FiniteMatrixGroup OnPhasors(int n) => OnCopies(n, 2);

    /// <summary>
    /// Dₙ × U(1)_J on ℝ²ⁿ (ℂⁿ with J): balanced reciprocal circuits, one complex gain per piece, dimension 2(⌊n/2⌋ + 1).
    /// </summary>
    public static ProductGroup OnPhasorsWithQuarterTurn(int n) =>
        new(OnPhasors(n), SymmetryGroups.QuarterTurn(n), $"D{n} × U(1)_J on ℝ^{2 * n}");

    /// <summary>
    /// The symmetry ladder of c stacked n-phase circuits on the phasor space ℂⁿ ⊗ ℂᶜ ≅ ℝ^{2cn} (Theorem 12(c) and
    /// Proposition 12.1, §19.2 of v5). Index order: (Re | Im) · cn + circuit · n + phase, as in
    /// <see cref="PhasorVector.ToRealified"/> of a vector indexed circuit · n + phase.
    /// <list type="bullet">
    /// <item><paramref name="includeReversal"/> = false: ℤₙ × U(1)_J (untransposed circuits; Z(+) ≠ Z(−)), dimension
    /// 2c²·n.</item>
    /// <item>true: Dₙ × U(1)_J (transposed circuits), dimension 2c²(⌊n/2⌋ + 1).</item>
    /// <item><paramref name="includeCircuitSwaps"/>: add the permutations of identical circuits (for c = 2, the swap),
    /// which split each c × c block into circuit-sum and circuit-difference modes; dimension 2·2(⌊n/2⌋ + 1) for c = 2.</item>
    /// </list>
    /// </summary>
    public static ProductGroup OnCircuits(int n, int circuits, bool includeReversal = true, bool includeCircuitSwaps = false)
    {
        if (n < 3) throw new ArgumentOutOfRangeException(nameof(n), "Dₙ is used here for n ≥ 3.");
        if (circuits < 1) throw new ArgumentOutOfRangeException(nameof(circuits));
        var copies = Matrix<double>.Build.DenseIdentity(2 * circuits);
        var gens = new List<Matrix<double>> { copies.KroneckerProduct(PhasorVector.CyclicShift(n)) };
        if (includeReversal) gens.Add(copies.KroneckerProduct(Reversal(n)));
        if (includeCircuitSwaps && circuits > 1)
        {
            var reIm = Matrix<double>.Build.DenseIdentity(2);
            var phases = Matrix<double>.Build.DenseIdentity(n);
            // The symmetric group on the circuits is generated by a transposition and a c-cycle.
            gens.Add(reIm.KroneckerProduct(Transposition(circuits, 0, 1)).KroneckerProduct(phases));
            if (circuits > 2) gens.Add(reIm.KroneckerProduct(PhasorVector.CyclicShift(circuits)).KroneckerProduct(phases));
        }

        var finiteName = $"{(includeReversal ? "D" : "ℤ")}{n}{(includeCircuitSwaps && circuits > 1 ? $" × S{circuits}" : "")}";
        var finite = new FiniteMatrixGroup($"{finiteName} on {circuits} circuits", gens);
        return new ProductGroup(finite, SymmetryGroups.QuarterTurn(circuits * n),
            $"{finiteName} × U(1)_J on ℂ^{n} ⊗ ℂ^{circuits}");
    }

    /// <summary>
    /// Theorem 12(c): Dₙ × U(1)_J on c circuits. Every piece is one complex-type block of multiplicity c, so the
    /// transfer object is one c × c complex matrix per piece and dim = 2c²(⌊n/2⌋ + 1).
    /// </summary>
    public static IReadOnlyList<IsotypicComponent> DecompositionOnCircuits(int n, int circuits) =>
        Pieces(n).Select(p => new IsotypicComponent(p.Label, IrreducibleType.Complex, 2 * p.Dimension, circuits)).ToList();

    private static Matrix<double> Transposition(int size, int a, int b)
    {
        var t = Matrix<double>.Build.DenseIdentity(size);
        t[a, a] = 0;
        t[b, b] = 0;
        t[a, b] = 1;
        t[b, a] = 1;
        return t;
    }

    /// <summary>
    /// The real isotypic pieces of Dₙ on ℝⁿ, built from the rows of the generalized Clarke matrix Cₙ (§13): the zero
    /// sequence 1/√n, the planes (√(2/n) cos 2πki/n, √(2/n) sin 2πki/n) for k = 1..⌊(n−1)/2⌋, and for even n the
    /// alternating sequence (−1)ⁱ/√n. Cₙ is the transform that block-diagonalizes Dₙ as well as ℤₙ.
    /// </summary>
    public static IReadOnlyList<DihedralPiece> Pieces(int n)
    {
        var c = new ClarkeTransform(n).Matrix;
        var pieces = new List<DihedralPiece> { new("zero sequence", [c.Row(0)]) };
        for (var k = 1; k <= (n - 1) / 2; k++)
            pieces.Add(new DihedralPiece($"plane of sequences ({k}, {n - k})", [c.Row(2 * k - 1), c.Row(2 * k)]));
        if (n % 2 == 0) pieces.Add(new DihedralPiece("alternating sequence", [c.Row(n - 1)]));
        return pieces;
    }

    /// <summary>
    /// Theorem 1's isotypic decomposition of Dₙ on c copies of ℝⁿ: every piece is of real type with multiplicity c,
    /// so dim = c²·(⌊n/2⌋ + 1).
    /// </summary>
    public static IReadOnlyList<IsotypicComponent> Decomposition(int n, int copies) =>
        Pieces(n).Select(p => new IsotypicComponent(p.Label, IrreducibleType.Real, p.Dimension, copies)).ToList();

    /// <summary>
    /// Dₙ × U(1)_J on ℂⁿ: each piece (complexified) is one complex-type block of multiplicity 1 — one complex gain per
    /// piece, dimension 2(⌊n/2⌋ + 1).
    /// </summary>
    public static IReadOnlyList<IsotypicComponent> DecompositionWithQuarterTurn(int n) =>
        Pieces(n).Select(p => new IsotypicComponent(p.Label, IrreducibleType.Complex, 2 * p.Dimension, 1)).ToList();

    /// <summary>
    /// The transfer object of a Dₙ-equivariant operator A on ℝⁿ ⊗ ℝᶜ: one c × c real matrix M_ρ per piece ρ, with
    /// (M_ρ)_{ab} = (e_a ⊗ b₀)ᵀ A (e_b ⊗ b₀) for the first basis vector b₀ of the piece. By Theorem 1 (real type),
    /// A acts on piece ρ as M_ρ ⊗ I_{dim ρ}, so this one matrix determines the whole block.
    /// </summary>
    public static IReadOnlyList<Matrix<double>> TransferBlocks(Matrix<double> a, int n, int copies)
    {
        var blocks = new List<Matrix<double>>();
        foreach (var piece in Pieces(n))
        {
            var b0 = piece.Basis[0];
            var m = Matrix<double>.Build.Dense(copies, copies);
            for (var r = 0; r < copies; r++)
            for (var c = 0; c < copies; c++)
            {
                var sum = 0d;
                for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                    sum += b0[i] * a[r * n + i, c * n + j] * b0[j];
                m[r, c] = sum;
            }

            blocks.Add(m);
        }

        return blocks;
    }

    /// <summary>
    /// The inverse of <see cref="TransferBlocks"/>: A = Σ_ρ M_ρ ⊗ Π_ρ. Every family of c × c matrices gives a member of
    /// 𝒜(Dₙ); this is the isomorphism 𝒜(Dₙ) ≅ ⊕_ρ M_c(ℝ) of Theorem 1, written out.
    /// </summary>
    public static Matrix<double> FromTransferBlocks(IReadOnlyList<Matrix<double>> blocks, int n)
    {
        var pieces = Pieces(n);
        if (blocks.Count != pieces.Count) throw new ArgumentException("One block per piece is required.");

        var copies = blocks[0].RowCount;
        var result = Matrix<double>.Build.Dense(copies * n, copies * n);
        for (var p = 0; p < pieces.Count; p++) result += blocks[p].KroneckerProduct(pieces[p].Projector);
        return result;
    }
}

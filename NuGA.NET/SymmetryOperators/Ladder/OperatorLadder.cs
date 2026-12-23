using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Symmetry;

namespace NuGA.NET.SymmetryOperators.Ladder;

/// <summary>One row of Table 4 (§15, extended in v5): a symmetry and everything it fixes.</summary>
/// <param name="Symmetry">The symmetry G.</param>
/// <param name="OperatorClass">The operator class 𝒜(G).</param>
/// <param name="Transform">The transform that block-diagonalizes it.</param>
/// <param name="TransferObject">The transfer object (what a filter "is" in the spectral domain).</param>
/// <param name="Source">The source work and result.</param>
public sealed record SymmetryRung(string Symmetry, string OperatorClass, string Transform, string TransferObject, string Source);

/// <summary>A computable rung on the phasor space ℝ²ⁿ: a name, its group and the commutant dimension.</summary>
/// <param name="Name">Display name.</param>
/// <param name="Group">The symmetry group.</param>
/// <param name="ClassDimension">dim_ℝ 𝒜(G) from Cor. 1.3.</param>
public sealed record PhasorRung(string Name, ISymmetryGroup Group, int ClassDimension);

/// <summary>
/// §15 "The complete ladder". Moving down the ladder relaxes symmetry and enlarges the class; Theorem 2 measures, for
/// any given operator, how far it lies from each rung, and the nested identity attributes the error to each relaxed
/// symmetry. Moving up decouples more and requires more symmetry of the physical system.
/// </summary>
public static class OperatorLadder
{
    /// <summary>
    /// Table 4 of the paper (v5), verbatim as data. The rows that v5 adds are marked "v5:" in <see cref="SymmetryRung.Symmetry"/>:
    /// SU(2) dual polarization (Thm 13), Dₙ × U(1)_J (Thm 12), Dₙ × U(1)_J on c circuits (Thm 12, Prop. 12.1) and the
    /// steered convolutions that sit off the ladder (Thms 16–18). The rotating-frame row now also cites Theorem 20.
    /// </summary>
    public static IReadOnlyList<SymmetryRung> Table4 { get; } =
    [
        new("SO(N), N ≥ 3, with time shifts", "Scalar filters", "Fourier transform", "One real-coefficient filter", "Dalal; Cor. 1.1"),
        new("SO(2)ᴹ (TOPs torus) + shifts", "Per-plane complex filters", "Per-plane FT", "M complex responses", "Dalal TOPs; Cor. 1.2"),
        new("v5: SU(2) on dual-polarization ℝ⁴ + shifts", "Quaternion filters; time-invariant part complex scalar", "FT per polarization pair", "One quaternion per frequency", "Thm 13"),
        new("v5: Dₙ × U(1)_J (one frequency)", "Balanced reciprocal circuits", "Generalized Clarke Cₙ", "⌊n/2⌋+1 complex gains, λₖ = λₙ₋ₖ", "Thm 12"),
        new("v5: Dₙ × U(1)_J on c circuits", "Coupled reciprocal circuits", "Cₙ per circuit", "c × c complex matrix per piece", "Thm 12, Prop. 12.1"),
        new("ℤₙ × U(1)_J (one frequency)", "Balanced circuits", "DFT over phases (Thm 8 sparse form)", "n complex sequence gains", "Draft; Cor. 1.3"),
        new("ℤₙ only (one frequency)", "Balanced, widely linear", "Modal projectors + J-split", "Complex gains + conjugate k → −k blocks", "Montoya–Eid; Cor. 1.3, Thm 2"),
        new("ℤₙ × ℤ_T (periodic)", "Balanced LTI periodic systems", "2-D DFT", "Surface H(k, m)", "Thm 3; Thm 4"),
        new("ℤₙ × twisted shifts at ω₀", "Balanced rotating-frame systems", "2-D DFT + mirror pairing", "2 × 2 widely linear blocks on (ω, 2ω₀ − ω)", "Thm 5; passivity Thm 20"),
        new("ℤ_T₀ (period-T₀ shifts only)", "LPTV systems", "Harmonic transfer function", "Matrix of sidebands", "[19, 20]"),
        new("None (time shifts only)", "All LTI multichannel systems", "FT + polarization split", "Full matrix Ĥ(ω)", "Thm 3; Thm 6"),
        new("v5: off the ladder", "Steered (rotor) convolutions: nonlinear", "—", "Linear part h₁ (Haar projection) + nonlinear part", "Thms 16–18"),
    ];

    /// <summary>
    /// The single-frequency cyclic ladder of Cor. 1.3 on the phasor space ℝ²ⁿ, from the smallest class to the
    /// largest: ℤₙ × U(1)_J × ⟨K⟩ (n) ⊂ ℤₙ × U(1)_J (2n) ⊂ ℤₙ (4n) and U(1)_J (2n²).
    /// </summary>
    public static IReadOnlyList<PhasorRung> CyclicRungs(int n) =>
    [
        new("ℤₙ × U(1)_J × ⟨K⟩: one real gain per sequence", SymmetryGroups.CyclicPhaseShiftWithQuarterTurnAndConjugation(n), n),
        new("ℤₙ × U(1)_J: balanced circuits (draft)", SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(n), 2 * n),
        new("ℤₙ: balanced widely linear (Montoya–Eid)", SymmetryGroups.CyclicPhaseShift(n), 4 * n),
        new("U(1)_J: complex-linear", SymmetryGroups.QuarterTurn(n), 2 * n * n),
    ];

    /// <summary>
    /// The dihedral rungs on ℝ²ⁿ (Theorem 12, §19.1): adding phase-order reversal R to each cyclic rung. Dₙ × U(1)_J is the class of
    /// balanced <i>reciprocal</i> circuits (2(⌊n/2⌋ + 1)), Dₙ alone its widely linear extension (4(⌊n/2⌋ + 1)), whose
    /// blocks are full 2 × 2 real matrices.
    /// </summary>
    public static IReadOnlyList<PhasorRung> DihedralRungs(int n) =>
    [
        new("Dₙ × U(1)_J: balanced reciprocal circuits", SymmetryGroups.DihedralPhaseShiftWithQuarterTurn(n), 2 * (n / 2 + 1)),
        new("Dₙ: balanced reciprocal widely linear", SymmetryGroups.DihedralPhaseShift(n), 4 * (n / 2 + 1)),
    ];

    /// <summary>
    /// The ladder of c stacked n-phase circuits on ℂⁿ ⊗ ℂᶜ (Proposition 12.1): ℤₙ × U(1)_J (untransposed,
    /// 2c²n), Dₙ × U(1)_J (transposed, 2c²(⌊n/2⌋ + 1)), and for identical circuits the circuit permutations on top.
    /// For n = 3, c = 2 the dimensions are 24, 16 and 8.
    /// </summary>
    public static IReadOnlyList<PhasorRung> CircuitRungs(int n, int circuits)
    {
        var pieces = n / 2 + 1;
        var rungs = new List<PhasorRung>();
        if (circuits == 2)
            rungs.Add(new("Dₙ × S₂ × U(1)_J: identical transposed circuits (sum/difference modes)",
                DihedralSymmetry.OnCircuits(n, 2, includeReversal: true, includeCircuitSwaps: true), 2 * 2 * pieces));
        rungs.Add(new("Dₙ × U(1)_J: transposed circuits (coupled reciprocal)",
            DihedralSymmetry.OnCircuits(n, circuits), 2 * circuits * circuits * pieces));
        rungs.Add(new("ℤₙ × U(1)_J: untransposed balanced circuits",
            DihedralSymmetry.OnCircuits(n, circuits, includeReversal: false), 2 * circuits * circuits * n));
        return rungs;
    }

    /// <summary>ρ_G of a phasor operator for every rung of <see cref="DihedralRungs"/>.</summary>
    public static IReadOnlyList<(PhasorRung Rung, double Rho)> ClassifyDihedral(Matrix<double> a)
    {
        if (a.RowCount % 2 != 0) throw new ArgumentException("A phasor operator acts on ℝ²ⁿ.");
        return DihedralRungs(a.RowCount / 2).Select(r => (r, EquivariantProjection.Rho(a, r.Group))).ToList();
    }

    /// <summary>
    /// ρ_G of a phasor operator A (2n × 2n) for every rung of <see cref="CyclicRungs"/>: how far A is from being a
    /// balanced circuit, a balanced widely linear operator, a complex-linear operator, etc.
    /// </summary>
    public static IReadOnlyList<(PhasorRung Rung, double Rho)> Classify(Matrix<double> a)
    {
        if (a.RowCount % 2 != 0) throw new ArgumentException("A phasor operator acts on ℝ²ⁿ.");
        return CyclicRungs(a.RowCount / 2).Select(r => (r, EquivariantProjection.Rho(a, r.Group))).ToList();
    }
}

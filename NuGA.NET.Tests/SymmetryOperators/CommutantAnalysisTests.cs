using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Symmetry;
using Xunit;

namespace NuGA.NET.Tests.SymmetryOperators;

/// <summary>Theorem 1 and Corollaries 1.1–1.3: check T1 of Appendix A (the 37 cases behind Table 3).</summary>
public class CommutantAnalysisTests
{
    public static IEnumerable<object[]> CyclicCases() => Enumerable.Range(3, 6).Select(n => new object[] { n });

    [Theory]
    [MemberData(nameof(CyclicCases))]
    public void T1_cyclic_ladder_matches_Schur_prediction_and_Table3(int n)
    {
        // ℤₙ on ℝⁿ: real circulants.
        AssertDimension(SymmetryGroups.CyclicChannelShift(n), CommutantAnalysis.CyclicDecomposition(n, 1), n);
        // ℤₙ on ℝ²ⁿ (no J): 4n.
        AssertDimension(SymmetryGroups.CyclicPhaseShift(n), CommutantAnalysis.CyclicDecomposition(n, 2), 4 * n);
        // U(1)_J on ℝ²ⁿ: 2n².
        AssertDimension(SymmetryGroups.QuarterTurn(n), CommutantAnalysis.QuarterTurnDecomposition(n), 2 * n * n);
        // ℤₙ × U(1)_J: 2n (balanced circuits).
        AssertDimension(SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(n),
            CommutantAnalysis.CyclicWithQuarterTurnDecomposition(n), 2 * n);
        // ℤₙ × U(1)_J × ⟨K⟩: n.
        AssertDimension(SymmetryGroups.CyclicPhaseShiftWithQuarterTurnAndConjugation(n),
            CommutantAnalysis.CyclicWithQuarterTurnAndConjugationDecomposition(n), n);
    }

    [Theory]
    [InlineData(2, 2)]
    [InlineData(3, 1)]
    [InlineData(4, 1)]
    [InlineData(5, 1)]
    [InlineData(6, 1)]
    public void T1_Cor11_rotation_invariant_class_collapses(int n, int expected)
    {
        AssertDimension(SymmetryGroups.SpecialOrthogonal(n), CommutantAnalysis.SpecialOrthogonalDecomposition(n), expected);
        Assert.Equal(n == 2 ? IrreducibleType.Complex : IrreducibleType.Real,
            CommutantAnalysis.ClassifyIrreducible(SymmetryGroups.SpecialOrthogonal(n)));
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void T1_Cor12_TOPs_torus_gives_one_complex_gain_per_plane(int planes) =>
        AssertDimension(SymmetryGroups.TopsTorus(planes), CommutantAnalysis.TorusDecomposition(planes), 2 * planes);

    [Fact]
    public void Character_formula_agrees_with_null_space_for_finite_groups()
    {
        foreach (var n in new[] { 3, 4, 5, 6 })
        foreach (var g in new[]
                 {
                     SymmetryGroups.CyclicChannelShift(n), SymmetryGroups.CyclicPhaseShift(n),
                     SymmetryGroups.CyclicPhaseShiftWithQuarterTurnAndConjugation(n),
                 })
            Assert.Equal(CommutantAnalysis.Dimension(g), g.CharacterPrediction(), 9);
    }

    [Fact]
    public void Quaternionic_type_example_Q8_on_R4()
    {
        // Left multiplication by the quaternion units i and j on ℍ ≅ ℝ⁴ generates Q₈; its commutant is right
        // multiplication by ℍ, so the irreducible is of quaternionic type (dim 4).
        var li = Matrix<double>.Build.DenseOfArray(new double[,]
            { { 0, -1, 0, 0 }, { 1, 0, 0, 0 }, { 0, 0, 0, -1 }, { 0, 0, 1, 0 } });
        var lj = Matrix<double>.Build.DenseOfArray(new double[,]
            { { 0, 0, -1, 0 }, { 0, 0, 0, 1 }, { 1, 0, 0, 0 }, { 0, -1, 0, 0 } });
        var q8 = new FiniteMatrixGroup("Q8 on ℝ^4", [li, lj]);

        Assert.Equal(8, q8.Order);
        Assert.Equal(IrreducibleType.Quaternionic, CommutantAnalysis.ClassifyIrreducible(q8));
        Assert.Equal(4.0, q8.CharacterPrediction(), 12);
    }

    [Fact]
    public void Cor11_SO3_average_is_trace_over_N_times_identity()
    {
        var rng = TestHelpers.Rng(11);
        var so3 = SymmetryGroups.SpecialOrthogonal(3);
        var a = TestHelpers.RandomMatrix(3, 3, rng);
        var byBasis = CommutantAnalysis.ProjectOntoBasis(a, CommutantAnalysis.Basis(so3));
        Assert.True((so3.Average(a) - byBasis).FrobeniusNorm() < 1e-13);
    }

    private static void AssertDimension(ISymmetryGroup group, IReadOnlyList<IsotypicComponent> theory, int table3)
    {
        var numerical = CommutantAnalysis.Dimension(group);
        Assert.Equal(table3, CommutantAnalysis.SchurPrediction(theory));
        Assert.Equal(table3, numerical);
    }
}

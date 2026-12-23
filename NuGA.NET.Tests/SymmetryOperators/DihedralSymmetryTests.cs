using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators;
using NuGA.NET.SymmetryOperators.Ladder;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Symmetry;
using Xunit;
using static NuGA.NET.Tests.SymmetryOperators.TestHelpers;

namespace NuGA.NET.Tests.SymmetryOperators;

/// <summary>
/// Theorem 12 (dihedral ladder, §19.1 of v5): dimensions, matrix-valued blocks, non-commutativity, and the link to
/// reciprocity (Theorem 9(d)). v5 quotes this implementation's walkthrough output as its verification.
/// </summary>
public class DihedralSymmetryTests
{
    public static IEnumerable<object[]> Sizes() => Enumerable.Range(3, 6).Select(n => new object[] { n });

    [Theory]
    [MemberData(nameof(Sizes))]
    public void Dihedral_commutant_dimensions_match_Schur_and_character_predictions(int n)
    {
        var onChannels = DihedralSymmetry.OnChannels(n);
        Assert.Equal(2 * n, onChannels.Order);

        var expected = n / 2 + 1;
        Assert.Equal(expected, CommutantAnalysis.Dimension(onChannels));
        Assert.Equal(expected, CommutantAnalysis.SchurPrediction(DihedralSymmetry.Decomposition(n, 1)));
        Assert.Equal(expected, onChannels.CharacterPrediction(), 9);

        var onPhasors = DihedralSymmetry.OnPhasors(n);
        Assert.Equal(4 * expected, CommutantAnalysis.Dimension(onPhasors));
        Assert.Equal(4 * expected, CommutantAnalysis.SchurPrediction(DihedralSymmetry.Decomposition(n, 2)));
        Assert.Equal(4 * expected, onPhasors.CharacterPrediction(), 9);

        var withJ = DihedralSymmetry.OnPhasorsWithQuarterTurn(n);
        Assert.Equal(2 * expected, CommutantAnalysis.Dimension(withJ));
        Assert.Equal(2 * expected, CommutantAnalysis.SchurPrediction(DihedralSymmetry.DecompositionWithQuarterTurn(n)));
    }

    [Fact]
    public void Dihedral_group_is_not_commutative_and_satisfies_RPR_equals_P_inverse()
    {
        var p = NuGA.NET.SymmetryOperators.Signals.PhasorVector.CyclicShift(5);
        var r = DihedralSymmetry.Reversal(5);
        Assert.True((r * p * r - p.Transpose()).FrobeniusNorm() < 1e-15);
        Assert.True((r * p - p * r).FrobeniusNorm() > 1);
        Assert.True((r * r - Matrix<double>.Build.DenseIdentity(5)).FrobeniusNorm() < 1e-15);
    }

    [Fact]
    public void Dihedral_rotation_planes_are_real_type_but_complex_type_under_the_cyclic_group()
    {
        // Restrict both groups to the plane of the sequence pair (1, n − 1) and classify it (Theorem 1, m = 1).
        const int n = 5;
        var plane = DihedralSymmetry.Pieces(n)[1];
        var basis = Matrix<double>.Build.DenseOfColumnVectors(plane.Basis);

        ISymmetryGroup Restrict(FiniteMatrixGroup g) =>
            new FiniteMatrixGroup($"{g.Name} on plane", g.Generators.Select(x => basis.Transpose() * x * basis));

        Assert.Equal(IrreducibleType.Complex, CommutantAnalysis.ClassifyIrreducible(Restrict(SymmetryGroups.CyclicChannelShift(n))));
        Assert.Equal(IrreducibleType.Real, CommutantAnalysis.ClassifyIrreducible(Restrict(DihedralSymmetry.OnChannels(n))));
    }

    [Theory]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(6)]
    public void Equivariant_operators_are_direct_sums_of_full_matrix_blocks(int n)
    {
        var rng = Rng(170 + n);
        var group = DihedralSymmetry.OnPhasors(n);
        var cls = new OperatorClass(group);
        var a = cls.Random(rng);
        var b = cls.Random(rng);

        // A ↦ (M_ρ) is an algebra isomorphism 𝒜(Dₙ) ≅ ⊕_ρ M₂(ℝ): it is invertible on the class and multiplicative.
        var blocksA = DihedralSymmetry.TransferBlocks(a, n, 2);
        var blocksB = DihedralSymmetry.TransferBlocks(b, n, 2);
        Assert.True((DihedralSymmetry.FromTransferBlocks(blocksA, n) - a).FrobeniusNorm() < 1e-13);

        var blocksAb = DihedralSymmetry.TransferBlocks(a * b, n, 2);
        for (var p = 0; p < blocksA.Count; p++)
            Assert.True((blocksAb[p] - blocksA[p] * blocksB[p]).FrobeniusNorm() < 1e-13);

        // The blocks are general 2 × 2 matrices, so the class is non-commutative (unlike every abelian rung).
        Assert.True((a * b - b * a).FrobeniusNorm() > 1e-3);

        // Any family of blocks synthesizes an operator in the class.
        var arbitrary = blocksA.Select(_ => RandomMatrix(2, 2, rng)).ToList();
        Assert.True(cls.Contains(DihedralSymmetry.FromTransferBlocks(arbitrary, n)));
    }

    [Fact]
    public void Dihedral_with_J_is_the_class_of_balanced_reciprocal_circuits()
    {
        const int n = 5;
        var rng = Rng(175);
        var g = DihedralSymmetry.OnPhasorsWithQuarterTurn(n);

        // A reciprocal balanced circuit lies in the class; a non-reciprocal one (rotating machine) does not.
        var reciprocal = LinearAlgebraKernels.Realify(CirculantOperator.Random(n, rng, reciprocal: true).Matrix);
        var machine = LinearAlgebraKernels.Realify(CirculantOperator.Random(n, rng).Matrix);
        Assert.True(EquivariantProjection.Rho(reciprocal, g) < 1e-14);
        Assert.True(EquivariantProjection.Rho(machine, g) > 0.05);

        // The dihedral rung sits inside the cyclic rung: ℤₙ × U(1)_J ⊂ Dₙ × U(1)_J as groups, so the nested identity holds.
        var nested = EquivariantProjection.Nested(machine, SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(n), g);
        Assert.True(nested.PythagorasDefect < 1e-12 * Math.Max(1, nested.ToLarge));
        Assert.True(nested.ToSmall < 1e-24); // the machine is balanced: all its distance comes from breaking R

        var rhos = OperatorLadder.ClassifyDihedral(reciprocal);
        Assert.All(rhos, r => Assert.True(r.Rho < 1e-14));
    }

    [Fact]
    public void Dihedral_time_invariant_operators_have_equal_positive_and_negative_sequence_surfaces()
    {
        // Theorem 3 with Γ = Dₙ: Ĥ(m) ∈ End_{Dₙ}, i.e. symmetric circulant, so H(k, m) = H(n − k, m).
        const int n = 4, period = 6;
        var h = ConvolutionOperator.RandomEquivariant(DihedralSymmetry.OnChannels(n), period, Rng(176));
        var surface = h.TransferSurface();
        for (var m = 0; m < period; m++)
        for (var k = 1; k < n; k++)
            Assert.True((surface[k, m] - surface[n - k, m]).Magnitude < 1e-13);

        var model = new SymmetrySignalModel(SymmetryGroups.ChannelAndTime(DihedralSymmetry.OnChannels(n), period), period, n);
        Assert.True(model.IsFilter(h.ToMatrix()));
    }
}

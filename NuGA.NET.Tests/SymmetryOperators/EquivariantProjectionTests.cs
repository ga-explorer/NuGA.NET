using NuGA.NET.SymmetryOperators.Ladder;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Symmetry;
using Xunit;
using static NuGA.NET.Tests.SymmetryOperators.TestHelpers;

namespace NuGA.NET.Tests.SymmetryOperators;

/// <summary>Theorem 2 (projection onto the class): check T2 of Appendix A, on G = ℤ₃ × ⟨J⟩ acting on ℝ⁶.</summary>
public class EquivariantProjectionTests
{
    [Fact]
    public void T2_group_average_equals_least_squares_projection_and_is_idempotent()
    {
        var rng = Rng(21);
        var g = SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(3);
        var a = RandomMatrix(6, 6, rng);

        var average = EquivariantProjection.Project(a, g);
        var leastSquares = CommutantAnalysis.ProjectOntoBasis(a, CommutantAnalysis.Basis(g));

        Assert.True((average - leastSquares).FrobeniusNorm() < 1e-14 * 10); // paper: 1.3e-15
        Assert.True((g.Average(average) - average).FrobeniusNorm() < 1e-15 * 10); // paper: 1.1e-16
        Assert.True(new OperatorClass(g).Contains(average));
    }

    [Fact]
    public void T2_rho_is_the_optimal_approximation_error()
    {
        var rng = Rng(22);
        var g = SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(3);
        var cls = new OperatorClass(g);
        var a = RandomMatrix(6, 6, rng);
        var rho = EquivariantProjection.Rho(a, g);

        // No member of the class is closer than 𝒫_G(A).
        for (var trial = 0; trial < 200; trial++)
        {
            var b = g.Average(a) + 0.1 * cls.Random(rng);
            Assert.True((a - b).FrobeniusNorm() / a.FrobeniusNorm() >= rho - 1e-14);
        }
    }

    [Fact]
    public void T2_rhoJ_is_Montoya_Eid_index_and_the_U1_projection()
    {
        var rng = Rng(23);
        var j = PhasorVector.J(3);
        var a = RandomMatrix(6, 6, rng);

        var plus = ComplexStructureSplit.ComplexLinearPart(a, j);
        var minus = ComplexStructureSplit.ConjugateLinearPart(a, j);
        Assert.True((plus + minus - a).FrobeniusNorm() < 1e-14);
        Assert.True((plus * j - j * plus).FrobeniusNorm() < 1e-14);
        Assert.True((minus * j + j * minus).FrobeniusNorm() < 1e-14);

        var rhoJ = ComplexStructureSplit.RhoJ(a, j);
        Assert.Equal(minus.FrobeniusNorm() / a.FrobeniusNorm(), rhoJ, 14);
        Assert.Equal(EquivariantProjection.Rho(a, SymmetryGroups.QuarterTurn(3)), rhoJ, 14);

        // The finite group ⟨J⟩ ≅ ℤ₄ gives the same projection as U(1)_J.
        var z4 = new FiniteMatrixGroup("⟨J⟩", [j]);
        Assert.Equal(4, z4.Order);
        Assert.True((z4.Average(a) - plus).FrobeniusNorm() < 1e-14);
    }

    [Fact]
    public void T2_nested_identity_for_Z3_inside_Z3_times_U1J()
    {
        var rng = Rng(24);
        var a = RandomMatrix(6, 6, rng);
        var nested = EquivariantProjection.Nested(a,
            SymmetryGroups.CyclicPhaseShift(3), SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(3));

        Assert.True(nested.PythagorasDefect < 1e-12 * nested.ToLarge);
    }

    [Fact]
    public void Ladder_classifies_a_balanced_circuit()
    {
        var rng = Rng(25);
        var z = CirculantOperator.Random(3, rng);
        var realified = NuGA.NET.SymmetryOperators.LinearAlgebraKernels.Realify(z.Matrix);
        var rhos = OperatorLadder.Classify(realified).ToDictionary(r => r.Rung.ClassDimension, r => r.Rho);

        Assert.True(rhos[6] < 1e-14);  // ℤ₃ × U(1)_J: it IS a balanced circuit
        Assert.True(rhos[12] < 1e-14); // ℤ₃ (larger class)
        Assert.True(rhos[18] < 1e-14); // U(1)_J (complex-linear)
        Assert.True(rhos[3] > 0.01);   // ℤ₃ × U(1)_J × ⟨K⟩ would need real sequence gains
        Assert.Equal(12, OperatorLadder.Table4.Count); // v5: 8 rows of v4 + 4 new rows
        Assert.Equal(4, OperatorLadder.Table4.Count(r => r.Symmetry.StartsWith("v5:")));
    }
}

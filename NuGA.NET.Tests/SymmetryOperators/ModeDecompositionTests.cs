using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Symmetry;
using NuGA.NET.Tests.Filtering;
using Xunit;
using static NuGA.NET.SymmetryOperators.Symmetry.IrreducibleType;

namespace NuGA.NET.Tests.SymmetryOperators;

/// <summary>The numerical decomposition into modes against Theorem 1, Table 3 and the commutant.</summary>
public class ModeDecompositionTests
{
    private static Matrix<double> Eye(int n) => Matrix<double>.Build.DenseIdentity(n);

    private static readonly (ISymmetryGroup Group, (IrreducibleType, int, int)[]? Expected)[] Groups =
    [
        (SymmetryGroups.CyclicChannelShift(6), [(Real, 1, 1), (Real, 1, 1), (Complex, 2, 1), (Complex, 2, 1)]),
        (SymmetryGroups.CyclicPhaseShift(3), [(Real, 1, 2), (Complex, 2, 2)]),
        (SymmetryGroups.QuarterTurn(4), [(Complex, 2, 4)]),
        (SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(5), [.. Enumerable.Repeat((Complex, 2, 1), 5)]),
        (SymmetryGroups.CyclicPhaseShiftWithQuarterTurnAndConjugation(4), [(Real, 2, 1), (Real, 2, 1), (Complex, 4, 1)]),
        (SymmetryGroups.SpecialOrthogonal(5), [(Real, 5, 1)]), (SymmetryGroups.SpecialOrthogonal(2), [(Complex, 2, 1)]),
        (SymmetryGroups.TopsTorus(3), [(Complex, 2, 1), (Complex, 2, 1), (Complex, 2, 1)]),
        (DihedralSymmetry.OnCopies(5, 3), [(Real, 1, 3), (Real, 2, 3), (Real, 2, 3)]),
        (SymmetryGroups.DihedralPhaseShiftWithQuarterTurn(3), [(Complex, 2, 1), (Complex, 4, 1)]),
        (DualPolarizationSymmetry.SpecialUnitary(2), [(Quaternionic, 4, 2)]),
        (DualPolarizationSymmetry.QuaternionGroup(3), [(Quaternionic, 4, 3)]),
        (SymmetryGroups.PhasePermutations(5), [(Real, 1, 1), (Real, 4, 1)]),
        (SymmetryGroups.DualThreePhase(), [(Complex, 2, 1), (Complex, 2, 1), (Complex, 2, 1)]),
        (SymmetryGroups.DualThreePhase(true), [(Real, 2, 1), (Real, 2, 1), (Real, 2, 1)]),
        (SymmetryGroups.ChannelAndTime(SymmetryGroups.CyclicChannelShift(3), 8), null), (SymmetryGroups.TwistedTimeShift(12, 3), null)
    ];

    private static void Near(Matrix<double> expected, Matrix<double> actual, double tolerance)
        => Assert.True((expected - actual).Enumerate().Max(Math.Abs) <= tolerance);

    [Fact]
    public void ModesOfTheGroupsOfThePaper()
    {
        foreach (var (group, expected) in Groups)
        {
            var (modes, random, n) = (new ModeDecomposition(group), new Random(4), group.Dimension);
            if (expected is not null) Assert.Equal(expected, modes.Modes.Select(m => (m.Type, m.IrrepDimension, m.Multiplicity)));
            Assert.Equal(CommutantAnalysis.SchurPrediction(modes.Components), modes.Dimension);
            if (n <= 12) Assert.Equal(CommutantAnalysis.Dimension(group), modes.Dimension);
            var e = modes.Modes.SelectMany(m => m.Copies).Aggregate((a, b) => a.Append(b));
            Near(Eye(n), e.TransposeThisAndMultiply(e), 1e-13);

            // The blocks are the average, and they multiply like the operators.
            var (x, y) = (random.Matrix(n, n), random.Matrix(n, n));
            var (px, py) = (group.Average(x), group.Average(y));
            var (bx, by) = (modes.GetBlocks(px), modes.GetBlocks(py));
            Near(px, modes.GetOperator(modes.GetBlocks(x)), 1e-13);
            Near(px * py, modes.GetOperator(bx.Zip(by, (a, b) => a * b)), 1e-12);
            var v = random.Vector(n);
            foreach (var (m, block, adjoint) in modes.Modes.Zip(bx, modes.GetBlocks(px.Transpose())))
            {
                Assert.True((adjoint - block.ConjugateTranspose()).FrobeniusNorm() < 1e-12);
                Assert.True((m.GetCoordinates(px * v) - block * m.GetCoordinates(v)).FrobeniusNorm() < 1e-12);
                Assert.True((m.GetVector(m.GetCoordinates(v)) - m.Projector * v).L2Norm() < 1e-13);
                Assert.Equal((int)m.Type, m.GetCoefficients(x).Count);
                // The group acts in the same way on every copy.
                foreach (var g in group.Generators)
                    foreach (var copy in m.Copies)
                        Near(m.Copies[0].TransposeThisAndMultiply(g * m.Copies[0]), copy.TransposeThisAndMultiply(g * copy), 1e-12);
            }
        }
    }

    [Fact]
    public void WindingPlanesCarryTheKnownHarmonics()
    {
        var group = SymmetryGroups.DualThreePhase();
        Assert.Equal(12, group.Order);
        double[] axes = [0, 120, 240, 30, 150, 270];
        var modes = new ModeDecomposition(group).Modes;
        foreach (var (harmonic, plane) in new[] { (1, 0), (3, 1), (5, 2), (7, 2), (9, 1), (11, 0), (13, 0) })
        {
            var x = Vector<double>.Build.Dense(6, i => Math.Cos(harmonic * (axes[i] * Math.PI / 180 - 0.3)));
            Assert.Equal(0, (modes[plane].Projector * x - x).L2Norm(), 1e-12);
        }
    }

    [Fact]
    public void AWrongAverageIsFound() => Assert.Throws<ArgumentException>(() => new ModeDecomposition(new WithoutAverage()));

    private sealed class WithoutAverage : ISymmetryGroup
    {
        public string Name => "wrong";

        public int Dimension => 4;

        public IReadOnlyList<Matrix<double>> Generators => SymmetryGroups.CyclicChannelShift(4).Generators;

        public Matrix<double> Average(Matrix<double> a) => a;
    }
}

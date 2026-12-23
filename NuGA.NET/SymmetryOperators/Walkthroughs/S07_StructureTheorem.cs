using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Symmetry;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §6–7 — the axiom "operator class = commutant of the symmetry group" and Theorem 1 (real Schur
/// structure), with Corollaries 1.1 (collapse of SO(N)), 1.2 (TOPs torus) and 1.3 (cyclic ladder).
///
/// Library types used: <see cref="PhasorVector"/> (§6 phasor space, J, K), <see cref="SymmetryGroups"/> (every
/// group of Table 3), <see cref="CommutantAnalysis"/> (null space of A g = g A, and the Schur prediction from the
/// isotypic pieces), <see cref="FiniteMatrixGroup.CharacterPrediction"/> and <see cref="RotationGroup"/>.
///
/// What to take away: the size of the operator class is decided by the symmetry alone. Bigger groups give
/// smaller classes; SO(N) for N ≥ 3 is so big that only scalars survive.
/// </summary>
public static class S07_StructureTheorem
{
    public static void Run()
    {
        Fmt.Chapter("6-7", "Symmetry decides the operator class (Axiom, Theorem 1, Corollaries 1.1-1.3)");

        // ---------------------------------------------------------------- §6: phasor space and J
        Fmt.Section("Phasor space C^n realified as R^2n, with the quarter-turn J (PDF §6, PhasorVector)");
        const int n3 = 3;
        var j = PhasorVector.J(n3);
        Fmt.Check("J^2 + I = 0   (J is a complex structure)", (j * j + Matrix<double>.Build.DenseIdentity(2 * n3)).FrobeniusNorm());
        var z = PhasorVector.Random(n3, new Random(1));
        var jz = new PhasorVector(z.Values.Select(v => Complex.ImaginaryOne * v));
        var jMu = j * Vector<double>.Build.DenseOfArray(z.ToRealified());
        Fmt.Check("J (Re z ; Im z) = (Re jz ; Im jz)   (J is multiplication by j)",
            (jMu - Vector<double>.Build.DenseOfArray(jz.ToRealified())).L2Norm());

        // ---------------------------------------------------------------- Theorem 1 / Table 3
        Fmt.Section("Commutant dimensions three ways (PDF Table 3)");
        Fmt.Line("Schur     = sum_i m_i^2 dim_R D_i over the isotypic pieces            (Theorem 1, CommutantAnalysis.SchurPrediction)");
        Fmt.Line("computed  = dim of the null space of { A g - g A = 0 }                (CommutantAnalysis.Dimension)");
        Fmt.Line("character = (1/|G|) sum_g chi(g)^2, finite groups only                (FiniteMatrixGroup.CharacterPrediction)");
        Console.WriteLine();
        Console.WriteLine($"    {"Group, space",-30}{"n",4}{"Schur",8}{"computed",10}{"character",11}");

        var mismatches = 0;
        void Row(string label, int n, IReadOnlyList<IsotypicComponent> pieces, ISymmetryGroup g)
        {
            var predicted = CommutantAnalysis.SchurPrediction(pieces);
            var computed = CommutantAnalysis.Dimension(g);
            var character = g is FiniteMatrixGroup f ? Fmt.F(f.CharacterPrediction(), 0) : "-";
            if (computed != predicted) mismatches++;
            Console.WriteLine($"    {label,-30}{n,4}{predicted,8}{computed,10}{character,11}{(computed == predicted ? "" : "   <-- MISMATCH")}");
        }

        foreach (var n in new[] { 3, 4, 6, 8 })
        {
            Row("Z_n on R^n (real circulants)", n, CommutantAnalysis.CyclicDecomposition(n, copies: 1), SymmetryGroups.CyclicChannelShift(n));
            Row("Z_n on R^2n (no J)", n, CommutantAnalysis.CyclicDecomposition(n, copies: 2), SymmetryGroups.CyclicPhaseShift(n));
            Row("U(1)_J on R^2n", n, CommutantAnalysis.QuarterTurnDecomposition(n), SymmetryGroups.QuarterTurn(n));
            Row("Z_n x U(1)_J on R^2n", n, CommutantAnalysis.CyclicWithQuarterTurnDecomposition(n), SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(n));
            Row("Z_n x U(1)_J x <K> on R^2n", n, CommutantAnalysis.CyclicWithQuarterTurnAndConjugationDecomposition(n),
                SymmetryGroups.CyclicPhaseShiftWithQuarterTurnAndConjugation(n));
        }
        for (var nn = 2; nn <= 6; nn++)
            Row("SO(N) on R^N", nn, CommutantAnalysis.SpecialOrthogonalDecomposition(nn), SymmetryGroups.SpecialOrthogonal(nn));
        for (var m = 2; m <= 3; m++)
            Row("TOPs torus SO(2)^M on R^2M", m, CommutantAnalysis.TorusDecomposition(m), SymmetryGroups.TopsTorus(m));
        Console.WriteLine();
        Fmt.Line($"Mismatches: {mismatches}");

        Fmt.Section("Where the Schur count comes from: the isotypic pieces of Z_3 on R^6 (no J)");
        foreach (var piece in CommutantAnalysis.CyclicDecomposition(3, copies: 2))
            Fmt.Line($"{piece.Label,-22} type {piece.Type,-8} irrep dim {piece.IrrepDimension}, multiplicity {piece.Multiplicity}"
                     + $"  ->  m^2 dim D = {piece.TransferDimension}");
        Fmt.Line("total 4 + 8 = 12: Montoya-Eid's 12-dimensional class (6 complex-linear + 6 conjugate-linear).");

        // ---------------------------------------------------------------- Corollary 1.1
        Fmt.Section("Corollary 1.1: what survives full rotation invariance in R^3");
        var so3 = SymmetryGroups.SpecialOrthogonal(3);
        var basis = CommutantAnalysis.Basis(so3);
        Fmt.Line($"basis of A(SO(3)) has {basis.Count} element (normalised, so it is I/sqrt3):");
        Fmt.Matrix(basis[0]);
        var a = Fmt.RandomMatrix(new Random(3), 3, 3);
        var avg = so3.Average(a);
        Fmt.Check("|| P_SO(3)(A) - (tr A / 3) I ||  for a random A", (avg - Matrix<double>.Build.DenseIdentity(3) * (a.Trace() / 3)).FrobeniusNorm());
        Fmt.Line("=> a 'rotation-invariant linear system' on R^3 is one scalar filter applied to every channel.");
    }
}

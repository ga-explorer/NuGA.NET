using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Ladder;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Symmetry;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §19.1 (v5) — Theorem 12, the dihedral ladder: Dₙ = ⟨cyclic shift P, phase-order reversal R⟩.
/// v4 listed non-abelian channel groups as open (its §17); this walkthrough worked the dihedral case out, and v5
/// quotes its output as the verification of Theorem 12 ("NuGA.NET walkthrough S17"). The file keeps its S17 name for
/// that reason. The double-circuit and quaternionic cases of §19.2–19.3 are in <see cref="S19_NonAbelianCases"/>.
///
/// Library types used: <see cref="DihedralSymmetry"/> (the group, its isotypic pieces, the matrix-valued transfer
/// blocks), <see cref="CommutantAnalysis"/>, <see cref="OperatorClass"/>, <see cref="EquivariantProjection"/>,
/// <see cref="CirculantOperator"/>, <see cref="ConvolutionOperator"/> and <see cref="OperatorLadder.ClassifyDihedral"/>.
///
/// What to take away: adding the reflection R turns every rotation plane from complex type into real type. On the
/// phasor space (two copies of ℝⁿ) each piece then has multiplicity 2, so the operator class is a sum of full
/// 2 × 2 matrix algebras — the first non-commutative filter algebra in the ladder. With J added, it is exactly the
/// class of balanced reciprocal circuits, which explains Theorem 9(d) by symmetry.
/// </summary>
public static class S17_DihedralSymmetry
{
    public static void Run()
    {
        Fmt.Chapter("19.1", "Dihedral ladder (Theorem 12): a non-abelian channel group with matrix-valued blocks");

        const int n = 5;
        var rng = new Random(17);
        var p = PhasorVector.CyclicShift(n);
        var r = DihedralSymmetry.Reversal(n);

        Fmt.Section("The group D_n = <P, R>: P^n = R^2 = I and R P R = P^-1, so it is not commutative");
        Fmt.Check("R P R - P^-1", (r * p * r - p.Transpose()).FrobeniusNorm());
        Fmt.Value("||R P - P R||   (not zero: D_n is non-abelian)", Fmt.F((r * p - p * r).FrobeniusNorm(), 3));
        Fmt.Value("|D_5|", DihedralSymmetry.OnChannels(n).Order.ToString());

        Fmt.Section("Commutant dimensions: Schur prediction vs null space vs character formula");
        Console.WriteLine($"    {"Group, space",-30}{"n",4}{"Schur",8}{"computed",10}{"character",11}");
        foreach (var nn in new[] { 3, 4, 5, 6 })
        {
            Row("D_n on R^n", nn, DihedralSymmetry.Decomposition(nn, 1), DihedralSymmetry.OnChannels(nn));
            Row("D_n on R^2n (no J)", nn, DihedralSymmetry.Decomposition(nn, 2), DihedralSymmetry.OnPhasors(nn));
            Row("D_n x U(1)_J on R^2n", nn, DihedralSymmetry.DecompositionWithQuarterTurn(nn), DihedralSymmetry.OnPhasorsWithQuarterTurn(nn));
        }
        Fmt.Line("Compare Z_n on R^2n: 4n (= 20 for n = 5). Adding R cuts it to 4(floor(n/2) + 1) = 12.");

        Fmt.Section("Why: the reflection turns each rotation plane from complex type into real type");
        var plane = DihedralSymmetry.Pieces(n)[1];
        var basis = Matrix<double>.Build.DenseOfColumnVectors(plane.Basis);
        FiniteMatrixGroup Restrict(FiniteMatrixGroup g) =>
            new($"{g.Name} on plane", g.Generators.Select(x => basis.Transpose() * x * basis));
        Fmt.Value($"type of '{plane.Label}' under Z_5",
            CommutantAnalysis.ClassifyIrreducible(Restrict(SymmetryGroups.CyclicChannelShift(n))).ToString());
        Fmt.Value($"type of '{plane.Label}' under D_5",
            CommutantAnalysis.ClassifyIrreducible(Restrict(DihedralSymmetry.OnChannels(n))).ToString());
        Fmt.Line("Under Z_n the rotation P is a complex structure on the plane (gains a + bJ). R anticommutes with it,");
        Fmt.Line("so only real multiples of the identity survive.");

        Fmt.Section("Matrix-valued blocks: A in A(D_5 on R^10) is one 2 x 2 real matrix per piece");
        var cls = new OperatorClass(DihedralSymmetry.OnPhasors(n));
        var a = cls.Random(rng);
        var b = cls.Random(rng);
        var blocksA = DihedralSymmetry.TransferBlocks(a, n, 2);
        var blocksB = DihedralSymmetry.TransferBlocks(b, n, 2);
        var blocksAb = DihedralSymmetry.TransferBlocks(a * b, n, 2);
        var pieces = DihedralSymmetry.Pieces(n);
        for (var k = 0; k < pieces.Count; k++)
        {
            Fmt.Line($"M for '{pieces[k].Label}' (rows/cols: Re copy, Im copy):");
            Fmt.Matrix(blocksA[k]);
        }

        Fmt.Check("A - sum_rho M_rho (x) Pi_rho   (the blocks determine A)",
            (DihedralSymmetry.FromTransferBlocks(blocksA, n) - a).FrobeniusNorm());
        Fmt.Check("max_rho || M_rho(AB) - M_rho(A) M_rho(B) ||   (blocks multiply)",
            Enumerable.Range(0, pieces.Count).Max(k => (blocksAb[k] - blocksA[k] * blocksB[k]).FrobeniusNorm()));
        Fmt.Value("||AB - BA||   (not zero: the filter algebra is non-commutative)", Fmt.F((a * b - b * a).FrobeniusNorm(), 3));

        Fmt.Section("With J: D_n x U(1)_J is the class of balanced RECIPROCAL circuits (Theorem 9(d) by symmetry)");
        var reciprocal = LinearAlgebraKernels.Realify(CirculantOperator.Random(n, rng, reciprocal: true).Matrix);
        var machine = CirculantOperator.Random(n, rng);
        var machineReal = LinearAlgebraKernels.Realify(machine.Matrix);
        foreach (var (name, op) in new[] { ("reciprocal circulant (Z = Z^T)", reciprocal), ("rotating machine (Z != Z^T)", machineReal) })
        foreach (var (rung, rho) in OperatorLadder.ClassifyDihedral(op))
            Fmt.Value($"{name}: rho for '{rung.Name}'", Fmt.E(rho));
        Fmt.Value("machine: max_k |lambda_k - lambda_{n-k}|   (what breaking R costs)", Fmt.F(machine.ReciprocityGap(), 3));

        var nested = EquivariantProjection.Nested(machineReal,
            SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(n), DihedralSymmetry.OnPhasorsWithQuarterTurn(n));
        Fmt.Check("nested identity  Z_n x U(1)_J  inside  D_n x U(1)_J   (Theorem 2)", nested.PythagorasDefect);
        Fmt.Value("share of the machine's distance due to breaking R", Fmt.F(nested.Between / nested.ToLarge, 4));

        Fmt.Section("With time: D_n x Z_T filters have H(k, m) = H(n - k, m) on the whole surface (Theorem 3)");
        const int period = 8;
        var h = ConvolutionOperator.RandomEquivariant(DihedralSymmetry.OnChannels(n), period, rng);
        var surface = h.TransferSurface();
        var worst = 0d;
        for (var m = 0; m < period; m++)
        for (var k = 1; k < n; k++)
            worst = Math.Max(worst, (surface[k, m] - surface[n - k, m]).Magnitude);
        Fmt.Check("max |H(k, m) - H(n - k, m)|", worst);
    }

    private static void Row(string label, int n, IReadOnlyList<IsotypicComponent> pieces, ISymmetryGroup g)
    {
        var predicted = CommutantAnalysis.SchurPrediction(pieces);
        var computed = CommutantAnalysis.Dimension(g);
        var character = g is FiniteMatrixGroup f ? Fmt.F(f.CharacterPrediction(), 0) : "-";
        Console.WriteLine($"    {label,-30}{n,4}{predicted,8}{computed,10}{character,11}{(computed == predicted ? "" : "   <-- MISMATCH")}");
    }
}

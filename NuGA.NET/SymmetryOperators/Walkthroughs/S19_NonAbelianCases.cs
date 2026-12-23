using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Ladder;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Symmetry;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §19.2–19.3 (v5) — the two non-abelian cases after the dihedral one (<see cref="S17_DihedralSymmetry"/>):
/// the transposed double-circuit line (Theorem 12(c) with c = 2, Proposition 12.1) and dual-polarization signals
/// (Theorem 13, quaternionic type).
///
/// Library types used: <see cref="DihedralSymmetry.OnCircuits"/>, <see cref="OperatorLadder.CircuitRungs"/>,
/// <see cref="MultiCircuitSequenceNetwork"/>, <see cref="DualPolarizationSymmetry"/>, <see cref="CommutantAnalysis"/>.
///
/// What to take away: real-type blocks of multiplicity two give a full 2 × 2 complex matrix per sequence, whose
/// off-diagonal entry is the inter-circuit coupling; quaternionic blocks give one quaternion per mode, whose
/// conjugate-linear part a time-invariant system cannot realize.
/// </summary>
public static class S19_NonAbelianCases
{
    public static void Run()
    {
        Fmt.Chapter("19.2-19.3", "Multiplicity two (double-circuit line) and quaternionic type (dual polarization)");

        Fmt.Section("Proposition 12.1: the symmetry ladder of two three-phase circuits (commutant dimensions)");
        Fmt.Value("D3 on R^3 (x) R^2 (two circuits, real, no J)", CommutantAnalysis.Dimension(DihedralSymmetry.OnCopies(3, 2)).ToString());
        foreach (var rung in OperatorLadder.CircuitRungs(3, 2))
        {
            var computed = CommutantAnalysis.Dimension(rung.Group);
            Fmt.Value(rung.Name, $"{computed} (predicted {rung.ClassDimension}){(computed == rung.ClassDimension ? "" : "  <-- MISMATCH")}");
        }

        Fmt.Value("Theorem 12(c) Schur prediction for D3 x U(1)_J on 2 circuits",
            CommutantAnalysis.SchurPrediction(DihedralSymmetry.DecompositionOnCircuits(3, 2)).ToString());

        Fmt.Section("Proposition 12.1: sequence networks of the illustrative transposed line of §19.2 (ohm/km)");
        var (self, mutual) = MultiCircuitSequenceNetwork.PaperExample();
        var z = MultiCircuitSequenceNetwork.TransposedLine(3, self, mutual);
        var nets = MultiCircuitSequenceNetwork.SequenceNetworks(z, 3);
        var (zero, others) = MultiCircuitSequenceNetwork.PredictedNetworks(3, self, mutual);
        Fmt.Check("off-sequence coupling in (I2 (x) S3)^H Z (I2 (x) S3)", MultiCircuitSequenceNetwork.OffSequenceCoupling(z, 3));
        Fmt.Check("Z(+) - Z(-)", (nets[1] - nets[2]).FrobeniusNorm());
        Fmt.Check("Z(0) - [zs + 2 zm],  Z(+) - [zs - zm]   (closed form)", (nets[0] - zero).FrobeniusNorm() + (nets[1] - others).FrobeniusNorm());
        Fmt.Line("Z(0) =");
        PrintComplex(nets[0]);
        Fmt.Line("Z(+) =");
        PrintComplex(nets[1]);
        Fmt.Value("|zero-sequence mutual| / |positive-sequence mutual|", Fmt.F(nets[0][0, 1].Magnitude / nets[1][0, 1].Magnitude, 1));
        Fmt.Line("That ratio is why ground-fault protection of parallel lines needs zero-sequence mutual compensation.");

        var zr = LinearAlgebraKernels.Realify(z);
        Fmt.Check("rho of the line for D3 x U(1)_J on two circuits (it is in the class)", EquivariantProjection.Rho(zr, DihedralSymmetry.OnCircuits(3, 2)));
        Fmt.Value("rho for D3 x S2 x U(1)_J (the two circuits are not identical)",
            Fmt.E(EquivariantProjection.Rho(zr, DihedralSymmetry.OnCircuits(3, 2, includeCircuitSwaps: true))));

        Fmt.Section("Theorem 13(a)-(b): polarization-independent operators are quaternionic");
        Fmt.Value("Q8 on R^4", CommutantAnalysis.Dimension(DualPolarizationSymmetry.QuaternionGroup()).ToString());
        Fmt.Value("SU(2) on R^4", CommutantAnalysis.Dimension(DualPolarizationSymmetry.SpecialUnitary()).ToString());
        Fmt.Value("U(2) = SU(2) x U(1) on R^4", CommutantAnalysis.Dimension(DualPolarizationSymmetry.Unitary()).ToString());
        Fmt.Value("SU(2) on R^4 (x) R^2 (two modes)", CommutantAnalysis.Dimension(DualPolarizationSymmetry.SpecialUnitary(2)).ToString());
        Fmt.Value("type of C^2 under SU(2)", CommutantAnalysis.ClassifyIrreducible(DualPolarizationSymmetry.SpecialUnitary()).ToString());

        var id = Matrix<double>.Build.DenseIdentity(4);
        var (i, j, k) = (DualPolarizationSymmetry.UnitI, DualPolarizationSymmetry.UnitJ, DualPolarizationSymmetry.UnitK);
        Fmt.Check("i^2 + I, j^2 + I, k^2 + I, ij + ji   (quaternion relations)",
            (i * i + id).FrobeniusNorm() + (j * j + id).FrobeniusNorm() + (k * k + id).FrobeniusNorm() + (i * j + j * i).FrobeniusNorm());
        var su2 = DualPolarizationSymmetry.SpecialUnitary();
        Fmt.Check("max || u g - g u ||, u in {i, j, k}, g an SU(2) generator",
            new[] { i, j, k }.Max(u => su2.Generators.Max(g => (u * g - g * u).FrobeniusNorm())));

        Fmt.Section("Theorem 13(c): with time shifts the j and k parts vanish (complex scalar filters)");
        foreach (var period in new[] { 7, 9 })
        {
            var gens = DualPolarizationSymmetry.PassbandGenerators(period)
                .Append(SymmetryGroups.TimeShift(period, 2).Generators[0]).ToList();
            var gram = gens.Select(LinearAlgebraKernels.CommutationConstraint).Select(c => c.TransposeThisAndMultiply(c))
                .Aggregate((a, b) => a + b);
            var basis = LinearAlgebraKernels.NullSpaceOfSymmetricPsd(gram);
            var h = HilbertTransform.Matrix(period, 2);
            var worst = basis.Max(v =>
            {
                var a = LinearAlgebraKernels.Unvectorize(v, 2 * period);
                return (a * h - h * a).FrobeniusNorm();
            });
            Fmt.Value($"T = {period}: dim of the time-invariant SU(2) class (predicted T + 1 = {period + 1})", basis.Count.ToString());
            Fmt.Check($"T = {period}: max || A H - H A || over its basis (no j, k part)", worst);
        }

        Fmt.Line("The conjugate-linear (j, k) part needs time-varying processing such as optical phase conjugation.");
    }

    private static void PrintComplex(Matrix<Complex> m)
    {
        for (var r = 0; r < m.RowCount; r++)
            Fmt.Line("  " + string.Join("   ", Enumerable.Range(0, m.ColumnCount).Select(c => Fmt.C(m[r, c], 2))));
    }
}

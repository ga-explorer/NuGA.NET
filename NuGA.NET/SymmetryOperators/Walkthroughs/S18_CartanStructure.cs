using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.Matrices.MatrixFunctions;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §18 (v5) — Theorem 11, the N-phase Cartan structure of the DFT rotor, with Corollaries 11.1–11.2 and
/// the v5 correction of Theorem 7 (the spin lift has period 8 only when N ≡ 0 or 3 mod 4).
///
/// Library types used: <see cref="DftCartanStructure"/> (Hartley and reversal matrices, the real logarithm K_N, the
/// real projectors, eigenblades, the closed-form generator and fractional path), <see cref="SpinLift"/> (a matrix
/// model of Spin(2N) by Jordan–Wigner Clifford generators) and <see cref="RealifiedDftRotor"/>.
///
/// What to take away: the DFT is exp(j(π/4)(I + R − 2H)). Its eigenspaces, blades and fractional powers come from
/// products of the Hartley and reversal matrices, with no eigenvector computation, and the rotor's spin lift has
/// period 4 or 8 depending on N mod 4.
/// </summary>
public static class S18_CartanStructure
{
    public static void Run()
    {
        Fmt.Chapter("18", "The N-phase Cartan structure of the DFT rotor (Theorem 11, Corollaries 11.1-11.2)");

        Fmt.Section("Theorem 11(a)-(b): F = exp(jK), K = (pi/4)(I + R - 2H); real projectors from H and R");
        Console.WriteLine($"    {"N",3} {"H^2-I",9} {"HR-RH",9} {"F^2-R",9} {"exp(jK)-F",10} {"exp(jK')-F",11} {"sum P-I",9} {"FP-lP",9}  traces (1,-1,-j,j)  McClellan-Parks");
        for (var n = 2; n <= 16; n++)
        {
            var c = new DftCartanStructure(n);
            var id = Matrix<double>.Build.DenseIdentity(n);
            var e1 = (c.Hartley * c.Hartley - id).FrobeniusNorm();
            var e2 = (c.Hartley * c.Reversal - c.Reversal * c.Hartley).FrobeniusNorm();
            var e3 = (c.Dft * c.Dft - c.Reversal.ToComplex()).FrobeniusNorm();
            var e4 = (ExpJ(c.Logarithm) - c.Dft).FrobeniusNorm();
            var e5 = (ExpJ(c.AlternativeLogarithm) - c.Dft).FrobeniusNorm();
            var sum = DftCartanStructure.AllEigenvalues.Aggregate(Matrix<double>.Build.Dense(n, n), (acc, l) => acc + c.Projector(l));
            var e6 = (sum - id).FrobeniusNorm();
            var e7 = DftCartanStructure.AllEigenvalues.Max(l =>
                (c.Dft * c.Projector(l).ToComplex() - DftCartanStructure.Value(l) * c.Projector(l).ToComplex()).FrobeniusNorm());
            var m = c.Multiplicities;
            var mp = DftEigenvalueMultiplicities.Predicted(n);
            Console.WriteLine($"    {n,3} {Fmt.E(e1),9} {Fmt.E(e2),9} {Fmt.E(e3),9} {Fmt.E(e4),10} {Fmt.E(e5),11} {Fmt.E(e6),9} {Fmt.E(e7),9}  {Mult(m),-18}  {Mult(mp)}{(m == mp ? "" : "  <-- MISMATCH")}");
        }

        Fmt.Section("N = 3: the eigenvectors of [4] lie in the ranges of P_1, P_-1, P_-j");
        var c3 = new DftCartanStructure(3);
        var rm = Math.Sqrt(3) - 1;
        var rp = Math.Sqrt(3) + 1;
        foreach (var (lambda, v) in new (DftEigenvalue, double[])[]
                 {
                     (DftEigenvalue.One, [1, rm / 2, rm / 2]), (DftEigenvalue.MinusOne, [1, -rp / 2, -rp / 2]),
                     (DftEigenvalue.MinusJ, [0, 1, -1]),
                 })
        {
            var x = Vector<double>.Build.DenseOfArray(v);
            Fmt.Check($"P_{lambda} v - v   for v = {Fmt.V(v, 3)}", (c3.Projector(lambda) * x - x).L2Norm());
        }

        Fmt.Section("Theorem 11(c), (e): closed-form generator B_N and the eigenvector-free fractional path");
        foreach (var n in new[] { 3, 5, 8 })
        {
            var c = new DftCartanStructure(n);
            var q = new RealifiedDftRotor(n).Matrix;
            var blades = Math.PI * c.Eigenblade(DftEigenvalue.MinusOne) +
                         Math.PI / 2 * (c.Eigenblade(DftEigenvalue.J) - c.Eigenblade(DftEigenvalue.MinusJ));
            var half = c.RealFractionalPath(0.5);
            Fmt.Check($"N = {n}: B_N - (pi B_-1 + (pi/2)(B_j - B_-j))", (c.Generator - blades).FrobeniusNorm());
            Fmt.Check($"N = {n}: exp(B_N) - Q_N", (c.Generator.ExpOfSkewSymmetric() - q).FrobeniusNorm());
            Fmt.Check($"N = {n}: R(1/2)^2 - Q_N   (R(t) = realify(sum e^(jt theta) P))", (half * half - q).FrobeniusNorm());
        }

        Fmt.Section("Corollary 11.1: dimension of the real commutant of Q_N");
        Console.WriteLine($"    {"N",3} {"formula",8} {"null space",11}");
        for (var n = 2; n <= 8; n++)
        {
            var c = new DftCartanStructure(n);
            var q = new RealifiedDftRotor(n).Matrix;
            var constraint = LinearAlgebraKernels.CommutationConstraint(q);
            var numeric = LinearAlgebraKernels.NullSpaceOfSymmetricPsd(constraint.TransposeThisAndMultiply(constraint)).Count;
            Console.WriteLine($"    {n,3} {c.PredictedCommutantDimension,8} {numeric,11}{(numeric == c.PredictedCommutantDimension ? "" : "  <-- MISMATCH")}");
        }

        Fmt.Section("Corollary 11.2 (corrects v4): the spin lift S_N in Spin(2N)");
        Console.WriteLine($"    {"N",3} {"S g S^-1 - Q g",15} {"scalar part",12} {"closed product",15} {"period",7} {"predicted",10}");
        for (var n = 2; n <= 6; n++)
        {
            var c = new DftCartanStructure(n);
            var lift = new SpinLift(c.Generator);
            var closed = SpinLift.ClosedProduct(c, lift.Gammas);
            var closedErr = Math.Min((closed - lift.Spinor).FrobeniusNorm(), (closed + lift.Spinor).FrobeniusNorm());
            var period = lift.Period();
            Console.WriteLine($"    {n,3} {Fmt.E(lift.VectorActionError()),15} {Fmt.E(lift.ScalarPart.Magnitude),12} {Fmt.E(closedErr),15} {period,7} {c.SpinLiftPeriod,10}{(period == c.SpinLiftPeriod ? "" : "  <-- MISMATCH")}");
        }

        Fmt.Line("S^4 = (-1)^(m_j + m_-j): period 8 for N = 0, 3 (mod 4) and 4 for N = 1, 2 (mod 4). v4 said 8 for every N.");
        Fmt.Line("The vector action Q_N always has period 4, and the scalar part is 0 for every N because m_-1 >= 1.");
    }

    private static Matrix<Complex> ExpJ(Matrix<double> k)
    {
        var evd = k.Evd(Symmetricity.Symmetric);
        var v = evd.EigenVectors.ToComplex();
        var d = Matrix<Complex>.Build.DenseOfDiagonalVector(
            Vector<Complex>.Build.Dense(k.RowCount, i => Complex.FromPolarCoordinates(1, evd.EigenValues[i].Real)));
        return v * d * v.ConjugateTranspose();
    }

    private static string Mult(DftEigenvalueMultiplicities m) => $"({m.One}, {m.MinusOne}, {m.MinusJ}, {m.J})";
}

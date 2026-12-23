using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §13 — Theorem 7 (the realified DFT rotor) and Theorem 8 (sparse realization of symmetrical
/// components for every n).
///
/// Theorem 7 looks at the cross-channel DFT itself as a geometric object: a fixed rotation of ℝ²ᴺ of order 4.
/// Theorem 8 says that, after the constant real Clarke stage, the step to sequence phasors is an extremely sparse
/// orthogonal map with entries 0, ±1, ±1/√2 — proving, for every n, the pattern the draft tabulated.
///
/// Library types used: <see cref="RealifiedDftRotor"/> (Matrix, EigenvalueMultiplicities, FractionalPath, which since
/// v5 uses the closed-form generator of Theorem 11 from <see cref="DftCartanStructure"/>), <see cref="DftEigenvalueMultiplicities"/>,
/// <see cref="ClarkeTransform"/>, <see cref="SequenceTransform"/> and <see cref="SparseSequenceRealization"/>.
/// </summary>
public static class S13_DftRotorAndSparseRealization
{
    public static void Run()
    {
        Fmt.Chapter("13", "The DFT rotor (Theorem 7) and the sparse Clarke-to-sequence map (Theorem 8)");

        Fmt.Section("Theorem 7: Q_N = realify(F_N) is a rotation with Q^4 = I");
        Console.WriteLine($"    {"N",3} {"||QtQ-I||",10} {"det Q",8} {"||Q^4-I||",10}   mult(1, -1, -j, j)   McClellan-Parks   ||R(1/2)^2 - Q||");
        for (var n = 2; n <= 9; n++)
        {
            var rotor = new RealifiedDftRotor(n);
            var q = rotor.Matrix;
            var id = Matrix<double>.Build.DenseIdentity(2 * n);
            var orth = (q.TransposeThisAndMultiply(q) - id).FrobeniusNorm();
            var q4 = (q * q * q * q - id).FrobeniusNorm();
            var m = rotor.EigenvalueMultiplicities();
            var mp = DftEigenvalueMultiplicities.Predicted(n);
            var half = rotor.FractionalPath(0.5);                     // the "half Fourier transform" between frames
            var halfErr = (half * half - q).FrobeniusNorm();
            Console.WriteLine($"    {n,3} {Fmt.E(orth),10} {Fmt.F(q.Determinant(), 4),8} {Fmt.E(q4),10}   {Mult(m),-18}   {Mult(mp),-15}{(m == mp ? "" : " <-- MISMATCH")}   {Fmt.E(halfErr)}");
        }
        Fmt.Line("Eigenvalues 1, -1, +-j mean rotation angles 0, pi, pi/2 only. -1 always occurs, so the rotor's");
        Fmt.Line("scalar part is zero for every N. R(t) = exp(t B_N) is the discrete fractional Fourier transform:");
        Fmt.Line("R(0) = I (phase frame), R(1) = Q (sequence frame), and R(1/2) applied twice gives Q. Since v5, B_N is");
        Fmt.Line("the closed form of Theorem 11, and the spin lift's period (4 or 8 by N mod 4) is in walkthrough 18.");

        Fmt.Section("Theorem 8: from generalised Clarke phasors Z = C_n u to sequence phasors q = S_n^H u");
        Console.WriteLine($"    {"n",3} {"q err",10} {"M vs S^H C^T",13} {"orth err",10} {"nonzeros",9} {"max/row",8}  entry magnitudes");
        for (var n = 3; n <= 12; n++)
        {
            var real = new SparseSequenceRealization(n);
            var seq = new SequenceTransform(n);
            var u = Fmt.RandomPhasor(new Random(800 + n), n);
            // The library hard-codes the theorem's formulas (q0 = Z0, q_k = (Zc,k − jZs,k)/√2, …); check them
            // against the definition q = Sₙᴴ u, and the whole matrix against Sₙᴴ Cₙᵀ.
            var qErr = (real.Analyze(u) - seq.Analyze(u)).L2Norm();
            var direct = seq.Matrix.ConjugateTranspose() * real.Clarke.Matrix.Transpose().ToComplex();
            var mErr = (real.ComplexTransfer - direct).FrobeniusNorm();
            var mt = real.TransferMatrix;
            var orth = (mt.TransposeThisAndMultiply(mt) - Matrix<double>.Build.DenseIdentity(2 * n)).FrobeniusNorm();
            var nonzeros = 0;
            var maxPerRow = 0;
            var magnitudes = new SortedSet<string>();
            for (var i = 0; i < 2 * n; i++)
            {
                var row = 0;
                for (var j = 0; j < 2 * n; j++)
                {
                    var v = Math.Abs(mt[i, j]);
                    if (v < 1e-12) continue;
                    row++;
                    magnitudes.Add(Math.Abs(v - 1) < 1e-12 ? "1" : Math.Abs(v - 1 / Math.Sqrt(2)) < 1e-12 ? "1/sqrt2" : Fmt.F(v));
                }
                nonzeros += row;
                maxPerRow = Math.Max(maxPerRow, row);
            }
            Console.WriteLine($"    {n,3} {Fmt.E(qErr),10} {Fmt.E(mErr),13} {Fmt.E(orth),10} {nonzeros,9} {maxPerRow,8}  {{{string.Join(", ", magnitudes)}}}");
        }

        Fmt.Section("The n = 3 transfer matrix (rows: Re q0, Re q1, Re q2, Im q0, Im q1, Im q2; columns: Re Z0, Re Za, Re Zb, Im Z0, Im Za, Im Zb)");
        var r3 = new SparseSequenceRealization(3);
        Fmt.Matrix(r3.TransferMatrix);
        Fmt.Section("Its plane transfers (SparseSequenceRealization.PlaneTransfers)");
        foreach (var pt in r3.PlaneTransfers())
            Fmt.Line($"Clarke pair {pt.Pair} -> sequence {pt.Sequence}: {pt.Kind,-10} weight {Fmt.F(pt.Weight, 4)}");
        Fmt.Line("Plus the unit transfer Z0 -> q0: one unit transfer and four of weight 1/sqrt2, the draft's five-transfer P/N form.");
        Fmt.Line("Each N transfer reverses a plane, but the composite map is complex-linear: it is not a conjugate part A_minus.");
    }

    private static string Mult(DftEigenvalueMultiplicities m) => $"({m.One}, {m.MinusOne}, {m.MinusJ}, {m.J})";
}

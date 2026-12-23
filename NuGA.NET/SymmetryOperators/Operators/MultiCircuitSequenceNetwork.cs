using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Operators;

/// <summary>
/// Proposition 12.1 (sequence networks of a double-circuit line), §19.2 of v5, for c stacked n-phase circuits.
/// <para>
/// The phase impedance Z of c transposed n-phase circuits is a c × c array of n × n blocks Z_ab, each a symmetric
/// circulant with self term zs,ab and mutual term zm,ab. Index order is circuit · n + phase. Then
/// (I_c ⊗ Sₙ)ᴴ Z (I_c ⊗ Sₙ) is block diagonal by sequence, with one c × c matrix per sequence k:
/// Z(k)_ab = sₖᴴ Z_ab sₖ. For n = 3: Z(0) = [zs,ab + 2zm,ab] and Z(+) = Z(−) = [zs,ab − zm,ab]
/// (for general n: zs + (n − 1)zm and zs − zm).
/// </para>
/// <para>
/// This is Theorem 12(c) with multiplicity c: the transfer object is a full, non-commutative M_c(ℂ) block per
/// sequence. Its off-diagonal entries are the inter-circuit couplings. For a line on one tower, the zero-sequence
/// mutual coupling is much larger than the positive-sequence one, which is why ground-fault protection of
/// parallel lines needs zero-sequence mutual compensation.
/// </para>
/// <para>
/// Without transposition (ℤₙ symmetry only, each Z_ab a general circulant) the result is still block diagonal by
/// sequence, but Z(+) ≠ Z(−) in general.
/// </para>
/// </summary>
public static class MultiCircuitSequenceNetwork
{
    /// <summary>The symmetric circulant with <paramref name="self"/> on the diagonal and <paramref name="mutual"/> elsewhere.</summary>
    public static Matrix<Complex> TransposedBlock(int n, Complex self, Complex mutual) =>
        Matrix<Complex>.Build.Dense(n, n, (i, j) => i == j ? self : mutual);

    /// <summary>
    /// The cn × cn phase impedance of c transposed n-phase circuits from c × c tables of self and mutual terms.
    /// The tables should be symmetric (reciprocity).
    /// </summary>
    public static Matrix<Complex> TransposedLine(int n, Complex[,] self, Complex[,] mutual)
    {
        var c = self.GetLength(0);
        if (self.GetLength(1) != c || mutual.GetLength(0) != c || mutual.GetLength(1) != c)
            throw new ArgumentException("The self and mutual tables must both be c × c.");
        var z = Matrix<Complex>.Build.Dense(c * n, c * n);
        for (var a = 0; a < c; a++)
        for (var b = 0; b < c; b++)
            z.SetSubMatrix(a * n, b * n, TransposedBlock(n, self[a, b], mutual[a, b]));
        return z;
    }

    /// <summary>The sequence-domain matrix (I_c ⊗ Sₙ)ᴴ Z (I_c ⊗ Sₙ), index circuit · n + sequence.</summary>
    public static Matrix<Complex> SequenceDomain(Matrix<Complex> z, int n)
    {
        var c = CircuitCount(z, n);
        var s = Matrix<Complex>.Build.DenseIdentity(c).KroneckerProduct(new SequenceTransform(n).Matrix);
        return s.ConjugateTranspose() * z * s;
    }

    /// <summary>The c × c sequence network Z(k) for each sequence k = 0..n−1: Z(k)_ab = sₖᴴ Z_ab sₖ.</summary>
    public static IReadOnlyList<Matrix<Complex>> SequenceNetworks(Matrix<Complex> z, int n)
    {
        var c = CircuitCount(z, n);
        var zq = SequenceDomain(z, n);
        return Enumerable.Range(0, n)
            .Select(k => Matrix<Complex>.Build.Dense(c, c, (a, b) => zq[a * n + k, b * n + k]))
            .ToList();
    }

    /// <summary>
    /// The coupling between different sequences in the sequence domain, ‖off-sequence part‖_F. It vanishes for every
    /// ℤₙ-invariant Z (each block circulant).
    /// </summary>
    public static double OffSequenceCoupling(Matrix<Complex> z, int n)
    {
        var zq = SequenceDomain(z, n);
        var sum = 0.0;
        for (var i = 0; i < zq.RowCount; i++)
        for (var j = 0; j < zq.ColumnCount; j++)
            if (i % n != j % n) sum += zq[i, j].Magnitude * zq[i, j].Magnitude;
        return Math.Sqrt(sum);
    }

    /// <summary>Rebuild Z from its sequence networks: Z = (I_c ⊗ Sₙ) (⊕ₖ Z(k) placed at sequence k) (I_c ⊗ Sₙ)ᴴ.</summary>
    public static Matrix<Complex> FromSequenceNetworks(IReadOnlyList<Matrix<Complex>> networks)
    {
        var n = networks.Count;
        var c = networks[0].RowCount;
        var zq = Matrix<Complex>.Build.Dense(c * n, c * n);
        for (var k = 0; k < n; k++)
        for (var a = 0; a < c; a++)
        for (var b = 0; b < c; b++)
            zq[a * n + k, b * n + k] = networks[k][a, b];
        var s = Matrix<Complex>.Build.DenseIdentity(c).KroneckerProduct(new SequenceTransform(n).Matrix);
        return s * zq * s.ConjugateTranspose();
    }

    /// <summary>
    /// The closed form of Proposition 12.1 for transposed circuits: Z(0)_ab = zs,ab + (n − 1)zm,ab and
    /// Z(k)_ab = zs,ab − zm,ab for k ≠ 0. Returned as (zero sequence, every other sequence).
    /// </summary>
    public static (Matrix<Complex> Zero, Matrix<Complex> Others) PredictedNetworks(int n, Complex[,] self, Complex[,] mutual)
    {
        var c = self.GetLength(0);
        var zero = Matrix<Complex>.Build.Dense(c, c, (a, b) => self[a, b] + (n - 1) * mutual[a, b]);
        var others = Matrix<Complex>.Build.Dense(c, c, (a, b) => self[a, b] - mutual[a, b]);
        return (zero, others);
    }

    /// <summary>
    /// The illustrative double-circuit line of §19.2 (Ω/km, chosen for illustration only in the paper): circuit
    /// self terms zs = 0.12 + 0.80j and 0.10 + 0.76j, mutual terms zm = 0.05 + 0.33j and 0.05 + 0.31j, inter-circuit
    /// self/mutual terms 0.05 + 0.28j and 0.05 + 0.27j.
    /// </summary>
    public static (Complex[,] Self, Complex[,] Mutual) PaperExample()
    {
        var inter = new Complex(0.05, 0.28);
        var interMutual = new Complex(0.05, 0.27);
        var self = new[,] { { new Complex(0.12, 0.80), inter }, { inter, new Complex(0.10, 0.76) } };
        var mutual = new[,] { { new Complex(0.05, 0.33), interMutual }, { interMutual, new Complex(0.05, 0.31) } };
        return (self, mutual);
    }

    private static int CircuitCount(Matrix<Complex> z, int n)
    {
        if (z.RowCount != z.ColumnCount || z.RowCount % n != 0)
            throw new ArgumentException("Z must be square of size c·n.", nameof(z));
        return z.RowCount / n;
    }
}

using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;

namespace NuGA.NET.SymmetryOperators.Transforms;

/// <summary>Orientation of a 2 × 2 plane transfer: preserving (P, det &gt; 0) or reversing (N, det &lt; 0).</summary>
public enum PlaneTransferKind
{
    /// <summary>Orientation-preserving ("P" transfer of the draft).</summary>
    Preserving,

    /// <summary>Orientation-reversing ("N" transfer of the draft).</summary>
    Reversing,
}

/// <summary>
/// One plane transfer of Theorem 8: the 2 × 2 block of the realified Clarke-to-sequence map that sends the real
/// Clarke plane (Re Z_{c,k}, Re Z_{s,k}) into the sequence phase plane (Re q, Im q).
/// </summary>
/// <param name="Sequence">The target sequence index (k or n − k).</param>
/// <param name="Pair">The Clarke pair index k (1-based, as in Z_{c,k}).</param>
/// <param name="Block">The 2 × 2 block.</param>
/// <param name="Kind">P (det &gt; 0) or N (det &lt; 0).</param>
/// <param name="Weight">|det|^{1/2}, i.e. the common scale 1/√2.</param>
public sealed record PlaneTransfer(int Sequence, int Pair, Matrix<double> Block, PlaneTransferKind Kind, double Weight);

/// <summary>
/// Theorem 8 (sparse realization of symmetrical components), §13. For every n ≥ 3, with Z = Cₙu the generalized
/// Clarke phasors and q = Sₙᴴu the sequence phasors (0-based):
/// q₀ = Z₀, qₖ = (Z_{c,k} − jZ_{s,k})/√2, q_{n−k} = (Z_{c,k} + jZ_{s,k})/√2, q_{n/2} = Z_alt (n even).
/// <para>
/// Equivalently, the real 2n × 2n matrix that maps the embedded Clarke phasors (Re Z, Im Z) to the embedded sequence
/// phasors (Re q, Im q) is orthogonal, has all entries in {0, ±1, ±1/√2}, and has at most two nonzeros per row.
/// Each conjugate pair (k, n−k) is fed by the same pair of Clarke coordinates through one orientation-preserving (P)
/// and one orientation-reversing (N) plane transfer of weight 1/√2. For n = 3 the matrix has 10 nonzeros — the
/// five-transfer form of the draft [1] and of Remark 7 of [4]. This proves for all n the pattern the draft only
/// tabulated for n = 3..7.
/// </para>
/// <para>
/// <b>Caution (end of §13).</b> An individual N transfer reverses a plane orientation; it must not be confused with
/// the conjugate-linear part A₋ of an operator. The composite map is complex-linear (it is the realification of a
/// unitary complex matrix, see <see cref="ComplexTransfer"/>).
/// </para>
/// </summary>
public sealed class SparseSequenceRealization
{
    /// <summary>Build the realization for n ≥ 3 phases.</summary>
    public SparseSequenceRealization(int n)
    {
        Clarke = new ClarkeTransform(n);
        Phases = n;

        // The complex n × n map M with q = M Z (Z in the row order of ClarkeTransform.Matrix).
        var s = 1 / Math.Sqrt(2);
        var m = Matrix<Complex>.Build.Dense(n, n);
        m[0, 0] = 1;
        for (var k = 1; k <= Clarke.PairCount; k++)
        {
            int c = 2 * k - 1, sn = 2 * k;
            m[k, c] = s;
            m[k, sn] = new Complex(0, -s);
            m[n - k, c] = s;
            m[n - k, sn] = new Complex(0, s);
        }

        if (n % 2 == 0) m[n / 2, n - 1] = 1;

        ComplexTransfer = m;
        TransferMatrix = LinearAlgebraKernels.Realify(m);
    }

    /// <summary>The number of phases n.</summary>
    public int Phases { get; }

    /// <summary>The Clarke stage Cₙ.</summary>
    public ClarkeTransform Clarke { get; }

    /// <summary>The sparse unitary n × n map q = M Z of Theorem 8.</summary>
    public Matrix<Complex> ComplexTransfer { get; }

    /// <summary>The real 2n × 2n orthogonal transfer (realification of <see cref="ComplexTransfer"/>).</summary>
    public Matrix<double> TransferMatrix { get; }

    /// <summary>Apply Theorem 8's formulas: sequence phasors from Clarke phasors.</summary>
    public Vector<Complex> ClarkeToSequence(Vector<Complex> clarke) => ComplexTransfer * clarke;

    /// <summary>The complete analysis u ↦ q through the real Clarke stage and the sparse transfer.</summary>
    public Vector<Complex> Analyze(Vector<Complex> u) => ClarkeToSequence(Clarke.AnalyzeToVector(u));

    /// <summary>
    /// The plane transfers of every conjugate pair: for pair k, the 2 × 2 blocks from the real Clarke plane
    /// (Re Z_{c,k}, Re Z_{s,k}) into the sequence planes (Re qₖ, Im qₖ) and (Re q_{n−k}, Im q_{n−k}).
    /// Theorem 8 predicts one N transfer (into k) and one P transfer (into n − k), each of weight 1/√2.
    /// </summary>
    public IReadOnlyList<PlaneTransfer> PlaneTransfers()
    {
        var n = Phases;
        var list = new List<PlaneTransfer>();
        for (var k = 1; k <= Clarke.PairCount; k++)
        {
            int c = 2 * k - 1, sn = 2 * k;
            foreach (var target in new[] { k, n - k })
            {
                // Rows: Re q_target (index target), Im q_target (index target + n).
                // Columns: Re Z_c (index c), Re Z_s (index sn).
                var block = Matrix<double>.Build.DenseOfArray(new[,]
                {
                    { TransferMatrix[target, c], TransferMatrix[target, sn] },
                    { TransferMatrix[target + n, c], TransferMatrix[target + n, sn] },
                });
                var det = block.Determinant();
                list.Add(new PlaneTransfer(target, k, block,
                    det > 0 ? PlaneTransferKind.Preserving : PlaneTransferKind.Reversing, Math.Sqrt(Math.Abs(det))));
            }
        }

        return list;
    }
}

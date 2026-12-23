using MathNet.Numerics;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using MathNet.Numerics.LinearAlgebra.Factorization;

namespace NuGA.NET.Matrices;

/// <summary>
/// Singular value decomposition that does not fail for finite matrices.
/// <para>
/// The managed solver of Math.NET is a port of the LINPACK routine, and it squares the entries. If the squares overflow,
/// it stops with a <see cref="NonConvergenceException"/>, and if they underflow, the result is wrong. <see cref="SafeSvd"/>
/// scales such a matrix by a power of 2, which is exact. If the solver still doesn't converge, the ALGLIB solver is used.
/// All other matrices are passed to Math.NET as they are.
/// </para>
/// </summary>
public static class SafeSvdUtils
{
    /// <summary>
    /// Singular value decomposition A = U·diag(S)·Vᵀ with full square U and Vᵀ and descending singular values.
    /// </summary>
    /// <param name="matrix">The m × n matrix A.</param>
    /// <param name="computeVectors">False to compute the singular values only.</param>
    /// <exception cref="NonConvergenceException">A has an infinite or NaN entry, or neither solver converges.</exception>
    public static Svd<double> SafeSvd(this Matrix<double> matrix, bool computeVectors = true)
    {
        var largest = 0.0;
        for (var j = 0; j < matrix.ColumnCount; j++)
            for (var i = 0; i < matrix.RowCount; i++)
            {
                var value = Math.Abs(matrix[i, j]);
                if (!double.IsFinite(value)) throw new NonConvergenceException();
                if (value > largest) largest = value;
            }

        // Within these limits, squares and sums of squares of the entries stay far from overflow and underflow.
        if (largest == 0.0 || largest is > 1e-100 and < 1e100)
        {
            try
            {
                return matrix.Svd(computeVectors);
            }
            catch (NonConvergenceException)
            {
                return AlglibDecomposition(matrix, 0, computeVectors);
            }
        }

        var exponent = Math.ILogB(largest);
        var scaled = matrix.Map(value => Math.ScaleB(value, -exponent), Zeros.AllowSkip);
        try
        {
            var svd = scaled.Svd(computeVectors);

            return new ScaledSvd(ScaleBack(svd.S, exponent), svd.U, svd.VT, computeVectors);
        }
        catch (NonConvergenceException)
        {
            return AlglibDecomposition(scaled, exponent, computeVectors);
        }
    }

    private static Vector<double> ScaleBack(Vector<double> singularValues, int exponent)
        => exponent == 0 ? singularValues : singularValues.Map(value => Math.ScaleB(value, exponent), Zeros.AllowSkip);

    /// <summary>
    /// The decomposition of 2^exponent·A, computed by ALGLIB
    /// </summary>
    private static ScaledSvd AlglibDecomposition(Matrix<double> matrix, int exponent, bool computeVectors)
    {
        // 2 selects the full square factors, and the last option allows additional memory for speed.
        var vectors = computeVectors ? 2 : 0;
        if (!alglib.rmatrixsvd(matrix.ToArray(), matrix.RowCount, matrix.ColumnCount, vectors, vectors, 2, out var s, out var u, out var vt))
            throw new NonConvergenceException();

        return new ScaledSvd(
            ScaleBack(DenseVector.OfArray(s), exponent),
            computeVectors ? DenseMatrix.OfArray(u) : new DenseMatrix(matrix.RowCount, matrix.RowCount),
            computeVectors ? DenseMatrix.OfArray(vt) : new DenseMatrix(matrix.ColumnCount, matrix.ColumnCount),
            computeVectors
        );
    }


    /// <summary>
    /// A decomposition from given factors, with the derived quantities defined as in Math.NET
    /// </summary>
    private sealed class ScaledSvd(Vector<double> s, Matrix<double> u, Matrix<double> vt, bool vectorsComputed)
        : Svd<double>(s, u, vt, vectorsComputed)
    {
        /// <summary>
        /// Singular values up to this limit count as zero
        /// </summary>
        private double ZeroLimit
            => Precision.EpsilonOf(S.Maximum()) * Math.Max(U.RowCount, VT.RowCount);

        public override int Rank
            => S.Count(value => value > ZeroLimit);

        public override double L2Norm
            => S[0];

        public override double ConditionNumber
            => S[0] / S[S.Count - 1];

        public override double Determinant
        {
            get
            {
                if (U.RowCount != VT.RowCount)
                    throw new ArgumentException("Matrix must be square.");

                return S.Aggregate(1.0, (product, value) => product * value);
            }
        }

        public override void Solve(Matrix<double> input, Matrix<double> result)
        {
            for (var j = 0; j < input.ColumnCount; j++)
                result.SetColumn(j, SolveColumn(input.Column(j)));
        }

        public override void Solve(Vector<double> input, Vector<double> result)
            => SolveColumn(input).CopyTo(result);

        /// <summary>
        /// The least squares solution of smallest norm, x = V·diag(S)⁺·Uᵀ·b
        /// </summary>
        private Vector<double> SolveColumn(Vector<double> b)
        {
            if (!VectorsComputed)
                throw new InvalidOperationException("The singular vectors weren't computed.");

            var limit = ZeroLimit;
            var coordinates = U.TransposeThisAndMultiply(b);
            var scaled = new DenseVector(VT.RowCount);
            for (var i = 0; i < S.Count; i++)
                if (S[i] > limit) scaled[i] = coordinates[i] / S[i];

            return VT.TransposeThisAndMultiply(scaled);
        }
    }
}

using MathNet.Numerics.LinearAlgebra.Double;
using MathNet.Numerics.LinearAlgebra.Factorization;
using NuGA.NET.Matrices;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>Small matrix helpers of the derivative rules.</summary>
internal static class CalculusMatrices
{
    /// <summary>A residual above this fraction of its terms means that the rates break a condition that the operation needs.</summary>
    public const double Compatibility = 1e-8;

    public static DenseMatrix Zeros(int rows, int columns) => new(rows, columns);

    public static DenseMatrix Identity(int n) => DenseMatrix.CreateIdentity(n);

    public static double MaxAbs(RealMatrix a)
    {
        var max = 0d;
        for (var j = 0; j < a.ColumnCount; j++)
            for (var i = 0; i < a.RowCount; i++)
                max = Math.Max(max, Math.Abs(a[i, j]));

        return max;
    }

    /// <summary>tr(A·B).</summary>
    public static double TraceOfProduct(RealMatrix a, RealMatrix b)
    {
        var sum = 0d;
        for (var i = 0; i < a.RowCount; i++)
            for (var j = 0; j < a.ColumnCount; j++)
                sum += a[i, j] * b[j, i];

        return sum;
    }

    /// <summary>An orthonormal basis of the Euclidean complement of the span of an orthonormal basis.</summary>
    public static RealMatrix Complement(RealMatrix q)
    {
        var (n, k) = (q.RowCount, q.ColumnCount);
        if (k == 0) return Identity(n);
        if (k == n) return Zeros(n, 0);

        return q.QR(QRMethod.Full).Q.SubMatrix(0, n, k, n - k);
    }

    /// <summary>The entries above the diagonal, row by row.</summary>
    public static double[] UpperEntries(RealMatrix w)
    {
        var n = w.RowCount;
        var c = new double[n * (n - 1) / 2];
        var index = 0;
        for (var i = 0; i < n; i++)
            for (var j = i + 1; j < n; j++)
                c[index++] = w[i, j];

        return c;
    }

    /// <summary>The skew-symmetric matrix with the given entries above the diagonal.</summary>
    public static RealMatrix FromUpperEntries(ReadOnlySpan<double> c, int n)
    {
        if (c.Length != n * (n - 1) / 2)
            throw new ArgumentException($"Expected {n * (n - 1) / 2} bivector coordinates, got {c.Length}.");

        var w = new DenseMatrix(n, n);
        var index = 0;
        for (var i = 0; i < n; i++)
            for (var j = i + 1; j < n; j++)
            {
                w[i, j] = c[index++];
                w[j, i] = -w[i, j];
            }

        return w;
    }

    /// <summary>adj K and det K. It works for a singular matrix as well.</summary>
    public static (RealMatrix Adjugate, double Determinant) AdjugateAndDeterminant(RealMatrix k)
    {
        var m = k.RowCount;
        if (m == 0) return (Zeros(0, 0), 1);
        var svd = k.SafeSvd();
        if (svd.S[m - 1] > 1e-3 * svd.S[0])
        {
            // The inverse has smaller rounding errors than the singular vectors here.
            var lu = k.LU();

            return (lu.Inverse() * lu.Determinant, lu.Determinant);
        }

        var sign = Math.Sign(svd.U.Determinant()) * Math.Sign(svd.VT.Determinant());
        var others = DenseMatrix.CreateDiagonal(m, m, i => sign * svd.S.Where((_, j) => j != i).Aggregate(1d, (x, y) => x * y));

        return (svd.VT.TransposeThisAndMultiply(others).TransposeAndMultiply(svd.U), sign * svd.S.Aggregate(1d, (x, y) => x * y));
    }

    /// <summary>The pseudo-inverse, where singular values below the given fraction of the largest one count as zero.</summary>
    public static RealMatrix PseudoInverse(RealMatrix a, double relativeTolerance = 1e-15)
    {
        if (a.RowCount == 0 || a.ColumnCount == 0) return Zeros(a.ColumnCount, a.RowCount);
        var svd = a.SafeSvd();
        var limit = svd.S[0] * relativeTolerance;
        var middle = new DenseMatrix(a.ColumnCount, a.RowCount);
        for (var i = 0; i < svd.S.Count; i++)
            if (svd.S[i] > limit) middle[i, i] = 1 / svd.S[i];

        return svd.VT.TransposeThisAndMultiply(middle).TransposeAndMultiply(svd.U);
    }

    /// <summary>
    /// The pseudo-inverse of a symmetric matrix G, its rates for a constant rank, and an orthonormal basis of the null space.
    /// </summary>
    public static (RealMatrix Inverse, RealMatrix[] Rates, RealMatrix Null) SymmetricPseudoInverse(
        RealMatrix g, RealMatrix[] rates, double tolerance)
    {
        var evd = (0.5 * (g + g.Transpose())).Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Symmetric);
        var k = g.RowCount;
        var inverse = (RealMatrix)Zeros(k, k);
        var nullVectors = new List<RealVector>();
        for (var i = 0; i < k; i++)
        {
            var (value, v) = (evd.EigenValues[i].Real, evd.EigenVectors.Column(i));
            if (Math.Abs(value) > tolerance) inverse += v.OuterProduct(v / value);
            else nullVectors.Add(v);
        }

        var nullSpace = nullVectors.Count > 0 ? DenseMatrix.OfColumnVectors(nullVectors) : (RealMatrix)Zeros(k, 0);
        var result = rates.Select(d => -inverse * d * inverse).ToArray();
        if (nullVectors.Count > 0)
        {
            var z = nullSpace.TransposeAndMultiply(nullSpace);
            for (var p = 0; p < result.Length; p++)
            {
                var half = inverse * inverse * rates[p] * z;
                result[p] += half + half.Transpose();
            }
        }

        return (inverse, result, nullSpace);
    }

    public static ArgumentException ZeroBlade()
        => new("The result is the zero blade, where the direction of the subspace has no derivative.");
}

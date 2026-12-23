using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Factorization;
using NuGA.NET.Matrices;

namespace NuGA.NET.LinearAlgebra.LinearMaps;

/// <summary>
/// Canonical decomposition of a real orthogonal matrix Q into commuting rotations in
/// mutually orthogonal planes, plus at most one hyperplane reflection.
/// <para>
/// A general eigen-solver is not suitable for this task: for repeated eigenvalues it may
/// return dependent or non-orthogonal eigenvectors, and it cannot say how the eigenvalues
/// -1 pair up into half turns. This class uses orthogonal transformations only. The
/// eigenvalues cos(θ) of the symmetric part S = (Q + Qᵀ)/2 separate three invariant
/// subspaces. Near θ = 0 and θ = π the planes come from the skew-symmetric part
/// A = (Q - Qᵀ)/2, whose values sin(θ) are well-conditioned there, using an orthogonal
/// reduction to tridiagonal form and a bidiagonal singular value decomposition. Between
/// them, a plane is spanned by an eigenvector x of S and Q x, and is then deflated.
/// The planes are orthonormal to rounding error for any multiplicity of the angles.
/// </para>
/// </summary>
internal sealed class OrthogonalMatrixDecomposition
{
    /// <summary>
    /// One rotation plane: the rotation takes the unit vector U towards the orthogonal
    /// unit vector V by an angle in (0, π] having the given cosine and sine.
    /// </summary>
    internal readonly record struct RotationPlane(double[] U, double[] V, double Cos, double Sin)
    {
        /// <summary>
        /// True if this is an exact half turn, so its two eigenvalues are both -1
        /// </summary>
        public bool IsHalfTurn
            => Cos < 0d && Sin == 0d;
    }


    /// <summary>
    /// Decomposes the given orthogonal matrix
    /// </summary>
    public static OrthogonalMatrixDecomposition Create(SquareMatrix3 matrix)
    {
        return Create(Matrix<double>.Build.Dense(3, 3, (i, j) => matrix[i, j]));
    }

    /// <summary>
    /// Decomposes the given orthogonal matrix
    /// </summary>
    public static OrthogonalMatrixDecomposition Create(SquareMatrix4 matrix)
    {
        return Create(Matrix<double>.Build.Dense(4, 4, (i, j) => matrix[i, j]));
    }

    /// <summary>
    /// Decomposes the given orthogonal matrix
    /// </summary>
    public static OrthogonalMatrixDecomposition Create(Matrix<double> matrix)
    {
        if (matrix.RowCount != matrix.ColumnCount)
            throw new ArgumentException("The matrix must be square.", nameof(matrix));

        return new OrthogonalMatrixDecomposition(matrix);
    }

    /// <summary>
    /// True if QᵀQ equals the identity matrix within the given tolerance
    /// </summary>
    public static bool IsNearOrthogonal(Matrix<double> matrix, double tolerance = 1e-10d)
    {
        if (matrix.RowCount != matrix.ColumnCount)
            return false;

        var product = matrix.TransposeThisAndMultiply(matrix);

        for (var i = 0; i < matrix.RowCount; i++)
            for (var j = 0; j < matrix.ColumnCount; j++)
                if (!(Math.Abs(product[i, j] - (i == j ? 1d : 0d)) <= tolerance))
                    return false;

        return true;
    }


    private readonly List<RotationPlane> _planes = [];

    /// <summary>
    /// The planes of all rotations that are not the identity
    /// </summary>
    public IReadOnlyList<RotationPlane> Planes
        => _planes;

    /// <summary>
    /// The unit normal of the reflection hyperplane if the determinant is -1, else null
    /// </summary>
    public double[]? ReflectionNormal { get; private set; }


    private OrthogonalMatrixDecomposition(Matrix<double> matrix)
    {
        var n = matrix.RowCount;
        var symmetricPart = Matrix<double>.Build.Dense(n, n, (i, j) => 0.5d * (matrix[i, j] + matrix[j, i]));
        var evd = symmetricPart.Evd(Symmetricity.Symmetric);
        var cosines = evd.EigenValues.Select(z => z.Real).ToArray();
        var upperThreshold = GetSplittingThreshold(cosines, 0.2d, 0.8d);
        var lowerThreshold = GetSplittingThreshold(cosines, -0.8d, -0.2d);

        Matrix<double>? GetBasis(Func<double, bool> condition)
        {
            var columns = Enumerable
                .Range(0, n)
                .Where(k => condition(cosines[k]))
                .Select(k => evd.EigenVectors.Column(k))
                .ToArray();

            return columns.Length == 0
                ? null
                : Matrix<double>.Build.DenseOfColumnVectors(columns);
        }

        if (GetBasis(c => c >= upperThreshold) is { } upperBasis)
            AddSubspace(matrix, upperBasis, false);

        if (GetBasis(c => c < upperThreshold && c >= lowerThreshold) is { } middleBasis)
            AddMiddleSubspace(matrix, middleBasis);

        if (GetBasis(c => c < lowerThreshold) is { } lowerBasis)
            AddSubspace(matrix, lowerBasis, true);
    }

    /// <summary>
    /// The skew-symmetric logarithm Σ θₖ·(vₖuₖᵀ − uₖvₖᵀ) of the rotation, where θₖ in (0, π] is the angle of plane k.
    /// Call it only if there is no <see cref="ReflectionNormal"/>, because a reflection has no real logarithm.
    /// </summary>
    /// <param name="n">The order of the matrix.</param>
    public Matrix<double> GetLogarithm(int n)
    {
        var result = MathNet.Numerics.LinearAlgebra.Double.DenseMatrix.Create(n, n, 0d);

        foreach (var plane in _planes)
        {
            var angle = Math.Atan2(plane.Sin, plane.Cos);

            for (var j = 0; j < n; j++)
                for (var i = j + 1; i < n; i++)
                {
                    var value = angle * (plane.V[i] * plane.U[j] - plane.U[i] * plane.V[j]);
                    result[i, j] += value;
                    result[j, i] -= value;
                }
        }

        return result;
    }



    /// <summary>
    /// Finds a value inside the widest gap that the given cosines leave in the given range.
    /// Splitting there never separates the two equal cosines of one rotation plane.
    /// </summary>
    private static double GetSplittingThreshold(IEnumerable<double> cosines, double minValue, double maxValue)
    {
        var previous = minValue;
        var width = -1d;
        var threshold = 0.5d * (minValue + maxValue);

        foreach (var c in cosines.Where(c => c > minValue && c < maxValue).Order().Append(maxValue))
        {
            if (c - previous > width)
            {
                width = c - previous;
                threshold = 0.5d * (c + previous);
            }

            previous = c;
        }

        return threshold;
    }

    /// <summary>
    /// Adds the rotation in the plane of the given orthonormal vectors, taking its angle
    /// from the matrix itself
    /// </summary>
    private void AddPlane(Matrix<double> matrix, Vector<double> u, Vector<double> v)
    {
        var ru = matrix * u;
        var rv = matrix * v;
        var cos = 0.5d * (u.DotProduct(ru) + v.DotProduct(rv));
        var sin = 0.5d * (v.DotProduct(ru) - u.DotProduct(rv));
        var norm = Math.Sqrt(cos * cos + sin * sin);

        cos /= norm;
        sin /= norm;

        // Angles at the rounding error level are not distinguishable from 0 or π
        if (Math.Abs(sin) <= 0.5e-16d * matrix.RowCount)
        {
            if (cos > 0d) return;

            cos = -1d;
            sin = 0d;
        }

        _planes.Add(
            sin >= 0d
                ? new RotationPlane(u.ToArray(), v.ToArray(), cos, sin)
                : new RotationPlane(v.ToArray(), u.ToArray(), cos, -sin)
        );
    }

    /// <summary>
    /// Adds the rotation planes for angles near 0, or near π
    /// </summary>
    private void AddSubspace(Matrix<double> matrix, Matrix<double> basis, bool isLower)
    {
        var restricted = basis.TransposeThisAndMultiply(matrix * basis);
        var (planes, kernel) = GetSkewCanonicalPlanes(restricted);

        foreach (var (u, v) in planes)
            AddPlane(matrix, basis * u, basis * v);

        if (isLower && kernel is not null)
            ReflectionNormal = (basis * kernel).ToArray();
    }

    /// <summary>
    /// Adds the rotation planes for angles near a quarter turn
    /// </summary>
    private void AddMiddleSubspace(Matrix<double> matrix, Matrix<double> basis)
    {
        while (basis.ColumnCount >= 2)
        {
            var m = basis.ColumnCount;
            var restricted = basis.TransposeThisAndMultiply(matrix * basis);
            var symmetricPart = 0.5d * (restricted + restricted.Transpose());
            var u = symmetricPart.Evd(Symmetricity.Symmetric).EigenVectors.Column(0);

            var v = restricted * u;
            v = v - v.DotProduct(u) * u;
            v = v / v.L2Norm();
            v = v - v.DotProduct(u) * u;
            v = v / v.L2Norm();

            AddPlane(matrix, basis * u, basis * v);

            if (m == 2) return;

            // The last columns of a full QR factor complete (u, v) to an orthonormal basis
            var complement = Matrix<double>.Build
                .DenseOfColumnVectors(u, v)
                .QR(QRMethod.Full)
                .Q
                .SubMatrix(0, m, 2, m - 2);

            basis = basis * complement;
        }
    }

    /// <summary>
    /// Finds orthonormal pairs (u, v) such that the skew-symmetric part of the given matrix
    /// maps u to σ v and v to -σ u with σ ≥ 0, and the remaining kernel vector for odd sizes
    /// </summary>
    private static (List<(Vector<double> U, Vector<double> V)> Planes, Vector<double>? Kernel) GetSkewCanonicalPlanes(Matrix<double> matrix)
    {
        var n = matrix.RowCount;
        var a = Matrix<double>.Build.Dense(n, n, (i, j) => 0.5d * (matrix[i, j] - matrix[j, i]));
        var q = Matrix<double>.Build.DenseIdentity(n);

        // Householder reduction to tridiagonal form: a = q t qᵀ
        for (var k = 0; k < n - 2; k++)
        {
            var w = a.Column(k, k + 1, n - k - 1);
            var norm = w.L2Norm();

            if (norm == 0d) continue;

            w = w / norm;
            w[0] += w[0] >= 0d ? 1d : -1d;
            w = w / w.L2Norm();

            var h = Vector<double>.Build.Dense(n);
            h.SetSubVector(k + 1, n - k - 1, w);

            a = a - 2d * h.OuterProduct(h * a);
            a = a - 2d * (a * h).OuterProduct(h);
            q = q - 2d * (q * h).OuterProduct(h);
        }

        // The tridiagonal matrix maps the even coordinates to the odd ones by a bidiagonal
        // matrix, and its singular vectors span the invariant planes
        var evenCount = (n + 1) / 2;
        var oddCount = n / 2;
        var planes = new List<(Vector<double> U, Vector<double> V)>(oddCount);

        if (oddCount == 0)
            return (planes, q.Column(0));

        var bidiagonal = Matrix<double>.Build.Dense(oddCount, evenCount);

        for (var j = 0; j < oddCount; j++)
        {
            bidiagonal[j, j] = 0.5d * (a[2 * j + 1, 2 * j] - a[2 * j, 2 * j + 1]);

            if (j + 1 < evenCount)
                bidiagonal[j, j + 1] = 0.5d * (a[2 * j + 1, 2 * j + 2] - a[2 * j + 2, 2 * j + 1]);
        }

        var svd = bidiagonal.SafeSvd();

        Vector<double> GetEvenVector(int k)
        {
            var x = Vector<double>.Build.Dense(n);
            for (var i = 0; i < evenCount; i++) x[2 * i] = svd.VT[k, i];
            return q * x;
        }

        for (var k = 0; k < oddCount; k++)
        {
            var y = Vector<double>.Build.Dense(n);
            for (var i = 0; i < oddCount; i++) y[2 * i + 1] = svd.U[i, k];

            planes.Add((GetEvenVector(k), q * y));
        }

        return (planes, evenCount > oddCount ? GetEvenVector(oddCount) : null);
    }
}

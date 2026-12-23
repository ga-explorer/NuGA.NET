using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using MathNet.Numerics.LinearAlgebra.Factorization;
using NuGA.NET.QuadraticSpaces.Subspaces;

namespace NuGA.NET.QuadraticSpaces.Geometry;

/// <summary>
/// Creates the orthonormal basis of a round or tangent blade X of conformal geometric algebra from its centre, squared
/// radius and attitude, and finds the centre and the squared radius again from such a basis. The class works for the
/// canonical (e₊, e₋) and for the Witt (e_o, e_∞) coordinates.
/// </summary>
/// <remarks>
/// Every vector of the span is w·e_o + v + s·e_∞ with a Euclidean part v. The span has one direction P with a nonzero
/// weight w, and k - 1 directions dᵢ + δᵢ·e_∞ with zero weight:
/// <list type="bullet">
/// <item>The centre c satisfies c·dᵢ = δᵢ for every i, and c - p lies in the span of the dᵢ, where p = v/w for P. This
/// holds for the direct (OPNS) and for the dual (IPNS) blades.</item>
/// <item>The squared radius is ρ² = |c - p|² - P²/w² for a direct blade, and its negative for a dual blade.</item>
/// </list>
/// The accuracy far from the origin depends on the basis. If all basis vectors have a weight, then the rounding errors ε
/// of their coefficients become errors of about ε·|c|² relative to c. The basis of <see cref="CreateBasis"/> has the
/// weight in one vector only, and that vector is as short as possible, so this error does not appear.
/// </remarks>
internal static class ConformalRoundUtils
{
    private const double MachineEpsilon = 2.220446049250313e-16;

    /// <summary>
    /// Creates the basis of the direct round (e_o + c + ½(|c|² + ρ²)·e_∞) ∧ T_c[E], where T_c[E] is the attitude E
    /// translated to the centre c. Its vectors are orthonormal in the Euclidean metric of the coordinates.
    /// </summary>
    /// <param name="center">The centre c.</param>
    /// <param name="attitude">The attitude E. Its basis vectors are orthonormal.</param>
    /// <param name="squaredRadius">The squared radius ρ², which is 0 for a tangent and negative for an imaginary round.</param>
    /// <param name="originSquaredNorm">The Euclidean squared norm of the coordinates of e_o.</param>
    /// <param name="infinitySquaredNorm">The Euclidean squared norm of the coordinates of e_∞. The coordinates of e_o and e_∞ must be orthogonal.</param>
    /// <returns>
    /// The Euclidean parts of the basis vectors, their coefficients of e_o and e_∞, and the factor between the blade and
    /// the outer product of the basis vectors, without the weight of the attitude.
    /// </returns>
    public static (DenseMatrix Euclidean, double[] Weights, double[] Infinities, double Factor) CreateBasis(
        ReadOnlySpan<double> center, EuclideanSubspace attitude, double squaredRadius, double originSquaredNorm, double infinitySquaredNorm)
    {
        var n = center.Length;
        var k = attitude.SubspaceDimensions;
        var euclidean = new DenseMatrix(n, k + 1);
        var values = euclidean.Values;
        var weights = new double[k + 1];
        var infinities = new double[k + 1];
        var factor = 1.0;

        // y = Eᵀc, and the part of c orthogonal to the attitude in column 0.
        var y = new double[k];
        for (var j = 0; j < k; j++)
            for (var i = 0; i < n; i++)
            {
                values[(j + 1) * n + i] = attitude.BasisMatrix[i, j];
                y[j] += attitude.BasisMatrix[i, j] * center[i];
            }

        for (var i = 0; i < n; i++)
        {
            values[i] = center[i];
            for (var j = 0; j < k; j++) values[i] -= y[j] * values[(j + 1) * n + i];
        }

        // Rotate the attitude basis so that only its first vector a has a component along c: c·a = pivot.
        var pivot = 0.0;
        foreach (var component in y) pivot = double.Hypot(pivot, component);

        if (k == 1) pivot = y[0];
        else if (pivot > 0.0)
        {
            if (y[0] >= 0.0) pivot = -pivot;
            y[0] -= pivot;
            var scale = 0.0;
            foreach (var component in y) scale += component * component;

            var directions = values.AsSpan(n, n * k).ToArray();
            ApplyReflection(directions, n, k, y, 2.0 / scale);
            directions.CopyTo(values, n);
            factor = -1.0;
        }

        // P = e_o + c⊥ + ½(|c|² + ρ²)·e_∞ + pivot·a, minus its projection on the translated vector a + pivot·e_∞.
        var orthogonalSquaredNorm = 0.0;
        for (var i = 0; i < n; i++) orthogonalSquaredNorm += values[i] * values[i];

        var translatedSquaredNorm = 1.0 + infinitySquaredNorm * pivot * pivot;
        var infinity = 0.5 * (orthogonalSquaredNorm - pivot * pivot + squaredRadius) / translatedSquaredNorm;

        if (k > 0)
        {
            var translatedNorm = Math.Sqrt(translatedSquaredNorm);
            for (var i = 0; i < n; i++)
            {
                values[i] -= infinity * infinitySquaredNorm * pivot * values[n + i];
                values[n + i] /= translatedNorm;
            }

            infinities[1] = pivot / translatedNorm;
            factor *= translatedNorm;
        }

        var norm = originSquaredNorm + infinitySquaredNorm * infinity * infinity;
        for (var i = 0; i < n; i++) norm += values[i] * values[i];
        norm = Math.Sqrt(norm);

        for (var i = 0; i < n; i++) values[i] /= norm;
        weights[0] = 1.0 / norm;
        infinities[0] = infinity / norm;

        return (euclidean, weights, infinities, factor * norm);
    }

    /// <summary>
    /// Returns the centre c and ρ², where ρ² has the sign for a direct (OPNS) blade.
    /// </summary>
    /// <param name="euclidean">The n×k matrix of the Euclidean parts v of the basis vectors.</param>
    /// <param name="weights">The k coefficients w of e_o. The method overwrites them.</param>
    /// <param name="infinities">The k coefficients s of e_∞.</param>
    /// <param name="isTangent">
    /// True if X is known to be a tangent blade. A tangent blade of grade 1 is a null vector, and w = |v|²/(2s) then
    /// gives the weight without cancellation if the point is far from the origin.
    /// </param>
    /// <exception cref="InvalidOperationException">X contains only vectors of weight zero, so it has no centre.</exception>
    public static (DenseVector Center, double SquaredRadius) Decode(DenseMatrix euclidean, double[] weights, double[] infinities, bool isTangent)
    {
        var n = euclidean.RowCount;
        var k = euclidean.ColumnCount;
        var values = euclidean.Values;

        var norm = 0.0;
        foreach (var weight in weights) norm = double.Hypot(norm, weight);

        // The coefficients of a unit vector have rounding errors of about ε, so a smaller weight carries no information.
        if (k == 0 || !(norm > 64.0 * MachineEpsilon) || !double.IsFinite(norm))
            throw new InvalidOperationException("Degenerate round: ∞⌋X vanishes, so the blade has no centre.");

        // The reflection H = I - 2hhᵀ/(hᵀh) maps the weights to (∓norm, 0, ..., 0). The same H acts on the columns.
        var pivotWeight = weights[0] >= 0.0 ? -norm : norm;
        weights[0] -= pivotWeight;
        var scale = 0.0;
        foreach (var weight in weights) scale += weight * weight;
        scale = 2.0 / scale;

        ApplyReflection(values, n, k, weights, scale);
        ApplyReflection(infinities, 1, k, weights, scale);

        // The vector P of the largest weight, scaled to weight 1.
        var center = new DenseVector(n);
        var point = center.Values;
        var pointSquaredNorm = 0.0;
        for (var i = 0; i < n; i++) pointSquaredNorm += values[i] * values[i];

        if (isTangent && k == 1)
        {
            var infinity = infinities[0];
            if (Math.Abs(infinity) > Math.Abs(pivotWeight)) pivotWeight = pointSquaredNorm / (2.0 * infinity);
        }

        for (var i = 0; i < n; i++) point[i] = values[i] / pivotWeight;

        var pointSquare = pointSquaredNorm / pivotWeight / pivotWeight - 2.0 * (infinities[0] / pivotWeight);
        if (k == 1) return (center, isTangent ? 0.0 : -pointSquare);

        // c = p + D·(DᵀD)⁻¹·(δ - Dᵀp) through the QR decomposition D = Q·R: c - p = Q·R⁻ᵀ·(δ - Dᵀp).
        var m = k - 1;
        var directions = new DenseMatrix(n, m, values.AsSpan(n, n * m).ToArray());
        var residual = new double[m];
        for (var j = 0; j < m; j++)
        {
            var dot = 0.0;
            for (var i = 0; i < n; i++) dot += directions.Values[j * n + i] * point[i];
            residual[j] = infinities[j + 1] - dot;
        }

        var qr = directions.QR(QRMethod.Thin);
        for (var j = 0; j < m; j++)
        {
            for (var i = 0; i < j; i++) residual[j] -= qr.R[i, j] * residual[i];
            residual[j] /= qr.R[j, j];
        }

        var offset = (DenseVector)(qr.Q * DenseVector.OfArray(residual));
        var offsetSquaredNorm = offset.DotProduct(offset);
        for (var i = 0; i < n; i++) point[i] += offset.Values[i];

        return (center, isTangent ? 0.0 : offsetSquaredNorm - pointSquare);
    }

    /// <summary>Multiplies the column-major matrix from the right by I - scale·h·hᵀ.</summary>
    private static void ApplyReflection(double[] matrix, int rows, int columns, double[] h, double scale)
    {
        for (var i = 0; i < rows; i++)
        {
            var dot = 0.0;
            for (var j = 0; j < columns; j++) dot += matrix[j * rows + i] * h[j];
            dot *= scale;
            for (var j = 0; j < columns; j++) matrix[j * rows + i] -= dot * h[j];
        }
    }
}

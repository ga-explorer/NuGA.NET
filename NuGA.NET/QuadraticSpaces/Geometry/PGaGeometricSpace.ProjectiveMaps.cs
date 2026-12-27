using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Similitudes;

namespace NuGA.NET.QuadraticSpaces.Geometry;

using RealVector = Vector<double>;
using RealMatrix = Matrix<double>;

public partial class PGaGeometricSpace
{
    /// <summary>The map x ↦ L·x + t.</summary>
    /// <param name="linear">The matrix L, or null for the identity. It need not be invertible or square.</param>
    /// <param name="translation">The vector t, or null for zero.</param>
    /// <param name="outputSpace">The space of the images, or null to use this space or a new one.</param>
    public PGaProjectiveMap AffineMap(RealMatrix? linear, RealVector? translation = null, PGaGeometricSpace? outputSpace = null)
    {
        var matrix = AffineMatrix(linear, translation);
        if (outputSpace is not null && outputSpace.EuclideanDimensions != matrix.RowCount - 1)
            throw new ArgumentException("The linear part must have one row for each output dimension.", nameof(linear));

        return new PGaProjectiveMap(this, outputSpace ?? OfDimensions(matrix.RowCount - 1), matrix);
    }

    /// <summary>The map of a versor. With it, a motor can be combined with a camera or an affine map.</summary>
    public PGaProjectiveMap MotorMap(CanonicalSimilitude motor)
    {
        var motion = DecodeMotion(motor);

        return AffineMap(motion.Rotation, motion.Translation);
    }

    /// <summary>The map (x, 1) ↦ H·(x, 1) of homogeneous coordinates, for an invertible matrix H.</summary>
    /// <param name="matrix">The matrix H.</param>
    /// <param name="outputSpace">The space of the images, or null for this space.</param>
    public PGaProjectiveMap Homography(RealMatrix matrix, PGaGeometricSpace? outputSpace = null)
    {
        var result = new PGaProjectiveMap(this, outputSpace ?? this, matrix);

        return result.Outermorphism.IsInvertible
            ? result
            : throw new ArgumentException("The matrix of a homography must be invertible.", nameof(matrix));
    }

    /// <summary>
    /// The camera (u, 1) ∝ K·(R·x + t), which maps to a space with one dimension less. R and t take the coordinates of the world to
    /// those of the camera, which looks along its last axis.
    /// </summary>
    /// <param name="calibration">The calibration matrix K.</param>
    /// <param name="rotation">The rotation matrix R, or null for the identity.</param>
    /// <param name="translation">The vector t, or null for zero.</param>
    /// <param name="imageSpace">The space of the image, or null for a new one.</param>
    public PGaProjectiveMap PinholeCamera(
        RealMatrix calibration, RealMatrix? rotation = null, RealVector? translation = null, PGaGeometricSpace? imageSpace = null)
    {
        ArgumentNullException.ThrowIfNull(calibration);
        var n = EuclideanDimensions;
        if (n < 2 || calibration.RowCount != n || calibration.ColumnCount != n)
            throw new ArgumentException($"The calibration matrix must have the size {n}×{n}.", nameof(calibration));

        var pose = AffineMatrix(rotation, translation);
        if (pose.RowCount != n + 1) throw new ArgumentException($"The rotation matrix must have the size {n}×{n}.", nameof(rotation));

        var result = new PGaProjectiveMap(this, imageSpace ?? OfDimensions(n - 1), calibration * pose.SubMatrix(0, n, 0, n + 1));

        return result.Outermorphism.Rank == n
            ? result
            : throw new ArgumentException("The calibration and the rotation must be invertible.", nameof(calibration));
    }

    private PGaGeometricSpace OfDimensions(int n) => n == EuclideanDimensions ? this : Create(n);

    /// <summary>The matrix [[L, t], [0, 1]].</summary>
    private RealMatrix AffineMatrix(RealMatrix? linear, RealVector? translation)
    {
        var n = EuclideanDimensions;
        linear ??= DenseMatrix.CreateIdentity(n);
        var m = linear.RowCount;
        if (linear.ColumnCount != n) throw new ArgumentException("The linear part must have one column for each input dimension.", nameof(linear));
        if (translation is not null && translation.Count != m)
            throw new ArgumentException($"The translation must have {m} components.", nameof(translation));

        return DenseMatrix.Create(m + 1, n + 1, (i, j) => i == m ? j == n ? 1.0 : 0.0 : j < n ? linear[i, j] : translation?[i] ?? 0.0);
    }
}

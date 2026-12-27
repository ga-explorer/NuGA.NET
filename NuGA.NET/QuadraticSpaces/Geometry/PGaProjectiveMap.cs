using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;

namespace NuGA.NET.QuadraticSpaces.Geometry;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// A map of points between two Euclidean spaces that takes flats to flats, such as an affine map or a camera.
/// <para>
/// The matrix A maps the homogeneous coordinates (x, 1) of a point. A rigid motion is also a motor, which is the better choice for
/// it. Affine maps, homographies and cameras are not versors, so they are outermorphisms here. The methods AffineMap, MotorMap,
/// Homography and PinholeCamera of <see cref="PGaGeometricSpace"/> create them.
/// </para>
/// <para>
/// PGA has two forms of a flat. In the main form the vectors are planes, and <see cref="MapFlat"/> maps the blades of Point, Line,
/// HyperPlane and Flat. In the dual form the vectors are points, and <see cref="MapDualFlat"/> maps the blades of DualPoint, DualLine,
/// DualHyperPlane and DualFlat. Both keep the join of flats. The weight of an image point is multiplied by its homogeneous coordinate,
/// which is the depth for a camera.
/// </para>
/// </summary>
public sealed class PGaProjectiveMap
{
    internal PGaProjectiveMap(PGaGeometricSpace inputSpace, PGaGeometricSpace outputSpace, RealMatrix matrix)
    {
        InputSpace = inputSpace;
        OutputSpace = outputSpace;
        Outermorphism = Outermorphisms.Outermorphism.FromMatrix(inputSpace.GalileanSpaceBase, outputSpace.GalileanSpaceBase, matrix);
    }

    /// <summary>The space of the points to map.</summary>
    public PGaGeometricSpace InputSpace { get; }

    /// <summary>The space of the image points.</summary>
    public PGaGeometricSpace OutputSpace { get; }

    /// <summary>The map of the dual form, whose vectors are homogeneous points.</summary>
    public Outermorphism<CanonicalQuadraticSpace, CanonicalQuadraticSpace> Outermorphism { get; }

    /// <summary>A copy of the matrix A.</summary>
    public RealMatrix GetMatrix() => Outermorphism.GetMatrix();

    private DenseMatrix Matrix => Outermorphism.Matrix;

    /// <summary>True if finite points have finite images.</summary>
    public bool IsAffine
    {
        get
        {
            var last = Matrix.Row(Matrix.RowCount - 1);

            return last[last.Count - 1] != 0.0 && last.Take(last.Count - 1).All(x => x == 0.0);
        }
    }

    // ----------------------------------------------------------------------------------------------------------- points

    private RealVector MapHomogeneous(RealVector point)
    {
        var n = Matrix.ColumnCount - 1;
        if (point.Count != n) throw new ArgumentException($"The point must have {n} components.", nameof(point));

        return Matrix * DenseVector.Create(n + 1, i => i < n ? point[i] : 1.0);
    }

    /// <summary>The image of a point.</summary>
    /// <exception cref="ArgumentException">The image lies at infinity.</exception>
    public RealVector MapPoint(RealVector point)
    {
        var h = MapHomogeneous(point);
        var depth = h[h.Count - 1];
        if (!(Math.Abs(depth) > InputSpace.Tolerances.Zero * h.L2Norm()))
            throw new ArgumentException("The image of the point lies at infinity.", nameof(point));

        return h.SubVector(0, h.Count - 1) / depth;
    }

    /// <summary>The last homogeneous coordinate of the image of a point. A camera sees the point if its depth is positive.</summary>
    public double Depth(RealVector point) => MapHomogeneous(point)[Matrix.RowCount - 1];

    // ------------------------------------------------------------------------------------------------------------ flats

    /// <summary>The image of a point, line or other flat in the main form, where vectors are planes.</summary>
    public CanonicalSubspace MapFlat(CanonicalSubspace flat)
    {
        var image = Outermorphism.MapSubspace(flat.HodgeDual());

        return image.Weight == 0.0 ? OutputSpace.GalileanSpaceBase.ScalarZero() : image.HodgeUndual();
    }

    /// <summary>The image of a flat in the dual form, where vectors are points.</summary>
    public CanonicalSubspace MapDualFlat(CanonicalSubspace dualFlat) => Outermorphism.MapSubspace(dualFlat);

    /// <summary>
    /// All points whose image lies in a flat, in the main form: the line of sight of an image point, or the plane of an image line.
    /// </summary>
    public CanonicalSubspace PullBackFlat(CanonicalSubspace flat) => Outermorphism.Transpose().MapSubspace(flat);

    /// <summary>All points whose image lies in a flat, in the dual form.</summary>
    public CanonicalSubspace PullBackDualFlat(CanonicalSubspace dualFlat)
    {
        var image = PullBackFlat(dualFlat.HodgeUndual());

        return image.Weight == 0.0 ? image : image.HodgeDual();
    }

    /// <summary>The centre of a camera, which is the only point without an image.</summary>
    /// <exception cref="InvalidOperationException">The map is not a camera, or its centre lies at infinity.</exception>
    public RealVector GetCenter()
    {
        var kernel = Outermorphism.Kernel();
        if (kernel.SubspaceDimensions != 1) throw new InvalidOperationException("Only a camera has a centre.");

        var c = kernel.BasisMatrix.Column(0);
        if (!(Math.Abs(c[c.Count - 1]) > InputSpace.Tolerances.Zero))
            throw new InvalidOperationException("The centre lies at infinity, so this is a parallel projection.");

        return c.SubVector(0, c.Count - 1) / c[c.Count - 1];
    }

    // ------------------------------------------------------------------------------------------------------------ parts

    /// <summary>The matrix L of an affine map x ↦ L·x + t, as a map between the Euclidean spaces.</summary>
    /// <remarks>
    /// Its stretches, polar decomposition and pseudoinverse exist, but not those of the whole map, because the metric of PGA is
    /// degenerate.
    /// </remarks>
    /// <exception cref="InvalidOperationException">The map is not affine.</exception>
    public Outermorphism<EuclideanQuadraticSpace, EuclideanQuadraticSpace> GetLinearPart()
    {
        if (!IsAffine) throw new InvalidOperationException("Only an affine map has a linear part.");
        var (m, n) = (Matrix.RowCount - 1, Matrix.ColumnCount - 1);

        return Outermorphisms.Outermorphism.FromMatrix(InputSpace.EuclideanSpaceBase, OutputSpace.EuclideanSpaceBase, Matrix.SubMatrix(0, m, 0, n) / Matrix[m, n]);
    }

    /// <summary>The calibration K, the rotation R and the translation t of a camera, for example of a fitted one.</summary>
    /// <exception cref="InvalidOperationException">The map is not a camera, or it is a parallel projection.</exception>
    public CameraParameters GetCameraParameters()
    {
        var n = Matrix.RowCount;
        if (Matrix.ColumnCount != n + 1) throw new InvalidOperationException("Only a camera has a calibration.");
        var p = Matrix / Matrix.FrobeniusNorm();
        if (n % 2 == 1 && p.SubMatrix(0, n, 0, n).Determinant() < 0) p = -p;

        // The factorization M = K·R comes from the QR factorization of the matrix with the opposite order of rows and columns.
        var qr = DenseMatrix.Create(n, n, (i, j) => p[n - 1 - j, i]).QR();
        var k = DenseMatrix.Create(n, n, (i, j) => i <= j ? qr.R[n - 1 - j, n - 1 - i] : 0.0);
        var rotation = DenseMatrix.Create(n, n, (i, j) => qr.Q[j, n - 1 - i]);
        for (var i = 0; i < n; i++)
        {
            if (k[i, i] >= 0) continue;
            k.SetColumn(i, -k.Column(i));
            rotation.SetRow(i, -rotation.Row(i));
        }

        if (!(k.Diagonal().Min() > InputSpace.Tolerances.Rank * k.Values.Max(Math.Abs)))
            throw new InvalidOperationException("This camera is a parallel projection, which has no calibration matrix.");

        return new CameraParameters(k / k[n - 1, n - 1], rotation, k.Solve(p.Column(n)));
    }

    /// <summary>The versor with the same effect on points, or null if the map is not a rigid motion or reflection.</summary>
    public CanonicalSimilitude? TryToMotor()
    {
        if (!IsAffine || Matrix.RowCount != Matrix.ColumnCount) return null;
        var linear = GetLinearPart();
        if (!linear.IsIsometry()) return null;
        var n = Matrix.RowCount - 1;

        return OutputSpace.Translation(Matrix.Column(n, 0, n) / Matrix[n, n]).Compose(OutputSpace.EuclideanRotation(linear.Matrix));
    }

    /// <summary>The affine map between this one at t = 0 and another one at t = 1.</summary>
    /// <param name="other">The other map.</param>
    /// <param name="t">The parameter t.</param>
    /// <exception cref="InvalidOperationException">A map is not affine, or no real logarithm connects the maps.</exception>
    public PGaProjectiveMap Interpolate(PGaProjectiveMap other, double t)
    {
        ArgumentNullException.ThrowIfNull(other);
        if (!IsAffine || !other.IsAffine)
            throw new InvalidOperationException("Only affine maps can be interpolated, because the matrix of a homography has no fixed factor.");
        var (f, g) = (Normalized(this), Normalized(other));
        var a = f.Interpolate(g, t).GetMatrix();
        for (var j = 0; j < a.ColumnCount; j++) a[a.RowCount - 1, j] = j == a.ColumnCount - 1 ? 1.0 : 0.0;

        return new PGaProjectiveMap(InputSpace, OutputSpace, a);

        static Outermorphism<CanonicalQuadraticSpace, CanonicalQuadraticSpace> Normalized(PGaProjectiveMap map)
            => Outermorphisms.Outermorphism.FromMatrix(
                map.InputSpace.GalileanSpaceBase, map.OutputSpace.GalileanSpaceBase, map.Matrix / map.Matrix[map.Matrix.RowCount - 1, map.Matrix.ColumnCount - 1]);
    }

    // ------------------------------------------------------------------------------------------------------- operations

    /// <summary>The map "first <paramref name="first"/>, then this one".</summary>
    public PGaProjectiveMap Compose(PGaProjectiveMap first)
        => first.Matrix.RowCount == Matrix.ColumnCount
            ? new PGaProjectiveMap(first.InputSpace, OutputSpace, Matrix * first.Matrix)
            : throw new ArgumentException("The output space of the first map must be the input space of the second one.", nameof(first));

    /// <summary>The inverse map.</summary>
    /// <exception cref="InvalidOperationException">The map is not invertible.</exception>
    public PGaProjectiveMap Inverse() => new(OutputSpace, InputSpace, Outermorphism.Inverse().Matrix);

    /// <inheritdoc />
    public override string ToString() => $"PGaProjectiveMap({Matrix.ColumnCount - 1} -> {Matrix.RowCount - 1})";
}

/// <summary>The parts of a camera (u, 1) ∝ K·(R·x + t).</summary>
/// <param name="Calibration">The upper triangular matrix K, with a positive diagonal and the last number 1.</param>
/// <param name="Rotation">
/// The orthogonal matrix R. Its determinant is 1 for a camera of the three-dimensional space.
/// </param>
/// <param name="Translation">The vector t.</param>
public sealed record CameraParameters(RealMatrix Calibration, RealMatrix Rotation, RealVector Translation);

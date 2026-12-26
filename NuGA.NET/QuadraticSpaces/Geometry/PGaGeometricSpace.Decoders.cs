using MathNet.Numerics.LinearAlgebra.Double;
using MathNet.Numerics.LinearAlgebra.Factorization;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Subspaces;

namespace NuGA.NET.QuadraticSpaces.Geometry;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>A hyperplane n·x + δ = 0 with a unit normal, and the weight of its blade.</summary>
/// <param name="Normal">The unit normal n.</param>
/// <param name="OriginDistance">The number δ, the signed distance from the plane to the origin.</param>
/// <param name="Weight">The weight of the blade weight·(n + δ·e_0).</param>
public sealed record PGaPlane(RealVector Normal, double OriginDistance, double Weight);

/// <summary>A line of the three-dimensional space.</summary>
/// <param name="Direction">The unit direction d.</param>
/// <param name="Moment">The moment c × d for any point c of the line.</param>
/// <param name="Weight">The weight of the blade.</param>
public sealed record PGaLine(RealVector Direction, RealVector Moment, double Weight);

/// <summary>The parts of a finite flat.</summary>
/// <param name="Attitude">The Euclidean attitude, which has the weight of the flat.</param>
/// <param name="Center">The point of the flat nearest to the probe point.</param>
public sealed record PGaFlat(EuclideanSubspace Attitude, RealVector Center);

public partial class PGaGeometricSpace
{
    private int EuclideanDimensions => GalileanSpaceBase.Dimensions - 1;

    /// <summary>The sign between the attitude of a flat and the normal blade that the flat stores.</summary>
    private static double Parity(int attitudeDimensions) => attitudeDimensions % 2 == 0 ? -1 : 1;

    /// <summary>The Euclidean parts and the coefficients of e_0 of the planes of a flat.</summary>
    private (RealMatrix Normals, RealVector Offsets) GetPlanes(CanonicalSubspace pgaFlat)
    {
        var (n, k) = (EuclideanDimensions, pgaFlat.SubspaceDimensions);

        return (pgaFlat.BasisMatrix.SubMatrix(0, n, 0, k), pgaFlat.BasisMatrix.Row(n));
    }

    /// <summary>
    /// True if the element lies at infinity, such as a direction or the ideal line. Such an element has no finite point.
    /// </summary>
    public bool IsIdeal(CanonicalSubspace pgaBlade)
    {
        if (pgaBlade.SubspaceDimensions == 0) return false;
        if (pgaBlade.SubspaceDimensions == GalileanSpaceBase.Dimensions) return true;

        // The blade contains e_0 if the Euclidean parts of its vectors are dependent.
        return GetPlanes(pgaBlade).Normals.SafeSvd().S.Last() <= Tolerances.Geometric;
    }

    private void CheckFinite(CanonicalSubspace pgaBlade)
    {
        if (IsIdeal(pgaBlade))
            throw new ArgumentException("The element lies at infinity, so it has no position.");
    }

    /// <summary>The point of a finite flat nearest to a probe point, or to the origin.</summary>
    public RealVector DecodeCenter(CanonicalSubspace pgaFlat, RealVector? probePoint = null)
    {
        var x = probePoint ?? new DenseVector(EuclideanDimensions);
        if (x.Count != EuclideanDimensions)
            throw new ArgumentException($"Probe point dimension must be {EuclideanDimensions}.");

        CheckFinite(pgaFlat);
        if (pgaFlat.SubspaceDimensions == 0) return x.Clone();

        // The flat is the set of points with nⱼ·x + δⱼ = 0 for its planes.
        var (a, d) = GetPlanes(pgaFlat);
        var qr = a.QR(QRMethod.Thin);

        return x - qr.Q * qr.R.Transpose().Solve(a.TransposeThisAndMultiply(x) + d);
    }

    /// <summary>The Euclidean attitude of a finite flat with its weight, as the method Flat takes it.</summary>
    public EuclideanSubspace DecodeAttitude(CanonicalSubspace pgaFlat)
    {
        var k = pgaFlat.SubspaceDimensions;
        if (k == 0) return EuclideanSpaceBase.Scalar(pgaFlat.Weight).GaUndual(Parity(EuclideanDimensions));

        CheckFinite(pgaFlat);

        return EuclideanSpaceBase.Subspace(GetPlanes(pgaFlat).Normals, pgaFlat.Weight).GaUndual(Parity(EuclideanDimensions - k));
    }

    /// <summary>The attitude and the centre of a finite flat.</summary>
    public PGaFlat DecodeFlat(CanonicalSubspace pgaFlat, RealVector? probePoint = null)
        => new(DecodeAttitude(pgaFlat), DecodeCenter(pgaFlat, probePoint));

    /// <summary>The position of a finite point.</summary>
    public RealVector DecodePoint(CanonicalSubspace pgaPoint)
    {
        CheckGrade(pgaPoint, EuclideanDimensions, "A point");

        return DecodeCenter(pgaPoint);
    }

    /// <summary>The direction of an ideal point, multiplied by its weight.</summary>
    public RealVector DecodeDirection(CanonicalSubspace pgaDirection)
    {
        CheckGrade(pgaDirection, EuclideanDimensions, "An ideal point");
        if (!IsIdeal(pgaDirection))
            throw new ArgumentException("The point is finite, so it is not a direction.");

        return pgaDirection.HodgeUndual().ToVector().SubVector(0, EuclideanDimensions);
    }

    /// <summary>The unit normal, the distance and the weight of a finite hyperplane.</summary>
    public PGaPlane DecodeHyperPlane(CanonicalSubspace pgaHyperPlane)
    {
        CheckGrade(pgaHyperPlane, 1, "A hyperplane");
        CheckFinite(pgaHyperPlane);

        var v = pgaHyperPlane.ToVector();
        var normal = v.SubVector(0, EuclideanDimensions);
        var size = normal.L2Norm();

        return new PGaPlane(normal / size, v[EuclideanDimensions] / size, size);
    }

    /// <summary>The unit direction, the moment and the weight of a finite line of the three-dimensional space.</summary>
    public PGaLine DecodeLine3D(CanonicalSubspace pgaLine)
    {
        CheckLine(pgaLine);

        var direction = DecodeAttitude(pgaLine).ToVector();
        var size = direction.L2Norm();
        direction /= size;

        return new PGaLine(direction, Motions.Cross(DecodeCenter(pgaLine), direction), size);
    }

    private void CheckLine(CanonicalSubspace pgaLine)
    {
        if (EuclideanDimensions != 3)
            throw new InvalidOperationException("Line decoding is only valid in 3D Euclidean spaces (4D PGA).");

        CheckGrade(pgaLine, 2, "A line");
    }

    private static void CheckGrade(CanonicalSubspace blade, int grade, string name)
    {
        if (blade.SubspaceDimensions != grade)
            throw new ArgumentException($"{name} is a blade of grade {grade}.");
    }

    /// <summary>The rotation matrix and the translation of a versor. The matrix has the determinant −1 for an odd versor.</summary>
    public EuclideanMotion DecodeMotion(CanonicalSimilitude pgaVersor)
    {
        var n = EuclideanDimensions;
        var s = pgaVersor.GetIsometryMatrix();
        var r = s.SubMatrix(0, n, 0, n);

        // The versor maps the plane n + δ·e_0 to R·n + (δ − R·n·t)·e_0.
        return new EuclideanMotion(r, -r * s.Row(n, 0, n));
    }
}

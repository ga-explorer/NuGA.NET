using System.Runtime.CompilerServices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <summary>
/// Represents a gram schmidt frame 3-D.
/// </summary>
public class LinFloat64GramSchmidtFrame3D
{
    /// <summary>
    /// Creates a gram schmidt frame 3-D.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <param name="v3">The third vector.</param>
    /// <returns>The result.</returns>
    public static LinFloat64GramSchmidtFrame3D Create(LinFloat64Vector3D v1, LinFloat64Vector3D v2, LinFloat64Vector3D v3)
    {
        var matrix = (new double[,]
        {
            { v1.X, v2.X, v3.X },
            { v1.Y, v2.Y, v3.Y },
            { v1.Z, v2.Z, v3.Z }
        }).ToMathNetDenseMatrix();

        var qr = matrix.QR();

        var n1 = qr.R[0, 0];
        var n2 = qr.R[1, 1];
        var n3 = qr.R[2, 2];

        var e1 = n1 >= 0
            ? LinFloat64Vector3D.Create(qr.Q[0, 0], qr.Q[1, 0], qr.Q[2, 0])
            : LinFloat64Vector3D.Create(-qr.Q[0, 0], -qr.Q[1, 0], -qr.Q[2, 0]);

        var e2 = n2 >= 0
            ? LinFloat64Vector3D.Create(qr.Q[0, 1], qr.Q[1, 1], qr.Q[2, 1])
            : LinFloat64Vector3D.Create(-qr.Q[0, 1], -qr.Q[1, 1], -qr.Q[2, 1]);

        var e3 = n3 >= 0
            ? LinFloat64Vector3D.Create(qr.Q[0, 2], qr.Q[1, 2], qr.Q[2, 2])
            : LinFloat64Vector3D.Create(-qr.Q[0, 2], -qr.Q[1, 2], -qr.Q[2, 2]);

        return new LinFloat64GramSchmidtFrame3D(
            n1.Abs(), n2.Abs(), n3.Abs(),
            e1, e2, e3
        );
    }


    /// <summary>
    /// Gets the direction 1 norm.
    /// </summary>
    public double Direction1Norm { get; private set; }

    /// <summary>
    /// Gets the direction 2 norm.
    /// </summary>
    public double Direction2Norm { get; private set; }

    /// <summary>
    /// Gets the direction 3 norm.
    /// </summary>
    public double Direction3Norm { get; private set; }

    /// <summary>
    /// Gets the unit direction 1.
    /// </summary>
    public LinFloat64Vector3D UnitDirection1 { get; }

    /// <summary>
    /// Gets the unit direction 2.
    /// </summary>
    public LinFloat64Vector3D UnitDirection2 { get; }

    /// <summary>
    /// Gets the unit direction 3.
    /// </summary>
    public LinFloat64Vector3D UnitDirection3 { get; }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64GramSchmidtFrame3D(double direction1Norm, double direction2Norm, double direction3Norm, LinFloat64Vector3D unitDirection1, LinFloat64Vector3D unitDirection2, LinFloat64Vector3D unitDirection3)
    {
        Direction1Norm = direction1Norm;
        Direction2Norm = direction2Norm;
        Direction3Norm = direction3Norm;

        UnitDirection1 = unitDirection1;
        UnitDirection2 = unitDirection2;
        UnitDirection3 = unitDirection3;
    }


    /// <summary>
    /// Computes the clean norms.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64GramSchmidtFrame3D CleanNorms(double tolerance = Float64Utils.DefaultTolerance)
    {
        if (Direction1Norm.IsNearZero(tolerance))
            Direction1Norm = 0d;

        if (Direction2Norm.IsNearZero(tolerance))
            Direction2Norm = 0d;

        if (Direction3Norm.IsNearZero(tolerance))
            Direction3Norm = 0d;

        return this;
    }

    /// <summary>
    /// Gets the direction 1.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GetDirection1()
    {
        return Direction1Norm * UnitDirection1;
    }

    /// <summary>
    /// Gets the direction 2.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GetDirection2()
    {
        return Direction2Norm * UnitDirection2;
    }

    /// <summary>
    /// Gets the direction 3.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GetDirection3()
    {
        return Direction3Norm * UnitDirection3;
    }

    /// <summary>
    /// Gets the curvature 12.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetCurvature12()
    {
        return Direction2Norm / Direction1Norm;
    }

    /// <summary>
    /// Gets the curvature 23.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetCurvature23()
    {
        return Direction3Norm / Direction2Norm;
    }

    /// <summary>
    /// Gets the darboux blade 12.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D GetDarbouxBlade12()
    {
        return GetCurvature12() * UnitDirection1.Op(UnitDirection2);
    }

    /// <summary>
    /// Gets the darboux blade 23.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D GetDarbouxBlade23()
    {
        return GetCurvature23() * UnitDirection2.Op(UnitDirection3);
    }

    /// <summary>
    /// Gets the darboux bivector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D GetDarbouxBivector()
    {
        return GetDarbouxBlade12() + GetDarbouxBlade23();
    }
}
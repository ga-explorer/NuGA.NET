using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Frames.Space3D;

/// <summary>
/// This class represents a directions frame of 3 orthonormal vectors U, V, W where
/// the components are double precision numbers
/// </summary>
public class LinearFrame3D
{
    /// <summary>
    /// Create a set of 3 right-handed orthonormal direction vectors from the given vector
    /// </summary>
    /// <param name="uDirection">The u direction.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinearFrame3D CreateRightHanded(ILinFloat64Vector3D uDirection)
    {
        var s = uDirection.L2Norm();

        Debug.Assert(!s.IsNearZero());

        s = 1.0d / s;
        return new LinearFrame3D(
            uDirection.X * s,
            uDirection.Y * s,
            uDirection.Z * s,
            true
        );
    }

    /// <summary>
    /// Create a set of 3 left-handed orthonormal direction vectors from the given vector
    /// </summary>
    /// <param name="uDirection">The u direction.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinearFrame3D CreateLeftHanded(ILinFloat64Vector3D uDirection)
    {
        var s = uDirection.L2Norm();

        Debug.Assert(!s.IsNearZero());

        s = 1.0d / s;
        return new LinearFrame3D(
            uDirection.X * s,
            uDirection.Y * s,
            uDirection.Z * s,
            false
        );
    }


    /// <summary>
    /// Gets the u direction x.
    /// </summary>
    public double UDirectionX { get; }

    /// <summary>
    /// Gets the u direction y.
    /// </summary>
    public double UDirectionY { get; }

    /// <summary>
    /// Gets the u direction z.
    /// </summary>
    public double UDirectionZ { get; }

    /// <summary>
    /// Gets the v direction x.
    /// </summary>
    public double VDirectionX { get; }

    /// <summary>
    /// Gets the v direction y.
    /// </summary>
    public double VDirectionY { get; }

    /// <summary>
    /// Gets the v direction z.
    /// </summary>
    public double VDirectionZ { get; }

    /// <summary>
    /// Gets the w direction x.
    /// </summary>
    public double WDirectionX { get; }

    /// <summary>
    /// Gets the w direction y.
    /// </summary>
    public double WDirectionY { get; }

    /// <summary>
    /// Gets the w direction z.
    /// </summary>
    public double WDirectionZ { get; }

    /// <summary>
    /// Gets the u direction.
    /// </summary>
    public LinFloat64Vector3D UDirection
        => LinFloat64Vector3D.Create(UDirectionX, UDirectionY, UDirectionZ);

    /// <summary>
    /// Gets the v direction.
    /// </summary>
    public LinFloat64Vector3D VDirection
        => LinFloat64Vector3D.Create(VDirectionX, VDirectionY, VDirectionZ);

    /// <summary>
    /// Gets the w direction.
    /// </summary>
    public LinFloat64Vector3D WDirection
        => LinFloat64Vector3D.Create(WDirectionX, WDirectionY, WDirectionZ);

    /// <summary>
    /// Gets a value indicating whether this object is right handed.
    /// </summary>
    public bool IsRightHanded
        => UDirection.Determinant(VDirection, WDirection) > 0.0d;

    /// <summary>
    /// Gets a value indicating whether this object is left handed.
    /// </summary>
    public bool IsLeftHanded
        => UDirection.Determinant(VDirection, WDirection) < 0.0d;

    /// <summary>
    /// Gets a value indicating whether this object has na n component.
    /// </summary>
    public bool HasNaNComponent =>
        double.IsNaN(UDirectionX) ||
        double.IsNaN(UDirectionY) ||
        double.IsNaN(UDirectionZ) ||
        double.IsNaN(VDirectionX) ||
        double.IsNaN(VDirectionY) ||
        double.IsNaN(VDirectionZ) ||
        double.IsNaN(WDirectionX) ||
        double.IsNaN(WDirectionY) ||
        double.IsNaN(WDirectionZ);


    /// <summary>
    /// Initializes a new instance of the <see cref="LinearFrame3D"/> type.
    /// </summary>
    /// <param name="uDirection">The u direction.</param>
    /// <param name="vDirection">The v direction.</param>
    /// <param name="wDirection">The w direction.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinearFrame3D(ILinFloat64Vector3D uDirection, ILinFloat64Vector3D vDirection, ILinFloat64Vector3D wDirection)
    {
        UDirectionX = uDirection.X;
        UDirectionY = uDirection.Y;
        UDirectionZ = uDirection.Z;

        VDirectionX = vDirection.X;
        VDirectionY = vDirection.Y;
        VDirectionZ = vDirection.Z;

        WDirectionX = wDirection.X;
        WDirectionY = wDirection.Y;
        WDirectionZ = wDirection.Z;

        Debug.Assert(!HasNaNComponent);
    }

    private LinearFrame3D(double ux, double uy, double uz, bool rightHanded)
    {
        Debug.Assert(
            (ux * ux + uy * uy + uz * uz).IsNearEqual(1.0d)
        );

        UDirectionX = ux;
        UDirectionY = uy;
        UDirectionZ = uz;

        double vLength;
        var absUx = Math.Abs(ux);
        var absUy = Math.Abs(uy);
        var absUz = Math.Abs(uz);

        if (absUx < absUy && absUx < absUz)
        {
            //Ux is the smallest component in magnitude, make it zero in V
            vLength = Math.Sqrt(uy * uy + uz * uz);
            VDirectionX = 0.0d;
            VDirectionY = -uz / vLength;
            VDirectionZ = uy / vLength;
        }
        else if (absUy < absUx && absUy < absUz)
        {
            //Uy is the smallest component in magnitude, make it zero in V
            vLength = Math.Sqrt(ux * ux + uz * uz);
            VDirectionX = uz / vLength;
            VDirectionY = 0.0d;
            VDirectionZ = -ux / vLength;
        }
        else
        {
            //Uz is the smallest component in magnitude, make it zero in V
            vLength = Math.Sqrt(ux * ux + uy * uy);
            VDirectionX = -uy / vLength;
            VDirectionY = ux / vLength;
            VDirectionZ = 0.0d;
        }

        //Compute W as the cross product of U and V
        if (rightHanded)
        {
            WDirectionX = UDirectionY * VDirectionZ - UDirectionZ * VDirectionY;
            WDirectionY = UDirectionZ * VDirectionX - UDirectionX * VDirectionZ;
            WDirectionZ = UDirectionX * VDirectionY - UDirectionY * VDirectionX;
        }
        else
        {
            WDirectionX = UDirectionZ * VDirectionY - UDirectionY * VDirectionZ;
            WDirectionY = UDirectionX * VDirectionZ - UDirectionZ * VDirectionX;
            WDirectionZ = UDirectionY * VDirectionX - UDirectionX * VDirectionY;
        }

        Debug.Assert(!HasNaNComponent);
    }
}
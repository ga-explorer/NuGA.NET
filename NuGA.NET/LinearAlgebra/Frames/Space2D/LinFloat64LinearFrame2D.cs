using System.Diagnostics;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space2D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.Frames.Space2D;

/// <summary>
/// This class represents a directions frame of 2 orthonormal vectors U, V where
/// the components are double precision numbers
/// </summary>
public class LinFloat64LinearFrame2D
{
    /// <summary>
    /// Create a set of 2 right-handed orthonormal direction vectors from the given vector
    /// </summary>
    /// <returns>The result.</returns>
    public static LinFloat64LinearFrame2D CreateRightHanded(ILinFloat64Vector2D uDirection)
    {
        var s = uDirection.L2Norm();

        Debug.Assert(!s.IsNearZero());

        s = 1.0d / s;
        return new LinFloat64LinearFrame2D(uDirection.X * s, uDirection.Y * s, true);
    }

    /// <summary>
    /// Create a set of 2 left-handed orthonormal direction vectors from the given vector
    /// </summary>
    /// <param name="uDirection">The u direction.</param>
    /// <returns>The result.</returns>
    public static LinFloat64LinearFrame2D CreateLeftHanded(ILinFloat64Vector2D uDirection)
    {
        var s = uDirection.L2Norm();

        Debug.Assert(!s.IsNearZero());

        s = 1.0d / s;
        return new LinFloat64LinearFrame2D(uDirection.X * s, uDirection.Y * s, false);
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
    /// Gets the v direction x.
    /// </summary>
    public double VDirectionX { get; }

    /// <summary>
    /// Gets the v direction y.
    /// </summary>
    public double VDirectionY { get; }

    /// <summary>
    /// Gets the u direction.
    /// </summary>
    public LinFloat64Vector2D UDirection
    {
        get { return LinFloat64Vector2D.Create((Float64Scalar)UDirectionX, (Float64Scalar)UDirectionY); }
    }

    /// <summary>
    /// Gets the v direction.
    /// </summary>
    public LinFloat64Vector2D VDirection
    {
        get { return LinFloat64Vector2D.Create((Float64Scalar)VDirectionX, (Float64Scalar)VDirectionY); }
    }

    /// <summary>
    /// Gets a value indicating whether this object is right handed.
    /// </summary>
    public bool IsRightHanded
    {
        get { return UDirection.Determinant(VDirection) > 0.0d; }
    }

    /// <summary>
    /// Gets a value indicating whether this object is left handed.
    /// </summary>
    public bool IsLeftHanded
    {
        get { return UDirection.Determinant(VDirection) < 0.0d; }
    }

    /// <summary>
    /// Gets a value indicating whether this object has na n component.
    /// </summary>
    public bool HasNaNComponent
    {
        get
        {
            return double.IsNaN(UDirectionX) || double.IsNaN(UDirectionY) ||
                   double.IsNaN(VDirectionX) || double.IsNaN(VDirectionY);
        }
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64LinearFrame2D"/> type.
    /// </summary>
    /// <param name="uDirection">The u direction.</param>
    /// <param name="vDirection">The v direction.</param>
    public LinFloat64LinearFrame2D(ILinFloat64Vector2D uDirection, ILinFloat64Vector2D vDirection)
    {
        UDirectionX = uDirection.X;
        UDirectionY = uDirection.Y;

        VDirectionX = vDirection.X;
        VDirectionY = vDirection.Y;

        Debug.Assert(!HasNaNComponent);
    }

    private LinFloat64LinearFrame2D(double ux, double uy, bool rightHanded)
    {
        Debug.Assert((ux * ux + uy * uy).IsNearOne());

        UDirectionX = ux;
        UDirectionY = uy;

        if (rightHanded)
        {
            VDirectionX = -uy;
            VDirectionY = ux;
        }
        else
        {
            VDirectionX = uy;
            VDirectionY = -ux;
        }

        Debug.Assert(!HasNaNComponent);
    }
}
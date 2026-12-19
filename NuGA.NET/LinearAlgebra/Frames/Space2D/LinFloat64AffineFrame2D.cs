using System.Diagnostics;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space2D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.Frames.Space2D;

/// <summary>
/// This class represents a directions frame of 2 orthonormal vectors U, V where
/// the components are double precision numbers
/// </summary>
public class LinFloat64AffineFrame2D
{
    /// <summary>
    /// Creates an affine frame 2-D.
    /// </summary>
    /// <param name="origin">The origin.</param>
    /// <param name="uDirection">The u direction.</param>
    /// <param name="vDirection">The v direction.</param>
    /// <returns>The result.</returns>
    public static LinFloat64AffineFrame2D Create(ILinFloat64Vector2D origin, ILinFloat64Vector2D uDirection, ILinFloat64Vector2D vDirection)
    {
        return new LinFloat64AffineFrame2D(
            origin.X,
            origin.Y,
            uDirection.X,
            uDirection.Y,
            vDirection.X,
            vDirection.Y
        );
    }

    /// <summary>
    /// Create a right-handed orthonormal affine frame from the given origin and vector
    /// </summary>
    /// <param name="origin">The origin.</param>
    /// <param name="uDirection">The u direction.</param>
    /// <returns>The result.</returns>
    public static LinFloat64AffineFrame2D CreateRightHanded(ILinFloat64Vector2D origin, ILinFloat64Vector2D uDirection)
    {
        Debug.Assert(origin.IsValid() && uDirection.IsValid());

        var s = uDirection.L2Norm();

        Debug.Assert(!s.IsNearZero());

        s = 1.0d / s;
        return new LinFloat64AffineFrame2D(
            origin.X, origin.Y,
            uDirection.X * s, uDirection.Y * s,
            true
        );
    }

    /// <summary>
    /// Create a left-handed orthonormal affine frame from the given origin and vector
    /// </summary>
    /// <param name="origin">The origin.</param>
    /// <param name="uDirection">The u direction.</param>
    /// <returns>The result.</returns>
    public static LinFloat64AffineFrame2D CreateLeftHanded(ILinFloat64Vector2D origin, ILinFloat64Vector2D uDirection)
    {
        var s = uDirection.L2Norm();

        Debug.Assert(!s.IsNearZero());

        s = 1.0d / s;
        return new LinFloat64AffineFrame2D(
            origin.X, origin.Y,
            uDirection.X * s, uDirection.Y * s,
            true
        );
    }


    /// <summary>
    /// Gets the origin x.
    /// </summary>
    public double OriginX { get; }

    /// <summary>
    /// Gets the origin y.
    /// </summary>
    public double OriginY { get; }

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
    /// Gets the origin.
    /// </summary>
    public LinFloat64Vector2D Origin
        => LinFloat64Vector2D.Create((Float64Scalar)OriginX, (Float64Scalar)OriginY);

    /// <summary>
    /// Gets the u direction.
    /// </summary>
    public LinFloat64Vector2D UDirection
        => LinFloat64Vector2D.Create((Float64Scalar)UDirectionX, (Float64Scalar)UDirectionY);

    /// <summary>
    /// Gets the v direction.
    /// </summary>
    public LinFloat64Vector2D VDirection
        => LinFloat64Vector2D.Create((Float64Scalar)VDirectionX, (Float64Scalar)VDirectionY);

    /// <summary>
    /// Gets a value indicating whether this object is right handed.
    /// </summary>
    public bool IsRightHanded
        => UDirection.Determinant(VDirection) > 0.0d;

    /// <summary>
    /// Gets a value indicating whether this object is left handed.
    /// </summary>
    public bool IsLeftHanded
        => UDirection.Determinant(VDirection) < 0.0d;


    private LinFloat64AffineFrame2D(double ox, double oy, double ux, double uy, bool rightHanded)
    {
        Debug.Assert((ux * ux + uy * uy).IsNearEqual(1.0d));

        OriginX = ox;
        OriginY = oy;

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
    }

    private LinFloat64AffineFrame2D(double ox, double oy, double ux, double uy, double vx, double vy)
    {
        OriginX = ox;
        OriginY = oy;

        UDirectionX = ux;
        UDirectionY = uy;

        VDirectionX = vx;
        VDirectionY = vy;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsValid()
    {
        return !double.IsNaN(OriginX) &&
               !double.IsNaN(OriginY) &&
               !double.IsNaN(UDirectionX) &&
               !double.IsNaN(UDirectionY) &&
               !double.IsNaN(VDirectionX) &&
               !double.IsNaN(VDirectionY);
    }
}
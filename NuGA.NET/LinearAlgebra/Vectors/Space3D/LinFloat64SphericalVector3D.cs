using System.Runtime.CompilerServices;
using System.Text;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;

/// <summary>
/// Represents a spherical vector 3-D.
/// </summary>
public sealed class LinFloat64SphericalVector3D :
    ILinFloat64SphericalVector3D
{
    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 3;

    /// <summary>
    /// Gets the theta.
    /// </summary>
    public LinFloat64PolarAngle Theta { get; }

    /// <summary>
    /// Gets the phi.
    /// </summary>
    public LinFloat64PolarAngle Phi { get; }

    /// <summary>
    /// Gets the r.
    /// </summary>
    public Float64Scalar R { get; }

    /// <summary>
    /// Gets the x.
    /// </summary>
    public double X
        => R * Theta.Sin() * Phi.Cos();

    /// <summary>
    /// Gets the y.
    /// </summary>
    public double Y
        => R * Theta.Sin() * Phi.Sin();

    /// <summary>
    /// Gets the z.
    /// </summary>
    public double Z
        => R * Theta.Cos();

    /// <summary>
    /// Gets the item 1.
    /// </summary>
    public double Item1
        => X;

    /// <summary>
    /// Gets the item 2.
    /// </summary>
    public double Item2
        => Y;

    /// <summary>
    /// Gets the item 3.
    /// </summary>
    public double Item3
        => Z;
    
    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="i">The i.</param>
    public double this[int i] 
        => i switch
        {
            0 => X,
            1 => Y,
            2 => Z,
            _ => Float64Scalar.Zero
        };


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64SphericalVector3D"/> type.
    /// </summary>
    /// <param name="theta">The theta.</param>
    /// <param name="phi">The phi.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64SphericalVector3D(LinFloat64PolarAngle theta, LinFloat64PolarAngle phi)
    {
        Theta = theta.ToPolarAngleInPeriodicRange(Math.PI);
        Phi = phi;
        R = Float64Scalar.One;
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64SphericalVector3D"/> type.
    /// </summary>
    /// <param name="theta">The theta.</param>
    /// <param name="phi">The phi.</param>
    /// <param name="r">The r.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64SphericalVector3D(LinFloat64PolarAngle theta, LinFloat64PolarAngle phi, Float64Scalar r)
    {
        Theta = theta.ToPolarAngleInPeriodicRange(Math.PI);
        Phi = phi;
        R = r.ScalarValue > 0 ? r : Float64Scalar.Zero;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return R.IsValid() &&
               R.ScalarValue >= 0 &&
               Theta.IsValid() &&
               Phi.IsValid();
    }

    /// <summary>
    /// Determines whether this object is unit vector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsUnitVector()
    {
        return R.IsOne();
    }

    /// <summary>
    /// Determines whether this object is nearly unit vector, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearUnitVector(double tolerance = Float64Utils.DefaultTolerance)
    {
        return R.IsNearOne(tolerance);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return new StringBuilder()
            .Append("Spherical Position< theta: ")
            .Append(Theta)
            .Append(", phi: ")
            .Append(Phi)
            .Append(", r: ")
            .Append(R.ToString("G"))
            .Append(" >")
            .ToString();
    }
}
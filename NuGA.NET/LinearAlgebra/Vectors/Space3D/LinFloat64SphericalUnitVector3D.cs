using System.Runtime.CompilerServices;
using System.Text;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <summary>
/// Represents a spherical unit vector 3-D.
/// </summary>
public sealed class LinFloat64SphericalUnitVector3D :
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
    public Float64Scalar R
        => Float64Scalar.One;

    /// <summary>
    /// Gets the x component.
    /// </summary>
    public double X
        => Theta.Sin() * Phi.Cos();

    /// <summary>
    /// Gets the y component.
    /// </summary>
    public double Y
        => Theta.Sin() * Phi.Sin();

    /// <summary>
    /// Gets the z component.
    /// </summary>
    public double Z
        => Theta.Cos();

    /// <summary>
    /// Gets the first item.
    /// </summary>
    public double Item1
        => X;

    /// <summary>
    /// Gets the second item.
    /// </summary>
    public double Item2
        => Y;

    /// <summary>
    /// Gets the third item.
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
    /// Initializes a new instance of the <see cref="LinFloat64SphericalUnitVector3D"/> type.
    /// </summary>
    /// <param name="theta">The theta.</param>
    /// <param name="phi">The phi.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64SphericalUnitVector3D(ILinFloat64Angle theta, LinFloat64PolarAngle phi)
    {
        // Theta must be in [0, π]. The direction of (θ, φ) with θ in (π, 2π) is that of
        // (2π - θ, φ + π).
        if (theta.SinValue < 0d)
        {
            Theta = LinFloat64PolarAngle.FromVector(theta.CosValue, -theta.SinValue);
            Phi = LinFloat64PolarAngle.FromVector(-phi.CosValue, -phi.SinValue);
        }
        else
        {
            Theta = theta.ToPolarAngle();
            Phi = phi;
        }
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return Theta.IsValid() &&
               Phi.IsValid();
    }

    /// <summary>
    /// Determines whether this object is a unit vector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsUnitVector()
    {
        return true;
    }

    /// <summary>
    /// Determines whether this object is nearly unit vector, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearUnitVector(double tolerance = Float64Utils.DefaultTolerance)
    {
        return true;
    }
    
    /// <summary>
    /// Converts this object to a linear vector 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D ToLinVector3D()
    {
        var sinTheta =
            Theta.Sin();

        var cosTheta =
            Theta.Cos();

        return LinFloat64Vector3D.Create(
            sinTheta * Phi.Cos(),
            sinTheta * Phi.Sin(),
            cosTheta
        );
    }

    /// <summary>
    /// Converts this object to a linear vector 3-D.
    /// </summary>
    /// <param name="length">The length.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D ToLinVector3D(double length)
    {
        var rSinTheta =
            length * Theta.Sin();

        var rCosTheta =
            length * Theta.Cos();

        return LinFloat64Vector3D.Create(
            rSinTheta * Phi.Cos(),
            rSinTheta * Phi.Sin(),
            rCosTheta
        );
    }

    /// <summary>
    /// Converts this object to a linear spherical vector.
    /// </summary>
    /// <param name="r">The r.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64SphericalVector3D ToLinSphericalVector(double r)
    {
        return new LinFloat64SphericalVector3D(
            Theta,
            Phi,
            r
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return new StringBuilder()
            .Append("Unit Spherical Position< theta: ")
            .Append(Theta)
            .Append(", phi: ")
            .Append(Phi)
            .Append(" >")
            .ToString();
    }
}
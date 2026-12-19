using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;

/// <summary>
/// Defines the contract of a spherical vector 3-D.
/// </summary>
public interface ILinFloat64SphericalVector3D :
    ILinFloat64Vector3D
{
    /// <summary>
    /// Gets the r.
    /// </summary>
    Float64Scalar R { get; }

    /// <summary>
    /// Gets the theta.
    /// </summary>
    LinFloat64PolarAngle Theta { get; }

    /// <summary>
    /// Gets the phi.
    /// </summary>
    LinFloat64PolarAngle Phi { get; }

    /// <summary>
    /// Determines whether this object is unit vector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsUnitVector();

    /// <summary>
    /// Determines whether this object is nearly unit vector, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsNearUnitVector(double tolerance = 1e-12d);
}
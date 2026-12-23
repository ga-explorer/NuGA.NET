using NuGA.NET.LinearAlgebra.Angles;

namespace NuGA.NET.LinearAlgebra.Vectors.Space2D;

/// <summary>
/// Defines the contract of a polar vector 2-D.
/// </summary>
public interface ILinFloat64PolarVector2D :
    ILinFloat64Vector2D
{
    /// <summary>
    /// Gets the r.
    /// </summary>
    double R { get; }

    /// <summary>
    /// Gets the polar angle.
    /// </summary>
    LinFloat64PolarAngle PolarAngle { get; }

    /// <summary>
    /// Determines whether this object is a unit vector.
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
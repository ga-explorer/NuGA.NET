using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space2D;

/// <summary>
/// Defines the contract of a vector 2-D.
/// </summary>
public interface ILinFloat64Vector2D :
    ILinFloat64Vector,
    IPair<double>
{
    /// <summary>
    /// Gets the x component.
    /// </summary>
    double X { get; }

    /// <summary>
    /// Gets the y component.
    /// </summary>
    double Y { get; }
}
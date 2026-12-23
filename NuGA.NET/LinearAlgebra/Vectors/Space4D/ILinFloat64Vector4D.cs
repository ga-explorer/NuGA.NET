using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space4D;

/// <summary>
/// Defines the contract of a vector 4-D.
/// </summary>
public interface ILinFloat64Vector4D :
    ILinFloat64Vector,
    IQuad<double>
{
    /// <summary>
    /// Gets the x component.
    /// </summary>
    double X { get; }

    /// <summary>
    /// Gets the y component.
    /// </summary>
    double Y { get; }

    /// <summary>
    /// Gets the z component.
    /// </summary>
    double Z { get; }

    /// <summary>
    /// Gets the w component.
    /// </summary>
    double W { get; }
}
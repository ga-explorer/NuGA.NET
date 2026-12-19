using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;

/// <summary>
/// Defines the contract of a vector 4-D.
/// </summary>
public interface ILinFloat64Vector4D :
    ILinFloat64Vector,
    IQuad<double>
{
    /// <summary>
    /// Gets the x.
    /// </summary>
    double X { get; }

    /// <summary>
    /// Gets the y.
    /// </summary>
    double Y { get; }

    /// <summary>
    /// Gets the z.
    /// </summary>
    double Z { get; }

    /// <summary>
    /// Gets the w.
    /// </summary>
    double W { get; }
}
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;

/// <summary>
/// Defines the contract of a vector 3-D.
/// </summary>
public interface ILinFloat64Vector3D :
    ILinFloat64Vector,
    ITriplet<double>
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
}
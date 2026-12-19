using System.Numerics;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;

/// <summary>
/// Defines the contract of a complex vector 3-D.
/// </summary>
public interface ILinComplexVector3D :
    IAlgebraicElement,
    ITriplet<Complex>
{
    /// <summary>
    /// Gets the x.
    /// </summary>
    Complex X { get; }

    /// <summary>
    /// Gets the y.
    /// </summary>
    Complex Y { get; }

    /// <summary>
    /// Gets the z.
    /// </summary>
    Complex Z { get; }
}
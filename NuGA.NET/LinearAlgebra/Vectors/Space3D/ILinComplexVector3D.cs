using System.Numerics;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <summary>
/// Defines the contract of a complex vector 3-D.
/// </summary>
public interface ILinComplexVector3D :
    IAlgebraicElement,
    ITriplet<Complex>
{
    /// <summary>
    /// Gets the x component.
    /// </summary>
    Complex X { get; }

    /// <summary>
    /// Gets the y component.
    /// </summary>
    Complex Y { get; }

    /// <summary>
    /// Gets the z component.
    /// </summary>
    Complex Z { get; }
}
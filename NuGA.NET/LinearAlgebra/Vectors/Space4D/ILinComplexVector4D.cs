using System.Numerics;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space4D;

/// <summary>
/// Defines the contract of a complex vector 4-D.
/// </summary>
public interface ILinComplexVector4D :
    IAlgebraicElement,
    IQuad<Complex>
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

    /// <summary>
    /// Gets the w component.
    /// </summary>
    Complex W { get; }
}
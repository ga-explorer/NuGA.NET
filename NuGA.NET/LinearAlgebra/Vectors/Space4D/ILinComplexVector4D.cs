using System.Numerics;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;

/// <summary>
/// Defines the contract of a complex vector 4-D.
/// </summary>
public interface ILinComplexVector4D :
    IAlgebraicElement,
    IQuad<Complex>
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

    /// <summary>
    /// Gets the w.
    /// </summary>
    Complex W { get; }
}
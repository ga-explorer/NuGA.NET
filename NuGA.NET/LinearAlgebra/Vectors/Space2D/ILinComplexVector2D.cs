using System.Numerics;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space2D;

/// <summary>
/// Defines the contract of a complex vector 2-D.
/// </summary>
public interface ILinComplexVector2D :
    IAlgebraicElement,
    IPair<Complex>
{
    /// <summary>
    /// Gets the x component.
    /// </summary>
    Complex X { get; }

    /// <summary>
    /// Gets the y component.
    /// </summary>
    Complex Y { get; }
}
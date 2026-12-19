using System.Numerics;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.Vectors.Space2D;

/// <summary>
/// Defines the contract of a complex vector 2-D.
/// </summary>
public interface ILinComplexVector2D :
    IAlgebraicElement,
    IPair<Complex>
{
    /// <summary>
    /// Gets the x.
    /// </summary>
    Complex X { get; }

    /// <summary>
    /// Gets the y.
    /// </summary>
    Complex Y { get; }
}
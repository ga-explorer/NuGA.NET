namespace NuGA.NET.LinearAlgebra.Float64.Vectors;

/// <summary>
/// Defines the contract of a vector.
/// </summary>
public interface ILinFloat64Vector :
    IFloat64LinearAlgebraElement
{
    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="i">The i.</param>
    double this[int i] { get; }
}
namespace NuGA.NET.LinearAlgebra;

/// <summary>
/// Defines the contract of a linear algebra element.
/// </summary>
public interface ILinearAlgebraElement :
    IAlgebraicElement
{
    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    int VSpaceDimensions { get; }
}
namespace NuGA.NET.GeometricAlgebra;

/// <summary>
/// Defines the members of an element.
/// </summary>
public interface IXGaElement : 
    IAlgebraicElement
{
    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    XGaMetric Metric { get; }
}
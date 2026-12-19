using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra;

/// <summary>
/// Defines the members of an element.
/// </summary>
public interface IXGaFloat64Element :
    IFloat64Element,
    IXGaElement
{
    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    XGaFloat64Processor Processor { get; }
}
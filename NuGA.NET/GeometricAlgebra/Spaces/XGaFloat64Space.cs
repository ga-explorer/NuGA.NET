using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.BitManipulation;

namespace NuGA.NET.GeometricAlgebra.Spaces;

/// <summary>
/// Represents a space.
/// </summary>
public abstract class XGaFloat64Space
{
    /// <summary>
    /// Gets the dimension of the smallest base vector space containing all basis vectors used by this object.
    /// </summary>
    public abstract int VSpaceDimensions { get; }

    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public abstract XGaFloat64Processor Processor { get; }

    /// <summary>
    /// Gets the grades.
    /// </summary>
    public IEnumerable<int> Grades 
        => (1 + VSpaceDimensions).GetRange();

    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric 
        => Processor;
}
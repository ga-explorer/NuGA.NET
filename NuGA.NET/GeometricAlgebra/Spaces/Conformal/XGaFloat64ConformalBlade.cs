using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;

namespace NuGA.NET.GeometricAlgebra.Spaces.Conformal;

/// <summary>
/// Represents a conformal blade.
/// </summary>
public abstract class XGaFloat64ConformalBlade :
    IAlgebraicElement
{
    /// <summary>
    /// Gets the space.
    /// </summary>
    public XGaFloat64ConformalSpace Space { get; }

    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public XGaFloat64ConformalProcessor Processor 
        => XGaFloat64Processor.Conformal;

    /// <summary>
    /// Gets the blade.
    /// </summary>
    public abstract XGaFloat64KVector Blade { get; }

    
    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ConformalBlade</c> type.
    /// </summary>
    /// <param name="space">The geometric space.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    protected XGaFloat64ConformalBlade(XGaFloat64ConformalSpace space)
    {
        Space = space;
    }


    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool IsValid();
}
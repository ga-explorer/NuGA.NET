using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.LinearMaps.Versors;
using NuGA.NET.GeometricAlgebra.Processors;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;

/// <summary>
/// Base class for scaling rotor implementations.
/// </summary>
public abstract class XGaFloat64ScalingRotorBase : 
    XGaFloat64VersorBase, 
    IXGaFloat64ScalingRotor
{
    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ScalingRotorBase</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    protected XGaFloat64ScalingRotorBase(XGaFloat64Processor metric)
        : base(metric)
    {
    }


    /// <summary>
    /// Gets the scaling factor.
    /// </summary>
    /// <returns>The scaling factor.</returns>
    public abstract double GetScalingFactor();

    /// <summary>
    /// Gets the scaling rotor inverse.
    /// </summary>
    /// <returns>The scaling rotor inverse.</returns>
    public abstract IXGaFloat64ScalingRotor GetScalingRotorInverse();

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64Versor GetVersorInverse()
    {
        return GetScalingRotorInverse();
    }
}
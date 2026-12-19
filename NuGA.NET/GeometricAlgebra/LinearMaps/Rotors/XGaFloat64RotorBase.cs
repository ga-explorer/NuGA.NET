using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.LinearMaps.Versors;
using NuGA.NET.GeometricAlgebra.Processors;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;

/// <summary>
/// Base class for rotor implementations.
/// </summary>
public abstract class XGaFloat64RotorBase : 
    XGaFloat64ScalingRotorBase, 
    IXGaFloat64Rotor
{
    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64RotorBase</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    protected XGaFloat64RotorBase(XGaFloat64Processor metric)
        : base(metric)
    {
    }


    /// <summary>
    /// Gets the rotor inverse.
    /// </summary>
    /// <returns>The rotor inverse.</returns>
    public abstract IXGaFloat64Rotor GetRotorInverse();

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64Versor GetVersorInverse()
    {
        return GetRotorInverse();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64ScalingRotor GetScalingRotorInverse()
    {
        return GetRotorInverse();
    }
}
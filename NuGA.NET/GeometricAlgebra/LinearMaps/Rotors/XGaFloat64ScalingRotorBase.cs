using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.LinearMaps.Versors;
using NuGA.NET.GeometricAlgebra.Processors;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;

/// <summary>
/// Base class for scaling rotor implementations. A scaling rotor R, with scaling factor
/// s = R reverse(R), acts by the versor product R x reverse(R). It rotates vectors and scales
/// them by s, and scales the rotated blades of all other grades by the same factor s (not by
/// a power of s, so for s other than 1 the action on multivectors is not grade-wise scaling).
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

    /// <summary>
    /// Gets the adjoint of this map. A scaling rotor acts by R x reverse(R), so its adjoint acts
    /// by reverse(R) x R. This is the inverse map only when the scaling factor is 1.
    /// </summary>
    /// <returns>The adjoint map.</returns>
    public override IXGaFloat64Outermorphism GetOmAdjoint()
    {
        return XGaFloat64ScalingRotor.Create(GetMultivectorReverse());
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64Versor GetVersorInverse()
    {
        return GetScalingRotorInverse();
    }
}
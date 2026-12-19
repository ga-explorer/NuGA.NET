using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.LinearMaps.Versors;
using NuGA.NET.GeometricAlgebra.Processors;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Reflectors;

/// <summary>
/// Base class for reflector implementations.
/// </summary>
public abstract class XGaFloat64ReflectorBase : 
    XGaFloat64VersorBase, 
    IXGaFloat64Reflector
{
    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ReflectorBase</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    protected XGaFloat64ReflectorBase(XGaFloat64Processor metric)
        : base(metric)
    {
    }


    /// <summary>
    /// Gets the reflector inverse.
    /// </summary>
    /// <returns>The reflector inverse.</returns>
    public abstract IXGaFloat64Reflector GetReflectorInverse();

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64Versor GetVersorInverse()
    {
        return GetReflectorInverse();
    }
}
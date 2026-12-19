using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;

/// <summary>
/// Represents a computed outermorphism.
/// </summary>
public sealed class XGaFloat64ComputedOutermorphism :
    XGaFloat64OutermorphismBasisVectorOpBase
{
    /// <summary>
    /// Gets the basis map func.
    /// </summary>
    public Func<int, XGaFloat64Vector> BasisMapFunc { get; }

    /// <inheritdoc />
    public override XGaFloat64Processor Processor { get; }


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ComputedOutermorphism</c> type.
    /// </summary>
    /// <param name="basisMapFunc">The basis map func.</param>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64ComputedOutermorphism(Func<int, XGaFloat64Vector> basisMapFunc, XGaFloat64Processor processor)
    {
        BasisMapFunc = basisMapFunc;
        Processor = processor;
    }

    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return true;
    }


    /// <inheritdoc />
    public override IXGaFloat64Outermorphism GetOmAdjoint()
    {
        throw new NotImplementedException();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMapBasisVector(int index)
    {
        return BasisMapFunc(index);
    }

    
}
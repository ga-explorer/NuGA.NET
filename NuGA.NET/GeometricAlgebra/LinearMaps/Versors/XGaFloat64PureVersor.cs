using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Versors;

/// <summary>
/// This class represents a Householder reflection on a hyper-space represented
/// using its dual unit vector
/// </summary>
public sealed class XGaFloat64PureVersor 
    : XGaFloat64VersorBase
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="unitVectorStorage">The unit vector storage.</param>
    /// <returns>The resulting pure versor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64PureVersor Create(XGaFloat64Vector unitVectorStorage)
    {
        return new XGaFloat64PureVersor(unitVectorStorage);
    }


    /// <summary>
    /// Gets the vector.
    /// </summary>
    public XGaFloat64Vector Vector { get; }

    /// <summary>
    /// Gets the vector inverse.
    /// </summary>
    public XGaFloat64Vector VectorInverse { get; }

        
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private XGaFloat64PureVersor(XGaFloat64Vector vector)
        : base(vector.Processor)
    {
        Vector = vector;
        VectorInverse = vector.VersorInverse();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private XGaFloat64PureVersor(XGaFloat64Vector vector, XGaFloat64Vector vectorInverse)
        : base(vector.Processor)
    {
        Vector = vector;
        VectorInverse = vectorInverse;
    }


    /// <inheritdoc />
    public override bool IsValid()
    {
        // Make sure the storage and its reverse are correct
        if (!(Vector.VersorInverse() - VectorInverse).IsNearZero())
            return false;

        // Make sure storage gp reverse(storage) == 1
        var gp = 
            Vector.Gp(VectorInverse);

        // V V^-1 must equal 1 up to rounding, which can leave tiny
        // non-scalar terms, so compare the whole product instead of
        // requiring an exact scalar
        return (gp - 1).IsNearZero() || (gp + 1).IsNearZero();
    }

    /// <summary>
    /// Gets the pure dual versor inverse.
    /// </summary>
    /// <returns>The pure dual versor inverse.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureVersor GetPureDualVersorInverse()
    {
        return new XGaFloat64PureVersor(VectorInverse, Vector);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64Versor GetVersorInverse()
    {
        return GetPureDualVersorInverse();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivector()
    {
        return Vector;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivectorReverse()
    {
        return Vector;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivectorInverse()
    {
        return VectorInverse;
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMap(XGaFloat64Vector mv)
    {
        return Vector.Gp(-mv).GpVectorPart(VectorInverse);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMap(XGaFloat64Bivector mv)
    {
        return Vector.Gp(mv).GpBivectorPart(VectorInverse);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector kVector)
    {
        return Vector.Gp(kVector.GradeInvolution()).Gp(VectorInverse).GetHigherKVectorPart(kVector.Grade);
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector OmMap(XGaFloat64Multivector mv)
    {
        return Vector.Gp(mv.GradeInvolution()).Gp(VectorInverse);
    }
}
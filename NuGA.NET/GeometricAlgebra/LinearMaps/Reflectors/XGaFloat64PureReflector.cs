using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Reflectors;

/// <summary>
/// A pure (direct) reflector is a single vector.
/// The reflection happens in the unit vector itself, not its dual hyperplane
/// like the case for pure versors.
/// </summary>
public sealed class XGaFloat64PureReflector : 
    XGaFloat64ReflectorBase
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The resulting pure reflector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64PureReflector Create(XGaFloat64Vector vector)
    {
        return new XGaFloat64PureReflector(vector);
    }
        

    /// <summary>
    /// Gets the vector.
    /// </summary>
    public XGaFloat64Vector Vector { get; }

    /// <summary>
    /// Gets the vector inverse.
    /// </summary>
    public XGaFloat64Vector VectorInverse { get; }


    private XGaFloat64PureReflector(XGaFloat64Vector vector)
        : base(vector.Processor)
    {
        Vector = vector;
        VectorInverse = vector.VersorInverse();
    }

    private XGaFloat64PureReflector(XGaFloat64Vector vector, XGaFloat64Vector vectorInverse)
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

        //// Make sure storage gp inverse(storage) == 1
        //var gp = 
        //    GeometricProcessor.Gp(Vector, VectorInverse);

        //if (!gp.IsScalar())
        //    return false;

        //var diff =
        //    GeometricProcessor.Subtract(
        //        GeometricProcessor.GetTermScalar(gp, 0),
        //        GeometricProcessor.ScalarOne
        //    );

        //return GeometricProcessor.IsNearZero(diff);

        return true;
    }

    /// <summary>
    /// Gets the pure reflector inverse.
    /// </summary>
    /// <returns>The pure reflector inverse.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureReflector GetPureReflectorInverse()
    {
        return new XGaFloat64PureReflector(
            VectorInverse, 
            Vector
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64Reflector GetReflectorInverse()
    {
        return GetPureReflectorInverse();
    }
        

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMap(XGaFloat64Vector mv)
    {
        return Vector.Gp(mv).GpVectorPart(VectorInverse);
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
        return Vector.Gp(kVector).GpHigherKVectorPart(VectorInverse, kVector.Grade);
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector OmMap(XGaFloat64Multivector mv)
    {
        return Vector.Gp(mv).Gp(VectorInverse);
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
        
}
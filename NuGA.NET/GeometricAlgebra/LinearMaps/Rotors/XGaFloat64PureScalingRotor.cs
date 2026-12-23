using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;

/// <summary>
/// A pure rotor is the exponential of a 2-blade. The geometric product of
/// the rotor with its reverse is one. The squared norm of the 2-blade could either
/// be positive, zero, or negative. Each case has its own formulation for the exponential
/// See Section 7.4 of "Geometric Algebra for Computer Science"
/// </summary>
public sealed class XGaFloat64PureScalingRotor
    : XGaFloat64ScalingRotorBase
{
    /// <summary>
    /// Creates the identity.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <returns>The identity.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64PureScalingRotor CreateIdentity(XGaFloat64Processor metric)
    {
        return new XGaFloat64PureScalingRotor(metric, 1d);
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="scalarPart">The scalar part.</param>
    /// <returns>The resulting pure scaling rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64PureScalingRotor Create(XGaFloat64Processor metric, double scalarPart)
    {
        return new XGaFloat64PureScalingRotor(metric, scalarPart);
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="scalarPart">The scalar part.</param>
    /// <param name="bivectorPart">The bivector part.</param>
    /// <returns>The resulting pure scaling rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64PureScalingRotor Create(double scalarPart, XGaFloat64Bivector bivectorPart)
    {
        return new XGaFloat64PureScalingRotor(
            scalarPart + bivectorPart,
            scalarPart - bivectorPart
        );
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="multivector">The multivector.</param>
    /// <returns>The resulting pure scaling rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64PureScalingRotor Create(XGaFloat64Multivector multivector)
    {
        return new XGaFloat64PureScalingRotor(
            multivector,
            multivector.Reverse()
        );
    }
       
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="multivector">The multivector.</param>
    /// <param name="multivectorReverse">The multivector reverse.</param>
    /// <returns>The resulting pure scaling rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64PureScalingRotor Create(XGaFloat64Multivector multivector, XGaFloat64Multivector multivectorReverse)
    {
        return new XGaFloat64PureScalingRotor(
            multivector,
            multivectorReverse
        );
    }


    /// <summary>
    /// Converts the operand to <c>XGaFloat64Multivector</c> (implicit conversion).
    /// </summary>
    /// <param name="rotor">The rotor.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator XGaFloat64Multivector(XGaFloat64PureScalingRotor rotor)
    {
        return rotor.Multivector;
    }


    /// <summary>
    /// Gets the multivector representing this linear map.
    /// </summary>
    public XGaFloat64Multivector Multivector { get; }

    /// <summary>
    /// Gets the multivector reverse.
    /// </summary>
    public XGaFloat64Multivector MultivectorReverse { get; }


    private XGaFloat64PureScalingRotor(XGaFloat64Processor metric, double scalarPart)
        : base(metric)
    {
        Multivector = Processor.Scalar(scalarPart);
        MultivectorReverse = Multivector;
    }

    private XGaFloat64PureScalingRotor(double scalarPart, XGaFloat64Bivector bivectorPart)
        : base(bivectorPart.Processor)
    {
        Multivector = scalarPart + bivectorPart;
        MultivectorReverse = scalarPart - bivectorPart;
    }

    private XGaFloat64PureScalingRotor(XGaFloat64Multivector multivector, XGaFloat64Multivector multivectorReverse)
        : base(multivector.Processor)
    {
        Multivector = multivector;
        MultivectorReverse = multivectorReverse;
    }


    /// <inheritdoc />
    public override bool IsValid()
    {
        // Make sure the storage and its reverse are correct
        if (!(Multivector.Reverse() - MultivectorReverse).IsNearZero())
            return false;

        // Make sure storage contains only terms of grades 0,2
        if (!Multivector.IsEven(2))
            return false;

        // Make sure storage gp reverse(storage) == scalar
        var gp = 
            Multivector.Gp(MultivectorReverse);

        // R R~ must be a scalar up to rounding
        return gp.GetPart((IndexSet id) => !id.IsEmptySet).IsNearZero();
    }

    /// <summary>
    /// Gets the pure scaling rotor inverse.
    /// </summary>
    /// <returns>The pure scaling rotor inverse.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureScalingRotor GetPureScalingRotorInverse()
    {
        var scalingFactor = GetScalingFactor();
            
        return new XGaFloat64PureScalingRotor(
            MultivectorReverse / scalingFactor,
            Multivector / scalingFactor
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double GetScalingFactor()
    {
        return Multivector.Sp(MultivectorReverse);
    }
        
    /// <summary>
    /// Gets the pure rotor.
    /// </summary>
    /// <returns>The pure rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureRotor GetPureRotor()
    {
        var mv = Metric.IsEuclidean
            ? Multivector / Multivector.Sp(MultivectorReverse).Sqrt()
            : Multivector / Multivector.Sp(MultivectorReverse).SqrtOfAbs();

        return XGaFloat64PureRotor.Create(mv);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64ScalingRotor GetScalingRotorInverse()
    {
        return GetPureScalingRotorInverse();
    }
        
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMap(XGaFloat64Vector mv)
    {
        return Multivector.Gp(mv).GpVectorPart(MultivectorReverse);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMap(XGaFloat64Bivector mv)
    {
        return Multivector.Gp(mv).GpBivectorPart(MultivectorReverse);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector mv)
    {
        return Multivector.Gp(mv).GpHigherKVectorPart(MultivectorReverse, mv.Grade);
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector OmMap(XGaFloat64Multivector mv)
    {
        return Multivector.Gp(mv).Gp(MultivectorReverse);
    }

    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The resulting linear vector 2D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D OmMap(ILinFloat64Vector2D vector)
    {
        return Multivector.Gp(vector.ToXGaVector(Processor)).Gp(MultivectorReverse).VectorPartToVector2D();
    }

    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The resulting linear vector 3D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D OmMap(ILinFloat64Vector3D vector)
    {
        return Multivector.Gp(vector.ToXGaVector(Processor)).Gp(MultivectorReverse).VectorPartToVector3D();
    }


    /// <summary>
    /// Creates the pure scaling rotor.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The pure scaling rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureScalingRotor CreatePureScalingRotor(double scalingFactor)
    {
        var mv = scalingFactor.Sqrt() * Multivector;
        var mvReverse = mv.Reverse();

        return new XGaFloat64PureScalingRotor(
            mv,
            mvReverse
        );
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivector()
    {
        return Multivector;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivectorReverse()
    {
        return MultivectorReverse;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivectorInverse()
    {
        return MultivectorReverse / GetScalingFactor();
    }
        
}
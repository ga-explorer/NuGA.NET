using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;

/// <summary>
/// A pure rotor is the exponential of a 2-blade. The geometric product of
/// the rotor with its reverse is one. The squared norm of the 2-blade could either
/// be positive, zero, or negative. Each case has its own formulation for the exponential
/// See Section 7.4 of "Geometric Algebra for Computer Science"
/// </summary>
public sealed class XGaFloat64PureRotor
    : XGaFloat64RotorBase
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="scalarPart">The scalar part.</param>
    /// <param name="bivectorPart">The bivector part.</param>
    /// <returns>The resulting pure rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64PureRotor Create(double scalarPart, XGaFloat64Bivector bivectorPart)
    {
        return new XGaFloat64PureRotor(
            scalarPart + bivectorPart,
            scalarPart - bivectorPart
        );
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="multivector">The multivector.</param>
    /// <returns>The resulting pure rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64PureRotor Create(XGaFloat64Multivector multivector)
    {
        return new XGaFloat64PureRotor(
            multivector,
            multivector.Reverse()
        );
    }


    /// <summary>
    /// Converts the operand to <c>XGaFloat64Multivector</c> (implicit conversion).
    /// </summary>
    /// <param name="rotor">The rotor.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator XGaFloat64Multivector(XGaFloat64PureRotor rotor)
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


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private XGaFloat64PureRotor(double scalarPart, XGaFloat64Bivector bivectorPart)
        : base(bivectorPart.Processor)
    {
        Multivector = scalarPart + bivectorPart;
        MultivectorReverse = scalarPart - bivectorPart;
    }
        
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private XGaFloat64PureRotor(XGaFloat64Multivector multivector, XGaFloat64Multivector multivectorReverse)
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

        // Make sure storage gp reverse(storage) == 1
        var gp = 
            Multivector.Gp(MultivectorReverse);

        // R R~ must equal 1 up to rounding, which can leave tiny
        // non-scalar terms, so compare the whole product instead of
        // requiring an exact scalar
        return (gp - 1).IsNearZero();
    }

    /// <summary>
    /// Gets the pure rotor inverse.
    /// </summary>
    /// <returns>The pure rotor inverse.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureRotor GetPureRotorInverse()
    {
        return new XGaFloat64PureRotor(
            MultivectorReverse, 
            Multivector
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64Rotor GetRotorInverse()
    {
        return GetPureRotorInverse();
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
        return MultivectorReverse;
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double GetScalingFactor()
    {
        return 1d;
    }

    /// <summary>
    /// Gets the Euclidean angle bivector.
    /// </summary>
    /// <returns>The Euclidean angle bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Tuple<LinFloat64PolarAngle, XGaFloat64Bivector> GetEuclideanAngleBivector()
    {
        // R = cos(θ/2) + sin(θ/2) B with B a unit 2-blade. Recover θ with atan2,
        // which stays accurate near 0 and π where acos(cos(θ/2)) does not, and
        // avoid dividing by sin(θ/2) = 0 for the identity rotor.
        var scalarPart = Multivector.Scalar();
        var bivectorPart = Multivector.GetBivectorPart();
        var sinHalfAngle = bivectorPart.EMagnitude();

        var angle = (2d * Math.Atan2(sinHalfAngle, scalarPart)).RadiansToPolarAngle();

        var bivector = sinHalfAngle > 0
            ? bivectorPart.Divide(sinHalfAngle)
            : Processor.BivectorZero;

        return new Tuple<LinFloat64PolarAngle, XGaFloat64Bivector>(
            angle,
            bivector
        );
    }


    /// <summary>
    /// Creates the pure scaling rotor.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The pure scaling rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureScalingRotor CreatePureScalingRotor(double scalingFactor)
    {
        var s = scalingFactor.Sqrt();
        var scalarPart = s * Multivector.Scalar();
        var bivectorPart = s * Multivector.GetBivectorPart();

        return XGaFloat64PureScalingRotor.Create(
            scalarPart,
            bivectorPart
        );
    }
}
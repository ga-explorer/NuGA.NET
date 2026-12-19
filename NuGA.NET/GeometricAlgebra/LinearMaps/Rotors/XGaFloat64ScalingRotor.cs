using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Frames;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;

/// <summary>
/// Represents a scaling rotor.
/// </summary>
public class XGaFloat64ScalingRotor 
    : XGaFloat64ScalingRotorBase
{
    /// <summary>
    /// Creates the identity.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <returns>The identity.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64ScalingRotor CreateIdentity(XGaFloat64Processor metric)
    {
        return new XGaFloat64ScalingRotor(
            metric.ScalarOne
        );
    }
        
    /// <summary>
    /// Creates the given operand.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <returns>The resulting scaling rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64ScalingRotor Create(XGaFloat64Multivector mv)
    {
        return new XGaFloat64ScalingRotor(mv);
    }

    /// <summary>
    /// Creates the Euclidean pure scaling rotor.
    /// </summary>
    /// <param name="sourceVector">The vector being mapped.</param>
    /// <param name="targetVector">The vector giving the target direction.</param>
    /// <returns>The Euclidean pure scaling rotor.</returns>
    public static XGaFloat64ScalingRotor CreateEuclideanPureScalingRotor(XGaFloat64Vector sourceVector, XGaFloat64Vector targetVector)
    {
        var (cosHalfAngle, sinHalfAngle, unitPlane) =
            XGaFloat64RotorUtils.GetEuclideanRotationHalfAngleAndPlane(sourceVector, targetVector);

        if (sinHalfAngle == 0)
            return CreateIdentity(sourceVector.Processor);

        return new XGaFloat64ScalingRotor(
            cosHalfAngle + unitPlane.Times(sinHalfAngle)
        );
    }

    /// <summary>
    /// Create a simple rotor from an angle and a blade
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <param name="rotationBlade">The 2-blade of the rotation plane.</param>
    /// <returns>The Euclidean pure scaling rotor.</returns>
    public static XGaFloat64ScalingRotor CreateEuclideanPureScalingRotor(LinFloat64PolarAngle rotationAngle, XGaFloat64KVector rotationBlade)
    {
        var (cosHalfAngle, sinHalfAngle) = 
            rotationAngle.HalfPolarAngle();

        var rotationBladeScalar = sinHalfAngle / (-rotationBlade.ESp(rotationBlade)).Sqrt();
        var rotorStorage = cosHalfAngle + rotationBladeScalar * rotationBlade;

        //rotor.IsSimpleScalingRotor();

        return new XGaFloat64ScalingRotor(rotorStorage);
    }

    /// <summary>
    /// Creates the Euclidean pure scaling rotor.
    /// </summary>
    /// <param name="inputVector1">The first input vector.</param>
    /// <param name="inputVector2">The second input vector.</param>
    /// <param name="rotatedVector1">The first rotated vector.</param>
    /// <param name="rotatedVector2">The second rotated vector.</param>
    /// <returns>The Euclidean pure scaling rotor.</returns>
    public static XGaFloat64ScalingRotor CreateEuclideanPureScalingRotor(XGaFloat64Vector inputVector1, XGaFloat64Vector inputVector2, XGaFloat64Vector rotatedVector1, XGaFloat64Vector rotatedVector2)
    {
        var inputFrame = 
            XGaFloat64VectorFrameSpecs
                .CreateLinearlyIndependentSpecs()
                .CreateVectorFrame(
                    inputVector1, 
                    inputVector2
                );

        var rotatedFrame = 
            XGaFloat64VectorFrameSpecs
                .CreateLinearlyIndependentSpecs()
                .CreateVectorFrame(
                    rotatedVector1, 
                    rotatedVector2
                );

        return XGaFloat64PureScalingRotorSequence.CreateFromOrthonormalEuclideanFrames(
            inputFrame, 
            rotatedFrame, 
            true
        ).GetFinalScalingRotor();
    }
        
    /// <summary>
    /// Creates the Euclidean pure scaling rotor.
    /// </summary>
    /// <param name="baseSpaceDimensions">The base space dimensions.</param>
    /// <param name="inputVector1">The first input vector.</param>
    /// <param name="inputVector2">The second input vector.</param>
    /// <param name="rotatedVector1">The first rotated vector.</param>
    /// <param name="rotatedVector2">The second rotated vector.</param>
    /// <returns>The Euclidean pure scaling rotor.</returns>
    public static XGaFloat64ScalingRotor CreateEuclideanPureScalingRotor(int baseSpaceDimensions, XGaFloat64Vector inputVector1, XGaFloat64Vector inputVector2, XGaFloat64Vector rotatedVector1, XGaFloat64Vector rotatedVector2)
    {
        var inputFrame = 
            XGaFloat64VectorFrameSpecs
                .CreateLinearlyIndependentSpecs()
                .CreateVectorFrame(inputVector1, inputVector2);

        var rotatedFrame = 
            XGaFloat64VectorFrameSpecs
                .CreateLinearlyIndependentSpecs()
                .CreateVectorFrame(rotatedVector1, rotatedVector2);

        return XGaFloat64PureScalingRotorSequence.CreateFromEuclideanFrames(
            baseSpaceDimensions, 
            inputFrame, 
            rotatedFrame
        ).GetFinalScalingRotor();
    }

    /// <summary>
    /// Construct a rotor in the e_i-e_j plane with the given angle where i is less than j
    /// See: Computational Methods in Engineering by S.P. Venkateshan and Prasanna Swaminathan
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="i">The i.</param>
    /// <param name="j">The j.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The scaled givens rotor.</returns>
    public static XGaFloat64ScalingRotor CreateScaledGivensRotor(XGaFloat64Processor metric, int i, int j, LinFloat64PolarAngle rotationAngle)
    {
        Debug.Assert(i >= 0 && j > i);

        var (cosHalfAngle, sinHalfAngle) = 
            rotationAngle.HalfPolarAngle();

        var bladeId = IndexSet.Pair(i, j);

        var composer = metric.CreateMultivectorComposer();

        composer.SetScalarTerm(cosHalfAngle);
        composer.SetTerm(bladeId, sinHalfAngle);

        return new XGaFloat64ScalingRotor(
            composer.GetMultivector()
        );
    }
        

    /// <summary>
    /// Converts the operand to <c>XGaFloat64Multivector</c> (implicit conversion).
    /// </summary>
    /// <param name="rotor">The rotor.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator XGaFloat64Multivector(XGaFloat64ScalingRotor rotor)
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


    private XGaFloat64ScalingRotor(XGaFloat64Multivector mv)
        : base(mv.Processor)
    {
        Multivector = mv;
        MultivectorReverse = mv.Reverse();
    }

    private XGaFloat64ScalingRotor(XGaFloat64Multivector mv, XGaFloat64Multivector mvReverse)
        : base(mv.Processor)
    {
        Multivector = mv;
        MultivectorReverse = mvReverse;
    }

        
    /// <inheritdoc />
    public override bool IsValid()
    {
        // Make sure the storage and its reverse are correct
        if (!(Multivector.Reverse() - MultivectorReverse).IsNearZero())
            return false;

        // Make sure storage contains only terms of even grade
        if (!Multivector.IsEven())
            return false;

        // Make sure storage gp reverse(storage) == 1
        var gp = 
            Multivector.Gp(MultivectorReverse);

        // R R~ must be a scalar up to rounding
        return gp.GetPart((IndexSet id) => !id.IsEmptySet).IsNearZero();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double GetScalingFactor()
    {
        return Multivector.Sp(MultivectorReverse);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64ScalingRotor GetScalingRotorInverse()
    {
        return new XGaFloat64ScalingRotor(
            MultivectorReverse, 
            Multivector
        );
    }
        
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMap(XGaFloat64Vector mv)
    {
        return Multivector.Gp(mv).Gp(MultivectorReverse).GetVectorPart();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMap(XGaFloat64Bivector mv)
    {
        return Multivector.Gp(mv).Gp(MultivectorReverse).GetBivectorPart();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector mv)
    {
        return Multivector.Gp(mv).Gp(MultivectorReverse).GetHigherKVectorPart(mv.Grade);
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
}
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
/// Represents a rotor.
/// </summary>
public class XGaFloat64Rotor 
    : XGaFloat64RotorBase
{
    /// <summary>
    /// Creates the identity.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <returns>The identity.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Rotor CreateIdentity(XGaFloat64Processor metric)
    {
        return new XGaFloat64Rotor(
            metric.Scalar(1d)
        );
    }
        
    /// <summary>
    /// Creates the given operand.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <returns>The resulting rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64Rotor Create(XGaFloat64Multivector mv)
    {
        return new XGaFloat64Rotor(mv);
    }

    /// <summary>
    /// Creates the Euclidean pure rotor.
    /// </summary>
    /// <param name="sourceVector">The vector being mapped.</param>
    /// <param name="targetVector">The vector giving the target direction.</param>
    /// <returns>The Euclidean pure rotor.</returns>
    public static XGaFloat64Rotor CreateEuclideanPureRotor(XGaFloat64Vector sourceVector, XGaFloat64Vector targetVector)
    {
        var (cosHalfAngle, sinHalfAngle, unitPlane) =
            XGaFloat64RotorUtils.GetEuclideanRotationHalfAngleAndPlane(sourceVector, targetVector);

        if (sinHalfAngle == 0)
            return CreateIdentity(sourceVector.Processor);

        return new XGaFloat64Rotor(
            cosHalfAngle + unitPlane.Times(sinHalfAngle)
        );
    }

    /// <summary>
    /// Create a simple rotor from an angle and a blade
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <param name="rotationBlade">The 2-blade of the rotation plane.</param>
    /// <returns>The Euclidean pure rotor.</returns>
    public static XGaFloat64Rotor CreateEuclideanPureRotor(LinFloat64PolarAngle rotationAngle, XGaFloat64Bivector rotationBlade)
    {
        var (cosHalfAngle, sinHalfAngle) = 
            rotationAngle.HalfPolarAngle();

        // Normalize the blade: B / |B| with |B|^2 = -B.B for a Euclidean 2-blade
        var rotationBladeScalar =
            sinHalfAngle / (-rotationBlade.ESp(rotationBlade)).Sqrt();

        var rotorStorage =
            cosHalfAngle + rotationBladeScalar * rotationBlade;

        //rotor.IsSimpleRotor();

        return new XGaFloat64Rotor(rotorStorage);
    }

    /// <summary>
    /// Creates the Euclidean pure rotor.
    /// </summary>
    /// <param name="inputVector1">The first input vector.</param>
    /// <param name="inputVector2">The second input vector.</param>
    /// <param name="rotatedVector1">The first rotated vector.</param>
    /// <param name="rotatedVector2">The second rotated vector.</param>
    /// <returns>The Euclidean pure rotor.</returns>
    public static XGaFloat64Rotor CreateEuclideanPureRotor(XGaFloat64Vector inputVector1, XGaFloat64Vector inputVector2, XGaFloat64Vector rotatedVector1, XGaFloat64Vector rotatedVector2)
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

        return XGaFloat64PureRotorSequence.CreateFromOrthonormalEuclideanFrames(
            inputFrame, 
            rotatedFrame, 
            true
        ).GetFinalRotor();
    }
    
    /// <summary>
    /// Creates the Euclidean pure rotor.
    /// </summary>
    /// <param name="baseSpaceDimensions">The base space dimensions.</param>
    /// <param name="inputVector1">The first input vector.</param>
    /// <param name="inputVector2">The second input vector.</param>
    /// <param name="rotatedVector1">The first rotated vector.</param>
    /// <param name="rotatedVector2">The second rotated vector.</param>
    /// <returns>The Euclidean pure rotor.</returns>
    public static XGaFloat64Rotor CreateEuclideanPureRotor(int baseSpaceDimensions, XGaFloat64Vector inputVector1, XGaFloat64Vector inputVector2, XGaFloat64Vector rotatedVector1, XGaFloat64Vector rotatedVector2)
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

        return XGaFloat64PureRotorSequence.CreateFromEuclideanFrames(
            baseSpaceDimensions, 
            inputFrame, 
            rotatedFrame
        ).GetFinalRotor();
    }

    /// <summary>
    /// Construct a rotor in the e_i-e_j plane with the given angle where i is less than j
    /// See: Computational Methods in Engineering by S.P. Venkateshan and Prasanna Swaminathan
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <param name="i">The i.</param>
    /// <param name="j">The j.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The givens rotor.</returns>
    public static XGaFloat64Rotor CreateGivensRotor(XGaFloat64Processor processor, int i, int j, LinFloat64PolarAngle rotationAngle)
    {
        Debug.Assert(i >= 0 && j > i);

        var (cosHalfAngle, sinHalfAngle) = 
            rotationAngle.HalfPolarAngle();

        var bladeId = IndexSet.Pair(i, j);

        var composer = processor.CreateMultivectorComposer();

        composer.SetScalarTerm(cosHalfAngle);
        composer.SetTerm(bladeId, sinHalfAngle);

        return new XGaFloat64Rotor(
            composer.GetMultivector()
        );
    }
        

    /// <summary>
    /// Converts the operand to <c>XGaFloat64Multivector</c> (implicit conversion).
    /// </summary>
    /// <param name="rotor">The rotor.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator XGaFloat64Multivector(XGaFloat64Rotor rotor)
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


    private XGaFloat64Rotor(XGaFloat64Multivector mv)
        : base(mv.Processor)
    {
        Multivector = mv;
        MultivectorReverse = mv.Reverse();
    }

    private XGaFloat64Rotor(XGaFloat64Multivector mv, XGaFloat64Multivector mvReverse)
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

        // R R~ must equal 1 up to rounding, which can leave tiny
        // non-scalar terms, so compare the whole product instead of
        // requiring an exact scalar
        return (gp - 1).IsNearZero();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64Rotor GetRotorInverse()
    {
        return new XGaFloat64Rotor(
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
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double GetScalingFactor()
    {
        return 1d;
    }
}
using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Spaces.Conformal;

/// <summary>
/// Represents a conformal IPNS vector.
/// </summary>
public abstract class XGaFloat64ConformalIpnsVector :
    XGaFloat64ConformalBlade
{
    /// <summary>
    /// Gets a value indicating whether this object assume unit weight.
    /// </summary>
    protected bool AssumeUnitWeight { get; private set; }

    /// <inheritdoc />
    public override XGaFloat64KVector Blade 
        => Vector;

    /// <summary>
    /// Gets the vector.
    /// </summary>
    public XGaFloat64Vector Vector { get; }


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ConformalIpnsVector</c> type.
    /// </summary>
    /// <param name="space">The geometric space.</param>
    /// <param name="vector">The vector.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    protected XGaFloat64ConformalIpnsVector(XGaFloat64ConformalSpace space, XGaFloat64Vector vector)
        : base(space)
    {
        Debug.Assert(
            vector.VSpaceDimensions <= space.VSpaceDimensions
        );

        Vector = vector;
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ConformalIpnsVector</c> type.
    /// </summary>
    /// <param name="space">The geometric space.</param>
    /// <param name="vector">The vector.</param>
    /// <param name="assumeUnitWeight">The assume unit weight.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    protected XGaFloat64ConformalIpnsVector(XGaFloat64ConformalSpace space, XGaFloat64Vector vector, bool assumeUnitWeight)
        : base(space)
    {
        Debug.Assert(
            vector.VSpaceDimensions <= space.VSpaceDimensions
        );

        AssumeUnitWeight = assumeUnitWeight;
        Vector = vector;
    }


    /// <summary>
    /// Computes the square of the given operand.
    /// </summary>
    /// <returns>The resulting double.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double Square()
    {
        return Vector.SpSquared();
    }

    /// <summary>
    /// Returns the Euclidean part of the conformal vector (basis vectors 2, 3, ...)
    /// re-indexed to start at basis vector 0, without dividing by the weight.
    /// </summary>
    protected XGaFloat64Vector GetEuclideanPart()
    {
        // The indices are those of the Euclidean space, so its processor is needed
        var composer = XGaFloat64Processor.Euclidean.CreateVectorComposer();

        foreach (var (id, scalar) in Vector.IdScalarPairs)
            if (id.FirstIndex >= 2)
                composer.SetTerm(id.ShiftIndices(-2), scalar);

        return composer.GetVector();
    }

    /// <summary>
    /// Computes the weight.
    /// </summary>
    /// <returns>The resulting double.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double Weight()
    {
        return AssumeUnitWeight
            ? Processor.ScalarOne
            : -Space.InfinityBasisVector.Sp(Vector);
    }

    /// <summary>
    /// Gets the unit weight vector.
    /// </summary>
    /// <returns>The unit weight vector.</returns>
    public XGaFloat64Vector GetUnitWeightVector()
    {
        if (AssumeUnitWeight)
            return Vector;

        var weight = Weight();

        if (weight.IsZero())
            return Vector;

        if (!weight.IsOne()) 
            return Vector.Divide(weight);

        AssumeUnitWeight = true;

        return Vector;
    }

    /// <summary>
    /// Determines whether this object has unit weight.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool HasUnitWeight()
    {
        return AssumeUnitWeight || 
               (AssumeUnitWeight = (Weight() - 1d).IsZero());
    }
        
    /// <summary>
    /// Determines whether this object has zero weight.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool HasZeroWeight()
    {
        return !AssumeUnitWeight && 
               Weight().IsZero();
    }


    /// <summary>
    /// Gets the distance.
    /// </summary>
    /// <param name="positionVector">The Euclidean position.</param>
    /// <returns>The distance.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetDistance(XGaFloat64Vector positionVector)
    {
        var distance = 
            GetUnitWeightVector().Sp(
                Space.CreateIpnsPoint(positionVector).Vector
            );

        return HasZeroWeight()
            ? distance
            : -2d * distance;
    }

    /// <summary>
    /// Gets the distance.
    /// </summary>
    /// <param name="ipnsVector2">The second IPNS vector.</param>
    /// <returns>The distance.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetDistance(XGaFloat64ConformalIpnsVector ipnsVector2)
    {
        var distance =
            GetUnitWeightVector().Sp(ipnsVector2.GetUnitWeightVector());

        return HasZeroWeight() || ipnsVector2.HasZeroWeight()
            ? distance
            : -2d * distance;
    }
}
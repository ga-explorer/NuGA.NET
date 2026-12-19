using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Scaling;

/// <summary>
/// Represents a vector directional scaling.
/// </summary>
public sealed class LinFloat64VectorDirectionalScaling :
    LinFloat64DirectionalScalingLinearMap
{
    /// <summary>
    /// Creates a vector directional scaling.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="scalingVector">The scaling vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorDirectionalScaling Create(double scalingFactor, LinFloat64Vector scalingVector)
    {
        return new LinFloat64VectorDirectionalScaling(scalingFactor, scalingVector);
    }


    /// <inheritdoc />
    public override int VSpaceDimensions
        => ScalingVector.VSpaceDimensions;

    /// <inheritdoc />
    public override double ScalingFactor { get; }

    /// <inheritdoc />
    public override LinFloat64Vector ScalingVector { get; }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64VectorDirectionalScaling(double factor, LinFloat64Vector vector)
    {
        Debug.Assert(
            vector.IsNearUnit() &&
            factor.IsValid() &&
            factor.IsNotZero()
        );

        ScalingFactor = factor;
        ScalingVector = vector;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return
            ScalingVector.IsNearUnit() &&
            ScalingFactor.IsNotNaN() &&
            ScalingFactor.IsNotZero();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapBasisVector(int basisIndex)
    {
        var s = (ScalingFactor - 1d) * ScalingVector[basisIndex];

        return LinFloat64VectorComposer
            .Create()
            .SetVector(ScalingVector, s)
            .AddTerm(basisIndex, 1d)
            .GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapVector(LinFloat64Vector vector)
    {
        var s = (ScalingFactor - 1d) * Float64ArrayUtils.VectorDot(vector, ScalingVector);

        return LinFloat64VectorComposer
            .Create()
            .SetVector(vector)
            .AddVector(ScalingVector, s)
            .GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override ILinFloat64DirectionalScalingLinearMap GetDirectionalScalingInverse()
    {
        return GetVectorDirectionalScalingInverse();
    }

    /// <summary>
    /// Gets the vector directional scaling inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScaling GetVectorDirectionalScalingInverse()
    {
        return new LinFloat64VectorDirectionalScaling(
            1d / ScalingFactor,
            ScalingVector
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64VectorDirectionalScaling ToVectorDirectionalScaling()
    {
        return this;
    }
}
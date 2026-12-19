using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Scaling;

/// <summary>
/// Represents a vector directional scaling 3-D.
/// </summary>
public sealed class LinFloat64VectorDirectionalScaling3D :
    LinFloat64DirectionalScalingLinearMap3D
{
    /// <summary>
    /// Creates a vector directional scaling 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="scalingVector">The scaling vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorDirectionalScaling3D Create(double scalingFactor, ILinFloat64Vector3D scalingVector)
    {
        // The scaling direction must be a unit vector; normalize the given one.
        return new LinFloat64VectorDirectionalScaling3D(scalingFactor, scalingVector.ToUnitLinVector3D());
    }


    /// <inheritdoc />
    public override double ScalingFactor { get; }

    /// <inheritdoc />
    public override LinFloat64Vector3D ScalingVector { get; }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64VectorDirectionalScaling3D(double factor, LinFloat64Vector3D vector)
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
    public override LinFloat64Vector3D MapBasisVector(int basisIndex)
    {
        var s = (ScalingFactor - 1d) * ScalingVector[basisIndex];

        return LinFloat64Vector3DComposer
            .Create()
            .SetVector(ScalingVector, s)
            .AddTerm(basisIndex, 1d)
            .GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector3D MapVector(LinFloat64Vector3D vector)
    {
        var s = (ScalingFactor - 1d) * vector.VectorDot(ScalingVector);

        return LinFloat64Vector3DComposer
            .Create()
            .SetVector(vector)
            .AddVector(ScalingVector, s)
            .GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override ILinFloat64DirectionalScalingLinearMap3D GetDirectionalScalingInverse()
    {
        return GetVectorDirectionalScalingInverse();
    }

    /// <summary>
    /// Gets the vector directional scaling inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScaling3D GetVectorDirectionalScalingInverse()
    {
        return new LinFloat64VectorDirectionalScaling3D(
            1d / ScalingFactor,
            ScalingVector
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64VectorDirectionalScaling3D ToVectorDirectionalScaling()
    {
        return this;
    }
}
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Reflection;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Rotation;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Scaling;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;

namespace NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;

/// <summary>
/// Represents an identity linear map.
/// </summary>
public sealed class LinFloat64IdentityLinearMap :
    LinFloat64SimpleRotation,
    ILinFloat64DirectionalScalingLinearMap
{
    /// <summary>
    /// Creates an identity linear map.
    /// </summary>
    /// <param name="dimensions">The dimension of the space.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64IdentityLinearMap Create(int dimensions)
    {
        return new LinFloat64IdentityLinearMap(dimensions);
    }


    /// <inheritdoc />
    public override int VSpaceDimensions { get; }

    /// <summary>
    /// Gets the scaling factor.
    /// </summary>
    public double ScalingFactor
        => 1d;

    /// <summary>
    /// Gets the scaling vector.
    /// </summary>
    public LinFloat64Vector ScalingVector { get; }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64IdentityLinearMap(int dimensions)
    {
        if (dimensions < 1)
            throw new ArgumentOutOfRangeException(nameof(dimensions));

        VSpaceDimensions = dimensions;
        ScalingVector = 0.ToLinVector();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return true;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsIdentity()
    {
        return true;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsNearIdentity(double tolerance = 1e-12d)
    {
        return true;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapBasisVector(int axisIndex)
    {
        return axisIndex.ToLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapVector(LinFloat64Vector x)
    {
        return x;
    }

    /// <inheritdoc />
    public override LinFloat64HyperPlaneNormalReflectionSequence ToHyperPlaneReflectionSequence()
    {
        // The identity is the composition of zero reflections
        return LinFloat64HyperPlaneNormalReflectionSequence.Create(VSpaceDimensions);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64SimpleRotation GetInverseSimpleRotation()
    {
        return this;
    }

    /// <summary>
    /// Gets the directional scaling inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64DirectionalScalingLinearMap GetDirectionalScalingInverse()
    {
        return this;
    }

    /// <summary>
    /// Converts this object to a vector directional scaling.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScaling ToVectorDirectionalScaling()
    {
        return LinFloat64VectorDirectionalScaling.Create(
            1d,
            0.ToLinVector()
        );
    }
}
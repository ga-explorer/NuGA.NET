using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Scaling;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Reflection;

/// <summary>
/// Represents a hyper plane axis reflection 4-D.
/// </summary>
public sealed class LinFloat64HyperPlaneAxisReflection4D :
    LinFloat64ReflectionBase4D,
    ILinFloat64HyperPlaneNormalReflectionLinearMap4D
{
    /// <summary>
    /// Creates a hyper plane axis reflection 4-D.
    /// </summary>
    /// <param name="axisIndex">The axis index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64HyperPlaneAxisReflection4D Create(int axisIndex)
    {
        return new LinFloat64HyperPlaneAxisReflection4D(axisIndex);
    }

    /// <summary>
    /// Creates a hyper plane axis reflection 4-D.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64HyperPlaneAxisReflection4D Create(LinBasisVector axis)
    {
        return new LinFloat64HyperPlaneAxisReflection4D(axis.Index);
    }


    /// <summary>
    /// Gets the reflection normal axis.
    /// </summary>
    public LinBasisVector ReflectionNormalAxis { get; }

    /// <summary>
    /// Gets the reflection normal axis index.
    /// </summary>
    public int ReflectionNormalAxisIndex { get; }

    /// <summary>
    /// Gets the reflection normal.
    /// </summary>
    public LinFloat64Vector4D ReflectionNormal
        => ReflectionNormalAxis.ToLinVector4D();

    /// <inheritdoc />
    public override bool SwapsHandedness
        => true;

    /// <summary>
    /// Gets the scaling factor.
    /// </summary>
    public double ScalingFactor
        => -1d;

    /// <summary>
    /// Gets the scaling vector.
    /// </summary>
    public LinFloat64Vector4D ScalingVector
        => ReflectionNormalAxis.ToLinVector4D();


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64HyperPlaneAxisReflection4D(int basisIndex)
    {
        ReflectionNormalAxis = basisIndex switch
        {
            0 => LinBasisVector.Px,
            1 => LinBasisVector.Py,
            2 => LinBasisVector.Pz,
            3 => LinBasisVector.Pw,
            _ => throw new IndexOutOfRangeException()
        };

        ReflectionNormalAxisIndex = basisIndex;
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
        return false;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        return false;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapBasisVector(int basisIndex)
    {
        Debug.Assert(basisIndex >= 0);

        return LinFloat64Vector4DComposer
            .Create()
            .SetTerm(
                basisIndex,
                ReflectionNormalAxisIndex == basisIndex ? -1d : 1d
            ).GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector)
    {
        var composer =
            LinFloat64Vector4DComposer
                .Create()
                .SetVector(vector);

        composer[ReflectionNormalAxisIndex] *= -1d;

        return composer.GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64ReflectionBase4D GetReflectionLinearMapInverse()
    {
        return this;
    }

    /// <summary>
    /// Gets the hyper plane axis reflection inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64HyperPlaneAxisReflection4D GetHyperPlaneAxisReflectionInverse()
    {
        return this;
    }

    /// <summary>
    /// Gets the hyper plane normal reflection linear map inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64HyperPlaneNormalReflectionLinearMap4D GetHyperPlaneNormalReflectionLinearMapInverse()
    {
        return this;
    }

    /// <summary>
    /// Converts this object to a hyper plane normal reflection.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64HyperPlaneNormalReflection4D ToHyperPlaneNormalReflection()
    {
        return LinFloat64HyperPlaneNormalReflection4D.Create(ReflectionNormal);
    }

    /// <summary>
    /// Gets the directional scaling inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64DirectionalScalingLinearMap4D GetDirectionalScalingInverse()
    {
        return this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64HyperPlaneNormalReflectionSequence4D ToHyperPlaneReflectionSequence()
    {
        return LinFloat64HyperPlaneNormalReflectionSequence4D.Create(this);
    }

    /// <summary>
    /// Converts this object to a vector directional scaling.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScaling4D ToVectorDirectionalScaling()
    {
        return LinFloat64VectorDirectionalScaling4D.Create(
            -1d,
            ReflectionNormal
        );
    }
}
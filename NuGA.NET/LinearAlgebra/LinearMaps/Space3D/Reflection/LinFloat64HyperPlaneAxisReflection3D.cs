using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Scaling;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Reflection;

/// <summary>
/// Represents a hyper plane axis reflection 3-D.
/// </summary>
public sealed class LinFloat64HyperPlaneAxisReflection3D :
    LinFloat64ReflectionBase3D,
    ILinFloat64HyperPlaneNormalReflectionLinearMap3D
{
    /// <summary>
    /// Creates a hyper plane axis reflection 3-D.
    /// </summary>
    /// <param name="axisIndex">The axis index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64HyperPlaneAxisReflection3D Create(int axisIndex)
    {
        return new LinFloat64HyperPlaneAxisReflection3D(axisIndex);
    }

    /// <summary>
    /// Creates a hyper plane axis reflection 3-D.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64HyperPlaneAxisReflection3D Create(LinBasisVector axis)
    {
        return new LinFloat64HyperPlaneAxisReflection3D(axis.Index
        );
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
    public LinFloat64Vector3D ReflectionNormal
        => ReflectionNormalAxis.ToLinVector3D();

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
    public LinFloat64Vector3D ScalingVector
        => ReflectionNormalAxis.ToLinVector3D();


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64HyperPlaneAxisReflection3D(int basisIndex)
    {
        ReflectionNormalAxis = basisIndex switch
        {
            0 => LinBasisVector.Px,
            1 => LinBasisVector.Py,
            2 => LinBasisVector.Pz,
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
    public override LinFloat64Vector3D MapBasisVector(int basisIndex)
    {
        Debug.Assert(basisIndex >= 0);

        return LinFloat64Vector3DComposer
            .Create()
            .SetTerm(
                basisIndex,
                ReflectionNormalAxisIndex == basisIndex ? -1d : 1d
            ).GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector3D MapVector(LinFloat64Vector3D vector)
    {
        var composer =
            LinFloat64Vector3DComposer
                .Create()
                .SetVector(vector);

        composer[ReflectionNormalAxisIndex] *= -1d;

        return composer.GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64ReflectionBase3D GetReflectionLinearMapInverse()
    {
        return this;
    }

    /// <summary>
    /// Gets the hyper plane axis reflection inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64HyperPlaneAxisReflection3D GetHyperPlaneAxisReflectionInverse()
    {
        return this;
    }

    /// <summary>
    /// Gets the hyper plane normal reflection linear map inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64HyperPlaneNormalReflectionLinearMap3D GetHyperPlaneNormalReflectionLinearMapInverse()
    {
        return this;
    }

    /// <summary>
    /// Converts this object to a hyper plane normal reflection.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64HyperPlaneNormalReflection3D ToHyperPlaneNormalReflection()
    {
        return LinFloat64HyperPlaneNormalReflection3D.Create(ReflectionNormal);
    }

    /// <summary>
    /// Gets the directional scaling inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64DirectionalScalingLinearMap3D GetDirectionalScalingInverse()
    {
        return this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64HyperPlaneNormalReflectionSequence3D ToHyperPlaneReflectionSequence()
    {
        return LinFloat64HyperPlaneNormalReflectionSequence3D.Create(this);
    }

    /// <summary>
    /// Converts this object to a vector directional scaling.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScaling3D ToVectorDirectionalScaling()
    {
        return LinFloat64VectorDirectionalScaling3D.Create(
            -1d,
            ReflectionNormal
        );
    }
}
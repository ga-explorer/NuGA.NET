using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Scaling;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Reflection;

/// <summary>
/// Represents a hyper plane normal reflection 4-D.
/// </summary>
public sealed class LinFloat64HyperPlaneNormalReflection4D :
    LinFloat64ReflectionBase4D,
    ILinFloat64HyperPlaneNormalReflectionLinearMap4D
{
    /// <summary>
    /// Creates a hyper plane normal reflection 4-D.
    /// </summary>
    /// <param name="reflectionNormalX">The reflection normal x.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64HyperPlaneNormalReflection4D Create(double reflectionNormalX)
    {
        return new LinFloat64HyperPlaneNormalReflection4D(
            LinFloat64Vector4D.Create(reflectionNormalX, 0, 0, 0)
        );
    }

    /// <summary>
    /// Creates a hyper plane normal reflection 4-D.
    /// </summary>
    /// <param name="reflectionNormalX">The reflection normal x.</param>
    /// <param name="reflectionNormalY">The reflection normal y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64HyperPlaneNormalReflection4D Create(double reflectionNormalX, double reflectionNormalY)
    {
        return new LinFloat64HyperPlaneNormalReflection4D(
            LinFloat64Vector4D.Create(reflectionNormalX, reflectionNormalY, 0, 0)
        );
    }

    /// <summary>
    /// Creates a hyper plane normal reflection 4-D.
    /// </summary>
    /// <param name="reflectionNormalX">The reflection normal x.</param>
    /// <param name="reflectionNormalY">The reflection normal y.</param>
    /// <param name="reflectionNormalZ">The reflection normal z.</param>
    /// <param name="reflectionNormalW">The reflection normal w.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64HyperPlaneNormalReflection4D Create(double reflectionNormalX, double reflectionNormalY, double reflectionNormalZ, double reflectionNormalW)
    {
        return new LinFloat64HyperPlaneNormalReflection4D(
            LinFloat64Vector4D.Create(reflectionNormalX, reflectionNormalY, reflectionNormalZ, reflectionNormalW)
        );
    }

    /// <summary>
    /// Creates a hyper plane normal reflection 4-D.
    /// </summary>
    /// <param name="reflectionNormal">The reflection normal.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64HyperPlaneNormalReflection4D Create(ILinFloat64Vector4D reflectionNormal)
    {
        return new LinFloat64HyperPlaneNormalReflection4D(
            reflectionNormal.ToLinVector4D()
        );
    }


    /// <inheritdoc />
    public LinFloat64Vector4D ReflectionNormal { get; }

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
        => ReflectionNormal;


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64HyperPlaneNormalReflection4D(LinFloat64Vector4D vector)
    {
        // Public factories accept any non-zero normal; normalize it so that x ↦ x − 2(x·n)n
        // is an exact reflection (with a non-unit n the map would silently be wrong).
        if (vector.IsNearZero())
            throw new ArgumentException("The reflection normal must be non-zero.", nameof(vector));

        ReflectionNormal = vector.IsNearUnit() ? vector : vector.ToUnitLinVector4D();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return ReflectionNormal.IsValid();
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

        var s = -2d * ReflectionNormal[basisIndex];

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(ReflectionNormal, s)
            .AddTerm(basisIndex, 1d)
            .GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector)
    {
        var s = -2d * vector.VectorDot(ReflectionNormal);

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(vector)
            .AddVector(ReflectionNormal, s)
            .GetVector();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64ReflectionBase4D GetReflectionLinearMapInverse()
    {
        return this;
    }

    /// <summary>
    /// Gets the hyper plane normal reflection inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64HyperPlaneNormalReflection4D GetHyperPlaneNormalReflectionInverse()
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
        return this;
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
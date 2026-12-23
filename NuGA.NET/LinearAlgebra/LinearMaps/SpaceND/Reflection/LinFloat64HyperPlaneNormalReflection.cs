using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Scaling;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Reflection;

/// <summary>
/// Represents a hyper plane normal reflection.
/// </summary>
public sealed class LinFloat64HyperPlaneNormalReflection :
    LinFloat64ReflectionBase,
    ILinFloat64HyperPlaneNormalReflectionLinearMap
{
    /// <summary>
    /// Creates a hyper plane normal reflection.
    /// </summary>
    /// <param name="reflectionNormal">The reflection normal.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64HyperPlaneNormalReflection Create(params double[] reflectionNormal)
    {
        return Create(reflectionNormal.ToLinVector());
    }

    /// <summary>
    /// Creates a hyper plane normal reflection.
    /// </summary>
    /// <param name="reflectionNormal">The reflection normal.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64HyperPlaneNormalReflection Create(LinFloat64Vector reflectionNormal)
    {
        // The mapping formula x - 2 (x.u) u assumes a unit reflection normal;
        // normalize here so a non-unit input cannot silently produce a
        // non-orthogonal map in Release builds (was only a Debug.Assert)
        var u = reflectionNormal.ToUnitLinVector();

        if (u.IsZero)
            throw new ArgumentException("Reflection normal must be a non-zero vector", nameof(reflectionNormal));

        return new LinFloat64HyperPlaneNormalReflection(u);
    }


    /// <inheritdoc />
    public LinFloat64Vector ReflectionNormal { get; }

    /// <inheritdoc />
    public override int VSpaceDimensions
        => ReflectionNormal.VSpaceDimensions;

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
    public LinFloat64Vector ScalingVector
        => ReflectionNormal;


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64HyperPlaneNormalReflection(LinFloat64Vector vector)
    {
        Debug.Assert(vector.IsNearUnit());

        ReflectionNormal = vector;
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
    public override LinFloat64Vector MapBasisVector(int basisIndex)
    {
        Debug.Assert(basisIndex >= 0);

        var s = -2d * ReflectionNormal[basisIndex];

        return LinFloat64VectorComposer
            .Create()
            .SetVector(ReflectionNormal, s)
            .AddTerm(basisIndex, 1d)
            .GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapVector(LinFloat64Vector vector)
    {
        var s = -2d * Float64ArrayUtils.VectorDot(vector, ReflectionNormal);

        return LinFloat64VectorComposer
            .Create()
            .SetVector(vector)
            .AddVector(ReflectionNormal, s)
            .GetLinVector();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64ReflectionBase GetReflectionLinearMapInverse()
    {
        return this;
    }

    /// <summary>
    /// Gets the hyper plane normal reflection inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64HyperPlaneNormalReflection GetHyperPlaneNormalReflectionInverse()
    {
        return this;
    }

    /// <summary>
    /// Gets the hyper plane normal reflection linear map inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64HyperPlaneNormalReflectionLinearMap GetHyperPlaneNormalReflectionLinearMapInverse()
    {
        return this;
    }

    /// <summary>
    /// Converts this object to a hyper plane normal reflection.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64HyperPlaneNormalReflection ToHyperPlaneNormalReflection()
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

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64HyperPlaneNormalReflectionSequence ToHyperPlaneReflectionSequence()
    {
        return LinFloat64HyperPlaneNormalReflectionSequence.Create(this);
    }

    /// <summary>
    /// Converts this object to a vector directional scaling.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScaling ToVectorDirectionalScaling()
    {
        return LinFloat64VectorDirectionalScaling.Create(
            -1d,
            ReflectionNormal
        );
    }
}
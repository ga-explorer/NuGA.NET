using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Scaling;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Reflection;

/// <summary>
/// Represents a hyper plane axis reflection.
/// </summary>
public sealed class LinFloat64HyperPlaneAxisReflection :
    LinFloat64ReflectionBase,
    ILinFloat64HyperPlaneNormalReflectionLinearMap
{
    /// <summary>
    /// Creates a hyper plane axis reflection.
    /// </summary>
    /// <param name="dimensions">The dimensions.</param>
    /// <param name="axisIndex">The axis index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64HyperPlaneAxisReflection Create(int dimensions, int axisIndex)
    {
        return new LinFloat64HyperPlaneAxisReflection(dimensions, axisIndex);
    }

    /// <summary>
    /// Creates a hyper plane axis reflection.
    /// </summary>
    /// <param name="dimensions">The dimensions.</param>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64HyperPlaneAxisReflection Create(int dimensions, LinBasisVector axis)
    {
        return new LinFloat64HyperPlaneAxisReflection(
            dimensions,
            axis.Index
        );
    }


    /// <summary>
    /// Gets the reflection normal axis.
    /// </summary>
    public LinBasisVector ReflectionNormalAxis { get; }

    /// <summary>
    /// Gets the reflection normal.
    /// </summary>
    public LinFloat64Vector ReflectionNormal
        => ReflectionNormalAxis.ToLinVector();

    /// <inheritdoc />
    public override int VSpaceDimensions { get; }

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
        => ReflectionNormalAxis.ToLinVector();


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64HyperPlaneAxisReflection(int dimensions, int basisIndex)
    {
        VSpaceDimensions = dimensions;
        ReflectionNormalAxis = LinBasisVector.Positive(basisIndex);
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
    public override LinFloat64Vector MapBasisVector(int basisIndex)
    {
        Debug.Assert(basisIndex >= 0);

        return LinFloat64VectorComposer
            .Create()
            .SetTerm(
                basisIndex,
                ReflectionNormalAxis.Index == basisIndex
                    ? -1d : 1d
            ).GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapVector(LinFloat64Vector vector)
    {
        var composer =
            LinFloat64VectorComposer
                .Create()
                .SetVector(vector);

        composer[ReflectionNormalAxis.Index] *= -1d;

        return composer.GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64ReflectionBase GetReflectionLinearMapInverse()
    {
        return this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override Matrix<double> ToMatrix(int rowCount, int colCount)
    {
        return ToArray(rowCount, colCount);
    }

    /// <inheritdoc />
    public override Matrix<double> ToArray(int rowCount, int colCount)
    {
        var array = new double[rowCount, colCount];

        for (var j = 0; j < colCount; j++)
            array[j, j] = 1d;

        var i = ReflectionNormalAxis.Index;
        array[i, i] = -1d;

        return array.ToMathNetDenseMatrix();
    }

    /// <summary>
    /// Gets the hyper plane axis reflection inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64HyperPlaneAxisReflection GetHyperPlaneAxisReflectionInverse()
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
        return LinFloat64HyperPlaneNormalReflection.Create(ReflectionNormal);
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
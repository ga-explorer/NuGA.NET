using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Scaling;

/// <summary>
/// Represents an axis directional scaling 4-D.
/// </summary>
public sealed class LinFloat64AxisDirectionalScaling4D :
    LinFloat64DirectionalScalingLinearMap4D
{
    /// <summary>
    /// Creates an axis directional scaling 4-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="scalingBasisIndex">The scaling basis index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64AxisDirectionalScaling4D Create(double scalingFactor, int scalingBasisIndex)
    {
        return new LinFloat64AxisDirectionalScaling4D(
            scalingFactor,
            scalingBasisIndex
        );
    }

    /// <summary>
    /// Creates an axis directional scaling 4-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="scalingAxis">The scaling axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64AxisDirectionalScaling4D Create(double scalingFactor, LinBasisVector scalingAxis)
    {
        return new LinFloat64AxisDirectionalScaling4D(
            scalingFactor,
            scalingAxis.Index
        );
    }


    /// <inheritdoc />
    public override double ScalingFactor { get; }

    /// <inheritdoc />
    public LinBasisVector ScalingAxis { get; }

    /// <inheritdoc />
    public override LinFloat64Vector4D ScalingVector
        => ScalingAxis.ToLinVector4D();


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64AxisDirectionalScaling4D"/> type.
    /// </summary>
    /// <param name="factor">The factor.</param>
    /// <param name="basisIndex">The basis index.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64AxisDirectionalScaling4D(double factor, int basisIndex)
    {
        Debug.Assert(
            factor.IsNotZero()
        );

        ScalingFactor = factor;
        ScalingAxis = basisIndex.ToAxis4D();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return
            ScalingVector.IsNearUnit() &&
            ScalingFactor.IsNotZero();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex >= 0
        );

        var composer = new LinFloat64Vector4DComposer();

        composer.SetTerm(basisIndex, 1d);

        if (basisIndex == ScalingAxis.Index)
            composer.AddTerm(basisIndex, ScalingFactor - 1d);

        return composer.GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector)
    {
        return new LinFloat64Vector4DComposer()
            .SetVector(vector)
            .AddTerm(
                ScalingAxis.Index,
                (ScalingFactor - 1d) * vector.GetItem(ScalingAxis.Index)
            ).GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override ILinFloat64DirectionalScalingLinearMap4D GetDirectionalScalingInverse()
    {
        return GetAxisScalingInverse();
    }

    /// <summary>
    /// Gets the axis scaling inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64AxisDirectionalScaling4D GetAxisScalingInverse()
    {
        return new LinFloat64AxisDirectionalScaling4D(
            1d / ScalingFactor,
            ScalingAxis.Index
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64VectorDirectionalScaling4D ToVectorDirectionalScaling()
    {
        return LinFloat64VectorDirectionalScaling4D.Create(
            1d,
            ScalingVector
        );
    }
}
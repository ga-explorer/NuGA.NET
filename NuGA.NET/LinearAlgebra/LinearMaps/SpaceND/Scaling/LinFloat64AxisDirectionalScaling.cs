using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Scaling;

/// <summary>
/// Represents an axis directional scaling.
/// </summary>
public sealed class LinFloat64AxisDirectionalScaling :
    LinFloat64DirectionalScalingLinearMap
{
    /// <summary>
    /// Creates an axis directional scaling.
    /// </summary>
    /// <param name="dimensions">The dimensions.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="scalingBasisIndex">The scaling basis index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64AxisDirectionalScaling Create(int dimensions, double scalingFactor, int scalingBasisIndex)
    {
        return new LinFloat64AxisDirectionalScaling(
            scalingFactor,
            dimensions,
            scalingBasisIndex
        );
    }

    /// <summary>
    /// Creates an axis directional scaling.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="dimensions">The dimensions.</param>
    /// <param name="scalingAxis">The scaling axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64AxisDirectionalScaling Create(double scalingFactor, int dimensions, LinBasisVector scalingAxis)
    {
        return new LinFloat64AxisDirectionalScaling(
            scalingFactor,
            dimensions,
            scalingAxis.Index
        );
    }


    /// <inheritdoc />
    public override double ScalingFactor { get; }

    /// <inheritdoc />
    public LinBasisVector ScalingAxis { get; }

    /// <inheritdoc />
    public override int VSpaceDimensions { get; }

    /// <inheritdoc />
    public override LinFloat64Vector ScalingVector
        => ScalingAxis.ToLinVector();


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64AxisDirectionalScaling"/> type.
    /// </summary>
    /// <param name="factor">The factor.</param>
    /// <param name="dimensions">The dimensions.</param>
    /// <param name="basisIndex">The basis index.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64AxisDirectionalScaling(double factor, int dimensions, int basisIndex)
    {
        Debug.Assert(
            factor.IsNotZero()
        );

        VSpaceDimensions = dimensions;
        ScalingFactor = factor;
        ScalingAxis = LinBasisVector.Positive(basisIndex);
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
    public override LinFloat64Vector MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex >= 0
        );

        var composer = LinFloat64VectorComposer.Create();

        composer.SetTerm(basisIndex, 1d);

        if (basisIndex == ScalingAxis.Index)
            composer.AddTerm(basisIndex, ScalingFactor - 1d);

        return composer.GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapVector(LinFloat64Vector vector)
    {
        return LinFloat64VectorComposer.Create()
            .SetVector(vector)
            .AddTerm(
                ScalingAxis.Index,
                (ScalingFactor - 1d) * vector[ScalingAxis.Index]
            ).GetLinVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override ILinFloat64DirectionalScalingLinearMap GetDirectionalScalingInverse()
    {
        return GetAxisScalingInverse();
    }

    /// <summary>
    /// Gets the axis scaling inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64AxisDirectionalScaling GetAxisScalingInverse()
    {
        return new LinFloat64AxisDirectionalScaling(
            1d / ScalingFactor,
            VSpaceDimensions,
            ScalingAxis.Index
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64VectorDirectionalScaling ToVectorDirectionalScaling()
    {
        return LinFloat64VectorDirectionalScaling.Create(
            1d,
            ScalingVector
        );
    }
}
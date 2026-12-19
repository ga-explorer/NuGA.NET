using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Scaling;

/// <summary>
/// Represents an axis directional scaling 3-D.
/// </summary>
public sealed class LinFloat64AxisDirectionalScaling3D :
    LinFloat64DirectionalScalingLinearMap3D
{
    /// <summary>
    /// Creates an axis directional scaling 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="scalingBasisIndex">The scaling basis index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64AxisDirectionalScaling3D Create(double scalingFactor, int scalingBasisIndex)
    {
        return new LinFloat64AxisDirectionalScaling3D(
            scalingFactor,
            scalingBasisIndex
        );
    }

    /// <summary>
    /// Creates an axis directional scaling 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="scalingAxis">The scaling axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64AxisDirectionalScaling3D Create(double scalingFactor, LinBasisVector scalingAxis)
    {
        return new LinFloat64AxisDirectionalScaling3D(
            scalingFactor,
            scalingAxis.Index
        );
    }


    /// <inheritdoc />
    public override double ScalingFactor { get; }

    /// <inheritdoc />
    public LinBasisVector ScalingAxis { get; }

    /// <inheritdoc />
    public override LinFloat64Vector3D ScalingVector
        => ScalingAxis.ToLinVector3D();


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64AxisDirectionalScaling3D"/> type.
    /// </summary>
    /// <param name="factor">The factor.</param>
    /// <param name="basisIndex">The basis index.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64AxisDirectionalScaling3D(double factor, int basisIndex)
    {
        Debug.Assert(
            factor.IsNotZero()
        );

        ScalingFactor = factor;
        ScalingAxis = basisIndex.ToAxis3D();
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
    public override LinFloat64Vector3D MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex >= 0
        );

        var composer = LinFloat64Vector3DComposer.Create();

        composer.SetTerm(basisIndex, 1d);

        if (basisIndex == ScalingAxis.Index)
            composer.AddTerm(basisIndex, ScalingFactor - 1d);

        return composer.GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector3D MapVector(LinFloat64Vector3D vector)
    {
        return LinFloat64Vector3DComposer.Create()
            .SetVector(vector)
            .AddTerm(
                ScalingAxis.Index,
                (ScalingFactor - 1d) * vector.GetItem(ScalingAxis.Index)
            ).GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override ILinFloat64DirectionalScalingLinearMap3D GetDirectionalScalingInverse()
    {
        return GetAxisScalingInverse();
    }

    /// <summary>
    /// Gets the axis scaling inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64AxisDirectionalScaling3D GetAxisScalingInverse()
    {
        return new LinFloat64AxisDirectionalScaling3D(
            1d / ScalingFactor,
            ScalingAxis.Index
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64VectorDirectionalScaling3D ToVectorDirectionalScaling()
    {
        return LinFloat64VectorDirectionalScaling3D.Create(
            1d,
            ScalingVector
        );
    }
}
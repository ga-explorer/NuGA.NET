using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Rotation;

/// <summary>
/// Represents an axis to axis rotation 4-D.
/// </summary>
public sealed class LinFloat64AxisToAxisRotation4D :
    LinFloat64VectorToVectorRotationBase4D
{
    /// <inheritdoc />
    public LinBasisVector SourceAxis { get; }

    /// <inheritdoc />
    public LinBasisVector TargetAxis { get; }

    /// <inheritdoc />
    public override LinFloat64Vector4D SourceVector { get; }

    /// <inheritdoc />
    public override LinFloat64Vector4D TargetOrthogonalVector
        => TargetVector;

    /// <inheritdoc />
    public override LinFloat64Vector4D TargetVector { get; }

    /// <inheritdoc />
    public override double AngleCos
        => 0;

    /// <inheritdoc />
    public override LinFloat64PolarAngle Angle
        => LinFloat64PolarAngle.Angle90;


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64AxisToAxisRotation4D"/> type.
    /// </summary>
    /// <param name="uAxisIndex">The u axis index.</param>
    /// <param name="uAxisNegative">The u axis negative.</param>
    /// <param name="vAxisIndex">The v axis index.</param>
    /// <param name="vAxisNegative">The v axis negative.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64AxisToAxisRotation4D(int uAxisIndex, bool uAxisNegative, int vAxisIndex, bool vAxisNegative)
    {
        Debug.Assert(
            uAxisIndex != vAxisIndex
        );

        SourceAxis = uAxisIndex.ToAxis4D(uAxisNegative);
        TargetAxis = vAxisIndex.ToAxis4D(vAxisNegative);

        SourceVector = SourceAxis.ToLinVector4D();
        TargetVector = TargetAxis.ToLinVector4D();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return SourceAxis.Index != TargetAxis.Index;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsIdentity()
    {
        return SourceAxis.Index == TargetAxis.Index &&
               SourceAxis.IsNegative == TargetAxis.IsNegative;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsNearIdentity(double tolerance = 1e-12d)
    {
        return SourceAxis.Index == TargetAxis.Index &&
               SourceAxis.IsNegative == TargetAxis.IsNegative;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D ProjectOnRotationPlane(LinFloat64Vector4D vector)
    {
        return LinFloat64Vector4DComposer
            .Create()
            .SetTerm(SourceAxis.Index, vector[SourceAxis.Index])
            .SetTerm(TargetAxis.Index, vector[TargetAxis.Index])
            .GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapBasisVector(int basisIndex)
    {
        var s = basisIndex == SourceAxis.Index ? SourceAxis.IsNegative ? -1d : 1d : 0d;
        var r = basisIndex == TargetAxis.Index ? TargetAxis.IsNegative ? -1d : 1d : 0d;
        var rsPlus = r + s;
        var rsMinus = r - s;

        return LinFloat64Vector4DComposer
            .Create()
            .SetTerm(basisIndex, 1d)
            .SubtractTerm(
                SourceAxis.Index,
                SourceAxis.IsNegative ? -rsPlus : rsPlus
            ).SubtractTerm(
                TargetAxis.Index,
                TargetAxis.IsNegative ? -rsMinus : rsMinus
            ).GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector)
    {
        var r = TargetAxis.IsNegative
            ? -vector.GetItem(TargetAxis.Index)
            : vector.GetItem(TargetAxis.Index);

        var s = SourceAxis.IsNegative
            ? -vector.GetItem(SourceAxis.Index)
            : vector.GetItem(SourceAxis.Index);

        var rsPlus = r + s;
        var rsMinus = r - s;

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(vector)
            .SubtractTerm(
                SourceAxis.Index,
                SourceAxis.IsNegative ? -rsPlus : rsPlus
            ).SubtractTerm(
                TargetAxis.Index,
                TargetAxis.IsNegative ? -rsMinus : rsMinus
            ).GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVectorProjection(LinFloat64Vector4D vector)
    {
        var r = TargetAxis.IsNegative
            ? -vector[TargetAxis.Index]
            : vector[TargetAxis.Index];

        var s = SourceAxis.IsNegative
            ? -vector[SourceAxis.Index]
            : vector[SourceAxis.Index];

        return LinFloat64Vector4DComposer
            .Create()
            .SetTerm(
                SourceAxis.Index,
                SourceAxis.IsNegative ? r : -r
            ).SetTerm(
                TargetAxis.Index,
                TargetAxis.IsNegative ? -s : s
            ).GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64SimpleRotationBase4D GetSimpleVectorRotationInverse()
    {
        return new LinFloat64AxisToAxisRotation4D(
            TargetAxis.Index,
            TargetAxis.IsNegative,
            SourceAxis.Index,
            SourceAxis.IsNegative
        );
    }
}
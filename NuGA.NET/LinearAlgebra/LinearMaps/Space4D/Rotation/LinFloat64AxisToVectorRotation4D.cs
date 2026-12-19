using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Rotation;

/// <summary>
/// Represents an axis to vector rotation 4-D.
/// </summary>
public sealed class LinFloat64AxisToVectorRotation4D :
    LinFloat64VectorToVectorRotationBase4D
{
    /// <inheritdoc />
    public LinBasisVector SourceAxis { get; }

    /// <inheritdoc />
    public override LinFloat64Vector4D SourceVector { get; }

    /// <inheritdoc />
    public override LinFloat64Vector4D TargetOrthogonalVector { get; }

    /// <inheritdoc />
    public override LinFloat64Vector4D TargetVector { get; }

    /// <inheritdoc />
    public override double AngleCos { get; }

    /// <inheritdoc />
    public override LinFloat64PolarAngle Angle
        => AngleCos.ArcCos().RadiansToPolarAngle();


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64AxisToVectorRotation4D"/> type.
    /// </summary>
    /// <param name="uAxisIndex">The u axis index.</param>
    /// <param name="uAxisNegative">The u axis negative.</param>
    /// <param name="v">The v.</param>
    public LinFloat64AxisToVectorRotation4D(int uAxisIndex, bool uAxisNegative, ILinFloat64Vector4D v)
    {
        SourceAxis = uAxisIndex.ToAxis4D(uAxisNegative);
        SourceVector = SourceAxis.ToLinVector4D();
        TargetVector = v.ToUnitLinVector4D(); // only the direction of v matters

        AngleCos = Float64Utils.Clamp(TargetVector.VectorESp(SourceAxis), -1d, 1d);

        Debug.Assert(
            !AngleCos.IsNearMinusOne()
        );

        TargetOrthogonalVector =
            LinFloat64Vector4DComposer
                .Create()
                .SetVector(TargetVector)
                .SubtractTerm(SourceAxis.Index, SourceAxis.IsNegative ? -AngleCos : AngleCos)
                .Times(1d / (1d + AngleCos))
                .GetVector();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return
            TargetVector.IsNearUnit() &&
            !AngleCos.IsNearMinusOne();
    }

    /// <inheritdoc />
    public override LinFloat64Vector4D ProjectOnRotationPlane(LinFloat64Vector4D vector)
    {
        var xuDot = vector.VectorESp(SourceAxis);
        var xvDot = vector.VectorDot(TargetVector);
        var bivectorNormSquaredInv = 1d / (1d - AngleCos * AngleCos);

        var uScalar = (xuDot - xvDot * AngleCos) * bivectorNormSquaredInv;
        var vScalar = (xvDot - xuDot * AngleCos) * bivectorNormSquaredInv;

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(TargetVector, vScalar)
            .AddTerm(SourceAxis.Index, SourceAxis.IsNegative ? -uScalar : uScalar)
            .GetVector();
    }

    /// <inheritdoc />
    public override LinFloat64Vector4D MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex >= 0 && basisIndex < VSpaceDimensions
        );

        var r = TargetOrthogonalVector[basisIndex];
        var s =
            basisIndex == SourceAxis.Index
                ? SourceAxis.Sign.ToFloat64()
                : 0d;

        var rsPlus = r + s;
        var rsMinus = r - s;

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(TargetVector, -rsMinus)
            .AddTerm(basisIndex, 1d)
            .SubtractTerm(SourceAxis.Index, SourceAxis.IsNegative ? -rsPlus : rsPlus)
            .GetVector();
    }

    /// <inheritdoc />
    public override LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector)
    {
        var r = vector.VectorDot(TargetOrthogonalVector);

        var s = SourceAxis.IsNegative
            ? -vector.GetItem(SourceAxis.Index)
            : vector.GetItem(SourceAxis.Index);

        var rsPlus = r + s;
        var rsMinus = r - s;

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(vector)
            .SubtractVector(TargetVector, rsMinus)
            .SubtractTerm(
                SourceAxis.Index,
                SourceAxis.IsNegative ? -rsPlus : rsPlus
            ).GetVector();
    }

    /// <inheritdoc />
    public override LinFloat64Vector4D MapVectorProjection(LinFloat64Vector4D vector)
    {
        var r = vector.VectorDot(TargetOrthogonalVector);
        var s = SourceAxis.IsNegative ? -vector[SourceAxis.Index] : vector[SourceAxis.Index];

        var uScalar = r / (AngleCos - 1);
        var vScalar = s - uScalar * AngleCos;

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(TargetVector, vScalar)
            .AddTerm(SourceAxis.Index, SourceAxis.IsNegative ? -uScalar : uScalar)
            .GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64SimpleRotationBase4D GetSimpleVectorRotationInverse()
    {
        return LinFloat64VectorToAxisRotation4D.Create(
            TargetVector,
            SourceAxis.Index,
            SourceAxis.IsNegative
        );
    }
}
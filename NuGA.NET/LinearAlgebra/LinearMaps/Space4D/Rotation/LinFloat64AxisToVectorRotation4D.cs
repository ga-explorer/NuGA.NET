using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.LinearMaps.Space4D.Rotation;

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
    public override double AngleSin { get; }

    /// <inheritdoc />
    public override LinFloat64Vector4D PlaneUnitNormal { get; }

    /// <inheritdoc />
    public override LinFloat64PolarAngle Angle
        => LinFloat64PolarAngle.FromVector(AngleCos, AngleSin);


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64AxisToVectorRotation4D"/> type.
    /// </summary>
    /// <param name="uAxisIndex">The u axis index.</param>
    /// <param name="uAxisNegative">The u axis negative.</param>
    /// <param name="v">The vector.</param>
    public LinFloat64AxisToVectorRotation4D(int uAxisIndex, bool uAxisNegative, ILinFloat64Vector4D v)
    {
        SourceAxis = uAxisIndex.ToAxis4D(uAxisNegative);
        SourceVector = SourceAxis.ToLinVector4D();
        TargetVector = v.ToUnitLinVector4D(); // only the direction of v matters

        (PlaneUnitNormal, AngleCos, AngleSin) = GetRotationPlane(SourceVector, TargetVector);
        TargetOrthogonalVector = GetTargetOrthogonalVector(PlaneUnitNormal, AngleCos, AngleSin);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return
            SourceVector.IsNearUnit() &&
            TargetVector.IsNearUnit() &&
            PlaneUnitNormal.IsNearUnit() &&
            PlaneUnitNormal.IsNearOrthogonalTo(SourceVector);
    }

    /// <inheritdoc />
    public override LinFloat64Vector4D ProjectOnRotationPlane(LinFloat64Vector4D vector)
    {
        return ProjectInPlane(vector);
    }

    /// <inheritdoc />
    public override LinFloat64Vector4D MapBasisVector(int basisIndex)
    {
        return RotateBasisVectorInPlane(basisIndex);
    }

    /// <inheritdoc />
    public override LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector)
    {
        return RotateInPlane(vector);
    }

    /// <inheritdoc />
    public override LinFloat64Vector4D MapVectorProjection(LinFloat64Vector4D vector)
    {
        return RotateProjectionInPlane(vector);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64SimpleRotationBase4D GetSimpleVectorRotationInverse()
    {
        return LinFloat64VectorToVectorRotation4D.CreateFromPlane(
            TargetVector,
            AngleSin * SourceVector - AngleCos * PlaneUnitNormal,
            AngleCos,
            AngleSin
        );
    }
}
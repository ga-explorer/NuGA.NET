using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.LinearMaps.Space4D.Rotation;

/// <summary>
/// Represents a vector to axis rotation 4-D.
/// </summary>
public sealed class LinFloat64VectorToAxisRotation4D :
    LinFloat64VectorToVectorRotationBase4D
{
    /// <summary>
    /// Creates a vector to axis rotation 4-D.
    /// </summary>
    /// <param name="u">The u.</param>
    /// <param name="vAxis">The v axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToAxisRotation4D Create(ILinFloat64Vector4D u, LinBasisVector vAxis)
    {
        return new LinFloat64VectorToAxisRotation4D(
            u.ToUnitLinVector4D(),
            vAxis.Index,
            vAxis.IsNegative
        );
    }

    /// <summary>
    /// Creates a vector to axis rotation 4-D.
    /// </summary>
    /// <param name="u">The u.</param>
    /// <param name="vAxisIndex">The v axis index.</param>
    /// <param name="vAxisNegative">The v axis negative.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToAxisRotation4D Create(ILinFloat64Vector4D u, int vAxisIndex, bool vAxisNegative)
    {
        return new LinFloat64VectorToAxisRotation4D(
            u.ToUnitLinVector4D(),
            vAxisIndex,
            vAxisNegative
        );
    }

    /// <summary>
    /// Creates a vector to axis rotation 4-D to positive axis.
    /// </summary>
    /// <param name="u">The u.</param>
    /// <param name="vAxisIndex">The v axis index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToAxisRotation4D CreateToPositiveAxis(ILinFloat64Vector4D u, int vAxisIndex)
    {
        return new LinFloat64VectorToAxisRotation4D(
            u.ToUnitLinVector4D(),
            vAxisIndex,
            false
        );
    }

    /// <summary>
    /// Creates a vector to axis rotation 4-D to negative axis.
    /// </summary>
    /// <param name="u">The u.</param>
    /// <param name="vAxisIndex">The v axis index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToAxisRotation4D CreateToNegativeAxis(ILinFloat64Vector4D u, int vAxisIndex)
    {
        return new LinFloat64VectorToAxisRotation4D(
            u.ToUnitLinVector4D(),
            vAxisIndex,
            true
        );
    }


    /// <inheritdoc />
    public LinBasisVector TargetAxis { get; }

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


    private LinFloat64VectorToAxisRotation4D(LinFloat64Vector4D sourceVector, int targetAxisIndex, bool targetAxisNegative)
    {
        SourceVector = sourceVector;
        TargetAxis = targetAxisIndex.ToAxis4D(targetAxisNegative);
        TargetVector = TargetAxis.ToLinVector4D();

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
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapBasisVector(int basisIndex)
    {
        return RotateBasisVectorInPlane(basisIndex);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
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
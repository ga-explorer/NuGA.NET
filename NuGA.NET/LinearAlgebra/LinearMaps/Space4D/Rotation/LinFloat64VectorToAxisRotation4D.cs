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

    /// <summary>
    /// True when this is a 180-degree rotation, a case represented specially
    /// (the half-angle vector (TargetVector - AngleCos * SourceVector) / (1 + AngleCos)
    /// degenerates to 0/0 there).
    /// </summary>
    private bool IsHalfTurn
        => AngleCos <= -1d + 1e-15d;

    /// <inheritdoc />
    public override LinFloat64PolarAngle Angle
        => AngleCos.ArcCos().RadiansToPolarAngle();


    private LinFloat64VectorToAxisRotation4D(LinFloat64Vector4D sourceVector, int targetAxisIndex, bool targetAxisNegative)
    {
        Debug.Assert(
            sourceVector.IsNearUnit()
        );

        SourceVector = sourceVector;
        TargetAxis = targetAxisIndex.ToAxis4D(targetAxisNegative);
        TargetVector = TargetAxis.ToLinVector4D();

        AngleCos = Float64Utils.Clamp(SourceVector.VectorESp(TargetAxis), -1d, 1d);

        // Half turn (source = -target axis): the half-angle vector below is
        // 0/0, so pick an arbitrary unit vector orthogonal to the source vector
        // as the second direction of the rotation plane (same convention as the
        // n-D LinFloat64VectorToVectorRotation.GetRotationPlane).
        if (IsHalfTurn)
        {
            TargetOrthogonalVector = sourceVector.GetUnitNormal();
            return;
        }

        TargetOrthogonalVector =
            LinFloat64Vector4DComposer
                .Create()
                .SetVector(SourceVector, -AngleCos)
                .AddTerm(TargetAxis.Index, TargetAxis.Sign.ToFloat64())
                .Times(1d / (1d + AngleCos))
                .GetVector();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return
            SourceVector.IsNearUnit() &&
            (!IsHalfTurn ||
             TargetOrthogonalVector.IsNearUnit() &&
             TargetOrthogonalVector.IsNearOrthogonalTo(SourceVector));
    }

    /// <inheritdoc />
    public override LinFloat64Vector4D ProjectOnRotationPlane(LinFloat64Vector4D vector)
    {
        // For a half turn the rotation plane is (SourceVector, TargetOrthogonalVector)
        // and 1 - AngleCos^2 below is zero
        if (IsHalfTurn)
        {
            var uDot = vector.VectorDot(SourceVector);
            var nDot = vector.VectorDot(TargetOrthogonalVector);

            return LinFloat64Vector4DComposer
                .Create()
                .SetVector(SourceVector, uDot)
                .AddVector(TargetOrthogonalVector, nDot)
                .GetVector();
        }

        var xuDot = vector.VectorDot(SourceVector);
        var xvDot = vector.VectorESp(TargetAxis);
        var bivectorNormSquaredInv = 1d / (1d - AngleCos * AngleCos);

        var uScalar = (xuDot - xvDot * AngleCos) * bivectorNormSquaredInv;
        var vScalar = (xvDot - xuDot * AngleCos) * bivectorNormSquaredInv;

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(SourceVector, uScalar)
            .AddTerm(TargetAxis.Index, TargetAxis.IsNegative ? -vScalar : vScalar)
            .GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex >= 0
        );

        // 180-degree rotation in the plane (SourceVector, TargetOrthogonalVector)
        if (IsHalfTurn)
        {
            var s = SourceVector[basisIndex];
            var r = TargetOrthogonalVector[basisIndex];

            return LinFloat64Vector4DComposer
                .Create()
                .SetVector(SourceVector, -2d * s)
                .AddVector(TargetOrthogonalVector, -2d * r)
                .AddTerm(basisIndex, 1d)
                .GetVector();
        }
        else
        {
            var r = TargetOrthogonalVector[basisIndex];
            var s = SourceVector[basisIndex];
            var rsPlus = r + s;
            var rsMinus = r - s;

            return LinFloat64Vector4DComposer
                .Create()
                .SetVector(SourceVector, -rsPlus)
                .AddTerm(basisIndex, 1d)
                .SubtractTerm(TargetAxis.Index, TargetAxis.IsNegative ? -rsMinus : rsMinus)
                .GetVector();
        }
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector)
    {
        // 180-degree rotation in the plane (SourceVector, TargetOrthogonalVector)
        if (IsHalfTurn)
        {
            var s = vector.VectorDot(SourceVector);
            var r = vector.VectorDot(TargetOrthogonalVector);

            return LinFloat64Vector4DComposer
                .Create()
                .SetVector(vector)
                .AddVector(SourceVector, -2d * s)
                .AddVector(TargetOrthogonalVector, -2d * r)
                .GetVector();
        }
        else
        {
            var (r, s) = vector.VectorDot(TargetOrthogonalVector, SourceVector);
            var rsPlus = r + s;
            var rsMinus = r - s;

            return LinFloat64Vector4DComposer
                .Create()
                .SetVector(vector)
                .AddVector(SourceVector, -rsPlus)
                .SubtractTerm(TargetAxis.Index, TargetAxis.IsNegative ? -rsMinus : rsMinus)
                .GetVector();
        }
    }

    /// <inheritdoc />
    public override LinFloat64Vector4D MapVectorProjection(LinFloat64Vector4D vector)
    {
        // 180-degree rotation in the plane (SourceVector, TargetOrthogonalVector)
        if (IsHalfTurn)
        {
            var s = vector.VectorDot(SourceVector);
            var r = vector.VectorDot(TargetOrthogonalVector);

            return LinFloat64Vector4DComposer
                .Create()
                .SetVector(SourceVector, -s)
                .AddVector(TargetOrthogonalVector, -r)
                .GetVector();
        }
        else
        {
            var (r, s) = vector.VectorDot(TargetOrthogonalVector, SourceVector);

            var uScalar = r / (AngleCos - 1d);
            var vScalar = s - uScalar * AngleCos;

            return LinFloat64Vector4DComposer
                .Create()
                .SetVector(SourceVector, uScalar)
                .AddTerm(TargetAxis.Index, TargetAxis.IsNegative ? -vScalar : vScalar)
                .GetVector();
        }
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64SimpleRotationBase4D GetSimpleVectorRotationInverse()
    {
        return new LinFloat64AxisToVectorRotation4D(
            TargetAxis.Index,
            TargetAxis.IsNegative,
            SourceVector
        );
    }
}
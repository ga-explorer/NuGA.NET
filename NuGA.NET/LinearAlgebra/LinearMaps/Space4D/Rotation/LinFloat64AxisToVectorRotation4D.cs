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

        // Half turn (target = -source axis): the half-angle vector below is
        // 0/0, so pick an arbitrary unit vector orthogonal to the source vector
        // as the second direction of the rotation plane (same convention as the
        // n-D LinFloat64VectorToVectorRotation.GetRotationPlane).
        if (IsHalfTurn)
        {
            TargetOrthogonalVector = SourceVector.GetUnitNormal();
            return;
        }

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
    }

    /// <inheritdoc />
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
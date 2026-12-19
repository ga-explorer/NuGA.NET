using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Rotation;

/// <summary>
/// Represents an orthogonal vector to vector rotation 4-D.
/// </summary>
public sealed class LinFloat64OrthogonalVectorToVectorRotation4D :
    LinFloat64VectorToVectorRotationBase4D
{
    /// <inheritdoc />
    public override LinFloat64Vector4D SourceVector { get; }

    /// <inheritdoc />
    public override LinFloat64Vector4D TargetOrthogonalVector
        => TargetVector;

    /// <inheritdoc />
    public override LinFloat64Vector4D TargetVector { get; }

    /// <inheritdoc />
    public override double AngleCos
        => 0d;

    /// <inheritdoc />
    public override LinFloat64PolarAngle Angle
        => LinFloat64PolarAngle.Angle90;


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64OrthogonalVectorToVectorRotation4D"/> type.
    /// </summary>
    /// <param name="sourceVector">The source vector.</param>
    /// <param name="targetVector">The target vector.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64OrthogonalVectorToVectorRotation4D(ILinFloat64Vector4D sourceVector, ILinFloat64Vector4D targetVector)
    {
        Debug.Assert(
            sourceVector.IsNearUnit() &&
            targetVector.IsNearUnit() &&
            targetVector.IsNearOrthogonalTo(sourceVector)
        );

        SourceVector = sourceVector.ToLinVector4D();
        TargetVector = targetVector.ToLinVector4D();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return
            SourceVector.IsNearUnit() &&
            TargetVector.IsNearUnit() &&
            TargetVector.IsNearOrthogonalTo(SourceVector);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsIdentity()
    {
        return false;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsNearIdentity(double tolerance = 1e-12d)
    {
        return false;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D ProjectOnRotationPlane(LinFloat64Vector4D vector)
    {
        var (xuDot, xvDot) =
            vector.VectorDot(SourceVector, TargetVector);

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(SourceVector, xuDot)
            .AddVector(TargetVector, xvDot)
            .GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex >= 0
        );

        var r = TargetVector[basisIndex];
        var s = SourceVector[basisIndex];
        var rsPlus = r + s;
        var rsMinus = r - s;

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(SourceVector, -rsPlus)
            .AddVector(TargetVector, -rsMinus)
            .AddTerm(basisIndex, 1d)
            .GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector)
    {
        var (r, s) = vector.VectorDot(TargetVector, SourceVector);
        var rsPlus = r + s;
        var rsMinus = r - s;

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(vector)
            .AddVector(SourceVector, -rsPlus)
            .AddVector(TargetVector, -rsMinus)
            .GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVectorProjection(LinFloat64Vector4D vector)
    {
        var (r, s) = vector.VectorDot(TargetOrthogonalVector, SourceVector);

        return LinFloat64Vector4DComposer
            .Create()
            .SetVector(TargetVector, s)
            .SubtractVector(SourceVector, r)
            .GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64SimpleRotationBase4D GetSimpleVectorRotationInverse()
    {
        return new LinFloat64OrthogonalVectorToVectorRotation4D(
            TargetVector,
            SourceVector
        );
    }
}
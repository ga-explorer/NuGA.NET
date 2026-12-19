using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Rotation;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Scaling;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D;

/// <summary>
/// Represents an identity linear map 4-D.
/// </summary>
public sealed class LinFloat64IdentityLinearMap4D :
    LinFloat64VectorToVectorRotationBase4D,
    ILinFloat64DirectionalScalingLinearMap4D
{
    /// <summary>
    /// Gets the instance.
    /// </summary>
    public static LinFloat64IdentityLinearMap4D Instance { get; }
        = new LinFloat64IdentityLinearMap4D();


    /// <inheritdoc />
    public override LinFloat64Vector4D SourceVector { get; }

    /// <inheritdoc />
    public override LinFloat64Vector4D TargetOrthogonalVector { get; }

    /// <inheritdoc />
    public override LinFloat64Vector4D TargetVector
        => SourceVector;

    /// <inheritdoc />
    public override double AngleCos
        => 1d;

    /// <inheritdoc />
    public override LinFloat64PolarAngle Angle
        => LinFloat64PolarAngle.Angle0;

    /// <summary>
    /// Gets the scaling factor.
    /// </summary>
    public double ScalingFactor
        => 1d;

    /// <summary>
    /// Gets the scaling vector.
    /// </summary>
    public LinFloat64Vector4D ScalingVector
        => SourceVector;


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64IdentityLinearMap4D()
    {
        SourceVector = LinFloat64Vector4D.E1;
        TargetOrthogonalVector = LinFloat64Vector4D.E2;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return true;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsIdentity()
    {
        return true;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsNearIdentity(double tolerance = 1e-12d)
    {
        return true;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D ProjectOnRotationPlane(LinFloat64Vector4D vector)
    {
        return vector;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapBasisVector(int axisIndex)
    {
        return LinFloat64Vector4D.BasisVectors[axisIndex];
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVector(ILinFloat64Vector4D x)
    {
        return x.ToLinVector4D();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVectorProjection(LinFloat64Vector4D vector)
    {
        return vector;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64SimpleRotationBase4D GetSimpleVectorRotationInverse()
    {
        return this;
    }

    /// <summary>
    /// Gets the directional scaling inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64DirectionalScalingLinearMap4D GetDirectionalScalingInverse()
    {
        return this;
    }

    /// <summary>
    /// Converts this object to a vector directional scaling.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScaling4D ToVectorDirectionalScaling()
    {
        return LinFloat64VectorDirectionalScaling4D.Create(
            1d,
            LinFloat64Vector4D.E1
        );
    }
}
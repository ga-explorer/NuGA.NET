using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Reflection;
using NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Rotation;
using NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Scaling;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;

namespace NuGA.NET.LinearAlgebra.LinearMaps.Space3D;

/// <summary>
/// Represents an identity linear map 3-D.
/// </summary>
public sealed class LinFloat64IdentityLinearMap3D :
    LinFloat64Rotation3D,
    ILinFloat64DirectionalScalingLinearMap3D
{
    /// <summary>
    /// Gets the instance.
    /// </summary>
    public static LinFloat64IdentityLinearMap3D Instance { get; }
        = new LinFloat64IdentityLinearMap3D();


    /// <summary>
    /// Gets the scaling factor.
    /// </summary>
    public double ScalingFactor
        => 1d;

    /// <summary>
    /// Gets the scaling vector.
    /// </summary>
    public LinFloat64Vector3D ScalingVector
        => LinFloat64Vector3D.E1;


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64IdentityLinearMap3D()
    {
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
    public override LinFloat64Vector3D MapBasisVector(int axisIndex)
    {
        return LinFloat64Vector3D.BasisVectors[axisIndex];
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector3D MapVector(LinFloat64Vector3D x)
    {
        return x.ToLinVector3D();
    }

    /// <inheritdoc />
    public override LinFloat64HyperPlaneNormalReflectionSequence3D ToHyperPlaneReflectionSequence()
    {
        // The identity is the composition of zero reflections
        return LinFloat64HyperPlaneNormalReflectionSequence3D.Create();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Rotation3D GetInverseRotation()
    {
        return this;
    }

    /// <summary>
    /// Gets the directional scaling inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64DirectionalScalingLinearMap3D GetDirectionalScalingInverse()
    {
        return this;
    }

    /// <summary>
    /// Converts this object to a vector directional scaling.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorDirectionalScaling3D ToVectorDirectionalScaling()
    {
        return LinFloat64VectorDirectionalScaling3D.Create(
            1d,
            LinFloat64Vector3D.E1
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Quaternion GetQuaternion()
    {
        return LinFloat64Quaternion.Identity;
    }
}
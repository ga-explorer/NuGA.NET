using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Composers;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Reflection;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Rotation;

/// <summary>
/// Represents a rotation 3-D.
/// </summary>
public abstract class LinFloat64Rotation3D :
    LinFloat64ReflectionBase3D
{
    /// <inheritdoc />
    public override bool SwapsHandedness
        => false;

    /// <summary>
    /// Gets the quaternion.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract LinFloat64Quaternion GetQuaternion();

    /// <summary>
    /// Gets the inverse rotation.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract LinFloat64Rotation3D GetInverseRotation();


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64ReflectionBase3D GetReflectionLinearMapInverse()
    {
        return GetInverseRotation();
    }

    /// <summary>
    /// Converts this object to a rotation composer.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64RotationComposer3D ToRotationComposer()
    {
        return LinFloat64RotationComposer3D.CreateFromRotation(this);
    }
}
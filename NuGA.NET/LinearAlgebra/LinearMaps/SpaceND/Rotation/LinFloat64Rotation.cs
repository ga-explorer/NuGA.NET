using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Composers;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Reflection;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Rotation;

/// <summary>
/// Represents a rotation.
/// </summary>
public abstract class LinFloat64Rotation :
    LinFloat64ReflectionBase
{
    /// <inheritdoc />
    public override bool SwapsHandedness
        => false;

    /// <summary>
    /// Gets the inverse rotation.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract LinFloat64Rotation GetInverseRotation();


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64ReflectionBase GetReflectionLinearMapInverse()
    {
        return GetInverseRotation();
    }

    /// <summary>
    /// Converts this object to a vector to vector rotation sequence.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract LinFloat64PlanarRotationSequence ToVectorToVectorRotationSequence();

    //public abstract SimpleRotationSequence ToSimpleVectorRotationSequence();
}
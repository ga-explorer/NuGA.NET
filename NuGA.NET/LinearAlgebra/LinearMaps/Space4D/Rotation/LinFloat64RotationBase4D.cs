using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Reflection;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Rotation;

/// <summary>
/// The abstract base of all rotation 4-D implementations.
/// </summary>
public abstract class LinFloat64RotationBase4D :
    LinFloat64ReflectionBase4D
{
    /// <inheritdoc />
    public override bool SwapsHandedness
        => false;

    /// <summary>
    /// Gets the vector rotation inverse.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract LinFloat64RotationBase4D GetVectorRotationInverse();


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64ReflectionBase4D GetReflectionLinearMapInverse()
    {
        return GetVectorRotationInverse();
    }

    /// <summary>
    /// Converts this object to a vector to vector rotation sequence.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract LinFloat64VectorToVectorRotationSequence4D ToVectorToVectorRotationSequence();

    //public abstract SimpleRotationSequence ToSimpleVectorRotationSequence();
}
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Composers;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Rotation;

/// <summary>
/// Represents a simple rotation.
/// </summary>
public abstract class LinFloat64SimpleRotation :
    LinFloat64Rotation
{
    /// <summary>
    /// Gets the inverse simple rotation.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract LinFloat64SimpleRotation GetInverseSimpleRotation();

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Rotation GetInverseRotation()
    {
        return GetInverseSimpleRotation();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64PlanarRotationSequence ToVectorToVectorRotationSequence()
    {
        if (this is LinFloat64IdentityLinearMap)
            return LinFloat64PlanarRotationSequence.Create(VSpaceDimensions);

        if (this is LinFloat64PlanarRotation r1)
            return LinFloat64PlanarRotationSequence.Create(r1);

        return LinFloat64PlanarRotationSequence.CreateFromRotationMatrix(
            ToMatrix(VSpaceDimensions, VSpaceDimensions)
        );
    }

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public override SimpleRotationSequence ToSimpleVectorRotationSequence()
    //{
    //    var rotation = SimpleRotationSequence.Create(Dimensions);

    //    rotation.AppendRotation(this);

    //    return rotation;
    //}
}
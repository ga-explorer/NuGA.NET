using System.Runtime.CompilerServices;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Rotation;

/// <summary>
/// The abstract base of all simple rotation 4-D implementations.
/// </summary>
public abstract class LinFloat64SimpleRotationBase4D :
    LinFloat64RotationBase4D
{
    /// <summary>
    /// Gets the simple vector rotation inverse.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract LinFloat64SimpleRotationBase4D GetSimpleVectorRotationInverse();

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64RotationBase4D GetVectorRotationInverse()
    {
        return GetSimpleVectorRotationInverse();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64VectorToVectorRotationSequence4D ToVectorToVectorRotationSequence()
    {
        if (this is LinFloat64IdentityLinearMap4D)
            return LinFloat64VectorToVectorRotationSequence4D.Create();

        if (this is LinFloat64VectorToVectorRotationBase4D r1)
            return LinFloat64VectorToVectorRotationSequence4D.Create(r1);

        return LinFloat64VectorToVectorRotationSequence4D.CreateFromRotationMatrix(
            this.ToSquareMatrix4()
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
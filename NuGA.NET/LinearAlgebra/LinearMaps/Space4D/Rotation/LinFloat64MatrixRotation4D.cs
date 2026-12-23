using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.LinearMaps.Space4D.Reflection;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.LinearMaps.Space4D.Rotation;

/// <summary>
/// Represents a matrix rotation 4-D.
/// </summary>
public sealed class LinFloat64MatrixRotation4D :
    LinFloat64RotationBase4D
{
    /// <summary>
    /// Creates a matrix rotation 4-D from rotation.
    /// </summary>
    /// <param name="rotation">The rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64MatrixRotation4D CreateFromRotation(LinFloat64RotationBase4D rotation)
    {
        var rotationArray =
            rotation.ToSquareMatrix4();

        return new LinFloat64MatrixRotation4D(rotationArray);
    }


    private readonly SquareMatrix4 _rotationArray;


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64MatrixRotation4D(SquareMatrix4 rotationArray)
    {
        Debug.Assert(
            rotationArray.ComputeDeterminant().IsNearOne()
        );

        _rotationArray = rotationArray;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return _rotationArray.IsValid() &&
               _rotationArray.ComputeDeterminant().IsNearOne();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsIdentity()
    {
        for (var basisIndex = 0; basisIndex < 4; basisIndex++)
            if (!MapBasisVector(basisIndex).IsVectorBasis(basisIndex))
                return false;

        return true;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        for (var basisIndex = 0; basisIndex < 4; basisIndex++)
            if (!MapBasisVector(basisIndex).IsNearVectorBasis(basisIndex, tolerance))
                return false;

        return true;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapBasisVector(int basisIndex)
    {
        Debug.Assert(basisIndex >= 0);

        return _rotationArray.ColumnToTuple4D(basisIndex);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector)
    {
        return _rotationArray * vector;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64RotationBase4D GetVectorRotationInverse()
    {
        return new LinFloat64MatrixRotation4D(
            _rotationArray.Transpose()
        );
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64HyperPlaneNormalReflectionSequence4D ToHyperPlaneReflectionSequence()
    {
        return LinFloat64HyperPlaneNormalReflectionSequence4D.CreateFromReflectionMatrix(
            _rotationArray
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64VectorToVectorRotationSequence4D ToVectorToVectorRotationSequence()
    {
        return LinFloat64VectorToVectorRotationSequence4D.CreateFromRotationMatrix(
            _rotationArray
        );
    }

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public override SimpleRotationSequence ToSimpleVectorRotationSequence()
    //{
    //    return SimpleRotationSequence.CreateFromRotationMatrix(
    //        _rotationArray.ToMatrix()
    //    );
    //}
}
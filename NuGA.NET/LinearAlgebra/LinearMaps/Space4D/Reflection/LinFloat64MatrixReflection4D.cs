using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.LinearMaps.Space4D.Reflection;

/// <summary>
/// Represents a matrix reflection 4-D.
/// </summary>
public sealed class LinFloat64MatrixReflection4D :
    LinFloat64ReflectionBase4D
{
    /// <summary>
    /// Creates a matrix reflection 4-D from reflection.
    /// </summary>
    /// <param name="reflection">The reflection.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64MatrixReflection4D CreateFromReflection(LinFloat64ReflectionBase4D reflection)
    {
        var reflectionArray =
            reflection.ToSquareMatrix4();

        return new LinFloat64MatrixReflection4D(reflectionArray);
    }


    private readonly SquareMatrix4 _reflectionArray;


    /// <inheritdoc />
    public override bool SwapsHandedness
        => _reflectionArray.ComputeDeterminant().IsNegative();


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64MatrixReflection4D(SquareMatrix4 rotationArray)
    {
        Debug.Assert(
            rotationArray.ComputeDeterminant().Abs().IsNearOne()
        );

        _reflectionArray = rotationArray;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return _reflectionArray.IsValid() &&
               _reflectionArray.ComputeDeterminant().Abs().IsNearOne();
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
        Debug.Assert(
            basisIndex >= 0
        );

        return basisIndex < 4
            ? _reflectionArray.ColumnToTuple4D(basisIndex)
            : LinFloat64Vector4D.Zero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector)
    {
        return _reflectionArray * vector;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64ReflectionBase4D GetReflectionLinearMapInverse()
    {
        return new LinFloat64MatrixReflection4D(
            _reflectionArray.Transpose()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64HyperPlaneNormalReflectionSequence4D ToHyperPlaneReflectionSequence()
    {
        return LinFloat64HyperPlaneNormalReflectionSequence4D.CreateFromReflectionMatrix(_reflectionArray);
    }
}
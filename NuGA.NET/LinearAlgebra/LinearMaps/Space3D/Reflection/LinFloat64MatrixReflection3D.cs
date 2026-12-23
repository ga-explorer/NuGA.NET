using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Reflection;

/// <summary>
/// Represents a matrix reflection 3-D.
/// </summary>
public sealed class LinFloat64MatrixReflection3D :
    LinFloat64ReflectionBase3D
{
    /// <summary>
    /// Creates a matrix reflection 3-D from reflection.
    /// </summary>
    /// <param name="reflection">The reflection.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64MatrixReflection3D CreateFromReflection(LinFloat64ReflectionBase3D reflection)
    {
        var reflectionArray =
            reflection.ToSquareMatrix3();

        return new LinFloat64MatrixReflection3D(reflectionArray);
    }


    private readonly SquareMatrix3 _reflectionArray;


    /// <inheritdoc />
    public override bool SwapsHandedness
        => _reflectionArray.Determinant.IsNegative();


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64MatrixReflection3D(SquareMatrix3 rotationArray)
    {
        Debug.Assert(
            rotationArray.Determinant.Abs().IsNearOne()
        );

        _reflectionArray = rotationArray;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return _reflectionArray.IsValid() &&
               _reflectionArray.Determinant.Abs().IsNearOne();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsIdentity()
    {
        for (var basisIndex = 0; basisIndex < 3; basisIndex++)
            if (!MapBasisVector(basisIndex).IsVectorBasis(basisIndex))
                return false;

        return true;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        for (var basisIndex = 0; basisIndex < 3; basisIndex++)
            if (!MapBasisVector(basisIndex).IsNearVectorBasis(basisIndex, tolerance))
                return false;

        return true;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector3D MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex >= 0
        );

        return basisIndex < 3
            ? _reflectionArray.ColumnToTuple3D(basisIndex)
            : LinFloat64Vector3D.Zero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector3D MapVector(LinFloat64Vector3D vector)
    {
        return _reflectionArray * vector;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64ReflectionBase3D GetReflectionLinearMapInverse()
    {
        return new LinFloat64MatrixReflection3D(
            _reflectionArray.Transpose()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64HyperPlaneNormalReflectionSequence3D ToHyperPlaneReflectionSequence()
    {
        return LinFloat64HyperPlaneNormalReflectionSequence3D.CreateFromReflectionMatrix(_reflectionArray);
    }
}
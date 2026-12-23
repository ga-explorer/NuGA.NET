using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Composers;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Reflection;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Rotation;

/// <summary>
/// Represents a matrix rotation.
/// </summary>
public sealed class LinFloat64MatrixRotation :
    LinFloat64Rotation
{
    /// <summary>
    /// Creates a matrix rotation from rotation.
    /// </summary>
    /// <param name="rotation">The rotation.</param>
    /// <param name="size">The size.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64MatrixRotation CreateFromRotation(LinFloat64Rotation rotation, int size)
    {
        var rotationArray =
            rotation.ToArray(size, size);

        return new LinFloat64MatrixRotation(rotationArray);
    }

    /// <summary>
    /// Creates a matrix rotation forward clarke rotation.
    /// </summary>
    /// <param name="size">The size.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64MatrixRotation CreateForwardClarkeRotation(int size)
    {
        var rotationArray =
            MathNetNumericsMatrixStructureUtils.ClarkeRotationMatrix(size);

        return new LinFloat64MatrixRotation(rotationArray);
    }

    /// <summary>
    /// Creates a matrix rotation inverse clarke rotation.
    /// </summary>
    /// <param name="size">The size.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64MatrixRotation CreateInverseClarkeRotation(int size)
    {
        var rotationArray =
            MathNetNumericsMatrixStructureUtils.ClarkeRotationMatrix(size).Transpose();

        return new LinFloat64MatrixRotation(rotationArray);
    }


    private readonly Matrix<double> _rotationArray;


    /// <inheritdoc />
    public override int VSpaceDimensions
        => _rotationArray.RowCount;


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64MatrixRotation(Matrix<double> rotationArray)
    {
        Debug.Assert(
            rotationArray.Determinant().IsNearOne()
        );

        _rotationArray = rotationArray;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return _rotationArray.Determinant().IsNearOne();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsIdentity()
    {
        for (var basisIndex = 0; basisIndex < VSpaceDimensions; basisIndex++)
            if (!MapBasisVector(basisIndex).IsVectorBasis(basisIndex))
                return false;

        return true;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        for (var basisIndex = 0; basisIndex < VSpaceDimensions; basisIndex++)
            if (!MapBasisVector(basisIndex).IsNearVectorBasis(basisIndex, tolerance))
                return false;

        return true;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapBasisVector(int basisIndex)
    {
        Debug.Assert(basisIndex >= 0);

        return _rotationArray.Column(basisIndex).ToVectorNd();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector MapVector(LinFloat64Vector vector)
    {
        return _rotationArray.Multiply(
            vector.ToMathNetSparseVector(_rotationArray.ColumnCount)
        ).ToVectorNd();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Rotation GetInverseRotation()
    {
        return new LinFloat64MatrixRotation(
            _rotationArray.Transpose()
        );
    }


    /// <inheritdoc />
    public override Matrix<double> ToArray(int rowCount, int colCount)
    {
        // Like the base class, a matrix larger than the map leaves the extra basis vectors at zero
        var size = VSpaceDimensions;

        return Matrix<double>.Build.Dense(
            rowCount,
            colCount,
            (i, j) => i < size && j < size ? _rotationArray[i, j] : 0d
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override Matrix<double> ToMatrix(int rowCount, int colCount)
    {
        return ToArray(rowCount, colCount);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64HyperPlaneNormalReflectionSequence ToHyperPlaneReflectionSequence()
    {
        return LinFloat64HyperPlaneNormalReflectionSequence.CreateFromReflectionMatrix(
            _rotationArray
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64PlanarRotationSequence ToVectorToVectorRotationSequence()
    {
        return LinFloat64PlanarRotationSequence.CreateFromRotationMatrix(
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
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.LinearMaps.Space4D;

/// <summary>
/// Represents a matrix linear map 4-D.
/// </summary>
public sealed class LinFloat64MatrixLinearMap4D :
    ILinFloat64UnilinearMap4D
{
    private readonly SquareMatrix4 _mapArray;

    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 4;

    /// <summary>
    /// Gets the determinant.
    /// </summary>
    public double Determinant { get; }

    /// <summary>
    /// Gets a value indicating whether this map swaps the handedness (its determinant is negative).
    /// </summary>
    public bool SwapsHandedness
        => Determinant < 0;


    /// <summary>
    /// Wraps a 4×4 matrix as a linear map (the matrix is copied, column j is the image of eⱼ).
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64MatrixLinearMap4D Create(SquareMatrix4 matrix)
    {
        return new LinFloat64MatrixLinearMap4D(new SquareMatrix4(matrix));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64MatrixLinearMap4D(SquareMatrix4 mapArray)
    {
        _mapArray = mapArray;
        Determinant = _mapArray.ComputeDeterminant();
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return _mapArray.IsValid();
    }


    /// <summary>
    /// Maps the basis vector.
    /// </summary>
    /// <param name="basisIndex">The basis index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4D MapBasisVector(int basisIndex)
    {
        return _mapArray.ColumnToTuple4D(basisIndex);
    }

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector)
    {
        return _mapArray * vector;
    }

    /// <summary>
    /// Gets the inverse map.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64UnilinearMap4D GetInverseMap()
    {
        return new LinFloat64MatrixLinearMap4D(
            _mapArray.Inverse()
        );
    }

    /// <summary>
    /// Determines whether this object is the identity.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsIdentity()
    {
        for (var i = 0; i < VSpaceDimensions; i++)
        {
            for (var j = 0; j < i; j++)
                if (!_mapArray[i, j].IsZero())
                    return false;

            if (!_mapArray[i, i].IsOne())
                return false;

            for (var j = i + 1; j < VSpaceDimensions; j++)
                if (!_mapArray[i, j].IsZero())
                    return false;
        }

        return true;
    }

    /// <summary>
    /// Determines whether this object is nearly identity, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        for (var i = 0; i < VSpaceDimensions; i++)
        {
            for (var j = 0; j < i; j++)
                if (!_mapArray[i, j].IsNearZero(tolerance))
                    return false;

            if (!_mapArray[i, i].IsNearOne(tolerance))
                return false;

            for (var j = i + 1; j < VSpaceDimensions; j++)
                if (!_mapArray[i, j].IsNearZero(tolerance))
                    return false;
        }

        return true;
    }
}
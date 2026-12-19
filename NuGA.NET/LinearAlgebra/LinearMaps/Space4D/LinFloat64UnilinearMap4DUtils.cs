using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D;

/// <summary>
/// Extension and helper methods for unilinear map 4-D values.
/// </summary>
public static class LinFloat64UnilinearMap4DUtils
{
    /// <summary>
    /// Computes det(M) of a 4×4 matrix by Laplace expansion along the first two rows (products of
    /// complementary 2×2 minors). Used by the 4-D maps instead of
    /// <c>SquareMatrix4.Determinant</c>, whose cofactor expansion has sign errors (it returns +1
    /// for a row swap); see AUDIT.md.
    /// </summary>
    public static double ComputeDeterminant(this SquareMatrix4 m)
    {
        double a(int i, int j) => m[i, j];

        // 2×2 minors of rows 0,1 and of rows 2,3 for each column pair
        var s0 = a(0, 0) * a(1, 1) - a(1, 0) * a(0, 1);
        var s1 = a(0, 0) * a(1, 2) - a(1, 0) * a(0, 2);
        var s2 = a(0, 0) * a(1, 3) - a(1, 0) * a(0, 3);
        var s3 = a(0, 1) * a(1, 2) - a(1, 1) * a(0, 2);
        var s4 = a(0, 1) * a(1, 3) - a(1, 1) * a(0, 3);
        var s5 = a(0, 2) * a(1, 3) - a(1, 2) * a(0, 3);

        var c5 = a(2, 2) * a(3, 3) - a(3, 2) * a(2, 3);
        var c4 = a(2, 1) * a(3, 3) - a(3, 1) * a(2, 3);
        var c3 = a(2, 1) * a(3, 2) - a(3, 1) * a(2, 2);
        var c2 = a(2, 0) * a(3, 3) - a(3, 0) * a(2, 3);
        var c1 = a(2, 0) * a(3, 2) - a(3, 0) * a(2, 2);
        var c0 = a(2, 0) * a(3, 1) - a(3, 0) * a(2, 1);

        return s0 * c5 - s1 * c4 + s2 * c3 + s3 * c2 - s4 * c1 + s5 * c0;
    }

    /// <summary>
    /// Converts the given value to a square matrix 4.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix4 ToSquareMatrix4(this ILinFloat64UnilinearMap4D map)
    {
        var matrix = new SquareMatrix4();

        matrix.SetColumn(0, map.MapBasisVector(0));
        matrix.SetColumn(1, map.MapBasisVector(1));
        matrix.SetColumn(2, map.MapBasisVector(2));
        matrix.SetColumn(3, map.MapBasisVector(3));

        return matrix;
    }

    /// <summary>
    /// Converts the given value to a matrix.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Matrix<double> ToMatrix(this ILinFloat64UnilinearMap4D map)
    {
        return map.ToMatrix(4, 4);
    }

    /// <summary>
    /// Converts the given value to a matrix.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <param name="size">The size.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Matrix<double> ToMatrix(this ILinFloat64UnilinearMap4D map, int size)
    {
        return map.ToMatrix(size, size);
    }

    /// <summary>
    /// Converts the given value to a matrix.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <param name="rowCount">The row count.</param>
    /// <param name="colCount">The col count.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Matrix<double> ToMatrix(this ILinFloat64UnilinearMap4D map, int rowCount, int colCount)
    {
        if (rowCount < 4 || colCount < 4)
            throw new InvalidOperationException();

        var matrix = Matrix<double>.Build.Dense(rowCount, colCount);

        var vector0 = map.MapBasisVector(0);
        var vector1 = map.MapBasisVector(1);
        var vector2 = map.MapBasisVector(2);
        var vector3 = map.MapBasisVector(4);

        matrix[0, 0] = vector0.X;
        matrix[0, 1] = vector1.X;
        matrix[0, 2] = vector2.X;
        matrix[0, 3] = vector3.X;

        matrix[1, 0] = vector0.Y;
        matrix[1, 1] = vector1.Y;
        matrix[1, 2] = vector2.Y;
        matrix[1, 3] = vector3.Y;

        matrix[2, 0] = vector0.Z;
        matrix[2, 1] = vector1.Z;
        matrix[2, 2] = vector2.Z;
        matrix[2, 3] = vector3.Z;

        matrix[3, 0] = vector0.W;
        matrix[3, 1] = vector1.W;
        matrix[3, 2] = vector2.W;
        matrix[3, 3] = vector3.W;

        return matrix;
    }

    /// <summary>
    /// Gets the mapped basis vectors.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<LinFloat64Vector4D> GetMappedBasisVectors(this ILinFloat64UnilinearMap4D map)
    {
        yield return map.MapBasisVector(0);
        yield return map.MapBasisVector(1);
        yield return map.MapBasisVector(2);
        yield return map.MapBasisVector(3);
    }

    
    /// <summary>
    /// Creates the vector to vector rotation matrix.
    /// </summary>
    /// <param name="sourceVector">The source vector.</param>
    /// <param name="targetVector">The target vector.</param>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap CreateVectorToVectorRotationMatrix(this IReadOnlyDictionary<int, double> sourceVector, IReadOnlyDictionary<int, double> targetVector, int basisVectorIndex, int vSpaceDimensions)
    {
        var map2 = sourceVector.CreateVectorToBasisRotationMap(basisVectorIndex, vSpaceDimensions);
        var map1 = basisVectorIndex.CreateBasisToVectorRotationMap(targetVector, vSpaceDimensions);

        return map1.Map(map2);
    }

    /// <summary>
    /// Creates the basis to vector rotation map.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="unitVector">The unit vector.</param>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    public static LinFloat64UnilinearMap CreateBasisToVectorRotationMap(this int basisVectorIndex, IReadOnlyDictionary<int, double> unitVector, int vSpaceDimensions)
    {
        if (vSpaceDimensions < 2)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        var v1 = unitVector.GetVectorTermScalar(basisVectorIndex);

        // Special case: unitVector == e_{basisVectorIndex}
        if (v1.IsOne())
            return vSpaceDimensions.CreateIdentityLinUnilinearMap();

        // Special case: unitVector == -e_{basisVectorIndex}
        if (v1.IsMinusOne())
        {
            //TODO: Handle this case
            throw new InvalidOperationException();
        }

        var map =
            new LinFloat64UnilinearMapComposer();

        foreach (var (index, scalar) in unitVector)
        {
            // Fill column number basisVectorIndex
            map[index, basisVectorIndex] = scalar;

            if (index == basisVectorIndex)
                continue;

            // Fill row number basisVectorIndex
            map[basisVectorIndex, index] =
                -scalar;

            map[index, index] = 1d - scalar * scalar / v1;

            foreach (var (index2, scalar2) in unitVector)
            {
                if (index2 == basisVectorIndex || index2 == index)
                    continue;

                map[index, index2] = -(scalar * scalar2) / v1;
            }
        }

        return map.GetMap();
    }

    /// <summary>
    /// Creates the vector to basis rotation map.
    /// </summary>
    /// <param name="unitVector">The unit vector.</param>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    public static LinFloat64UnilinearMap CreateVectorToBasisRotationMap(this IReadOnlyDictionary<int, double> unitVector, int basisVectorIndex, int vSpaceDimensions)
    {
        if (vSpaceDimensions < 2)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        var v1 = unitVector.GetVectorTermScalar(basisVectorIndex);

        // Special case: unitVector == e_{basisVectorIndex}
        if (v1.IsOne())
            return vSpaceDimensions.CreateIdentityLinUnilinearMap();

        // Special case: unitVector == -e_{basisVectorIndex}
        if (v1.IsMinusOne())
        {
            //TODO: Handle this case
            throw new InvalidOperationException();
        }

        var map =
            new LinFloat64UnilinearMapComposer();

        foreach (var (index, scalar) in unitVector)
        {
            // Fill row number basisVectorIndex
            map[basisVectorIndex, index] = scalar;

            if (index == basisVectorIndex)
                continue;

            // Fill column number basisVectorIndex
            map[index, basisVectorIndex] =
                -scalar;

            // Fill diagonal
            map[index, index] = 1d - scalar * scalar / v1;

            // Fill remaining items
            foreach (var (index2, scalar2) in unitVector)
            {
                if (index2 == basisVectorIndex || index2 == index)
                    continue;

                map[index, index2] = -(scalar * scalar2) / v1;
            }
        }

        return map.GetMap();
    }


}
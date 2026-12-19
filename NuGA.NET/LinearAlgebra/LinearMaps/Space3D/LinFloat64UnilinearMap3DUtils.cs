using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Composers;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Rotation;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D;

/// <summary>
/// Extension and helper methods for unilinear map 3-D values.
/// </summary>
public static class LinFloat64UnilinearMap3DUtils
{
    /// <summary>
    /// Converts the given value to a square matrix 3.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix3 ToSquareMatrix3(this ILinFloat64UnilinearMap3D map)
    {
        var matrix = new SquareMatrix3();

        matrix.SetColumn(0, map.MapBasisVector(0));
        matrix.SetColumn(1, map.MapBasisVector(1));
        matrix.SetColumn(2, map.MapBasisVector(2));

        return matrix;
    }

    /// <summary>
    /// Converts the given value to a matrix.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Matrix<double> ToMatrix(this ILinFloat64UnilinearMap3D map)
    {
        return map.ToMatrix(3, 3);
    }

    /// <summary>
    /// Converts the given value to a matrix.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <param name="size">The size.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Matrix<double> ToMatrix(this ILinFloat64UnilinearMap3D map, int size)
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
    public static Matrix<double> ToMatrix(this ILinFloat64UnilinearMap3D map, int rowCount, int colCount)
    {
        if (rowCount < 3 || colCount < 3)
            throw new InvalidOperationException();

        var matrix = Matrix<double>.Build.Dense(rowCount, colCount);

        var vector0 = map.MapBasisVector(0);
        var vector1 = map.MapBasisVector(1);
        var vector2 = map.MapBasisVector(2);

        matrix[0, 0] = vector0.X;
        matrix[0, 1] = vector1.X;
        matrix[0, 2] = vector2.X;

        matrix[1, 0] = vector0.Y;
        matrix[1, 1] = vector1.Y;
        matrix[1, 2] = vector2.Y;

        matrix[2, 0] = vector0.Z;
        matrix[2, 1] = vector1.Z;
        matrix[2, 2] = vector2.Z;

        return matrix;
    }

    /// <summary>
    /// Gets the mapped basis vectors.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<LinFloat64Vector3D> GetMappedBasisVectors(this ILinFloat64UnilinearMap3D map)
    {
        yield return map.MapBasisVector(0);
        yield return map.MapBasisVector(1);
        yield return map.MapBasisVector(2);
    }
    


    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static Float64Tuple3D MapVectorUsing(this IReadOnlyList<double> vector, LinFloat64UnilinearMap map)
    //{
    //    return map.MapVector(vector);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static Float64Tuple3D MapVectorUsing(this IReadOnlyDictionary<int, double> vector, LinFloat64UnilinearMap map)
    //{
    //    return map.MapVector(vector);
    //}


    /// <summary>
    /// Creates the vector to vector rotation map.
    /// </summary>
    /// <param name="sourceVector">The source vector.</param>
    /// <param name="targetVector">The target vector.</param>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap CreateVectorToVectorRotationMap(this IReadOnlyDictionary<int, double> sourceVector, IReadOnlyDictionary<int, double> targetVector, int basisVectorIndex, int vSpaceDimensions)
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


    /// <summary>
    /// Gets the orthogonalizing rotation.
    /// </summary>
    /// <param name="vector1">The vector 1.</param>
    /// <param name="vector2">The vector 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Rotation3D GetOrthogonalizingRotation(this LinFloat64Vector3D vector1, LinFloat64Vector3D vector2)
    {
        return LinFloat64RotationComposer3D
            .Create()
            .AppendBasisAlignmentRotation(vector1, vector2)
            .GetInverseRotation();
    }

    /// <summary>
    /// Computes the orthogonalize frame using rotation.
    /// </summary>
    /// <param name="vector1">The vector 1.</param>
    /// <param name="vector2">The vector 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<LinFloat64Vector3D> OrthogonalizeFrameUsingRotation(this LinFloat64Vector3D vector1, LinFloat64Vector3D vector2)
    {
        var rotation = vector1.GetOrthogonalizingRotation(vector2);

        return new Pair<LinFloat64Vector3D>(
            rotation.MapBasisVector(0),
            rotation.MapBasisVector(1)
        );
    }

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static LinFloat64UnilinearMap Power(this double scalar, LinFloat64UnilinearMap v1)
    //{
    //    return v1.MapScalars(s => Math.Log(scalar, s));
    //}


}
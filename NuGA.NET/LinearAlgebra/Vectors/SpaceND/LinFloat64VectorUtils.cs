using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Dictionary;
using NuGA.NET.Structures.Random;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.SpaceND;

using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// Extension and helper methods for vector values.
/// </summary>
public static class LinFloat64VectorUtils
{
    /// <summary>
    /// Computes the Euclidean norm of a list of scalars without intermediate overflow
    /// or underflow. The common case uses a single pass over the scalars; a second,
    /// rescaled pass is only made when the sum of squares leaves the range where it is
    /// accurate (very large or very small components).
    /// </summary>
    /// <param name="scalarList">The scalars (components) of the vector.</param>
    /// <returns>The Euclidean norm sqrt(sum of squares).</returns>
    public static double L2NormRobust(this IEnumerable<double> scalarList)
    {
        var sum = 0d;
        var maxAbs = 0d;

        foreach (var scalar in scalarList)
        {
            var a = Math.Abs(scalar);

            sum += a * a;

            if (a > maxAbs) maxAbs = a;
        }

        // Squares are non-negative, so a NaN sum can only come from a NaN scalar;
        // the norm of such a list is NaN, not 0 or a rescaled value
        if (double.IsNaN(sum))
            return sum;

        if (sum >= 1e-280 && sum <= double.MaxValue)
            return Math.Sqrt(sum);

        if (maxAbs == 0d || double.IsPositiveInfinity(maxAbs))
            return maxAbs == 0d ? 0d : double.PositiveInfinity;

        var scaledSum = 0d;
        foreach (var scalar in scalarList)
        {
            var a = scalar / maxAbs;
            scaledSum += a * a;
        }

        return maxAbs * Math.Sqrt(scaledSum);
    }

    /// <summary>
    /// Determines whether the given value is finite.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsFinite(this IReadOnlyDictionary<int, double> vector)
    {
        return vector.Values.All(v => v.IsFinite());
    }

    /// <summary>
    /// Determines whether the given value is finite.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="maxLength">The max length.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsFinite(this IReadOnlyDictionary<int, double> vector, double maxLength)
    {
        return vector.IsFinite() && vector.L2Norm() <= maxLength;
    }


    /// <summary>
    /// Determines whether the given value is valid linear vector dictionary.
    /// </summary>
    /// <param name="indexScalarDictionary">The index scalar dictionary.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidLinVectorDictionary(this IReadOnlyDictionary<int, double> indexScalarDictionary)
    {
        return indexScalarDictionary.Count switch
        {
            0 => indexScalarDictionary is EmptyDictionary<int, double>,

            1 => indexScalarDictionary is SingleItemDictionary<int, double> dict &&
                 dict.Key >= 0 &&
                 dict.Value.IsValid() &&
                 !dict.Value.IsZero(),

            _ => indexScalarDictionary.All(p =>
                p.Key >= 0 &&
                p.Value.IsValid() &&
                !p.Value.IsZero()
            )
        };
    }

    /// <summary>
    /// Gets the vector term scalar.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetVectorTermScalar(this IReadOnlyList<double> vector, int index)
    {
        return index < 0 || index >= vector.Count
            ? 0d : vector[index];
    }

    /// <summary>
    /// Gets the vector term scalar.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetVectorTermScalar(this IReadOnlyDictionary<int, double> vector, int index)
    {
        return vector.TryGetValue(index, out var scalar)
            ? scalar
            : 0d;
    }


    /// <summary>
    /// Creates the linear random composer.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64RandomComposer CreateLinRandomComposer(this int vSpaceDimensions)
    {
        return new LinFloat64RandomComposer(vSpaceDimensions);
    }

    /// <summary>
    /// Creates the linear random composer.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <param name="seed">The seed.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64RandomComposer CreateLinRandomComposer(this int vSpaceDimensions, int seed)
    {
        return new LinFloat64RandomComposer(vSpaceDimensions, seed);
    }

    /// <summary>
    /// Creates the linear random composer.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <param name="randomGenerator">The random generator.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64RandomComposer CreateLinRandomComposer(this int vSpaceDimensions, Random randomGenerator)
    {
        return new LinFloat64RandomComposer(vSpaceDimensions, randomGenerator);
    }



    /// <summary>
    /// Gets the linear vector.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimension of the space.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector GetLinVector(this Random random, int dimensions)
    {
        var scalarArray = new double[dimensions];

        for (var i = 0; i < dimensions; i++)
            scalarArray[i] = random.NextDouble();

        return LinFloat64Vector.Create(scalarArray);
    }

    /// <summary>
    /// Gets the linear vector.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimension of the space.</param>
    /// <param name="minValue">The min value.</param>
    /// <param name="maxValue">The max value.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector GetLinVector(this Random random, int dimensions, double minValue, double maxValue)
    {
        var scalarArray = new double[dimensions];

        for (var i = 0; i < dimensions; i++)
            scalarArray[i] = random.NextDouble(minValue, maxValue);

        return LinFloat64Vector.Create(scalarArray);
    }

    /// <summary>
    /// Gets a vector whose non-zero components lie at randomly chosen distinct
    /// indices. The storage of <see cref="LinFloat64Vector"/> is dense; "sparse"
    /// refers only to the pattern of non-zero components.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimension of the space.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector GetSparseLinVector(this Random random, int dimensions)
    {
        if (dimensions < 1)
            return LinFloat64Vector.Zero;

        var count = random.Next(1, dimensions);

        var scalarArray = new double[dimensions];
        foreach (var index in random.GetDistinctIndices(count, dimensions))
            scalarArray[index] = random.NextDouble();

        return LinFloat64Vector.Create(scalarArray);
    }

    /// <summary>
    /// Gets a vector whose non-zero components lie at randomly chosen distinct
    /// indices. The storage of <see cref="LinFloat64Vector"/> is dense; "sparse"
    /// refers only to the pattern of non-zero components.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimension of the space.</param>
    /// <param name="count">The count.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector GetSparseLinVector(this Random random, int dimensions, int count)
    {
        if (dimensions < 1)
            return LinFloat64Vector.Zero;

        if (count > dimensions)
            count = dimensions;

        var scalarArray = new double[dimensions];
        foreach (var index in random.GetDistinctIndices(count, dimensions))
            scalarArray[index] = random.NextDouble();

        return LinFloat64Vector.Create(scalarArray);
    }

    /// <summary>
    /// Gets a vector whose non-zero components lie at randomly chosen distinct
    /// indices. The storage of <see cref="LinFloat64Vector"/> is dense; "sparse"
    /// refers only to the pattern of non-zero components.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimension of the space.</param>
    /// <param name="minValue">The min value.</param>
    /// <param name="maxValue">The max value.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector GetSparseLinVector(this Random random, int dimensions, double minValue, double maxValue)
    {
        if (dimensions < 1)
            return LinFloat64Vector.Zero;

        var count = random.Next(1, dimensions);

        var scalarArray = new double[dimensions];
        foreach (var index in random.GetDistinctIndices(count, dimensions))
            scalarArray[index] = random.NextDouble(minValue, maxValue);

        return LinFloat64Vector.Create(scalarArray);
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector ToLinVector(this int basisIndex, double scalar = 1d)
    {
        return LinFloat64Vector.Create(
            new KeyValuePair<int, double>(basisIndex, scalar)
        );
    }
    
    /// <summary>
    /// Converts the given value to a linear vector.
    /// </summary>
    /// <param name="vector">The item array.</param>
    /// <param name="normalize">The normalize.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector ToLinVector(this RealVector vector, bool normalize = false)
    {
        var itemArray = 
            normalize ? vector.DivideByL2Norm().ToArray() : vector.ToArray();
        
        return LinFloat64Vector.Create(itemArray);
    }
    
    /// <summary>
    /// Converts the given value to a linear vector.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="normalize">The normalize.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector ToLinVector(this double[] itemArray, bool normalize = false)
    {
        if (normalize)
            itemArray.VectorNormalizeInPlace();

        return LinFloat64Vector.Create(itemArray);
    }


    /// <summary>
    /// Tries to the vector to axis.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Tuple<bool, double, LinBasisVector> TryVectorToAxis(this IReadOnlyDictionary<int, double> itemArray)
    {
        if (itemArray.Count != 1)
            return new Tuple<bool, double, LinBasisVector>(
                false,
                0d,
                LinBasisVector.Px
            );

        var (basisIndex, scalar) = itemArray.First();

        return new Tuple<bool, double, LinBasisVector>(
            true,
            scalar.Abs(),
            LinBasisVector.Create(basisIndex, scalar < 0)
        );
    }

    /// <summary>
    /// Tries to the vector to axis.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <returns>The result.</returns>
    public static Tuple<bool, double, LinBasisVector> TryVectorToAxis(this IReadOnlyList<double> itemArray)
    {
        var dimensions = itemArray.Count;

        // Find if the given scaling vector is parallel to a basis vector
        var basisIndex = -1;
        for (var i = 0; i < dimensions; i++)
        {
            if (itemArray[i].IsZero()) continue;

            if (basisIndex >= 0)
            {
                basisIndex = -2;
                break;
            }

            basisIndex = i;
        }

        if (basisIndex < 0)
            return new Tuple<bool, double, LinBasisVector>(
                false,
                0d,
                LinBasisVector.Px
            );

        var scalar = itemArray[basisIndex];

        return new Tuple<bool, double, LinBasisVector>(
            true,
            scalar.Abs(),
            LinBasisVector.Create(basisIndex, scalar < 0)
        );
    }

    /// <summary>
    /// Tries to the vector to near axis.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns>The result.</returns>
    public static Tuple<bool, double, LinBasisVector> TryVectorToNearAxis(this double[] itemArray, double tolerance = Float64Utils.DefaultTolerance)
    {
        var dimensions = itemArray.Length;

        // Find if the given scaling vector is parallel to a basis vector
        var basisIndex = -1;
        for (var i = 0; i < dimensions; i++)
        {
            if (itemArray[i].IsNearZero(tolerance)) continue;

            if (basisIndex >= 0)
            {
                basisIndex = -2;
                break;
            }

            basisIndex = i;
        }

        if (basisIndex < 0)
            return new Tuple<bool, double, LinBasisVector>(
                false,
                0d,
                LinBasisVector.Px
            );

        var scalar = itemArray[basisIndex];
        return new Tuple<bool, double, LinBasisVector>(
            true,
            scalar.Abs(),
            LinBasisVector.Create(basisIndex, scalar < 0)
        );
    }


    /// <summary>
    /// Linearly interpolates the value.
    /// </summary>
    /// <param name="t">The t.</param>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector Lerp(this double t, LinFloat64Vector v1, LinFloat64Vector v2)
    {
        Debug.Assert(
            v1.IsValid() &&
            v2.IsValid() && t.IsValid()
        );

        return (1.0d - t) * v1 + t * v2;
    }


    /// <summary>
    /// Gets the tuple item pair.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <param name="itemIndex">The item index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<double> GetTupleItemPair(this IReadOnlyList<LinFloat64Vector> itemArray, int index, int itemIndex)
    {
        return new Pair<double>(
            itemArray[index][itemIndex],
            itemArray[index + 1][itemIndex]
        );
    }

    /// <summary>
    /// Gets the tuple item triplet.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <param name="itemIndex">The item index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Triplet<double> GetTupleItemTriplet(this IReadOnlyList<LinFloat64Vector> itemArray, int index, int itemIndex)
    {
        return new Triplet<double>(
            itemArray[index][itemIndex],
            itemArray[index + 1][itemIndex],
            itemArray[index + 2][itemIndex]
        );
    }

    /// <summary>
    /// Gets the tuple item quad.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <param name="itemIndex">The item index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quad<double> GetTupleItemQuad(this IReadOnlyList<LinFloat64Vector> itemArray, int index, int itemIndex)
    {
        return new Quad<double>(
            itemArray[index][itemIndex],
            itemArray[index + 1][itemIndex],
            itemArray[index + 2][itemIndex],
            itemArray[index + 3][itemIndex]
        );
    }

    /// <summary>
    /// Gets the tuple item quint.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <param name="itemIndex">The item index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quint<double> GetTupleItemQuint(this IReadOnlyList<LinFloat64Vector> itemArray, int index, int itemIndex)
    {
        return new Quint<double>(
            itemArray[index][itemIndex],
            itemArray[index + 1][itemIndex],
            itemArray[index + 2][itemIndex],
            itemArray[index + 3][itemIndex],
            itemArray[index + 4][itemIndex]
        );
    }

    /// <summary>
    /// Gets the tuple item hexad.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <param name="itemIndex">The item index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Hexad<double> GetTupleItemHexad(this IReadOnlyList<LinFloat64Vector> itemArray, int index, int itemIndex)
    {
        return new Hexad<double>(
            itemArray[index][itemIndex],
            itemArray[index + 1][itemIndex],
            itemArray[index + 2][itemIndex],
            itemArray[index + 3][itemIndex],
            itemArray[index + 4][itemIndex],
            itemArray[index + 5][itemIndex]
        );
    }
}
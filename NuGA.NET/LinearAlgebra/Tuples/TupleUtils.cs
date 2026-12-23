using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Tuples;

/// <summary>
/// Extension and helper methods for tuple values.
/// </summary>
public static class TupleUtils
{
    /// <summary>
    /// The Euclidean cross product between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple3D VectorCross(this IntTuple3D v1, IntTuple3D v2)
    {
        return new IntTuple3D(
            v1.ItemY * v2.ItemZ - v1.ItemZ * v2.ItemY,
            v1.ItemZ * v2.ItemX - v1.ItemX * v2.ItemZ,
            v1.ItemX * v2.ItemY - v1.ItemY * v2.ItemX
        );
    }

    /// <summary>
    /// The Euclidean distance between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int GetDistanceSquaredToPoint(this IntTuple2D v1, IntTuple2D v2)
    {
        return (v2 - v1).VectorLengthSquared;
    }

    /// <summary>
    /// The Euclidean distance between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int GetDistanceSquaredToPoint(this IntTuple3D v1, IntTuple3D v2)
    {
        return (v2 - v1).VectorLengthSquared;
    }


    /// <summary>
    /// Returns a new vector orthogonal to this one.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple2D GetNormal(this IntTuple2D vector)
    {
        return new IntTuple2D(-vector.Y, vector.X);
    }

    /// <summary>
    /// The Euclidean dot product between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int ESp(this IntTuple3D v1, IntTuple3D v2)
    {
        return v1.ItemX * v2.ItemX + v1.ItemY * v2.ItemY + v1.ItemZ * v2.ItemZ;
    }

    /// <summary>
    /// The absolute value of the Euclidean dot product between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int ESpAbs(this IntTuple2D v1, IntTuple2D v2)
    {
        return Math.Abs(v1.X * v2.X + v1.Y * v2.Y);
    }

    /// <summary>
    /// The absolute value of the Euclidean dot product between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int ESpAbs(this IntTuple3D v1, IntTuple3D v2)
    {
        return Math.Abs(v1.ItemX * v2.ItemX + v1.ItemY * v2.ItemY + v1.ItemZ * v2.ItemZ);
    }


    /// <summary>
    /// The Euclidean dot product between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int ESp(this IntTuple2D v1, IntTuple2D v2)
    {
        return v1.X * v2.X + v1.Y * v2.Y;
    }

    /// <summary>
    /// Returns a new tuple containing component-wise minimum values of the given tuples
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple2D Min(this IntTuple2D v1, IntTuple2D v2)
    {
        return new IntTuple2D(
            v1.X < v2.X ? v1.X : v2.X,
            v1.Y < v2.Y ? v1.Y : v2.Y
        );
    }

    /// <summary>
    /// Returns a new tuple containing component-wise minimum values of the given tuples
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple3D Min(this IntTuple3D v1, IntTuple3D v2)
    {
        return new IntTuple3D(
            v1.ItemX < v2.ItemX ? v1.ItemX : v2.ItemX,
            v1.ItemY < v2.ItemY ? v1.ItemY : v2.ItemY,
            v1.ItemZ < v2.ItemZ ? v1.ItemZ : v2.ItemZ
        );
    }


    /// <summary>
    /// Returns a new tuple containing component-wise maximum values of the given tuples
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple2D Max(this IntTuple2D v1, IntTuple2D v2)
    {
        return new IntTuple2D(
            v1.X > v2.X ? v1.X : v2.X,
            v1.Y > v2.Y ? v1.Y : v2.Y
        );
    }

    /// <summary>
    /// Returns a new tuple containing component-wise maximum values of the given tuples
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple3D Max(this IntTuple3D v1, IntTuple3D v2)
    {
        return new IntTuple3D(
            v1.ItemX > v2.ItemX ? v1.ItemX : v2.ItemX,
            v1.ItemY > v2.ItemY ? v1.ItemY : v2.ItemY,
            v1.ItemZ > v2.ItemZ ? v1.ItemZ : v2.ItemZ
        );
    }



    /// <summary>
    /// Returns a new tuple containing component-wise absolute values of the given tuple
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple2D Abs(this IntTuple2D tuple)
    {
        return new IntTuple2D(
            Math.Abs(tuple.X),
            Math.Abs(tuple.Y)
        );
    }

    /// <summary>
    /// Returns a new tuple containing component-wise absolute values of the given tuple
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple3D Abs(this IntTuple3D tuple)
    {
        return new IntTuple3D(
            Math.Abs(tuple.ItemX),
            Math.Abs(tuple.ItemY),
            Math.Abs(tuple.ItemZ)
        );
    }



    /// <summary>
    /// Converts the given value to a tuple 2-D int.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple2D ToTuple2DInt(this ILinFloat64Vector2D tuple)
    {
        return new IntTuple2D((int)tuple.X, (int)tuple.Y);
    }

    /// <summary>
    /// Converts the given value to a tuple 2-D int.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple2D ToTuple2DInt(this IntTuple2D tuple)
    {
        return new IntTuple2D(tuple.X, tuple.Y);
    }

    /// <summary>
    /// Converts the given value to a tuple 2-D int.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple2D ToTuple2DInt(this ILinFloat64Vector3D tuple)
    {
        return new IntTuple2D((int)tuple.X, (int)tuple.Y);
    }

    /// <summary>
    /// Converts the given value to a tuple 2-D int.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple2D ToTuple2DInt(this IntTuple3D tuple)
    {
        return new IntTuple2D(tuple.ItemX, tuple.ItemY);
    }

    /// <summary>
    /// Converts the given value to a tuple 2-D int.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple2D ToTuple2DInt(this ILinFloat64Vector4D tuple)
    {
        return new IntTuple2D((int)tuple.X, (int)tuple.Y);
    }


    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static DistinctTuplesList2D ToDistinctTuplesList(this IEnumerable<IFloat64Tuple2D> tuplesList)
    //{
    //    return new DistinctTuplesList2D(tuplesList);
    //}



    /// <summary>
    /// Converts the given value to a tuple 3-D int.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple3D ToTuple3DInt(this ILinFloat64Vector2D tuple)
    {
        return new IntTuple3D((int)tuple.X, (int)tuple.Y, 0);
    }

    /// <summary>
    /// Converts the given value to a tuple 3-D int.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple3D ToTuple3DInt(this IntTuple2D tuple)
    {
        return new IntTuple3D(tuple.X, tuple.Y, 0);
    }

    /// <summary>
    /// Converts the given value to a tuple 3-D int.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple3D ToTuple3DInt(this ILinFloat64Vector3D tuple)
    {
        return new IntTuple3D((int)tuple.X, (int)tuple.Y, (int)tuple.Z);
    }

    /// <summary>
    /// Converts the given value to a tuple 3-D int.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple3D ToTuple3DInt(this IntTuple3D tuple)
    {
        return new IntTuple3D(tuple.ItemX, tuple.ItemY, tuple.ItemZ);
    }

    /// <summary>
    /// Converts the given value to a tuple 3-D int.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple3D ToTuple3DInt(this ILinFloat64Vector4D tuple)
    {
        return new IntTuple3D((int)tuple.X, (int)tuple.Y, (int)tuple.Z);
    }


    /// <summary>
    /// Returns a permuted version of the components of this tuple
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <param name="xIndex">The x index.</param>
    /// <param name="yIndex">The y index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple2D Permute(this IntTuple2D tuple, int xIndex, int yIndex)
    {
        return new IntTuple2D(tuple[xIndex], tuple[yIndex]);
    }

    /// <summary>
    /// Returns a permuted version of the components of this tuple
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <param name="xIndex">The x index.</param>
    /// <param name="yIndex">The y index.</param>
    /// <param name="zIndex">The z index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple3D Permute(this IntTuple3D tuple, int xIndex, int yIndex, int zIndex)
    {
        return new IntTuple3D(tuple[xIndex], tuple[yIndex], tuple[zIndex]);
    }


    /// <summary>
    /// Returns a permuted version of the components of this tuple. The given indices are always
    /// converted to a valid range using modulus operation
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <param name="xIndex">The x index.</param>
    /// <param name="yIndex">The y index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple2D SafePermute(this IntTuple2D tuple, int xIndex, int yIndex)
    {
        return new IntTuple2D(tuple[xIndex.Mod(2)], tuple[yIndex.Mod(2)]);
    }

    /// <summary>
    /// Returns a permuted version of the components of this tuple. The given indices are always
    /// converted to a valid range using modulus operation
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <param name="xIndex">The x index.</param>
    /// <param name="yIndex">The y index.</param>
    /// <param name="zIndex">The z index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntTuple3D SafePermute(this IntTuple3D tuple, int xIndex, int yIndex, int zIndex)
    {
        return new IntTuple3D(tuple[xIndex.Mod(3)], tuple[yIndex.Mod(3)], tuple[zIndex.Mod(3)]);
    }




}
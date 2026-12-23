using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <summary>
/// Extension and helper methods for vector 3-D component values.
/// </summary>
public static class LinFloat64Vector3DComponentUtils
{
    /// <summary>
    /// The value of the smallest component in this vector
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetMinComponent(this ITriplet<double> vector)
    {
        return vector.Item1 < vector.Item2
            ? vector.Item1 < vector.Item3 ? vector.Item1 : vector.Item3
            : vector.Item2 < vector.Item3 ? vector.Item2 : vector.Item3;
    }

    /// <summary>
    /// The value of the largest component in this vector
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetMaxComponent(this ITriplet<double> vector)
    {
        return vector.Item1 > vector.Item2
            ? vector.Item1 > vector.Item3 ? vector.Item1 : vector.Item3
            : vector.Item2 > vector.Item3 ? vector.Item2 : vector.Item3;
    }

    /// <summary>
    /// The index of the smallest component in this vector
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int GetMinComponentIndex(this ITriplet<double> vector)
    {
        return vector.Item1 < vector.Item2 ? vector.Item1 < vector.Item3 ? 0 : 2 : vector.Item2 < vector.Item3 ? 1 : 2;
    }

    /// <summary>
    /// The index of the largest component in this vector
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int GetMaxComponentIndex(this ITriplet<double> vector)
    {
        return vector.Item1 > vector.Item2 ? vector.Item1 > vector.Item3 ? 0 : 2 : vector.Item2 > vector.Item3 ? 1 : 2;
    }

    /// <summary>
    /// The index of the largest absolute component in this vector
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int GetMaxAbsComponentIndex(this ITriplet<double> vector)
    {
        var absX = vector.Item1.Abs();
        var absY = vector.Item2.Abs();
        var absZ = vector.Item3.Abs();

        if (absX >= absY)
            return absX >= absZ ? 0 : 2;

        return absY >= absZ ? 1 : 2;
    }

    /// <summary>
    /// The index of the largest absolute component in this vector
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int GetMinAbsComponentIndex(this ITriplet<double> vector)
    {
        var absX = Math.Abs(vector.Item1);
        var absY = Math.Abs(vector.Item2);
        var absZ = Math.Abs(vector.Item3);

        if (absX < absY)
            return absX < absZ ? 0 : 2;

        return absY < absZ ? 1 : 2;
    }

    /// <summary>
    /// Returns a new vector containing component-wise minimum values of the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D Min(this ITriplet<double> v1, ITriplet<double> v2)
    {
        return LinFloat64Vector3D.Create(
            v1.Item1 < v2.Item1 ? v1.Item1 : v2.Item1,
            v1.Item2 < v2.Item2 ? v1.Item2 : v2.Item2,
            v1.Item3 < v2.Item3 ? v1.Item3 : v2.Item3
        );
    }

    /// <summary>
    /// Returns a new vector containing component-wise maximum values of the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D Max(this ITriplet<double> v1, ITriplet<double> v2)
    {
        return LinFloat64Vector3D.Create(
            v1.Item1 > v2.Item1 ? v1.Item1 : v2.Item1,
            v1.Item2 > v2.Item2 ? v1.Item2 : v2.Item2,
            v1.Item3 > v2.Item3 ? v1.Item3 : v2.Item3
        );
    }

    /// <summary>
    /// Returns a permuted version of the components of this vector
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="xIndex">The x index.</param>
    /// <param name="yIndex">The y index.</param>
    /// <param name="zIndex">The z index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D Permute(this ITriplet<double> vector, int xIndex, int yIndex, int zIndex)
    {
        return LinFloat64Vector3D.Create(
            vector.GetComponent(xIndex),
            vector.GetComponent(yIndex),
            vector.GetComponent(zIndex)
        );
    }

    /// <summary>
    /// Returns a permuted version of the components of this vector. The given indices are always
    /// converted to a valid range using modulus operation
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="xIndex">The x index.</param>
    /// <param name="yIndex">The y index.</param>
    /// <param name="zIndex">The z index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D SafePermute(this ITriplet<double> vector, int xIndex, int yIndex, int zIndex)
    {
        return LinFloat64Vector3D.Create(
            vector.GetComponent(xIndex.Mod(3)),
            vector.GetComponent(yIndex.Mod(3)),
            vector.GetComponent(zIndex.Mod(3))
        );
    }

    /// <summary>
    /// Gets the component.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float64Scalar GetComponent(this ITriplet<double> vector, int index)
    {
        return index switch
        {
            0 => vector.Item1,
            1 => vector.Item2,
            2 => vector.Item3,
            _ => Float64Scalar.Zero
        };
    }

    /// <summary>
    /// Gets the component.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float64Scalar GetComponent(this ITriplet<double> vector, LinBasisVector axis)
    {
        if (axis == LinBasisVector.Px) return vector.Item1;
        if (axis == LinBasisVector.Nx) return -vector.Item1;
        if (axis == LinBasisVector.Py) return vector.Item2;
        if (axis == LinBasisVector.Ny) return -vector.Item2;
        if (axis == LinBasisVector.Pz) return vector.Item3;
        if (axis == LinBasisVector.Nz) return -vector.Item3;

        return Float64Scalar.Zero;
    }

    /// <summary>
    /// Gets the components.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<Float64Scalar> GetComponents(this ITriplet<double> vector)
    {
        yield return vector.Item1;
        yield return vector.Item2;
        yield return vector.Item3;
    }

    /// <summary>
    /// Gets the components.
    /// </summary>
    /// <param name="vectorsList">The vectors list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<Float64Scalar> GetComponents(this IEnumerable<ITriplet<double>> vectorsList)
    {
        return vectorsList.SelectMany(t => t.GetComponents());
    }


    /// <summary>
    /// Maps the components.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalarMapping">The scalar mapping.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D MapComponents(this ITriplet<double> vector, Func<double, double> scalarMapping)
    {
        return LinFloat64Vector3D.Create(
            scalarMapping(vector.Item1),
            scalarMapping(vector.Item2),
            scalarMapping(vector.Item3)
        );
    }

    /// <summary>
    /// Computes the components min.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D ComponentsMin(this ITriplet<double> vector, double scalar)
    {
        return LinFloat64Vector3D.Create(
            Math.Min(vector.Item1, scalar),
            Math.Min(vector.Item2, scalar),
            Math.Min(vector.Item3, scalar)
        );
    }

    /// <summary>
    /// Computes the components max.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D ComponentsMax(this ITriplet<double> vector, double scalar)
    {
        return LinFloat64Vector3D.Create(
            Math.Max(vector.Item1, scalar),
            Math.Max(vector.Item2, scalar),
            Math.Max(vector.Item3, scalar)
        );
    }

    /// <summary>
    /// Computes the components min.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double ComponentsMin(this ITriplet<double> vector)
    {
        return Math.Min(vector.Item1, Math.Min(vector.Item2, vector.Item3));
    }

    /// <summary>
    /// Computes the components max.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double ComponentsMax(this ITriplet<double> vector)
    {
        return Math.Max(vector.Item1, Math.Max(vector.Item2, vector.Item3));
    }

    /// <summary>
    /// Computes the components abs.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D ComponentsAbs(this ITriplet<double> vector)
    {
        return LinFloat64Vector3D.Create(Math.Abs(vector.Item1),
            Math.Abs(vector.Item2),
            Math.Abs(vector.Item3));
    }

    /// <summary>
    /// Computes the components product.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D ComponentsProduct(this ITriplet<double> vector1, ITriplet<double> vector2)
    {
        return LinFloat64Vector3D.Create(vector1.Item1 * vector2.Item1,
            vector1.Item2 * vector2.Item2,
            vector1.Item3 * vector2.Item3);
    }

    /// <summary>
    /// Computes the components product.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <param name="vector3">The third vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D ComponentsProduct(this ITriplet<double> vector1, ITriplet<double> vector2, ITriplet<double> vector3)
    {
        return LinFloat64Vector3D.Create(vector1.Item1 * vector2.Item1 * vector3.Item1,
            vector1.Item2 * vector2.Item2 * vector3.Item2,
            vector1.Item3 * vector2.Item3 * vector3.Item3);
    }

    /// <summary>
    /// Gets the tuple x pair.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<double> GetTupleXPair(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Pair<double>(
            itemArray[index].Item1,
            itemArray[index + 1].Item1
        );
    }

    /// <summary>
    /// Gets the tuple x triplet.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Triplet<double> GetTupleXTriplet(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Triplet<double>(
            itemArray[index].Item1,
            itemArray[index + 1].Item1,
            itemArray[index + 2].Item1
        );
    }

    /// <summary>
    /// Gets the tuple x quad.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quad<double> GetTupleXQuad(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Quad<double>(
            itemArray[index].Item1,
            itemArray[index + 1].Item1,
            itemArray[index + 2].Item1,
            itemArray[index + 3].Item1
        );
    }
    
    /// <summary>
    /// Gets the tuple x quad.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quad<double> GetTupleXQuad(this IReadOnlyList<LinFloat64Vector3D> itemArray, int index)
    {
        return new Quad<double>(
            itemArray[index].Item1,
            itemArray[index + 1].Item1,
            itemArray[index + 2].Item1,
            itemArray[index + 3].Item1
        );
    }

    /// <summary>
    /// Gets the tuple x quint.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quint<double> GetTupleXQuint(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Quint<double>(
            itemArray[index].Item1,
            itemArray[index + 1].Item1,
            itemArray[index + 2].Item1,
            itemArray[index + 3].Item1,
            itemArray[index + 4].Item1
        );
    }

    /// <summary>
    /// Gets the tuple x hexad.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Hexad<double> GetTupleXHexad(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Hexad<double>(
            itemArray[index].Item1,
            itemArray[index + 1].Item1,
            itemArray[index + 2].Item1,
            itemArray[index + 3].Item1,
            itemArray[index + 4].Item1,
            itemArray[index + 5].Item1
        );
    }


    /// <summary>
    /// Gets the tuple y pair.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<double> GetTupleYPair(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Pair<double>(
            itemArray[index].Item2,
            itemArray[index + 1].Item2
        );
    }

    /// <summary>
    /// Gets the tuple y triplet.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Triplet<double> GetTupleYTriplet(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Triplet<double>(
            itemArray[index].Item2,
            itemArray[index + 1].Item2,
            itemArray[index + 2].Item2
        );
    }

    /// <summary>
    /// Gets the tuple y quad.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quad<double> GetTupleYQuad(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Quad<double>(
            itemArray[index].Item2,
            itemArray[index + 1].Item2,
            itemArray[index + 2].Item2,
            itemArray[index + 3].Item2
        );
    }
    
    /// <summary>
    /// Gets the tuple y quad.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quad<double> GetTupleYQuad(this IReadOnlyList<LinFloat64Vector3D> itemArray, int index)
    {
        return new Quad<double>(
            itemArray[index].Item2,
            itemArray[index + 1].Item2,
            itemArray[index + 2].Item2,
            itemArray[index + 3].Item2
        );
    }

    /// <summary>
    /// Gets the tuple y quint.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quint<double> GetTupleYQuint(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Quint<double>(
            itemArray[index].Item2,
            itemArray[index + 1].Item2,
            itemArray[index + 2].Item2,
            itemArray[index + 3].Item2,
            itemArray[index + 4].Item2
        );
    }

    /// <summary>
    /// Gets the tuple y hexad.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Hexad<double> GetTupleYHexad(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Hexad<double>(
            itemArray[index].Item2,
            itemArray[index + 1].Item2,
            itemArray[index + 2].Item2,
            itemArray[index + 3].Item2,
            itemArray[index + 4].Item2,
            itemArray[index + 5].Item2
        );
    }


    /// <summary>
    /// Gets the tuple z pair.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<double> GetTupleZPair(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Pair<double>(
            itemArray[index].Item3,
            itemArray[index + 1].Item3
        );
    }

    /// <summary>
    /// Gets the tuple z triplet.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Triplet<double> GetTupleZTriplet(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Triplet<double>(
            itemArray[index].Item3,
            itemArray[index + 1].Item3,
            itemArray[index + 2].Item3
        );
    }

    /// <summary>
    /// Gets the tuple z quad.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quad<double> GetTupleZQuad(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Quad<double>(
            itemArray[index].Item3,
            itemArray[index + 1].Item3,
            itemArray[index + 2].Item3,
            itemArray[index + 3].Item3
        );
    }
    
    /// <summary>
    /// Gets the tuple z quad.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quad<double> GetTupleZQuad(this IReadOnlyList<LinFloat64Vector3D> itemArray, int index)
    {
        return new Quad<double>(
            itemArray[index].Item3,
            itemArray[index + 1].Item3,
            itemArray[index + 2].Item3,
            itemArray[index + 3].Item3
        );
    }

    /// <summary>
    /// Gets the tuple z quint.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Quint<double> GetTupleZQuint(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Quint<double>(
            itemArray[index].Item3,
            itemArray[index + 1].Item3,
            itemArray[index + 2].Item3,
            itemArray[index + 3].Item3,
            itemArray[index + 4].Item3
        );
    }

    /// <summary>
    /// Gets the tuple z hexad.
    /// </summary>
    /// <param name="itemArray">The item array.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Hexad<double> GetTupleZHexad(this IReadOnlyList<ITriplet<double>> itemArray, int index)
    {
        return new Hexad<double>(
            itemArray[index].Item3,
            itemArray[index + 1].Item3,
            itemArray[index + 2].Item3,
            itemArray[index + 3].Item3,
            itemArray[index + 4].Item3,
            itemArray[index + 5].Item3
        );
    }


    // TODO: Make more of these
    /// <summary>
    /// Computes the ceiling to linear vector 3-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D CeilingToLinVector3D(this ITriplet<double> vector)
    {
        return vector.ToLinVector3D(Math.Ceiling);
    }

    /// <summary>
    /// Computes the floor to linear vector 3-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D FloorToLinVector3D(this ITriplet<double> vector)
    {
        return vector.ToLinVector3D(Math.Floor);
    }

    /// <summary>
    /// Computes the abs to linear vector 3-D.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D AbsToLinVector3D(this ITriplet<double> vector)
    {
        return vector.ToLinVector3D(Math.Abs);
    }

}
using System.Collections;
using System.Diagnostics;
using System.Text;

namespace NuGA.NET.LinearAlgebra.Tuples;

/// <summary>
/// Represents a bool tuple 3-D.
/// </summary>
public readonly record struct BoolTuple3D :
    IEnumerable<bool>
{
    /// <summary>
    /// Computes the component-wise logical NOT.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    public static BoolTuple3D operator !(BoolTuple3D v1)
    {
        return new BoolTuple3D(!v1.ItemX, !v1.ItemY, !v1.ItemZ);
    }

    /// <summary>
    /// Computes the component-wise logical OR.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static BoolTuple3D operator |(BoolTuple3D v1, BoolTuple3D v2)
    {
        return new BoolTuple3D(v1.ItemX | v2.ItemX, v1.ItemY | v2.ItemY, v1.ItemZ | v2.ItemZ);
    }

    /// <summary>
    /// Computes the component-wise logical AND.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static BoolTuple3D operator &(BoolTuple3D v1, BoolTuple3D v2)
    {
        return new BoolTuple3D(v1.ItemX & v2.ItemX, v1.ItemY & v2.ItemY, v1.ItemZ & v2.ItemZ);
    }

    /// <summary>
    /// Computes the component-wise logical XOR (or outer product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static BoolTuple3D operator ^(BoolTuple3D v1, BoolTuple3D v2)
    {
        return new BoolTuple3D(v1.ItemX ^ v2.ItemX, v1.ItemY ^ v2.ItemY, v1.ItemZ ^ v2.ItemZ);
    }


    /// <summary>
    /// First Component of tuple
    /// </summary>
    public bool ItemX { get; }

    /// <summary>
    /// Second Component of tuple
    /// </summary>
    public bool ItemY { get; }

    /// <summary>
    /// Third Component of tuple
    /// </summary>
    public bool ItemZ { get; }


    /// <summary>
    /// Get or set the ith component of this tuple
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    public bool this[int index]
    {
        get
        {
            Debug.Assert(index is 0 or 1 or 2);

            if (index == 0) return ItemX;
            if (index == 1) return ItemY;
            if (index == 2) return ItemZ;

            return false;
        }
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="BoolTuple3D"/> type.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    public BoolTuple3D(bool x, bool y, bool z)
    {
        ItemX = x;
        ItemY = y;
        ItemZ = z;
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="BoolTuple3D"/> type.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    public BoolTuple3D(BoolTuple3D tuple)
    {
        ItemX = tuple.ItemX;
        ItemY = tuple.ItemY;
        ItemZ = tuple.ItemZ;
    }


    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    public IEnumerator<bool> GetEnumerator()
    {
        yield return ItemX;
        yield return ItemY;
        yield return ItemZ;
    }

    IEnumerator IEnumerable.GetEnumerator()
    {
        yield return ItemX;
        yield return ItemY;
        yield return ItemZ;
    }

    /// <inheritdoc />
    public override string ToString()
    {
        return new StringBuilder()
            .Append("(")
            .Append(ItemX.ToString())
            .Append(", ")
            .Append(ItemY.ToString())
            .Append(", ")
            .Append(ItemZ.ToString())
            .Append(")")
            .ToString();
    }
}
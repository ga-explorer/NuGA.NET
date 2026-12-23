using System.Collections;
using System.Diagnostics;
using System.Text;

namespace NuGA.NET.LinearAlgebra.Tuples;

/// <summary>
/// Represents a bool tuple 2-D.
/// </summary>
public readonly record struct BoolTuple2D :
    IEnumerable<bool>
{
    /// <summary>
    /// Computes the component-wise logical NOT.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    public static BoolTuple2D operator !(BoolTuple2D v1)
    {
        return new BoolTuple2D(!v1.ItemX, !v1.ItemY);
    }

    /// <summary>
    /// Computes the component-wise logical OR.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static BoolTuple2D operator |(BoolTuple2D v1, BoolTuple2D v2)
    {
        return new BoolTuple2D(v1.ItemX | v2.ItemX, v1.ItemY | v2.ItemY);
    }

    /// <summary>
    /// Computes the component-wise logical AND.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static BoolTuple2D operator &(BoolTuple2D v1, BoolTuple2D v2)
    {
        return new BoolTuple2D(v1.ItemX & v2.ItemX, v1.ItemY & v2.ItemY);
    }

    /// <summary>
    /// Computes the component-wise logical XOR (or outer product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static BoolTuple2D operator ^(BoolTuple2D v1, BoolTuple2D v2)
    {
        return new BoolTuple2D(v1.ItemX ^ v2.ItemX, v1.ItemY ^ v2.ItemY);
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
    /// Get or set the ith component of this tuple
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    public bool this[int index]
    {
        get
        {
            Debug.Assert(index is 0 or 1);

            if (index == 0) return ItemX;
            if (index == 1) return ItemY;

            return false;
        }
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="BoolTuple2D"/> type.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    public BoolTuple2D(bool x, bool y)
    {
        ItemX = x;
        ItemY = y;
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="BoolTuple2D"/> type.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    public BoolTuple2D(BoolTuple2D tuple)
    {
        ItemX = tuple.ItemX;
        ItemY = tuple.ItemY;
    }


    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    public IEnumerator<bool> GetEnumerator()
    {
        yield return ItemX;
        yield return ItemY;
    }

    IEnumerator IEnumerable.GetEnumerator()
    {
        yield return ItemX;
        yield return ItemY;
    }

    /// <inheritdoc />
    public override string ToString()
    {
        return new StringBuilder()
            .Append("(")
            .Append(ItemX.ToString())
            .Append(", ")
            .Append(ItemY.ToString())
            .Append(")")
            .ToString();
    }
}
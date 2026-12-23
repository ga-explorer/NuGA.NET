using System.Collections;
using System.Diagnostics;
using System.Text;

namespace NuGA.NET.LinearAlgebra.Tuples;

/// <summary>
/// A 3-tuple of integer coordinates
/// </summary>
public readonly record struct IntTuple3D :
    IEnumerable<int>
{
    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    public static IntTuple3D operator -(IntTuple3D v1)
    {
        return new IntTuple3D(-v1.ItemX, -v1.ItemY, -v1.ItemZ);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static IntTuple3D operator +(IntTuple3D v1, IntTuple3D v2)
    {
        return new IntTuple3D(v1.ItemX + v2.ItemX, v1.ItemY + v2.ItemY, v1.ItemZ + v2.ItemZ);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static IntTuple3D operator -(IntTuple3D v1, IntTuple3D v2)
    {
        return new IntTuple3D(v1.ItemX - v2.ItemX, v1.ItemY - v2.ItemY, v1.ItemZ - v2.ItemZ);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    public static IntTuple3D operator *(IntTuple3D v1, int s)
    {
        return new IntTuple3D(v1.ItemX * s, v1.ItemY * s, v1.ItemZ * s);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    public static IntTuple3D operator *(int s, IntTuple3D v1)
    {
        return new IntTuple3D(v1.ItemX * s, v1.ItemY * s, v1.ItemZ * s);
    }


    /// <summary>
    /// Gets the item x.
    /// </summary>
    public int ItemX { get; }

    /// <summary>
    /// Gets the item y.
    /// </summary>
    public int ItemY { get; }

    /// <summary>
    /// Gets the item z.
    /// </summary>
    public int ItemZ { get; }

    /// <summary>
    /// The squared Euclidean length of this tuple if it represents a vector
    /// </summary>
    public int VectorLengthSquared
    {
        get { return ItemX * ItemX + ItemY * ItemY + ItemZ * ItemZ; }
    }

    /// <summary>
    /// True if the components of this tuple are zero
    /// </summary>
    public bool IsZeroVector
    {
        get { return VectorLengthSquared == 0; }
    }

    /// <summary>
    /// Get or set the ith component of this tuple
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    public int this[int index]
    {
        get
        {
            Debug.Assert(index >= 0 && index <= 2);

            if (index == 0) return ItemX;
            if (index == 1) return ItemY;
            if (index == 2) return ItemZ;

            return 0;
        }
    }

    /// <summary>
    /// The value of the smallest component in this tuple
    /// </summary>
    public int MinComponent
    {
        get { return ItemX < ItemY ? ItemX < ItemZ ? ItemX : ItemZ : ItemY < ItemZ ? ItemY : ItemZ; }
    }

    /// <summary>
    /// The value of the largest component in this tuple
    /// </summary>
    public int MaxComponent
    {
        get { return ItemX > ItemY ? ItemX > ItemZ ? ItemX : ItemZ : ItemY > ItemZ ? ItemY : ItemZ; }
    }

    /// <summary>
    /// The index of the smallest component in this tuple
    /// </summary>
    public int MinComponentIndex
    {
        get { return ItemX < ItemY ? ItemX < ItemZ ? 0 : 2 : ItemY < ItemZ ? 1 : 2; }
    }

    /// <summary>
    /// The index of the largest component in this tuple
    /// </summary>
    public int MaxComponentIndex
    {
        get { return ItemX > ItemY ? ItemX > ItemZ ? 0 : 2 : ItemY > ItemZ ? 1 : 2; }
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="IntTuple3D"/> type.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    public IntTuple3D(int x, int y, int z)
    {
        ItemX = x;
        ItemY = y;
        ItemZ = z;
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="IntTuple3D"/> type.
    /// </summary>
    /// <param name="v">The vector.</param>
    public IntTuple3D(IntTuple3D v)
    {
        ItemX = v.ItemX;
        ItemY = v.ItemY;
        ItemZ = v.ItemZ;
    }


    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    public IEnumerator<int> GetEnumerator()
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
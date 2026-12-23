using System.Collections;
using System.Diagnostics;
using System.Text;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Tuples;

/// <summary>
/// This structure is a integer 2-tuple that can hold the components of:
/// 1- 2D Position Vectors (Points)
/// 2- 2D Direction Vectors (Free Vectors)
/// 3- 2D Normals
/// 4- Complex numbers
/// </summary>
public readonly record struct IntTuple2D :
    IPair<int>,
    IEnumerable<int>
{
    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    public static IntTuple2D operator -(IntTuple2D v1)
    {
        return new IntTuple2D(-v1.X, -v1.Y);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static IntTuple2D operator +(IntTuple2D v1, IntTuple2D v2)
    {
        return new IntTuple2D(v1.X + v2.X, v1.Y + v2.Y);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static IntTuple2D operator -(IntTuple2D v1, IntTuple2D v2)
    {
        return new IntTuple2D(v1.X - v2.X, v1.Y - v2.Y);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    public static IntTuple2D operator *(IntTuple2D v1, int s)
    {
        return new IntTuple2D(v1.X * s, v1.Y * s);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    public static IntTuple2D operator *(int s, IntTuple2D v1)
    {
        return new IntTuple2D(v1.X * s, v1.Y * s);
    }


    /// <summary>
    /// First Component of tuple
    /// </summary>
    public int X { get; }

    /// <summary>
    /// Second Component of tuple
    /// </summary>
    public int Y { get; }
    
    /// <summary>
    /// Gets the first item.
    /// </summary>
    public int Item1 
        => X;

    /// <summary>
    /// Gets the second item.
    /// </summary>
    public int Item2 
        => Y;

    /// <summary>
    /// The squared Euclidean length of this tuple if it represents a vector
    /// </summary>
    public int VectorLengthSquared
    {
        get { return X * X + Y * Y; }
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
            Debug.Assert(index is 0 or 1);

            if (index == 0) return X;
            if (index == 1) return Y;

            return 0;
        }
    }

    /// <summary>
    /// True of the Euclidean squared length of this vector is zero
    /// </summary>
    public bool IsZeroVector
    {
        get { return VectorLengthSquared == 0; }
    }

    /// <summary>
    /// The value of the smallest component in this tuple
    /// </summary>
    public int MinComponent
    {
        get { return X < Y ? X : Y; }
    }

    /// <summary>
    /// The value of the largest component in this tuple
    /// </summary>
    public int MaxComponent
    {
        get { return X > Y ? X : Y; }
    }

    /// <summary>
    /// The index of the smallest component in this tuple
    /// </summary>
    public int MinComponentIndex
    {
        get { return X < Y ? 0 : 1; }
    }

    /// <summary>
    /// The index of the largest component in this tuple
    /// </summary>
    public int MaxComponentIndex
    {
        get { return X > Y ? 0 : 1; }
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="IntTuple2D"/> type.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    public IntTuple2D(int x, int y)
    {
        X = x;
        Y = y;
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="IntTuple2D"/> type.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    public IntTuple2D(IntTuple2D tuple)
    {
        X = tuple.X;
        Y = tuple.Y;
    }


    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    public IEnumerator<int> GetEnumerator()
    {
        yield return X;
        yield return Y;
    }

    IEnumerator IEnumerable.GetEnumerator()
    {
        yield return X;
        yield return Y;
    }

    /// <inheritdoc />
    public override string ToString()
    {
        return new StringBuilder()
            .Append("(")
            .Append(X.ToString())
            .Append(", ")
            .Append(Y.ToString())
            .Append(")")
            .ToString();
    }

}
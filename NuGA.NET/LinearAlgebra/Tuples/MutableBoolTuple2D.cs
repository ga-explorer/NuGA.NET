using System.Collections;
using System.Diagnostics;
using System.Text;

namespace NuGA.NET.LinearAlgebra.Tuples;

/// <summary>
/// Represents a mutable bool tuple 2-D.
/// </summary>
public sealed class MutableBoolTuple2D : IEnumerable<bool>
{
    /// <summary>
    /// Computes the component-wise logical NOT.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    public static MutableBoolTuple2D operator !(MutableBoolTuple2D v1)
    {
        return new MutableBoolTuple2D(!v1.X, !v1.Y);
    }

    /// <summary>
    /// Computes the component-wise logical OR.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static MutableBoolTuple2D operator |(MutableBoolTuple2D v1, MutableBoolTuple2D v2)
    {
        return new MutableBoolTuple2D(v1.X | v2.X, v1.Y | v2.Y);
    }

    /// <summary>
    /// Computes the component-wise logical AND.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static MutableBoolTuple2D operator &(MutableBoolTuple2D v1, MutableBoolTuple2D v2)
    {
        return new MutableBoolTuple2D(v1.X & v2.X, v1.Y & v2.Y);
    }

    /// <summary>
    /// Computes the component-wise logical XOR (or outer product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static MutableBoolTuple2D operator ^(MutableBoolTuple2D v1, MutableBoolTuple2D v2)
    {
        return new MutableBoolTuple2D(v1.X ^ v2.X, v1.Y ^ v2.Y);
    }

    //public static bool operator ==(MutableTupleBool2D v1, MutableTupleBool2D v2)
    //{
    //    return
    //        v1.X == v2.X &&
    //        v1.Y == v2.Y;
    //}

    //public static bool operator !=(MutableTupleBool2D v1, MutableTupleBool2D v2)
    //{
    //    return
    //        v1.X != v2.X ||
    //        v1.Y != v2.Y;
    //}


    /// <summary>
    /// First Component of tuple
    /// </summary>
    public bool X { get; set; }

    /// <summary>
    /// Second Component of tuple
    /// </summary>
    public bool Y { get; set; }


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

            if (index == 0) return X;
            if (index == 1) return Y;

            return false;
        }
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="MutableBoolTuple2D"/> type.
    /// </summary>
    public MutableBoolTuple2D()
    {
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="MutableBoolTuple2D"/> type.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    public MutableBoolTuple2D(bool x, bool y)
    {
        X = x;
        Y = y;
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="MutableBoolTuple2D"/> type.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    public MutableBoolTuple2D(MutableBoolTuple2D tuple)
    {
        X = tuple.X;
        Y = tuple.Y;
    }


    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    public IEnumerator<bool> GetEnumerator()
    {
        yield return X;
        yield return Y;
    }

    IEnumerator IEnumerable.GetEnumerator()
    {
        yield return X;
        yield return Y;
    }

    /// <summary>
    /// Determines whether this object equals the given one.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool Equals(MutableBoolTuple2D tuple)
    {
        return X.Equals(tuple.X) && Y.Equals(tuple.Y);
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
using System.Collections;
using System.Diagnostics;
using System.Numerics;
using System.Text;
using MathNet.Numerics;
using NuGA.NET.Structures.Text;

namespace NuGA.NET.LinearAlgebra.Vectors.Space2D;

/// <summary>
/// An immutable 2-tuple of double precision numbers
/// </summary>
public readonly record struct LinComplexVector2D :
    ILinComplexVector2D,
    IEnumerable<Complex>
{
    /// <summary>
    /// Gets the zero.
    /// </summary>
    public static LinComplexVector2D Zero { get; }
        = new LinComplexVector2D(0, 0);


    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    public static LinComplexVector2D operator -(LinComplexVector2D v1)
    {
        return new LinComplexVector2D(-v1.X, -v1.Y);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static LinComplexVector2D operator +(LinComplexVector2D v1, LinComplexVector2D v2)
    {
        return new LinComplexVector2D(v1.X + v2.X, v1.Y + v2.Y);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static LinComplexVector2D operator -(LinComplexVector2D v1, LinComplexVector2D v2)
    {
        return new LinComplexVector2D(v1.X - v2.X, v1.Y - v2.Y);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    public static LinComplexVector2D operator *(LinComplexVector2D v1, double s)
    {
        return new LinComplexVector2D(v1.X * s, v1.Y * s);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    public static LinComplexVector2D operator *(double s, LinComplexVector2D v1)
    {
        return new LinComplexVector2D(v1.X * s, v1.Y * s);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    public static LinComplexVector2D operator /(LinComplexVector2D v1, Complex s)
    {
        s = 1.0d / s;

        return new LinComplexVector2D(v1.X * s, v1.Y * s);
    }


    /// <summary>
    /// Gets the x component.
    /// </summary>
    public Complex X { get; }

    /// <summary>
    /// Gets the y component.
    /// </summary>
    public Complex Y { get; }

    /// <summary>
    /// Gets the first item.
    /// </summary>
    public Complex Item1
    {
        get { return X; }
    }

    /// <summary>
    /// Gets the second item.
    /// </summary>
    public Complex Item2
    {
        get { return Y; }
    }

    /// <summary>
    /// Get the ith component of this tuple
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    public Complex this[int index]
    {
        get
        {
            Debug.Assert(index is 0 or 1);

            if (index == 0) return X;
            if (index == 1) return Y;

            return 0.0d;
        }

    }

    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsValid()
    {
        return !X.IsNaN() && !Y.IsNaN();
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="LinComplexVector2D"/> type.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    public LinComplexVector2D(double x, double y)
    {
        X = x;
        Y = y;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinComplexVector2D"/> type.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    public LinComplexVector2D(Complex x, Complex y)
    {
        X = x;
        Y = y;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinComplexVector2D"/> type.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    public LinComplexVector2D(ILinComplexVector2D tuple)
    {
        X = tuple.X;
        Y = tuple.Y;

        Debug.Assert(IsValid());
    }


    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    public IEnumerator<Complex> GetEnumerator()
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
            .AppendComplexNumber(X.Real, X.Imaginary, "G")
            .Append(", ")
            .AppendComplexNumber(Y.Real, Y.Imaginary, "G")
            .Append(")")
            .ToString();
    }
}
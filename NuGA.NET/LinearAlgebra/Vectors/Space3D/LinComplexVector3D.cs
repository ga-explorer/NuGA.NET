using System.Collections;
using System.Diagnostics;
using System.Numerics;
using System.Text;
using MathNet.Numerics;
using NuGA.NET.Structures.Text;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <summary>
/// An immutable 2-tuple of double precision numbers
/// </summary>
public readonly record struct LinComplexVector3D :
    ILinComplexVector3D,
    IEnumerable<Complex>
{
    /// <summary>
    /// Gets the zero.
    /// </summary>
    public static LinComplexVector3D Zero { get; }
        = new LinComplexVector3D(0, 0, 0);


    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    public static LinComplexVector3D operator -(LinComplexVector3D v1)
    {
        return new LinComplexVector3D(
            -v1.X,
            -v1.Y,
            -v1.Z
        );
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static LinComplexVector3D operator +(LinComplexVector3D v1, LinComplexVector3D v2)
    {
        return new LinComplexVector3D(
            v1.X + v2.X,
            v1.Y + v2.Y,
            v1.Z + v2.Z
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    public static LinComplexVector3D operator -(LinComplexVector3D v1, LinComplexVector3D v2)
    {
        return new LinComplexVector3D(
            v1.X - v2.X,
            v1.Y - v2.Y,
            v1.Z - v2.Z
        );
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    public static LinComplexVector3D operator *(LinComplexVector3D v1, double s)
    {
        return new LinComplexVector3D(
            v1.X * s,
            v1.Y * s,
            v1.Z * s
        );
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    public static LinComplexVector3D operator *(double s, LinComplexVector3D v1)
    {
        return new LinComplexVector3D(
            v1.X * s,
            v1.Y * s,
            v1.Z * s
        );
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    public static LinComplexVector3D operator /(LinComplexVector3D v1, Complex s)
    {
        s = s.Reciprocal();

        return new LinComplexVector3D(
            v1.X * s,
            v1.Y * s,
            v1.Z * s
        );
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
    /// Gets the z component.
    /// </summary>
    public Complex Z { get; }

    /// <summary>
    /// Gets the first item.
    /// </summary>
    public Complex Item1 => X;

    /// <summary>
    /// Gets the second item.
    /// </summary>
    public Complex Item2 => Y;

    /// <summary>
    /// Gets the third item.
    /// </summary>
    public Complex Item3 => Z;

    /// <summary>
    /// Get the ith component of this tuple
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    public Complex this[int index]
    {
        get
        {
            Debug.Assert(index is 0 or 1 or 2);

            return index switch
            {
                0 => X,
                1 => Y,
                2 => Z,
                _ => 0.0d
            };
        }

    }

    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsValid()
    {
        return !X.IsNaN() && !Y.IsNaN() && !Z.IsNaN();
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="LinComplexVector3D"/> type.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    public LinComplexVector3D(double x, double y, double z)
    {
        X = x;
        Y = y;
        Z = z;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinComplexVector3D"/> type.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    public LinComplexVector3D(Complex x, Complex y, Complex z)
    {
        X = x;
        Y = y;
        Z = z;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinComplexVector3D"/> type.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    public LinComplexVector3D(ILinComplexVector3D tuple)
    {
        X = tuple.X;
        Y = tuple.Y;
        Z = tuple.Z;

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
        yield return Z;
    }

    IEnumerator IEnumerable.GetEnumerator()
    {
        yield return X;
        yield return Y;
        yield return Z;
    }

    /// <inheritdoc />
    public override string ToString()
    {
        return new StringBuilder()
            .Append("(")
            .AppendComplexNumber(X.Real, X.Imaginary, "G")
            .Append(", ")
            .AppendComplexNumber(Y.Real, Y.Imaginary, "G")
            .Append(", ")
            .AppendComplexNumber(Z.Real, Z.Imaginary, "G")
            .Append(")")
            .ToString();
    }
}
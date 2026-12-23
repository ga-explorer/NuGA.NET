using System.Collections;
using System.Diagnostics;
using System.Numerics;
using System.Text;
using MathNet.Numerics;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.Structures.Text;

namespace NuGA.NET.LinearAlgebra.Tuples;

/// <summary>
/// Represents a mutable complex tuple 2-D.
/// </summary>
public sealed class MutableComplexTuple2D :
    ILinComplexVector2D,
    IEnumerable<Complex>
{
    /// <summary>
    /// Gets the real x.
    /// </summary>
    public double RealX { get; set; }

    /// <summary>
    /// Gets the imag x.
    /// </summary>
    public double ImagX { get; set; }

    /// <summary>
    /// Gets the real y.
    /// </summary>
    public double RealY { get; set; }

    /// <summary>
    /// Gets the imag y.
    /// </summary>
    public double ImagY { get; set; }


    /// <summary>
    /// Gets the x component.
    /// </summary>
    public Complex X => new Complex(RealX, ImagX);

    /// <summary>
    /// Gets the y component.
    /// </summary>
    public Complex Y => new Complex(RealY, ImagY);

    /// <summary>
    /// Gets the first item.
    /// </summary>
    public Complex Item1 => X;

    /// <summary>
    /// Gets the second item.
    /// </summary>
    public Complex Item2 => Y;

    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsValid()
    {
        return !double.IsNaN(RealX) &&
               !double.IsNaN(ImagX) &&
               !double.IsNaN(RealY) &&
               !double.IsNaN(ImagY);
    }


    /// <summary>
    /// Get or set the ith component of this tuple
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
        set
        {
            Debug.Assert(!value.IsNaN());
            Debug.Assert(index is 0 or 1);

            if (index == 0)
            {
                RealX = value.Real;
                ImagX = value.Imaginary;
            }
            else if (index == 1)
            {
                RealY = value.Real;
                ImagY = value.Imaginary;
            }
        }
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="MutableComplexTuple2D"/> type.
    /// </summary>
    public MutableComplexTuple2D()
    {
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="MutableComplexTuple2D"/> type.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    public MutableComplexTuple2D(double x, double y)
    {
        RealX = x;
        RealY = y;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="MutableComplexTuple2D"/> type.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    public MutableComplexTuple2D(Complex x, Complex y)
    {
        RealX = x.Real;
        RealY = y.Real;

        ImagX = x.Imaginary;
        ImagY = y.Imaginary;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="MutableComplexTuple2D"/> type.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    public MutableComplexTuple2D(ILinFloat64Vector2D tuple)
    {
        RealX = tuple.X;
        RealY = tuple.Y;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="MutableComplexTuple2D"/> type.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    public MutableComplexTuple2D(ILinComplexVector2D tuple)
    {
        RealX = tuple.X.Real;
        RealY = tuple.Y.Real;

        ImagX = tuple.X.Imaginary;
        ImagY = tuple.Y.Imaginary;

        Debug.Assert(IsValid());
    }


    /// <summary>
    /// Sets the tuple.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    public MutableComplexTuple2D SetTuple(double x, double y)
    {
        RealX = x;
        RealY = y;

        ImagX = 0d;
        ImagY = 0d;

        Debug.Assert(IsValid());

        return this;
    }

    /// <summary>
    /// Sets the tuple.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    public MutableComplexTuple2D SetTuple(Complex x, Complex y)
    {
        RealX = x.Real;
        RealY = y.Real;

        ImagX = x.Imaginary;
        ImagY = y.Imaginary;

        Debug.Assert(IsValid());

        return this;
    }

    /// <summary>
    /// Sets the tuple.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public MutableComplexTuple2D SetTuple(ILinFloat64Vector2D tuple)
    {
        RealX = tuple.X;
        RealY = tuple.Y;

        ImagX = 0d;
        ImagY = 0d;

        Debug.Assert(IsValid());

        return this;
    }

    /// <summary>
    /// Sets the tuple.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public MutableComplexTuple2D SetTuple(ILinComplexVector2D tuple)
    {
        RealX = tuple.X.Real;
        RealY = tuple.Y.Real;

        ImagX = tuple.X.Imaginary;
        ImagY = tuple.Y.Imaginary;

        Debug.Assert(IsValid());

        return this;
    }


    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    public IEnumerator<Complex> GetEnumerator()
    {
        yield return new Complex(RealX, ImagX);
        yield return new Complex(RealY, ImagY);
    }

    IEnumerator IEnumerable.GetEnumerator()
    {
        yield return new Complex(RealX, ImagX);
        yield return new Complex(RealY, ImagY);
    }


    /// <inheritdoc />
    public override string ToString()
    {
        return new StringBuilder()
            .Append("(")
            .AppendComplexNumber(RealX, ImagX, "G")
            .Append(", ")
            .AppendComplexNumber(RealY, ImagY, "G")
            .Append(")")
            .ToString();
    }
}
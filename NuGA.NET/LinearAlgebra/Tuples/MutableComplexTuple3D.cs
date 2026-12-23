using System.Collections;
using System.Diagnostics;
using System.Numerics;
using System.Text;
using MathNet.Numerics;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Structures.Text;

namespace NuGA.NET.LinearAlgebra.Tuples;

/// <summary>
/// Represents a mutable complex tuple 3-D.
/// </summary>
public sealed class MutableComplexTuple3D : ILinComplexVector3D, IEnumerable<Complex>
{
    /// <summary>
    /// Gets the real x.
    /// </summary>
    public double RealX { get; set; }

    /// <summary>
    /// Gets the real y.
    /// </summary>
    public double RealY { get; set; }

    /// <summary>
    /// Gets the real z.
    /// </summary>
    public double RealZ { get; set; }


    /// <summary>
    /// Gets the imag x.
    /// </summary>
    public double ImagX { get; set; }

    /// <summary>
    /// Gets the imag y.
    /// </summary>
    public double ImagY { get; set; }

    /// <summary>
    /// Gets the imag z.
    /// </summary>
    public double ImagZ { get; set; }


    /// <summary>
    /// Gets the x component.
    /// </summary>
    public Complex X => new Complex(RealX, ImagX);

    /// <summary>
    /// Gets the y component.
    /// </summary>
    public Complex Y => new Complex(RealY, ImagY);

    /// <summary>
    /// Gets the z component.
    /// </summary>
    public Complex Z => new Complex(RealZ, ImagZ);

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
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsValid()
    {
        return !double.IsNaN(RealX) &&
               !double.IsNaN(ImagX) &&
               !double.IsNaN(RealY) &&
               !double.IsNaN(ImagY) &&
               !double.IsNaN(RealZ) &&
               !double.IsNaN(ImagZ);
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
            Debug.Assert(index is 0 or 1 or 2);

            if (index == 0) return X;
            if (index == 1) return Y;
            if (index == 2) return Z;

            return 0.0d;
        }
        set
        {
            Debug.Assert(!value.IsNaN());
            Debug.Assert(index is 0 or 1 or 2);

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
            else if (index == 2)
            {
                RealZ = value.Real;
                ImagZ = value.Imaginary;
            }
        }
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="MutableComplexTuple3D"/> type.
    /// </summary>
    public MutableComplexTuple3D()
    {
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="MutableComplexTuple3D"/> type.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    public MutableComplexTuple3D(double x, double y, double z)
    {
        RealX = x;
        RealY = y;
        RealZ = z;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="MutableComplexTuple3D"/> type.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    public MutableComplexTuple3D(Complex x, Complex y, Complex z)
    {
        RealX = x.Real;
        RealY = y.Real;
        RealZ = z.Real;

        ImagX = x.Imaginary;
        ImagY = y.Imaginary;
        ImagZ = z.Imaginary;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="MutableComplexTuple3D"/> type.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    public MutableComplexTuple3D(ILinFloat64Vector3D tuple)
    {
        RealX = tuple.X;
        RealY = tuple.Y;
        RealZ = tuple.Z;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="MutableComplexTuple3D"/> type.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    public MutableComplexTuple3D(ILinComplexVector3D tuple)
    {
        RealX = tuple.X.Real;
        RealY = tuple.Y.Real;
        RealZ = tuple.Z.Real;

        ImagX = tuple.X.Imaginary;
        ImagY = tuple.Y.Imaginary;
        ImagZ = tuple.Z.Imaginary;

        Debug.Assert(IsValid());
    }


    /// <summary>
    /// Sets the tuple.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The result.</returns>
    public MutableComplexTuple3D SetTuple(double x, double y, double z)
    {
        RealX = x;
        RealY = y;
        RealZ = z;

        Debug.Assert(IsValid());

        return this;
    }

    /// <summary>
    /// Sets the real tuple.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The result.</returns>
    public MutableComplexTuple3D SetRealTuple(double x, double y, double z)
    {
        RealX = x;
        RealY = y;
        RealZ = z;

        Debug.Assert(IsValid());

        return this;
    }

    /// <summary>
    /// Sets the imaginary tuple.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The result.</returns>
    public MutableComplexTuple3D SetImaginaryTuple(double x, double y, double z)
    {
        ImagX = x;
        ImagY = y;
        ImagZ = z;

        Debug.Assert(IsValid());

        return this;
    }

    /// <summary>
    /// Sets the tuple.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The result.</returns>
    public MutableComplexTuple3D SetTuple(Complex x, Complex y, Complex z)
    {
        RealX = x.Real;
        RealY = y.Real;
        RealZ = z.Real;

        ImagX = x.Imaginary;
        ImagY = y.Imaginary;
        ImagZ = z.Imaginary;

        Debug.Assert(IsValid());

        return this;
    }

    /// <summary>
    /// Sets the tuple.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public MutableComplexTuple3D SetTuple(ILinFloat64Vector3D tuple)
    {
        RealX = tuple.X;
        RealY = tuple.Y;
        RealZ = tuple.Z;

        ImagX = 0;
        ImagY = 0;
        ImagZ = 0;

        Debug.Assert(IsValid());

        return this;
    }

    /// <summary>
    /// Sets the real tuple.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public MutableComplexTuple3D SetRealTuple(ILinFloat64Vector3D tuple)
    {
        RealX = tuple.X;
        RealY = tuple.Y;
        RealZ = tuple.Z;

        Debug.Assert(IsValid());

        return this;
    }

    /// <summary>
    /// Sets the imaginary tuple.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public MutableComplexTuple3D SetImaginaryTuple(ILinFloat64Vector3D tuple)
    {
        ImagX = tuple.X;
        ImagY = tuple.Y;
        ImagZ = tuple.Z;

        Debug.Assert(IsValid());

        return this;
    }

    /// <summary>
    /// Sets the tuple.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public MutableComplexTuple3D SetTuple(ILinComplexVector3D tuple)
    {
        RealX = tuple.X.Real;
        RealY = tuple.Y.Real;
        RealZ = tuple.Z.Real;

        ImagX = tuple.X.Imaginary;
        ImagY = tuple.Y.Imaginary;
        ImagZ = tuple.Z.Imaginary;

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
        yield return new Complex(RealZ, ImagZ);
    }

    IEnumerator IEnumerable.GetEnumerator()
    {
        yield return new Complex(RealX, ImagX);
        yield return new Complex(RealY, ImagY);
        yield return new Complex(RealZ, ImagZ);
    }


    /// <inheritdoc />
    public override string ToString()
    {
        return new StringBuilder()
            .Append("(")
            .AppendComplexNumber(RealX, ImagX, "G")
            .Append(", ")
            .AppendComplexNumber(RealY, ImagY, "G")
            .Append(", ")
            .AppendComplexNumber(RealZ, ImagZ, "G")
            .Append(")")
            .ToString();
    }
}
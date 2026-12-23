using System.Diagnostics;
using System.Text;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Tuples;

/// <summary>
/// Represents a vector composer 2-D.
/// </summary>
public sealed class LinFloat64VectorComposer2D :
    ILinFloat64Vector2D
{
    /// <summary>
    /// Gets the x component.
    /// </summary>
    public double X
    {
        get;
        private set => field = value.IsValid() ? value : throw new InvalidOperationException();
    }

    /// <summary>
    /// Gets the y component.
    /// </summary>
    public double Y
    {
        get;
        private set => field = value.IsValid() ? value : throw new InvalidOperationException();
    }

    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 2;

    /// <summary>
    /// Gets the first item.
    /// </summary>
    public double Item1
        => X;

    /// <summary>
    /// Gets the second item.
    /// </summary>
    public double Item2
        => Y;

    /// <summary>
    /// Get or set the ith component of this tuple
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    public double this[int index]
    {
        get
        {
            return index switch
            {
                0 => X,
                1 => Y,
                _ => 0.0d
            };
        }
        set
        {
            if (index == 0) 
                X = value;
            else if (index == 1) 
                Y = value;
            else 
                throw new IndexOutOfRangeException();
        }
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64VectorComposer2D"/> type.
    /// </summary>
    public LinFloat64VectorComposer2D()
    {
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64VectorComposer2D"/> type.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    public LinFloat64VectorComposer2D(double x, double y)
    {
        X = x;
        Y = y;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64VectorComposer2D"/> type.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    public LinFloat64VectorComposer2D(IPair<double> tuple)
    {
        X = tuple.Item1;
        Y = tuple.Item2;

        Debug.Assert(IsValid());
    }
    
    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64VectorComposer2D"/> type.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    public LinFloat64VectorComposer2D(LinFloat64Vector2D tuple)
    {
        X = tuple.X;
        Y = tuple.Y;

        Debug.Assert(IsValid());
    }


    /// <summary>
    /// Sets the tuple.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer2D SetTuple(double x, double y)
    {
        X = x;
        Y = y;

        return this;
    }

    /// <summary>
    /// Sets the tuple.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer2D SetTuple(ILinFloat64Vector2D tuple)
    {
        X = tuple.X;
        Y = tuple.Y;

        return this;
    }
    
    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool IsValid()
    {
        return X.IsValid() &&
               Y.IsValid();
    }

    /// <summary>
    /// Sets this object to zero.
    /// </summary>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer2D SetToZero()
    {
        X = 0;
        Y = 0;

        return this;
    }

    /// <summary>
    /// Sets the direction.
    /// </summary>
    /// <param name="direction">The direction.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer2D SetDirection(ILinFloat64Vector2D direction)
    {
        var oldLength2 =
            direction.X * direction.X +
            direction.Y * direction.Y;

        var newLength2 = X * X + Y * Y;

        var s = Math.Sqrt(newLength2 / oldLength2);

        X = direction.X * s;
        Y = direction.Y * s;

        Debug.Assert(IsValid());

        return this;
    }

    /// <summary>
    /// Sets the length.
    /// </summary>
    /// <param name="d">The d.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer2D SetLength(double d)
    {
        var s = d / Math.Sqrt(X * X + Y * Y);

        X = X * s;
        Y = Y * s;

        Debug.Assert(IsValid());

        return this;
    }

    /// <summary>
    /// Sets the length to unit.
    /// </summary>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer2D SetLengthToUnit()
    {
        var s = 1 / Math.Sqrt(X * X + Y * Y);

        X = X * s;
        Y = Y * s;

        Debug.Assert(IsValid());

        return this;
    }

    /// <summary>
    /// Sets this object to negative.
    /// </summary>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer2D SetToNegative()
    {
        X = -X;
        Y = -Y;

        return this;
    }

    /// <summary>
    /// Sets this object to same side.
    /// </summary>
    /// <param name="direction">The direction.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer2D SetToSameSide(ILinFloat64Vector2D direction)
    {
        if (!(X * direction.X + Y * direction.Y).IsNegative())
            return this;

        X = -X;
        Y = -Y;

        return this;
    }

    /// <summary>
    /// Sets this object to other side.
    /// </summary>
    /// <param name="direction">The direction.</param>
    /// <returns>The result.</returns>
    public LinFloat64VectorComposer2D SetToOtherSide(ILinFloat64Vector2D direction)
    {
        if (!(X * direction.X + Y * direction.Y).IsPositive())
            return this;

        X = -X;
        Y = -Y;

        return this;
    }


    /// <inheritdoc />
    public override string ToString()
    {
        return new StringBuilder()
            .Append("(")
            .Append(X.ToString("G"))
            .Append(", ")
            .Append(Y.ToString("G"))
            .Append(")")
            .ToString();
    }
}
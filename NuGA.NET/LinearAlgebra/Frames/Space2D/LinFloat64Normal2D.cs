using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Frames.Space2D;

/// <summary>
/// Represents a normal 2-D.
/// </summary>
public sealed class LinFloat64Normal2D :
    ILinFloat64Vector2D
{
    /// <summary>
    /// Gets the x component.
    /// </summary>
    public double X { get; private set; }

    /// <summary>
    /// Gets the y component.
    /// </summary>
    public double Y { get; private set; }
    
    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index">The index.</param>
    public double this[int index] 
        => index switch
        {
            0 => X,
            1 => Y,
            _ => Float64Scalar.Zero
        };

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
    /// Initializes a new instance of the <see cref="LinFloat64Normal2D"/> type.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Normal2D()
    {
        X = 0;
        Y = 0;
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64Normal2D"/> type.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Normal2D(double x, double y)
    {
        X = x;
        Y = y;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64Normal2D"/> type.
    /// </summary>
    /// <param name="normal">The normal.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Normal2D(ILinFloat64Vector2D normal)
    {
        X = normal.X;
        Y = normal.Y;

        Debug.Assert(IsValid());
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return X.IsValid() &&
               Y.IsValid();
    }

    /// <summary>
    /// Reset the normal to zero
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Reset()
    {
        X = 0;
        Y = 0;
    }

    /// <summary>
    /// Set the normal to the given value
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Set(double x, double y)
    {
        X = x;
        Y = y;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Set the normal to the given value
    /// </summary>
    /// <param name="normalPair">The normal pair.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Set(IPair<double> normalPair)
    {
        X = normalPair.Item1;
        Y = normalPair.Item2;

        Debug.Assert(IsValid());
    }
    
    /// <summary>
    /// Set the normal to the given value
    /// </summary>
    /// <param name="normalPair">The normal pair.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Set(LinFloat64Vector2D normalPair)
    {
        X = normalPair.Item1;
        Y = normalPair.Item2;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Add the given vector to the normal of this vertex
    /// </summary>
    /// <param name="dx">The dx.</param>
    /// <param name="dy">The dy.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Update(double dx, double dy)
    {
        X += dx;
        Y += dy;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Add the given vector to this normal
    /// </summary>
    /// <param name="normalPair">The normal pair.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Update(IPair<double> normalPair)
    {
        X += normalPair.Item1;
        Y += normalPair.Item2;

        Debug.Assert(IsValid());
    }
    
    /// <summary>
    /// Add the given vector to this normal
    /// </summary>
    /// <param name="normalPair">The normal pair.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Update(LinFloat64Vector2D normalPair)
    {
        X += normalPair.Item1;
        Y += normalPair.Item2;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Make the normal vector of this vertex a unit vector if not near zero
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void MakeUnit()
    {
        var s = Math.Sqrt(X * X + Y * Y);
        if (s.IsNearZero())
            return;

        s = 1.0d / s;
        X *= s;
        Y *= s;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Reverse the direction of the normal and make its length 1
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void MakeNegativeUnit()
    {
        var s = Math.Sqrt(X * X + Y * Y);
        if (s.IsNearZero())
            return;

        s = -1.0d / s;
        X *= s;
        Y *= s;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Reverse the direction of the normal
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void MakeNegative()
    {
        X = -X;
        Y = -Y;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Gets the negative.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Normal2D GetNegative()
    {
        return new LinFloat64Normal2D(-X, -Y);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return $"({X:G}, {Y:G})";
    }
}
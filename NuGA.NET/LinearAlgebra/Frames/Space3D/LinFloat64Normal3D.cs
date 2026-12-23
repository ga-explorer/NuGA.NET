using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Frames.Space3D;

/// <summary>
/// Represents a normal 3-D.
/// </summary>
public sealed record LinFloat64Normal3D :
    ILinFloat64Vector3D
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
    /// Gets the z component.
    /// </summary>
    public double Z
    {
        get;
        private set => field = value.IsValid() ? value : throw new InvalidOperationException();
    }

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index">The index.</param>
    public double this[int index] 
        => index switch
        {
            0 => X,
            1 => Y,
            2 => Z,
            _ => Float64Scalar.Zero
        };

    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 3;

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
    /// Gets the third item.
    /// </summary>
    public double Item3
        => Z;


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64Normal3D"/> type.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Normal3D()
    {
        X = 0;
        Y = 0;
        Z = 0;
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64Normal3D"/> type.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Normal3D(double x, double y, double z)
    {
        X = x;
        Y = y;
        Z = z;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64Normal3D"/> type.
    /// </summary>
    /// <param name="normal">The normal.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Normal3D(ILinFloat64Vector3D normal)
    {
        X = normal.X;
        Y = normal.Y;
        Z = normal.Z;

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
               Y.IsValid() &&
               Z.IsValid();
    }

    /// <summary>
    /// Reset the normal to zero
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Reset()
    {
        X = 0;
        Y = 0;
        Z = 0;
    }

    /// <summary>
    /// Set the normal to the given value
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Set(double x, double y, double z)
    {
        X = x;
        Y = y;
        Z = z;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Set the normal to the given value
    /// </summary>
    /// <param name="normalTriplet">The normal triplet.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Set(ITriplet<double> normalTriplet)
    {
        X = normalTriplet.Item1;
        Y = normalTriplet.Item2;
        Z = normalTriplet.Item3;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Add the given vector to the normal of this vertex
    /// </summary>
    /// <param name="dx">The dx.</param>
    /// <param name="dy">The dy.</param>
    /// <param name="dz">The dz.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Update(double dx, double dy, double dz)
    {
        X += dx;
        Y += dy;
        Z += dz;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Add the given vector to this normal
    /// </summary>
    /// <param name="normalTriplet">The normal triplet.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Update(ITriplet<double> normalTriplet)
    {
        X += normalTriplet.Item1;
        Y += normalTriplet.Item2;
        Z += normalTriplet.Item3;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Make the normal vector of this vertex a unit vector if not near zero
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void MakeUnit()
    {
        var s = Math.Sqrt(X * X + Y * Y + Z * Z);
        if (s.IsNearZero())
            return;

        s = 1.0d / s;
        X *= s;
        Y *= s;
        Z *= s;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Reverse the direction of the normal and make its length 1
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void MakeNegativeUnit()
    {
        var s = Math.Sqrt(X * X + Y * Y + Z * Z);
        if (s.IsNearZero())
            return;

        s = -1.0d / s;
        X *= s;
        Y *= s;
        Z *= s;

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
        Z = -Z;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Gets the negative.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Normal3D GetNegative()
    {
        return new LinFloat64Normal3D(-X, -Y, -Z);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return $"({X:G}, {Y:G}, {Z:G})";
    }
}
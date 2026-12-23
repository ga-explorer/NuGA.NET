using System.Collections;
using System.Runtime.CompilerServices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Vectors.Space2D;

/// <summary>
/// Gets the i Float64 scalar.
/// </summary>
public readonly record struct LinFloat64Scalar2D :
    ILinFloat64Multivector2D,
    IFloat64Scalar
{
    /// <summary>
    /// Gets the zero.
    /// </summary>
    public static LinFloat64Scalar2D Zero { get; }
        = new LinFloat64Scalar2D(Float64Scalar.Zero);

    /// <summary>
    /// Gets the basis vector e0.
    /// </summary>
    public static LinFloat64Scalar2D E0 { get; }
        = new LinFloat64Scalar2D(Float64Scalar.One);

    /// <summary>
    /// Gets the negative basis vector e0.
    /// </summary>
    public static LinFloat64Scalar2D NegativeE0 { get; }
        = new LinFloat64Scalar2D(Float64Scalar.NegativeOne);


    /// <summary>
    /// Creates a scalar 2-D.
    /// </summary>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D Create(double scalar)
    {
        if (scalar.IsZero())
            return Zero;

        if (scalar.IsOne())
            return E0;

        if (scalar.IsMinusOne())
            return NegativeE0;

        return new LinFloat64Scalar2D(scalar);
    }


    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D operator +(LinFloat64Scalar2D v1)
    {
        return v1;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D operator -(LinFloat64Scalar2D v1)
    {
        return new LinFloat64Scalar2D(-v1.Scalar);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D operator +(LinFloat64Scalar2D v1, double v2)
    {
        return new LinFloat64Scalar2D(v1.Scalar + v2);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D operator +(double v1, LinFloat64Scalar2D v2)
    {
        return new LinFloat64Scalar2D(v1 + v2.Scalar);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D operator +(LinFloat64Scalar2D v1, LinFloat64Scalar2D v2)
    {
        return new LinFloat64Scalar2D(v1.Scalar + v2.Scalar);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D operator -(LinFloat64Scalar2D v1, double v2)
    {
        return new LinFloat64Scalar2D(v1.Scalar - v2);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D operator -(double v1, LinFloat64Scalar2D v2)
    {
        return new LinFloat64Scalar2D(v1 - v2.Scalar);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D operator -(LinFloat64Scalar2D v1, LinFloat64Scalar2D v2)
    {
        return new LinFloat64Scalar2D(v1.Scalar - v2.Scalar);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D operator *(LinFloat64Scalar2D v1, double v2)
    {
        return new LinFloat64Scalar2D(v1.Scalar * v2);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D operator *(double v1, LinFloat64Scalar2D v2)
    {
        return new LinFloat64Scalar2D(v1 * v2.Scalar);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D operator *(LinFloat64Scalar2D v1, LinFloat64Scalar2D v2)
    {
        return new LinFloat64Scalar2D(v1.Scalar * v2.Scalar);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D operator /(LinFloat64Scalar2D v1, double v2)
    {
        return new LinFloat64Scalar2D(v1.Scalar / v2);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D operator /(double v1, LinFloat64Scalar2D v2)
    {
        return new LinFloat64Scalar2D(v1 / v2.Scalar);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar2D operator /(LinFloat64Scalar2D v1, LinFloat64Scalar2D v2)
    {
        return new LinFloat64Scalar2D(v1.Scalar / v2.Scalar);
    }


    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 3;

    /// <summary>
    /// Gets the scalar.
    /// </summary>
    public Float64Scalar Scalar { get; }

    /// <summary>
    /// Gets the coefficient of the basis vector e1.
    /// </summary>
    public Float64Scalar Scalar1
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis vector e2.
    /// </summary>
    public Float64Scalar Scalar2
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e12.
    /// </summary>
    public Float64Scalar Scalar12
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the count.
    /// </summary>
    public int Count
        => 4;

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index">The index.</param>
    public Float64Scalar this[int index]
    {
        get
        {
            if (index is < 0 or > 3)
                throw new IndexOutOfRangeException();

            return index == 0
                ? Scalar
                : Float64Scalar.Zero;
        }
    }
    
    /// <summary>
    /// Gets the scalar value.
    /// </summary>
    public double ScalarValue 
        => Scalar.ScalarValue;


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Scalar2D(Float64Scalar scalar)
    {
        Scalar = scalar;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return Scalar.IsValid();
    }

    /// <summary>
    /// Determines whether this object is zero.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZero()
    {
        return Scalar.IsZero();
    }

    /// <summary>
    /// Determines whether this object is nearly zero, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearZero(double tolerance = Float64Utils.DefaultTolerance)
    {
        return Scalar.IsNearZero(tolerance);
    }
    
    /// <summary>
    /// Converts this object to a scalar.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar ToScalar()
    {
        return Scalar;
    }

    /// <summary>
    /// Computes the Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2Norm()
    {
        return Scalar.Abs();
    }

    /// <summary>
    /// Computes the squared Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2NormSquared()
    {
        return Scalar.Square();
    }

    /// <summary>
    /// Converts this object to a multivector 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector2D ToMultivector2D()
    {
        return LinFloat64Multivector2D.Create(this);
    }

    /// <summary>
    /// Negates the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D Negative()
    {
        return new LinFloat64Scalar2D(-Scalar);
    }

    /// <summary>
    /// Computes the grade involution.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D GradeInvolution()
    {
        return this;
    }

    /// <summary>
    /// Reverses the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D Reverse()
    {
        return this;
    }

    /// <summary>
    /// Computes the Clifford conjugate.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D CliffordConjugate()
    {
        return this;
    }

    /// <summary>
    /// Inverts the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D Inverse()
    {
        return IsZero()
            ? throw new InvalidOperationException()
            : new LinFloat64Scalar2D(Scalar.Inverse());
    }


    /// <summary>
    /// Computes the direction to unit normal 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D DirectionToUnitNormal2D()
    {
        if (Scalar.IsZero())
            return LinFloat64Bivector2D.E12;

        return Scalar.IsPositive()
            ? LinFloat64Bivector2D.E12
            : LinFloat64Bivector2D.E21;
    }

    /// <summary>
    /// Computes the direction to normal 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D DirectionToNormal2D()
    {
        if (Scalar.IsZero())
            return LinFloat64Bivector2D.E12;

        return LinFloat64Bivector2D.Create(1d / Scalar.ScalarValue);
    }

    /// <summary>
    /// Computes the direction to normal 2-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D DirectionToNormal2D(double scalingFactor)
    {
        if (Scalar.IsZero())
            return LinFloat64Bivector2D.E12;

        return LinFloat64Bivector2D.Create(scalingFactor / Scalar.ScalarValue);
    }

    /// <summary>
    /// Computes the normal to unit direction 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D NormalToUnitDirection2D()
    {
        if (Scalar.IsZero())
            return LinFloat64Bivector2D.E12;

        return Scalar.IsPositive()
            ? LinFloat64Bivector2D.E12
            : LinFloat64Bivector2D.E21;
    }

    /// <summary>
    /// Computes the normal to direction 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D NormalToDirection2D()
    {
        if (Scalar.IsZero())
            return LinFloat64Bivector2D.E12;

        return LinFloat64Bivector2D.Create(1d / Scalar.ScalarValue);
    }

    /// <summary>
    /// Computes the normal to direction 2-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D NormalToDirection2D(double scalingFactor)
    {
        if (Scalar.IsZero())
            return LinFloat64Bivector2D.E12;

        return LinFloat64Bivector2D.Create(scalingFactor / Scalar.ScalarValue);
    }


    /// <summary>
    /// Computes the dual 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D Dual2D()
    {
        return LinFloat64Bivector2D.Create(-Scalar);
    }

    /// <summary>
    /// Computes the un dual 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D UnDual2D()
    {
        return LinFloat64Bivector2D.Create(Scalar);
    }

    
    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D Op(LinFloat64Scalar2D mv2)
    {
        return Create(
            Scalar * mv2.Scalar
        );
    }

    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D Op(LinFloat64Vector2D mv2)
    {
        return LinFloat64Vector2D.Create(
            Scalar * mv2.Scalar1,
            Scalar * mv2.Scalar2
        );
    }

    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D Op(LinFloat64Bivector2D mv2)
    {
        return LinFloat64Bivector2D.Create(
            Scalar * mv2.Scalar12
        );
    }

    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector2D Op(LinFloat64Multivector2D mv2)
    {
        var mv = LinFloat64Multivector2D.Zero;

        if (!mv2.KVector0.IsZero())
            mv += Op(mv2.KVector0);

        if (!mv2.KVector1.IsZero())
            mv += Op(mv2.KVector1);

        if (!mv2.KVector2.IsZero())
            mv += Op(mv2.KVector2);

        return mv;
    }


    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Scalar2D mv2)
    {
        return Scalar * mv2.Scalar;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Vector2D mv2)
    {
        return Float64Scalar.Zero;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Bivector2D mv2)
    {
        return Float64Scalar.Zero;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Multivector2D mv2)
    {
        var mv = 0d;

        if (!IsZero() && !mv2.KVector0.IsZero())
            mv += Sp(mv2.KVector0);

        return mv;
    }




    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<Float64Scalar> GetEnumerator()
    {
        yield return Scalar;
        yield return Scalar1;
        yield return Scalar2;
        yield return Scalar12;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return $"({Scalar})<>";
    }

}
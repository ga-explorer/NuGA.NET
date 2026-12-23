using System.Collections;
using System.Runtime.CompilerServices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <summary>
/// Gets the i Float64 scalar.
/// </summary>
public readonly record struct LinFloat64Scalar3D :
    ILinFloat64KVector3D,
    IFloat64Scalar
{
    /// <summary>
    /// Gets the zero.
    /// </summary>
    public static LinFloat64Scalar3D Zero { get; }
        = new LinFloat64Scalar3D(Float64Scalar.Zero);

    /// <summary>
    /// Gets the one.
    /// </summary>
    public static LinFloat64Scalar3D One { get; }
        = new LinFloat64Scalar3D(1d);

    /// <summary>
    /// Gets the basis vector e0.
    /// </summary>
    public static LinFloat64Scalar3D E0 { get; }
        = new LinFloat64Scalar3D(1d);

    /// <summary>
    /// Gets the negative basis vector e0.
    /// </summary>
    public static LinFloat64Scalar3D NegativeE0 { get; }
        = new LinFloat64Scalar3D(-1d);


    /// <summary>
    /// Creates a scalar 3-D.
    /// </summary>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D Create(double scalar)
    {
        if (scalar.IsZero())
            return Zero;

        if (scalar.IsOne())
            return E0;

        if (scalar.IsNegativeOne())
            return NegativeE0;

        return new LinFloat64Scalar3D(scalar);
    }


    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D operator +(LinFloat64Scalar3D v1)
    {
        return v1;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D operator -(LinFloat64Scalar3D v1)
    {
        return new LinFloat64Scalar3D(-v1.Scalar);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D operator +(LinFloat64Scalar3D v1, double v2)
    {
        return new LinFloat64Scalar3D(v1.Scalar + v2);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D operator +(double v1, LinFloat64Scalar3D v2)
    {
        return new LinFloat64Scalar3D(v1 + v2.Scalar);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D operator +(LinFloat64Scalar3D v1, LinFloat64Scalar3D v2)
    {
        return new LinFloat64Scalar3D(v1.Scalar + v2.Scalar);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D operator -(LinFloat64Scalar3D v1, double v2)
    {
        return new LinFloat64Scalar3D(v1.Scalar - v2);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D operator -(double v1, LinFloat64Scalar3D v2)
    {
        return new LinFloat64Scalar3D(v1 - v2.Scalar);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D operator -(LinFloat64Scalar3D v1, LinFloat64Scalar3D v2)
    {
        return new LinFloat64Scalar3D(v1.Scalar - v2.Scalar);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D operator *(LinFloat64Scalar3D v1, double v2)
    {
        return new LinFloat64Scalar3D(v1.Scalar * v2);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D operator *(double v1, LinFloat64Scalar3D v2)
    {
        return new LinFloat64Scalar3D(v1 * v2.Scalar);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D operator *(LinFloat64Scalar3D v1, LinFloat64Scalar3D v2)
    {
        return new LinFloat64Scalar3D(v1.Scalar * v2.Scalar);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D operator /(LinFloat64Scalar3D v1, double v2)
    {
        return new LinFloat64Scalar3D(v1.Scalar / v2);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D operator /(double v1, LinFloat64Scalar3D v2)
    {
        return new LinFloat64Scalar3D(v1 / v2.Scalar);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Scalar3D operator /(LinFloat64Scalar3D v1, LinFloat64Scalar3D v2)
    {
        return new LinFloat64Scalar3D(v1.Scalar / v2.Scalar);
    }


    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 3;

    /// <summary>
    /// Gets the grade.
    /// </summary>
    public int Grade
        => 0;

    /// <summary>
    /// Gets the scalar.
    /// </summary>
    public double Scalar { get; }

    /// <summary>
    /// Gets the coefficient of the basis vector e1.
    /// </summary>
    public double Scalar1
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis vector e2.
    /// </summary>
    public double Scalar2
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis vector e3.
    /// </summary>
    public double Scalar3
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e12.
    /// </summary>
    public double Scalar12
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e13.
    /// </summary>
    public double Scalar13
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e23.
    /// </summary>
    public double Scalar23
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e123.
    /// </summary>
    public double Scalar123
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the count.
    /// </summary>
    public int Count
        => 8;

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index">The index.</param>
    public Float64Scalar this[int index]
    {
        get
        {
            if (index is < 0 or > 7)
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
        => Scalar;


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Scalar3D(double scalar)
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
    /// Converts this object to a scalar.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar ToScalar()
    {
        return Scalar;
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
    /// Converts this object to a multivector 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector3D ToMultivector3D()
    {
        return LinFloat64Multivector3D.Create(this);
    }

    /// <summary>
    /// Negates the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Negative()
    {
        return new LinFloat64Scalar3D(-Scalar);
    }

    /// <summary>
    /// Computes the grade involution.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D GradeInvolution()
    {
        return this;
    }

    /// <summary>
    /// Reverses the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Reverse()
    {
        return this;
    }

    /// <summary>
    /// Computes the Clifford conjugate.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D CliffordConjugate()
    {
        return this;
    }

    /// <summary>
    /// Inverts the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Inverse()
    {
        return IsZero()
            ? throw new InvalidOperationException()
            : new LinFloat64Scalar3D(Scalar.Inverse());
    }


    /// <summary>
    /// Computes the direction to unit normal 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D DirectionToUnitNormal3D()
    {
        if (Scalar.IsZero())
            return LinFloat64Trivector3D.E123;

        return Scalar.IsPositive()
            ? LinFloat64Trivector3D.E123
            : LinFloat64Trivector3D.NegativeE123;
    }

    /// <summary>
    /// Computes the direction to normal 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D DirectionToNormal3D()
    {
        if (Scalar.IsZero())
            return LinFloat64Trivector3D.E123;

        return LinFloat64Trivector3D.Create(1d / Scalar);
    }

    /// <summary>
    /// Computes the direction to normal 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D DirectionToNormal3D(double scalingFactor)
    {
        if (Scalar.IsZero())
            return LinFloat64Trivector3D.E123;

        return LinFloat64Trivector3D.Create(scalingFactor / Scalar);
    }

    /// <summary>
    /// Computes the normal to unit direction 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D NormalToUnitDirection3D()
    {
        if (Scalar.IsZero())
            return LinFloat64Trivector3D.E123;

        return Scalar.IsPositive()
            ? LinFloat64Trivector3D.E123
            : LinFloat64Trivector3D.NegativeE123;
    }

    /// <summary>
    /// Computes the normal to direction 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D NormalToDirection3D()
    {
        if (Scalar.IsZero())
            return LinFloat64Trivector3D.E123;

        return LinFloat64Trivector3D.Create(1d / Scalar);
    }

    /// <summary>
    /// Computes the normal to direction 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D NormalToDirection3D(double scalingFactor)
    {
        if (Scalar.IsZero())
            return LinFloat64Trivector3D.E123;

        return LinFloat64Trivector3D.Create(scalingFactor / Scalar);
    }


    /// <summary>
    /// Computes the dual.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D Dual()
    {
        // The dual is the contraction on the inverse pseudo-scalar -e123
        return LinFloat64Trivector3D.Create(-Scalar);
    }

    /// <summary>
    /// Computes the un dual.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D UnDual()
    {
        return LinFloat64Trivector3D.Create(Scalar);
    }


    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Scalar3D mv2)
    {
        return Scalar * mv2.Scalar;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Vector3D mv2)
    {
        return Float64Scalar.Zero;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Bivector3D mv2)
    {
        return Float64Scalar.Zero;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Trivector3D mv2)
    {
        return Float64Scalar.Zero;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Multivector3D mv2)
    {
        var mv = 0d;

        if (!IsZero() && !mv2.KVector0.IsZero())
            mv += Sp(mv2.KVector0);

        return mv;
    }
    
    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Op(LinFloat64Scalar3D mv2)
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
    public LinFloat64Vector3D Op(LinFloat64Vector3D mv2)
    {
        return LinFloat64Vector3D.Create(
            Scalar * mv2.Scalar1,
            Scalar * mv2.Scalar2,
            Scalar * mv2.Scalar3
        );
    }

    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D Op(LinFloat64Bivector3D mv2)
    {
        return LinFloat64Bivector3D.Create(
            Scalar * mv2.Xy,
            Scalar * mv2.Xz,
            Scalar * mv2.Yz
        );
    }

    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D Op(LinFloat64Trivector3D mv2)
    {
        return LinFloat64Trivector3D.Create(
            Scalar * mv2.Scalar123
        );
    }

    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector3D Op(LinFloat64Multivector3D mv2)
    {
        var mv = LinFloat64Multivector3D.Zero;

        if (!mv2.KVector0.IsZero())
            mv += Op(mv2.KVector0);

        if (!mv2.KVector1.IsZero())
            mv += Op(mv2.KVector1);

        if (!mv2.KVector2.IsZero())
            mv += Op(mv2.KVector2);

        if (!mv2.KVector3.IsZero())
            mv += Op(mv2.KVector3);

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
        yield return Scalar3;
        yield return Scalar13;
        yield return Scalar23;
        yield return Scalar123;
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
using System.Collections;
using System.Runtime.CompilerServices;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Vectors.Space2D;

/// <summary>
/// Gets the i linear Float64 multivector 2-D.
/// </summary>
public readonly record struct LinFloat64Multivector2D :
    ILinFloat64Multivector2D
{
    /// <summary>
    /// Gets the zero.
    /// </summary>
    public static LinFloat64Multivector2D Zero { get; }
        = new LinFloat64Multivector2D();

    /// <summary>
    /// Gets the basis vector e0.
    /// </summary>
    public static LinFloat64Multivector2D E0 { get; }
        = new LinFloat64Multivector2D(LinFloat64Scalar2D.E0);

    /// <summary>
    /// Gets the basis vector e1.
    /// </summary>
    public static LinFloat64Multivector2D E1 { get; }
        = new LinFloat64Multivector2D(LinFloat64Vector2D.E1);

    /// <summary>
    /// Gets the basis vector e2.
    /// </summary>
    public static LinFloat64Multivector2D E2 { get; }
        = new LinFloat64Multivector2D(LinFloat64Vector2D.E2);

    /// <summary>
    /// Gets the basis blade e12.
    /// </summary>
    public static LinFloat64Multivector2D E12 { get; }
        = new LinFloat64Multivector2D(LinFloat64Bivector2D.E12);

    /// <summary>
    /// Gets the basis blade e21.
    /// </summary>
    public static LinFloat64Multivector2D E21 { get; }
        = new LinFloat64Multivector2D(LinFloat64Bivector2D.E21);

    /// <summary>
    /// Gets the negative basis vector e0.
    /// </summary>
    public static LinFloat64Multivector2D NegativeE0 { get; }
        = new LinFloat64Multivector2D(LinFloat64Scalar2D.NegativeE0);

    /// <summary>
    /// Gets the negative basis vector e1.
    /// </summary>
    public static LinFloat64Multivector2D NegativeE1 { get; }
        = new LinFloat64Multivector2D(LinFloat64Vector2D.NegativeE1);

    /// <summary>
    /// Gets the negative basis vector e2.
    /// </summary>
    public static LinFloat64Multivector2D NegativeE2 { get; }
        = new LinFloat64Multivector2D(LinFloat64Vector2D.NegativeE2);


    /// <summary>
    /// Creates a multivector 2-D.
    /// </summary>
    /// <param name="kVector">The k vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D Create(LinFloat64Scalar2D kVector)
    {
        return new LinFloat64Multivector2D(kVector);
    }

    /// <summary>
    /// Creates a multivector 2-D.
    /// </summary>
    /// <param name="kVector">The k vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D Create(LinFloat64Vector2D kVector)
    {
        return new LinFloat64Multivector2D(kVector);
    }

    /// <summary>
    /// Creates a multivector 2-D.
    /// </summary>
    /// <param name="kVector">The k vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D Create(LinFloat64Bivector2D kVector)
    {
        return new LinFloat64Multivector2D(kVector);
    }

    /// <summary>
    /// Creates a multivector 2-D.
    /// </summary>
    /// <param name="kVector0">The k vector 0.</param>
    /// <param name="kVector1">The first k vector.</param>
    /// <param name="kVector2">The second k vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D Create(LinFloat64Scalar2D kVector0, LinFloat64Vector2D kVector1, LinFloat64Bivector2D kVector2)
    {
        return new LinFloat64Multivector2D(
            kVector0,
            kVector1,
            kVector2
        );
    }


    /// <summary>
    /// Implements the <c>LinFloat64Multivector2D</c> operator.
    /// </summary>
    /// <param name="mv">The multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator LinFloat64Multivector2D(LinFloat64Scalar2D mv)
    {
        return new LinFloat64Multivector2D(mv);
    }

    /// <summary>
    /// Implements the <c>LinFloat64Multivector2D</c> operator.
    /// </summary>
    /// <param name="mv">The multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator LinFloat64Multivector2D(LinFloat64Vector2D mv)
    {
        return new LinFloat64Multivector2D(mv);
    }

    /// <summary>
    /// Implements the <c>LinFloat64Multivector2D</c> operator.
    /// </summary>
    /// <param name="mv">The multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator LinFloat64Multivector2D(LinFloat64Bivector2D mv)
    {
        return new LinFloat64Multivector2D(mv);
    }


    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv">The multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator +(LinFloat64Multivector2D mv)
    {
        return mv;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv">The multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator -(LinFloat64Multivector2D mv)
    {
        return new LinFloat64Multivector2D(
            -mv.KVector0,
            -mv.KVector1,
            -mv.KVector2
        );
    }


    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator +(LinFloat64Multivector2D mv1, LinFloat64Scalar2D mv2)
    {
        return new LinFloat64Multivector2D(
            mv1.KVector0 + mv2,
            mv1.KVector1,
            mv1.KVector2
        );
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator +(LinFloat64Multivector2D mv1, LinFloat64Vector2D mv2)
    {
        return new LinFloat64Multivector2D(
            mv1.KVector0,
            mv1.KVector1 + mv2,
            mv1.KVector2
        );
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator +(LinFloat64Multivector2D mv1, LinFloat64Bivector2D mv2)
    {
        return new LinFloat64Multivector2D(
            mv1.KVector0,
            mv1.KVector1,
            mv1.KVector2 + mv2
        );
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator +(LinFloat64Scalar2D mv1, LinFloat64Multivector2D mv2)
    {
        return new LinFloat64Multivector2D(
            mv1 + mv2.KVector0,
            mv2.KVector1,
            mv2.KVector2
        );
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator +(LinFloat64Vector2D mv1, LinFloat64Multivector2D mv2)
    {
        return new LinFloat64Multivector2D(
            mv2.KVector0,
            mv1 + mv2.KVector1,
            mv2.KVector2
        );
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator +(LinFloat64Bivector2D mv1, LinFloat64Multivector2D mv2)
    {
        return new LinFloat64Multivector2D(
            mv2.KVector0,
            mv2.KVector1,
            mv1 + mv2.KVector2
        );
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator +(LinFloat64Multivector2D mv1, LinFloat64Multivector2D mv2)
    {
        return new LinFloat64Multivector2D(
            mv1.KVector0 + mv2.KVector0,
            mv1.KVector1 + mv2.KVector1,
            mv1.KVector2 + mv2.KVector2
        );
    }


    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator -(LinFloat64Multivector2D mv1, LinFloat64Scalar2D mv2)
    {
        return new LinFloat64Multivector2D(
            mv1.KVector0 - mv2,
            mv1.KVector1,
            mv1.KVector2
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator -(LinFloat64Multivector2D mv1, LinFloat64Vector2D mv2)
    {
        return new LinFloat64Multivector2D(
            mv1.KVector0,
            mv1.KVector1 - mv2,
            mv1.KVector2
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator -(LinFloat64Multivector2D mv1, LinFloat64Bivector2D mv2)
    {
        return new LinFloat64Multivector2D(
            mv1.KVector0,
            mv1.KVector1,
            mv1.KVector2 - mv2
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator -(LinFloat64Scalar2D mv1, LinFloat64Multivector2D mv2)
    {
        return new LinFloat64Multivector2D(
            mv1 - mv2.KVector0,
            -mv2.KVector1,
            -mv2.KVector2
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator -(LinFloat64Vector2D mv1, LinFloat64Multivector2D mv2)
    {
        return new LinFloat64Multivector2D(
            -mv2.KVector0,
            mv1 - mv2.KVector1,
            -mv2.KVector2
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator -(LinFloat64Bivector2D mv1, LinFloat64Multivector2D mv2)
    {
        return new LinFloat64Multivector2D(
            -mv2.KVector0,
            -mv2.KVector1,
            mv1 - mv2.KVector2
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Multivector2D operator -(LinFloat64Multivector2D mv1, LinFloat64Multivector2D mv2)
    {
        return new LinFloat64Multivector2D(
            mv1.KVector0 - mv2.KVector0,
            mv1.KVector1 - mv2.KVector1,
            mv1.KVector2 - mv2.KVector2
        );
    }


    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 3;

    /// <summary>
    /// Gets the k vector 0.
    /// </summary>
    public LinFloat64Scalar2D KVector0 { get; }

    /// <summary>
    /// Gets the k vector 1.
    /// </summary>
    public LinFloat64Vector2D KVector1 { get; }

    /// <summary>
    /// Gets the k vector 2.
    /// </summary>
    public LinFloat64Bivector2D KVector2 { get; }

    /// <summary>
    /// Gets the scalar.
    /// </summary>
    public Float64Scalar Scalar
        => KVector0.Scalar;

    /// <summary>
    /// Gets the coefficient of the basis vector e1.
    /// </summary>
    public Float64Scalar Scalar1
        => KVector1.Scalar1;

    /// <summary>
    /// Gets the coefficient of the basis vector e2.
    /// </summary>
    public Float64Scalar Scalar2
        => KVector1.Scalar2;

    /// <summary>
    /// Gets the coefficient of the basis blade e12.
    /// </summary>
    public Float64Scalar Scalar12
        => KVector2.Scalar12;

    /// <summary>
    /// Gets the count.
    /// </summary>
    public int Count
        => 4;

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The index.</param>
    public Float64Scalar this[int grade, int index]
    {
        get
        {
            return grade switch
            {
                0 => index == 0
                    ? KVector0.Scalar
                    : throw new IndexOutOfRangeException(nameof(index)),

                1 => index switch
                {
                    0 => KVector1.Scalar1,
                    1 => KVector1.Scalar2,
                    _ => throw new IndexOutOfRangeException(nameof(index))
                },

                2 => index switch
                {
                    0 => KVector2.Scalar12,
                    _ => throw new IndexOutOfRangeException(nameof(index))
                },

                _ => throw new IndexOutOfRangeException(nameof(index))
            };
        }
    }

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="id">The id.</param>
    public Float64Scalar this[int id]
    {
        get
        {
            return id switch
            {
                0 => KVector0.Scalar,

                1 => KVector1.Scalar1,
                2 => KVector1.Scalar2,

                3 => KVector2.Scalar12,

                _ => throw new IndexOutOfRangeException(nameof(id))
            };
        }
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64Multivector2D"/> type.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector2D()
    {
        KVector0 = LinFloat64Scalar2D.Zero;
        KVector1 = LinFloat64Vector2D.Zero;
        KVector2 = LinFloat64Bivector2D.Zero;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Multivector2D(LinFloat64Scalar2D kVector0)
    {
        KVector0 = kVector0;
        KVector1 = LinFloat64Vector2D.Zero;
        KVector2 = LinFloat64Bivector2D.Zero;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Multivector2D(LinFloat64Vector2D kVector1)
    {
        KVector0 = LinFloat64Scalar2D.Zero;
        KVector1 = kVector1;
        KVector2 = LinFloat64Bivector2D.Zero;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Multivector2D(LinFloat64Bivector2D kVector2)
    {
        KVector0 = LinFloat64Scalar2D.Zero;
        KVector1 = LinFloat64Vector2D.Zero;
        KVector2 = kVector2;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Multivector2D(LinFloat64Scalar2D kVector0, LinFloat64Bivector2D kVector2)
    {
        KVector0 = kVector0;
        KVector1 = LinFloat64Vector2D.Zero;
        KVector2 = kVector2;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Multivector2D(LinFloat64Scalar2D kVector0, LinFloat64Vector2D kVector1, LinFloat64Bivector2D kVector2)
    {
        KVector0 = kVector0;
        KVector1 = kVector1;
        KVector2 = kVector2;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return KVector0.IsValid() &&
               KVector1.IsValid() &&
               KVector2.IsValid();
    }

    /// <summary>
    /// Determines whether this object is zero.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZero()
    {
        return KVector0.IsZero() &&
               KVector1.IsZero() &&
               KVector2.IsZero();
    }

    /// <summary>
    /// Determines whether this object is nearly zero, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearZero(double tolerance = 1e-12d)
    {
        return L2Norm().IsNearZero(tolerance);
    }

    /// <summary>
    /// Computes the squared Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2NormSquared()
    {
        return KVector0.L2NormSquared() +
               KVector1.L2NormSquared() +
               KVector2.L2NormSquared();
    }

    /// <summary>
    /// Converts this object to a multivector 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector2D ToMultivector2D()
    {
        return this;
    }

    /// <summary>
    /// Computes the Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2Norm()
    {
        return L2NormSquared().Sqrt();
    }

    /// <summary>
    /// Computes the grade involution.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector2D GradeInvolution()
    {
        return new LinFloat64Multivector2D(
            KVector0,
            KVector1.GradeInvolution(),
            KVector2
        );
    }

    /// <summary>
    /// Reverses the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector2D Reverse()
    {
        return new LinFloat64Multivector2D(
            KVector0,
            KVector1,
            KVector2.Reverse()
        );
    }

    /// <summary>
    /// Computes the Clifford conjugate.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector2D CliffordConjugate()
    {
        return new LinFloat64Multivector2D(
            KVector0,
            KVector1.CliffordConjugate(),
            KVector2.CliffordConjugate()
        );
    }

    
    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Scalar2D mv2)
    {
        var mv = 0d;

        if (!KVector0.IsZero() && !mv2.IsZero())
            mv += KVector0.Sp(mv2);

        return mv;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Vector2D mv2)
    {
        var mv = 0d;

        if (!KVector1.IsZero() && !mv2.IsZero())
            mv += KVector1.Sp(mv2);

        return mv;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Bivector2D mv2)
    {
        var mv = 0d;

        if (!KVector2.IsZero() && !mv2.IsZero())
            mv += KVector2.Sp(mv2);

        return mv;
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

        if (!KVector0.IsZero() && !mv2.KVector0.IsZero())
            mv += KVector0.Sp(mv2.KVector0);

        if (!KVector1.IsZero() && !mv2.KVector1.IsZero())
            mv += KVector1.Sp(mv2.KVector1);

        if (!KVector2.IsZero() && !mv2.KVector2.IsZero())
            mv += KVector2.Sp(mv2.KVector2);

        return mv;
    }

    
    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector2D Op(LinFloat64Scalar2D mv2)
    {
        var mv = Zero;

        if (!KVector0.IsZero())
            mv += KVector0.Op(mv2);

        if (!KVector1.IsZero())
            mv += KVector1.Op(mv2);

        if (!KVector2.IsZero())
            mv += KVector2.Op(mv2);

        return mv;
    }
    
    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector2D Op(LinFloat64Vector2D mv2)
    {
        var mv = Zero;

        if (!KVector0.IsZero())
            mv += KVector0.Op(mv2);

        if (!KVector1.IsZero())
            mv += KVector1.Op(mv2);

        if (!KVector2.IsZero())
            mv += KVector2.Op(mv2);

        return mv;
    }
    
    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector2D Op(LinFloat64Bivector2D mv2)
    {
        var mv = Zero;

        if (!KVector0.IsZero())
            mv += KVector0.Op(mv2);

        if (!KVector1.IsZero())
            mv += KVector1.Op(mv2);

        return mv;
    }

    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector2D Op(LinFloat64Multivector2D mv2)
    {
        var mv = Zero;

        if (!KVector0.IsZero())
            mv += KVector0.Op(mv2);

        if (!KVector1.IsZero())
            mv += KVector1.Op(mv2);

        if (!KVector2.IsZero())
            mv += KVector2.Op(mv2);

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
        return $"{KVector0} + {KVector1} + {KVector2}";
    }

}
using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Euclidean2D;

/// <summary>
/// Represents an Euclidean GA 2 multivector.
/// </summary>
public readonly record struct Ega2Multivector :
    IAlgebraicElement
{
    /// <summary>
    /// Gets the zero.
    /// </summary>
    public static Ega2Multivector Zero { get; }
        = new Ega2Multivector(0, 0, 0, 0);

    /// <summary>
    /// Gets the Euclidean 0.
    /// </summary>
    public static Ega2Multivector E0 { get; }
        = new Ega2Multivector(1, 0, 0, 0);

    /// <summary>
    /// Gets the Euclidean 0 negative.
    /// </summary>
    public static Ega2Multivector E0Negative { get; }
        = new Ega2Multivector(-1, 0, 0, 0);
        
    /// <summary>
    /// Gets the Euclidean 1.
    /// </summary>
    public static Ega2Multivector E1 { get; }
        = new Ega2Multivector(0, 1, 0, 0);
        
    /// <summary>
    /// Gets the Euclidean 1 negative.
    /// </summary>
    public static Ega2Multivector E1Negative { get; }
        = new Ega2Multivector(0, -1, 0, 0);
        
    /// <summary>
    /// Gets the Euclidean 2.
    /// </summary>
    public static Ega2Multivector E2 { get; }
        = new Ega2Multivector(0, 0, 1, 0);
        
    /// <summary>
    /// Gets the Euclidean 2 negative.
    /// </summary>
    public static Ega2Multivector E2Negative { get; }
        = new Ega2Multivector(0, 0, -1, 0);
        
    /// <summary>
    /// Gets the Euclidean 1E 2.
    /// </summary>
    public static Ega2Multivector E1E2 { get; }
        = new Ega2Multivector(0, 0, 0, 1);
        
    /// <summary>
    /// Gets the Euclidean 1E 2 negative.
    /// </summary>
    public static Ega2Multivector E1E2Negative { get; }
        = new Ega2Multivector(0, 0, 0, -1);

        
    /// <summary>
    /// Creates the scalar.
    /// </summary>
    /// <param name="scalar0">The 0th scalar.</param>
    /// <returns>The scalar.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector CreateScalar(double scalar0)
    {
        return new Ega2Multivector(scalar0, 0d, 0d, 0d);
    }

    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <returns>The resulting Euclidean GA 2 multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector Vector(double scalar1, double scalar2)
    {
        return new Ega2Multivector(0d, scalar1, scalar2, 0d);
    }
        
    /// <summary>
    /// Creates a vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The resulting Euclidean GA 2 multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector Vector(ILinFloat64Vector2D vector)
    {
        return new Ega2Multivector(0d, vector.X, vector.Y, 0d);
    }

    /// <summary>
    /// Creates a bivector.
    /// </summary>
    /// <param name="scalar12">The scalar 12.</param>
    /// <returns>The resulting Euclidean GA 2 multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector Bivector(double scalar12)
    {
        return new Ega2Multivector(0d, 0d, 0d, scalar12);
    }
        
    /// <summary>
    /// Creates the scalar bivector.
    /// </summary>
    /// <param name="scalar0">The 0th scalar.</param>
    /// <param name="scalar12">The scalar 12.</param>
    /// <returns>The scalar bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector CreateScalarBivector(double scalar0, double scalar12)
    {
        return new Ega2Multivector(scalar0, 0d, 0d, scalar12);
    }
        
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="scalar0">The 0th scalar.</param>
    /// <param name="vector">The vector.</param>
    /// <param name="scalar12">The scalar 12.</param>
    /// <returns>The resulting Euclidean GA 2 multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector Create(double scalar0, ILinFloat64Vector2D vector, double scalar12)
    {
        return new Ega2Multivector(scalar0, vector.X, vector.Y, scalar12);
    }
        
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="scalar0">The 0th scalar.</param>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <param name="scalar12">The scalar 12.</param>
    /// <returns>The resulting Euclidean GA 2 multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector Create(double scalar0, double scalar1, double scalar2, double scalar12)
    {
        return new Ega2Multivector(scalar0, scalar1, scalar2, scalar12);
    }


    /// <summary>
    /// Converts the operand to <c>Ega2Multivector</c> (implicit conversion).
    /// </summary>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator Ega2Multivector(double scalar)
    {
        return new Ega2Multivector(scalar, 0, 0, 0);
    }
        
    /// <summary>
    /// Converts the operand to <c>Ega2Multivector</c> (implicit conversion).
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator Ega2Multivector(LinFloat64Vector2D vector)
    {
        return new Ega2Multivector(0, vector.X, vector.Y, 0);
    }


    /// <summary>
    /// Returns the operand unchanged.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator +(Ega2Multivector mv1)
    {
        return mv1;
    }

    /// <summary>
    /// Negates the operand.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator -(Ega2Multivector mv1)
    {
        return new Ega2Multivector(
            -mv1.Scalar0,
            -mv1.Scalar1,
            -mv1.Scalar2,
            -mv1.Scalar12
        );
    }
        

    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator +(Ega2Multivector mv1, double mv2)
    {
        return new Ega2Multivector(
            mv1.Scalar0 + mv2,
            mv1.Scalar1,
            mv1.Scalar2,
            mv1.Scalar12
        );
    }
        
    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator +(double mv1, Ega2Multivector mv2)
    {
        return new Ega2Multivector(
            mv1 + mv2.Scalar0,
            mv2.Scalar1,
            mv2.Scalar2,
            mv2.Scalar12
        );
    }
        
    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator +(Ega2Multivector mv1, ILinFloat64Vector2D mv2)
    {
        return new Ega2Multivector(
            mv1.Scalar0,
            mv1.Scalar1 + mv2.X,
            mv1.Scalar2 + mv2.Y,
            mv1.Scalar12
        );
    }
        
    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator +(ILinFloat64Vector2D mv1, Ega2Multivector mv2)
    {
        return new Ega2Multivector(
            mv2.Scalar0,
            mv1.X + mv2.Scalar1,
            mv1.Y + mv2.Scalar2,
            mv2.Scalar12
        );
    }

    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator +(Ega2Multivector mv1, Ega2Multivector mv2)
    {
        return new Ega2Multivector(
            mv1.Scalar0 + mv2.Scalar0,
            mv1.Scalar1 + mv2.Scalar1,
            mv1.Scalar2 + mv2.Scalar2,
            mv1.Scalar12 + mv2.Scalar12
        );
    }

        
    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator -(Ega2Multivector mv1, double mv2)
    {
        return new Ega2Multivector(
            mv1.Scalar0 - mv2,
            mv1.Scalar1,
            mv1.Scalar2,
            mv1.Scalar12
        );
    }
        
    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator -(double mv1, Ega2Multivector mv2)
    {
        return new Ega2Multivector(
            mv1 - mv2.Scalar0,
            -mv2.Scalar1,
            -mv2.Scalar2,
            -mv2.Scalar12
        );
    }
        
    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator -(Ega2Multivector mv1, ILinFloat64Vector2D mv2)
    {
        return new Ega2Multivector(
            mv1.Scalar0,
            mv1.Scalar1 - mv2.X,
            mv1.Scalar2 - mv2.Y,
            mv1.Scalar12
        );
    }
        
    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator -(ILinFloat64Vector2D mv1, Ega2Multivector mv2)
    {
        return new Ega2Multivector(
            -mv2.Scalar0,
            mv1.X - mv2.Scalar1,
            mv1.Y - mv2.Scalar2,
            -mv2.Scalar12
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator -(Ega2Multivector mv1, Ega2Multivector mv2)
    {
        return new Ega2Multivector(
            mv1.Scalar0 - mv2.Scalar0,
            mv1.Scalar1 - mv2.Scalar1,
            mv1.Scalar2 - mv2.Scalar2,
            mv1.Scalar12 - mv2.Scalar12
        );
    }
        

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator *(Ega2Multivector mv1, double mv2)
    {
        return new Ega2Multivector(
            mv1.Scalar0 * mv2,
            mv1.Scalar1 * mv2,
            mv1.Scalar2 * mv2,
            mv1.Scalar12 * mv2
        );
    }
        
    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator *(double mv1, Ega2Multivector mv2)
    {
        return new Ega2Multivector(
            mv1 * mv2.Scalar0,
            mv1 * mv2.Scalar1,
            mv1 * mv2.Scalar2,
            mv1 * mv2.Scalar12
        );
    }
        
    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Ega2Multivector operator /(Ega2Multivector mv1, double mv2)
    {
        mv2 = 1d / mv2;

        return new Ega2Multivector(
            mv1.Scalar0 * mv2,
            mv1.Scalar1 * mv2,
            mv1.Scalar2 * mv2,
            mv1.Scalar12 * mv2
        );
    }


    /// <summary>
    /// Gets the scalar part.
    /// </summary>
    public double Scalar0 { get; }

    /// <summary>
    /// Gets the coefficient of the basis vector e1.
    /// </summary>
    public double Scalar1 { get; }

    /// <summary>
    /// Gets the coefficient of the basis vector e2.
    /// </summary>
    public double Scalar2 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e12.
    /// </summary>
    public double Scalar12 { get; }

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    public double this[int grade, int index]
    {
        get
        {
            return grade switch
            {
                < 0 or > 2 => throw new ArgumentOutOfRangeException(nameof(grade)),
                0 => index == 0 ? Scalar0 : throw new IndexOutOfRangeException(nameof(index)),
                1 => index switch
                {
                    0 => Scalar1,
                    1 => Scalar2,
                    _ => throw new IndexOutOfRangeException(nameof(index))
                },
                _ => index == 0 ? Scalar12 : throw new IndexOutOfRangeException(nameof(index))
            };
        }
    }

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    public double this[int id]
    {
        get
        {
            return id switch
            {
                0 => Scalar0,
                1 => Scalar1,
                2 => Scalar2,
                3 => Scalar12,
                _ => throw new IndexOutOfRangeException()
            };
        }
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private Ega2Multivector(double scalar0, double scalar1, double scalar2, double scalar12)
    {
        Scalar0 = scalar0;
        Scalar1 = scalar1;
        Scalar2 = scalar2;
        Scalar12 = scalar12;

        Debug.Assert(IsValid());
    }


    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return Scalar0.IsValid() &&
               Scalar1.IsValid() &&
               Scalar2.IsValid() &&
               Scalar12.IsValid();
    }
        
    /// <summary>
    /// Gets the scalar part of this element.
    /// </summary>
    /// <returns>The scalar part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Ega2Multivector GetScalarPart()
    {
        return new Ega2Multivector(Scalar0, 0d, 0d, 0d);
    }
        
    /// <summary>
    /// Gets the vector part of this element.
    /// </summary>
    /// <returns>The vector part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Ega2Multivector GetVectorPart()
    {
        return new Ega2Multivector(0d, Scalar1, Scalar2, 0d);
    }
        
    /// <summary>
    /// Gets the bivector part of this element.
    /// </summary>
    /// <returns>The bivector part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Ega2Multivector GetBivectorPart()
    {
        return new Ega2Multivector(0d, 0d, 0d, Scalar12);
    }
        
    /// <summary>
    /// Gets the scalar bivector part of this element.
    /// </summary>
    /// <returns>The scalar bivector part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Ega2Multivector GetScalarBivectorPart()
    {
        return new Ega2Multivector(Scalar0, 0d, 0d, Scalar12);
    }

    /// <summary>
    /// Gets the vector part as vector 2D.
    /// </summary>
    /// <returns>The vector part as vector 2D.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D GetVectorPartAsVector2D()
    {
        return LinFloat64Vector2D.Create((Float64Scalar)Scalar1, (Float64Scalar)Scalar2);
    }

    /// <summary>
    /// Computes the metric squared norm A ∗ Ã of this element (may be negative or zero in non-Euclidean metrics).
    /// </summary>
    /// <returns>The resulting double.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double NormSquared()
    {
        return Scalar0 * Scalar0 + 
               Scalar1 * Scalar1 + 
               Scalar2 * Scalar2 + 
               Scalar12 * Scalar12;
    }

    /// <summary>
    /// Computes the metric norm sqrt(|A Ã|) of this element.
    /// </summary>
    /// <returns>The resulting double.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double Norm()
    {
        return Float64Utils.Hypot(Scalar0, Scalar1, Scalar2, Scalar12);
    }

    /// <summary>
    /// Computes the grade involution of this element (grade k is multiplied by (-1)^k).
    /// </summary>
    /// <returns>The resulting Euclidean GA 2 multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Ega2Multivector GradeInvolution()
    {
        return new Ega2Multivector(
            Scalar0,
            -Scalar1,
            -Scalar2,
            Scalar12
        );
    }

    /// <summary>
    /// Computes the reverse of this element (the order of the basis vectors in every basis blade is reversed: grade k is multiplied by (-1)^(k(k-1)/2)).
    /// </summary>
    /// <returns>The resulting Euclidean GA 2 multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Ega2Multivector Reverse()
    {
        return new Ega2Multivector(
            Scalar0,
            Scalar1,
            Scalar2,
            -Scalar12
        );
    }
        
    /// <summary>
    /// Computes the Clifford conjugate of this element, the composition of the reverse and the grade involution.
    /// </summary>
    /// <returns>The resulting Euclidean GA 2 multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Ega2Multivector CliffordConjugate()
    {
        return new Ega2Multivector(
            Scalar0,
            -Scalar1,
            -Scalar2,
            -Scalar12
        );
    }

        
    /// <summary>
    /// Computes the multiplicative inverse of this element.
    /// </summary>
    /// <returns>The resulting Euclidean GA 2 multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Ega2Multivector Inverse()
    {
        // The product of a 2D multivector with its Clifford conjugate is always a scalar:
        //    M * conjugate(M) = s0^2 + s12^2 - s1^2 - s2^2
        // which is zero only for multivectors having no inverse. Scaling avoids overflow and
        // underflow of the squares, and factoring avoids cancellation in them.
        var norm = Norm();

        var s0 = Scalar0 / norm;
        var s1 = Scalar1 / norm;
        var s2 = Scalar2 / norm;
        var s12 = Scalar12 / norm;

        var evenNorm = Math.Sqrt(s0 * s0 + s12 * s12);
        var oddNorm = Math.Sqrt(s1 * s1 + s2 * s2);
        var d = (evenNorm - oddNorm) * (evenNorm + oddNorm) * norm;

        return new Ega2Multivector(
            s0 / d,
            -s1 / d,
            -s2 / d,
            -s12 / d
        );
    }


    /// <summary>
    /// Computes the scalar product of this element with <paramref name="mv2"/> (this is the left operand).
    /// </summary>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The scalar product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double Sp(Ega2Multivector mv2)
    {
        return Scalar0 * mv2.Scalar0 + Scalar1 * mv2.Scalar1 + Scalar2 * mv2.Scalar2 - Scalar12 * mv2.Scalar12;
    }
        
    /// <summary>
    /// Computes the outer (wedge) product of this element with <paramref name="mv2"/> (this is the left operand).
    /// </summary>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The outer (wedge) product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Ega2Multivector Op(Ega2Multivector mv2)
    {
        return new Ega2Multivector(
            Scalar0 * mv2.Scalar0,
            Scalar0 * mv2.Scalar1 + Scalar1 * mv2.Scalar0,
            Scalar0 * mv2.Scalar2 + Scalar2 * mv2.Scalar0,
            Scalar0 * mv2.Scalar12 + Scalar1 * mv2.Scalar2 - Scalar2 * mv2.Scalar1 + Scalar12 * mv2.Scalar0
        );
    }
        
    /// <summary>
    /// Computes the geometric product of this element with <paramref name="mv2"/> (this is the left operand).
    /// </summary>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Ega2Multivector Gp(Ega2Multivector mv2)
    {
        return new Ega2Multivector(
            Scalar0 * mv2.Scalar0 + Scalar1 * mv2.Scalar1 + Scalar2 * mv2.Scalar2 - Scalar12 * mv2.Scalar12,
            Scalar0 * mv2.Scalar1 + Scalar1 * mv2.Scalar0 - Scalar2 * mv2.Scalar12 + Scalar12 * mv2.Scalar2,
            Scalar0 * mv2.Scalar2 + Scalar1 * mv2.Scalar12 + Scalar2 * mv2.Scalar0 - Scalar12 * mv2.Scalar1,
            Scalar0 * mv2.Scalar12 + Scalar1 * mv2.Scalar2 - Scalar2 * mv2.Scalar1 + Scalar12 * mv2.Scalar0
        );
    }
        
    /// <summary>
    /// Computes the left contraction of this element with <paramref name="mv2"/> (this is the left operand).
    /// </summary>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The left contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Ega2Multivector Lcp(Ega2Multivector mv2)
    {
        return new Ega2Multivector(
            Scalar0 * mv2.Scalar0 + Scalar1 * mv2.Scalar1 + Scalar2 * mv2.Scalar2 - Scalar12 * mv2.Scalar12,
            Scalar0 * mv2.Scalar1 + Scalar1 * mv2.Scalar0 - Scalar2 * mv2.Scalar12,
            Scalar0 * mv2.Scalar2 + Scalar1 * mv2.Scalar12 + Scalar2 * mv2.Scalar0,
            Scalar0 * mv2.Scalar12 + Scalar12 * mv2.Scalar0
        );
    }
        
    /// <summary>
    /// Computes the right contraction of this element with <paramref name="mv2"/> (this is the left operand).
    /// </summary>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The right contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Ega2Multivector Rcp(Ega2Multivector mv2)
    {
        return new Ega2Multivector(
            Scalar0 * mv2.Scalar0 + Scalar1 * mv2.Scalar1 + Scalar2 * mv2.Scalar2 - Scalar12 * mv2.Scalar12,
            Scalar0 * mv2.Scalar1 + Scalar1 * mv2.Scalar0 + Scalar12 * mv2.Scalar2,
            Scalar0 * mv2.Scalar2 + Scalar2 * mv2.Scalar0 - Scalar12 * mv2.Scalar1,
            Scalar0 * mv2.Scalar12 + Scalar12 * mv2.Scalar0
        );
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return $"'{Scalar0:G}'<> + '{Scalar1:G}'<1> + '{Scalar2:G}'<2> + '{Scalar12:G}'<1,2>";
    }
}
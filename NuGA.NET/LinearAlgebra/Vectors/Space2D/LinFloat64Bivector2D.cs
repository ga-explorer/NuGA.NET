using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Vectors.Space2D;

/// <summary>
/// Gets the i linear Float64 multivector 2-D.
/// </summary>
public readonly record struct LinFloat64Bivector2D :
    ILinFloat64Multivector2D
{
    /// <summary>
    /// Gets the zero.
    /// </summary>
    public static LinFloat64Bivector2D Zero { get; }
        = new LinFloat64Bivector2D(Float64Scalar.Zero);

    /// <summary>
    /// Gets the basis blade e12.
    /// </summary>
    public static LinFloat64Bivector2D E12 { get; }
        = new LinFloat64Bivector2D(Float64Scalar.One);

    /// <summary>
    /// Gets the basis blade e21.
    /// </summary>
    public static LinFloat64Bivector2D E21 { get; }
        = new LinFloat64Bivector2D(Float64Scalar.NegativeOne);


    /// <summary>
    /// Creates a bivector 2-D.
    /// </summary>
    /// <param name="scalar12">The scalar 12.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector2D Create(double scalar12)
    {
        return new LinFloat64Bivector2D(scalar12);
    }


    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector2D operator +(LinFloat64Bivector2D mv1)
    {
        return mv1;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector2D operator -(LinFloat64Bivector2D mv1)
    {
        return new LinFloat64Bivector2D(-mv1.Scalar12);
    }


    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector2D operator +(LinFloat64Bivector2D mv1, LinFloat64Bivector2D mv2)
    {
        return new LinFloat64Bivector2D(mv1.Scalar12 + mv2.Scalar12);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector2D operator -(LinFloat64Bivector2D mv1, LinFloat64Bivector2D mv2)
    {
        return new LinFloat64Bivector2D(mv1.Scalar12 - mv2.Scalar12);
    }


    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector2D operator *(LinFloat64Bivector2D mv1, double mv2)
    {
        return new LinFloat64Bivector2D(mv1.Scalar12 * mv2);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector2D operator *(double mv1, LinFloat64Bivector2D mv2)
    {
        return new LinFloat64Bivector2D(mv1 * mv2.Scalar12);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector2D operator /(LinFloat64Bivector2D mv1, double mv2)
    {
        mv2 = 1d / mv2;

        return new LinFloat64Bivector2D(mv1.Scalar12 * mv2);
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
        => Scalar12;

    /// <summary>
    /// Gets the xy.
    /// </summary>
    public Float64Scalar Xy
        => Scalar12;

    /// <summary>
    /// Gets the yx.
    /// </summary>
    public Float64Scalar Yx
        => -Scalar12;

    /// <summary>
    /// Gets the scalar.
    /// </summary>
    public Float64Scalar Scalar
        => Float64Scalar.Zero;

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
    public Float64Scalar Scalar12 { get; }

    /// <summary>
    /// Gets the count.
    /// </summary>
    public int Count
        => 4;

    /// <summary>
    /// Get or set the ith component of this multivector
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    public Float64Scalar this[int index]
    {
        get
        {
            if (index is < 0 or > 3)
                throw new IndexOutOfRangeException();

            return index switch
            {
                3 => Scalar12,
                _ => Float64Scalar.Zero
            };
        }
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Bivector2D(Float64Scalar scalar12)
    {
        Scalar12 = scalar12;

        Debug.Assert(IsValid());
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return Scalar12.IsValid();
    }

    /// <summary>
    /// Determines whether this object is zero.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZero()
    {
        return Scalar12.IsZero();
    }

    /// <summary>
    /// Determines whether this object is nearly zero, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearZero(double tolerance = Float64Utils.DefaultTolerance)
    {
        return L2Norm().IsNearZero(tolerance);
    }

    /// <summary>
    /// Computes the Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2Norm()
    {
        return Math.Abs(Scalar12.ScalarValue);
    }

    /// <summary>
    /// Computes the squared Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2NormSquared()
    {
        return Scalar12.Square();
    }

    /// <summary>
    /// Converts this object to a unit bivector.
    /// </summary>
    /// <param name="zeroAsSymmetric">The zero as symmetric.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D ToUnitBivector(bool zeroAsSymmetric = true)
    {
        if (Scalar12.IsZero())
            return zeroAsSymmetric ? E12 : Zero;

        return Scalar12.ScalarValue > 0d ? E12 : Create(-1d);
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
    public LinFloat64Bivector2D Negative()
    {
        return new LinFloat64Bivector2D(-Scalar12);
    }

    /// <summary>
    /// Negates the value.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D Negative(double scalingFactor)
    {
        return new LinFloat64Bivector2D(
            -Scalar12 * scalingFactor
        );
    }

    /// <summary>
    /// Computes the grade involution.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D GradeInvolution()
    {
        return this;
    }

    /// <summary>
    /// Reverses the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D Reverse()
    {
        return Negative();
    }

    /// <summary>
    /// Computes the Clifford conjugate.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D CliffordConjugate()
    {
        return Negative();
    }

    /// <summary>
    /// Inverts the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D Inverse()
    {
        return Negative(1d / L2NormSquared());
    }


    /// <summary>
    /// Computes the direction to unit normal 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D DirectionToUnitNormal2D()
    {
        if (Scalar12.IsZero())
            return LinFloat64Scalar2D.E0;

        return Scalar12.IsPositive()
            ? LinFloat64Scalar2D.E0
            : LinFloat64Scalar2D.NegativeE0;
    }

    /// <summary>
    /// Computes the direction to normal 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D DirectionToNormal2D()
    {
        if (Scalar12.IsZero())
            return LinFloat64Scalar2D.E0;

        return LinFloat64Scalar2D.Create(1d / Scalar12.ScalarValue);
    }

    /// <summary>
    /// Computes the direction to normal 2-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D DirectionToNormal2D(double scalingFactor)
    {
        if (Scalar12.IsZero())
            return LinFloat64Scalar2D.E0;

        return LinFloat64Scalar2D.Create(scalingFactor / Scalar12.ScalarValue);
    }

    /// <summary>
    /// Computes the normal to unit direction 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D NormalToUnitDirection2D()
    {
        if (Scalar12.IsZero())
            return LinFloat64Scalar2D.E0;

        return Scalar12.IsPositive()
            ? LinFloat64Scalar2D.E0
            : LinFloat64Scalar2D.NegativeE0;
    }

    /// <summary>
    /// Computes the normal to direction 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D NormalToDirection2D()
    {
        if (Scalar12.IsZero())
            return LinFloat64Scalar2D.E0;

        return LinFloat64Scalar2D.Create(1d / Scalar12.ScalarValue);
    }

    /// <summary>
    /// Computes the normal to direction 2-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D NormalToDirection2D(double scalingFactor)
    {
        if (Scalar12.IsZero())
            return LinFloat64Scalar2D.E0;

        return LinFloat64Scalar2D.Create(scalingFactor / Scalar12.ScalarValue);
    }


    /// <summary>
    /// Computes the dual 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D Dual2D()
    {
        return LinFloat64Scalar2D.Create(Scalar12);
    }

    /// <summary>
    /// Computes the dual 2-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D Dual2D(double scalingFactor)
    {
        return LinFloat64Scalar2D.Create(
            Scalar12 * scalingFactor
        );
    }

    /// <summary>
    /// Computes the un dual 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D UnDual2D()
    {
        return LinFloat64Scalar2D.Create(-Scalar12);
    }

    /// <summary>
    /// Computes the un dual 2-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D UnDual2D(double scalingFactor)
    {
        return LinFloat64Scalar2D.Create(
            -Scalar12 * scalingFactor
        );
    }

    
    /// <summary>
    /// Converts this object to a x ga bivector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector ToXGaBivector()
    {
        return XGaFloat64Processor
            .Euclidean
            .CreateBivectorComposer()
            .SetBivectorTerm(0, 1, Xy.ScalarValue)
            .GetBivector();
    }
    
    /// <summary>
    /// Converts this object to a xy bivector 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D ToXyBivector3D()
    {
        return LinFloat64Bivector3D.Create(Xy.ScalarValue, 0, 0);
    }

    
    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Scalar2D mv2)
    {
        return Float64Scalar.Zero;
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
        return -(Scalar12 * mv2.Scalar12);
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

        if (!IsZero() && !mv2.KVector2.IsZero())
            mv += Sp(mv2.KVector2);

        return mv;
    }

    
    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D Op(LinFloat64Scalar2D mv2)
    {
        return Create(
            Scalar12 * mv2.Scalar
        );
    }
    
    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D Op(LinFloat64Vector2D mv2)
    {
        return LinFloat64Scalar2D.Zero;
    }

    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar2D Op(LinFloat64Bivector2D mv2)
    {
        return LinFloat64Scalar2D.Zero;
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

        return mv;
    }

    /// <summary>
    /// Computes the right contraction.
    /// </summary>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D Rcp(LinFloat64Vector2D v2)
    {
        var s1 =
            Scalar12 * v2.Scalar2;

        var s2 =
            -Scalar12 * v2.Scalar1;

        return LinFloat64Vector2D.Create(s1, s2);
    }
    
    /// <summary>
    /// Computes the geometric product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D Gp(LinFloat64Vector2D mv2)
    {
        var s1 =
            Scalar12 * mv2.Scalar2;

        var s2 =
            -Scalar12 * mv2.Scalar1;

        return LinFloat64Vector2D.Create(s1, s2);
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
        return $"({Scalar12:G10})<1,2>";
    }

}
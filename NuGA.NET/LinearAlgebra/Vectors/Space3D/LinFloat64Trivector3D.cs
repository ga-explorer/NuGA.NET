using System.Collections;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <summary>
/// Gets the i linear Float64 k vector 3-D.
/// </summary>
public readonly record struct LinFloat64Trivector3D :
    ILinFloat64KVector3D
{
    /// <summary>
    /// Gets the zero.
    /// </summary>
    public static LinFloat64Trivector3D Zero { get; }
        = new LinFloat64Trivector3D(Float64Scalar.Zero);

    /// <summary>
    /// Gets the basis blade e123.
    /// </summary>
    public static LinFloat64Trivector3D E123 { get; }
        = new LinFloat64Trivector3D(Float64Scalar.One);

    /// <summary>
    /// Gets the negative basis blade e123.
    /// </summary>
    public static LinFloat64Trivector3D NegativeE123 { get; }
        = new LinFloat64Trivector3D(Float64Scalar.NegativeOne);

    /// <summary>
    /// Gets the inverse e 123.
    /// </summary>
    public static LinFloat64Trivector3D InverseE123 { get; }
        = new LinFloat64Trivector3D(Float64Scalar.NegativeOne);

    /// <summary>
    /// Creates a trivector 3-D.
    /// </summary>
    /// <param name="scalar123">The scalar 123.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Trivector3D Create(double scalar123)
    {
        return new LinFloat64Trivector3D(scalar123);
    }

    /// <summary>
    /// Creates a trivector 3-D.
    /// </summary>
    /// <param name="scalar123">The scalar 123.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Trivector3D Create(Float64Scalar scalar123)
    {
        return new LinFloat64Trivector3D(scalar123);
    }


    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv">The multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Trivector3D operator +(LinFloat64Trivector3D mv)
    {
        return mv;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv">The multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Trivector3D operator -(LinFloat64Trivector3D mv)
    {
        return new LinFloat64Trivector3D(
            -mv.Scalar123
        );
    }


    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Trivector3D operator +(LinFloat64Trivector3D mv1, LinFloat64Trivector3D mv2)
    {
        return new LinFloat64Trivector3D(
            mv1.Scalar123 + mv2.Scalar123
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Trivector3D operator -(LinFloat64Trivector3D mv1, LinFloat64Trivector3D mv2)
    {
        return new LinFloat64Trivector3D(
            mv1.Scalar123 - mv2.Scalar123
        );
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Trivector3D operator *(LinFloat64Trivector3D mv1, double mv2)
    {
        return new LinFloat64Trivector3D(
            mv1.Scalar123 * mv2
        );
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Trivector3D operator *(double mv1, LinFloat64Trivector3D mv2)
    {
        return new LinFloat64Trivector3D(
            mv1 * mv2.Scalar123
        );
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Trivector3D operator /(LinFloat64Trivector3D mv1, double mv2)
    {
        return new LinFloat64Trivector3D(
            mv1.Scalar123 / mv2
        );
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Trivector3D operator /(double mv1, LinFloat64Trivector3D mv2)
    {
        return new LinFloat64Trivector3D(
            mv1 / -mv2.Scalar123
        );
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
        => 3;

    /// <summary>
    /// Gets the scalar.
    /// </summary>
    public double Scalar
        => Float64Scalar.Zero;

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
    public double Scalar123 { get; }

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

            return index == 7
                ? Scalar123
                : Float64Scalar.Zero;
        }
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Trivector3D(Float64Scalar scalar123)
    {
        Scalar123 = scalar123;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return Scalar123.IsValid();
    }

    /// <summary>
    /// Determines whether this object is zero.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZero()
    {
        return Scalar123.IsZero();
    }

    /// <summary>
    /// Determines whether this object is nearly zero, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearZero(double tolerance = 1e-12d)
    {
        return Scalar123.IsNearZero(tolerance);
    }

    /// <summary>
    /// Computes the Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2Norm()
    {
        return Scalar123.Abs();
    }

    /// <summary>
    /// Computes the squared Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2NormSquared()
    {
        return Scalar123.Square();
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
    public LinFloat64Trivector3D Negative()
    {
        return new LinFloat64Trivector3D(-Scalar123);
    }

    /// <summary>
    /// Computes the grade involution.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D GradeInvolution()
    {
        return Negative();
    }

    /// <summary>
    /// Reverses the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D Reverse()
    {
        return Negative();
    }

    /// <summary>
    /// Computes the Clifford conjugate.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D CliffordConjugate()
    {
        return this;
    }


    /// <summary>
    /// Computes the direction to unit normal 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D DirectionToUnitNormal3D()
    {
        if (Scalar123.IsZero())
            return LinFloat64Scalar3D.E0;

        return Scalar123.IsPositive()
            ? LinFloat64Scalar3D.E0
            : LinFloat64Scalar3D.NegativeE0;
    }

    /// <summary>
    /// Computes the direction to normal 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D DirectionToNormal3D()
    {
        if (Scalar123.IsZero())
            return LinFloat64Scalar3D.E0;

        return LinFloat64Scalar3D.Create(1d / Scalar123);
    }

    /// <summary>
    /// Computes the direction to normal 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D DirectionToNormal3D(double scalingFactor)
    {
        if (Scalar123.IsZero())
            return LinFloat64Scalar3D.E0;

        return LinFloat64Scalar3D.Create(scalingFactor / Scalar123);
    }

    /// <summary>
    /// Computes the normal to unit direction 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D NormalToUnitDirection3D()
    {
        if (Scalar123.IsZero())
            return LinFloat64Scalar3D.E0;

        return Scalar123.IsPositive()
            ? LinFloat64Scalar3D.E0
            : LinFloat64Scalar3D.NegativeE0;
    }

    /// <summary>
    /// Computes the normal to direction 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D NormalToDirection3D()
    {
        if (Scalar123.IsZero())
            return LinFloat64Scalar3D.E0;

        return LinFloat64Scalar3D.Create(1d / Scalar123);
    }

    /// <summary>
    /// Computes the normal to direction 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D NormalToDirection3D(double scalingFactor)
    {
        if (Scalar123.IsZero())
            return LinFloat64Scalar3D.E0;

        return LinFloat64Scalar3D.Create(scalingFactor / Scalar123);
    }


    /// <summary>
    /// Computes the dual 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Dual3D()
    {
        return LinFloat64Scalar3D.Create(-Scalar123);
    }

    /// <summary>
    /// Computes the dual 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Dual3D(double scalingFactor)
    {
        return LinFloat64Scalar3D.Create(-Scalar123 * scalingFactor);
    }

    /// <summary>
    /// Computes the un dual 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D UnDual3D()
    {
        return LinFloat64Scalar3D.Create(Scalar123);
    }

    /// <summary>
    /// Computes the un dual 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D UnDual3D(double scalingFactor)
    {
        return LinFloat64Scalar3D.Create(Scalar123 * scalingFactor);
    }
    

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Scalar3D mv2)
    {
        return Float64Scalar.Zero;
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
        return -(Scalar123 * mv2.Scalar123);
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

        if (!IsZero() && !mv2.KVector3.IsZero())
            mv += Sp(mv2.KVector3);

        return mv;
    }

    
    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D Op(LinFloat64Scalar3D mv2)
    {
        return Create(
            Scalar123 * mv2.Scalar
        );
    }
    
    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Op(LinFloat64Vector3D mv2)
    {
        return LinFloat64Scalar3D.Zero;
    }
    
    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Op(LinFloat64Bivector3D mv2)
    {
        return LinFloat64Scalar3D.Zero;
    }

    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Op(LinFloat64Trivector3D mv2)
    {
        return LinFloat64Scalar3D.Zero;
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

        return mv;
    }


    /// <summary>
    /// Converts this object to a x ga trivector.
    /// </summary>
    /// <param name="processor">The processor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64HigherKVector ToXGaTrivector(XGaFloat64Processor processor)
    {
        return processor
            .CreateTrivectorComposer()
            .SetTrivectorTerm(0, 1, 2, Scalar123)
            .GetHigherKVector();
    }

    /// <summary>
    /// Converts this object to a x ga trivector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64HigherKVector ToXGaTrivector()
    {
        return XGaFloat64Processor
            .Euclidean
            .CreateTrivectorComposer()
            .SetTrivectorTerm(0, 1, 2, Scalar123)
            .GetHigherKVector();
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
        return $"({Scalar123})<1,2,3>";
    }
}
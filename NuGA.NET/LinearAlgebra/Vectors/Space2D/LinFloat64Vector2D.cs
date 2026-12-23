using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Extensions;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space2D;

/// <summary>
/// An immutable 2-tuple of double precision numbers
/// </summary>
public readonly record struct LinFloat64Vector2D :
    ILinFloat64Vector2D,
    ILinFloat64Multivector2D
{
    /// <summary>
    /// Gets the default tolerance comparer.
    /// </summary>
    public static ToleranceComparer DefaultToleranceComparer { get; }
        = new ToleranceComparer(12);


    /// <summary>
    /// Represents a tolerance comparer.
    /// </summary>
    public readonly record struct ToleranceComparer :
        IEqualityComparer<LinFloat64Vector2D>
    {
        /// <summary>
        /// Gets the decimal places.
        /// </summary>
        public int DecimalPlaces { get; }

        /// <summary>
        /// Gets the tolerance.
        /// </summary>
        public double Tolerance { get; }


        /// <summary>
        /// Initializes a new instance of the <see cref="ToleranceComparer"/> type.
        /// </summary>
        /// <param name="decimalPlaces">The decimal places.</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public ToleranceComparer(int decimalPlaces = 12)
        {
            if (decimalPlaces is < 3 or > 30)
                throw new ArgumentOutOfRangeException(nameof(decimalPlaces));

            DecimalPlaces = decimalPlaces;
            Tolerance = Math.Pow(10, -decimalPlaces);
        }
        
        /// <summary>
        /// Initializes a new instance of the <see cref="ToleranceComparer"/> type.
        /// </summary>
        /// <param name="tolerance">The tolerance.</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public ToleranceComparer(double tolerance = Float64Utils.DefaultTolerance)
            : this((int)Math.Ceiling(-Math.Abs(tolerance).Log10()))
        {
        }


        /// <summary>
        /// Determines whether this object equals the given one.
        /// </summary>
        /// <param name="a">The a.</param>
        /// <param name="b">The b.</param>
        /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool Equals(LinFloat64Vector2D a, LinFloat64Vector2D b)
        {
            return (a - b).L2Norm() < Tolerance;
        }

        /// <summary>
        /// Gets the hash code.
        /// </summary>
        /// <param name="v">The vector.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public int GetHashCode(LinFloat64Vector2D v)
        {
            return HashCode.Combine(
                Math.Round(v.X, DecimalPlaces - 3), 
                Math.Round(v.Y, DecimalPlaces - 3)
            );
        }
    }
    
    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64Vector2D"/> type.
    /// </summary>
    /// <param name="decimalPlaces">The decimal places.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Dictionary<LinFloat64Vector2D, T> CreateToleranceDictionary<T>(int decimalPlaces = 12)
    {
        return new Dictionary<LinFloat64Vector2D, T>(
            new ToleranceComparer(decimalPlaces)
        );
    }
    
    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64Vector2D"/> type.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Dictionary<LinFloat64Vector2D, T> CreateToleranceDictionary<T>(double tolerance = Float64Utils.DefaultTolerance)
    {
        return new Dictionary<LinFloat64Vector2D, T>(
            new ToleranceComparer(tolerance)
        );
    }


    /// <summary>
    /// Gets the zero.
    /// </summary>
    public static LinFloat64Vector2D Zero { get; }
        = new LinFloat64Vector2D(
            Float64Scalar.Zero,
            Float64Scalar.Zero
        );

    /// <summary>
    /// Gets the basis vector e1.
    /// </summary>
    public static LinFloat64Vector2D E1 { get; }
        = new LinFloat64Vector2D(
            Float64Scalar.One,
            Float64Scalar.Zero
        );

    /// <summary>
    /// Gets the basis vector e2.
    /// </summary>
    public static LinFloat64Vector2D E2 { get; }
        = new LinFloat64Vector2D(
            Float64Scalar.Zero,
            Float64Scalar.One
        );

    /// <summary>
    /// Gets the negative basis vector e1.
    /// </summary>
    public static LinFloat64Vector2D NegativeE1 { get; }
        = new LinFloat64Vector2D(
            Float64Scalar.NegativeOne,
            Float64Scalar.Zero
        );

    /// <summary>
    /// Gets the negative basis vector e2.
    /// </summary>
    public static LinFloat64Vector2D NegativeE2 { get; }
        = new LinFloat64Vector2D(
            Float64Scalar.Zero,
            Float64Scalar.NegativeOne
        );

    /// <summary>
    /// Gets the symmetric.
    /// </summary>
    public static LinFloat64Vector2D Symmetric { get; }
        = new LinFloat64Vector2D(
            Float64Scalar.One,
            Float64Scalar.One
        );

    /// <summary>
    /// Gets the unit symmetric.
    /// </summary>
    public static LinFloat64Vector2D UnitSymmetric { get; }
        = new LinFloat64Vector2D(
            Float64Scalar.InvSqrt2,
            Float64Scalar.InvSqrt2
        );

    
    /// <summary>
    /// Creates a vector 2-D.
    /// </summary>
    /// <param name="scalars">The scalars.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D Create(double[] scalars)
    {
        scalars.ValidateLength(2);

        return new LinFloat64Vector2D(
            scalars[0],
            scalars[1]
        );
    }
    
    /// <summary>
    /// Creates a vector 2-D.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D Create(double x, double y)
    {
        return new LinFloat64Vector2D(x, y);
    }

    /// <summary>
    /// Creates a vector 2-D.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D Create(int x, int y)
    {
        return new LinFloat64Vector2D(Float64Scalar.Create(x), Float64Scalar.Create(y));
    }

    /// <summary>
    /// Creates a vector 2-D.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D Create(long x, long y)
    {
        return new LinFloat64Vector2D(Float64Scalar.Create(x), Float64Scalar.Create(y));
    }

    /// <summary>
    /// Creates a vector 2-D.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D Create(float x, float y)
    {
        return new LinFloat64Vector2D(Float64Scalar.Create(x), Float64Scalar.Create(y));
    }

    /// <summary>
    /// Creates a vector 2-D.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D Create(IPair<double> tuple)
    {
        return new LinFloat64Vector2D(tuple.Item1, tuple.Item2);
    }
    
    /// <summary>
    /// Creates a vector 2-D from polar.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D CreateFromPolar(ILinFloat64Angle angle)
    {
        return new LinFloat64Vector2D(
            angle.Cos(),
            angle.Sin()
        );
    }

    /// <summary>
    /// Creates a vector 2-D from polar.
    /// </summary>
    /// <param name="length">The length.</param>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D CreateFromPolar(Float64Scalar length, ILinFloat64Angle angle)
    {
        return new LinFloat64Vector2D(
            length * angle.Cos(),
            length * angle.Sin()
        );
    }

    /// <summary>
    /// Creates a vector 2-D equal xy.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D CreateEqualXy(double x)
    {
        var scalar = new Float64Scalar(x);

        return new LinFloat64Vector2D(scalar, scalar);
    }

    /// <summary>
    /// Creates a vector 2-D unit vector.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D CreateUnitVector(double x, double y)
    {
        var s = Float64Utils.Hypot(x, y);

        if (s == 0d) return UnitSymmetric;

        return new LinFloat64Vector2D(x / s, y / s);
    }

    /// <summary>
    /// Computes the vector symmetric.
    /// </summary>
    /// <param name="vectorLength">The vector length.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D VectorSymmetric(double vectorLength)
    {
        var scalar = new Float64Scalar(vectorLength / 2d.Sqrt());

        return new LinFloat64Vector2D(scalar, scalar);
    }

    
    /// <summary>
    /// Implements the <c>operator</c> operator.
    /// </summary>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator (double, double)(LinFloat64Vector2D v)
    {
        return (v.X, v.Y);
    }

    /// <summary>
    /// Implements the <c>LinFloat64Vector2D</c> operator.
    /// </summary>
    /// <param name="v">The vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator LinFloat64Vector2D((double, double) v)
    {
        return Create(v.Item1, v.Item2);
    }


    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D operator -(LinFloat64Vector2D v1)
    {
        return new LinFloat64Vector2D(-v1.X, -v1.Y);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D operator +(LinFloat64Vector2D v1, LinFloat64Vector2D v2)
    {
        return new LinFloat64Vector2D(v1.X + v2.X, v1.Y + v2.Y);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D operator +(LinFloat64Vector2D v1, ILinFloat64Vector2D v2)
    {
        return new LinFloat64Vector2D(v1.X + v2.X, v1.Y + v2.Y);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D operator +(ILinFloat64Vector2D v1, LinFloat64Vector2D v2)
    {
        return new LinFloat64Vector2D(v1.X + v2.X, v1.Y + v2.Y);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D operator -(LinFloat64Vector2D v1, LinFloat64Vector2D v2)
    {
        return new LinFloat64Vector2D(v1.X - v2.X, v1.Y - v2.Y);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D operator -(LinFloat64Vector2D v1, ILinFloat64Vector2D v2)
    {
        return new LinFloat64Vector2D(v1.X - v2.X, v1.Y - v2.Y);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D operator -(ILinFloat64Vector2D v1, LinFloat64Vector2D v2)
    {
        return new LinFloat64Vector2D(v1.X - v2.X, v1.Y - v2.Y);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D operator *(LinFloat64Vector2D v1, double s)
    {
        return new LinFloat64Vector2D(v1.X * s, v1.Y * s);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D operator *(double s, LinFloat64Vector2D v1)
    {
        return new LinFloat64Vector2D(v1.X * s, v1.Y * s);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D operator /(LinFloat64Vector2D v1, double s)
    {
        s = 1d / s;

        return new LinFloat64Vector2D(v1.X * s, v1.Y * s);
    }


    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 2;

    /// <summary>
    /// Gets the scalar.
    /// </summary>
    public Float64Scalar Scalar
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis vector e1.
    /// </summary>
    public Float64Scalar Scalar1
        => X;

    /// <summary>
    /// Gets the coefficient of the basis vector e2.
    /// </summary>
    public Float64Scalar Scalar2
        => Y;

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
    /// Gets the x component.
    /// </summary>
    public double X { get; }

    /// <summary>
    /// Gets the y component.
    /// </summary>
    public double Y { get; }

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
    /// Get the ith component of this tuple
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    public double this[int index]
    {
        get
        {
            if (index is < 0 or > 3)
                throw new IndexOutOfRangeException();

            return index switch
            {
                1 => X,
                2 => Y,
                _ => 0
            };
        }

    }
    
    Float64Scalar IReadOnlyList<Float64Scalar>.this[int index] 
        => this[index];


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Vector2D(double x, double y)
    {
        X = x;
        Y = y;

        Debug.Assert(IsValid());
    }
    

    /// <summary>
    /// Splits this object into its components.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Deconstruct(out double x, out double y)
    {
        x = X;
        y = Y;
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
    /// Determines whether this object is zero.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZero()
    {
        return X.IsZero() &&
               Y.IsZero();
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
    /// Gets the polar angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle GetPolarAngle()
    {
        return LinFloat64PolarAngle.FromVector(X, Y);
    }

    /// <summary>
    /// Computes the Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2Norm()
    {
        return Float64Utils.Hypot(X, Y);
    }

    /// <summary>
    /// Computes the squared Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2NormSquared()
    {
        return X.Square() + Y.Square();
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
    public LinFloat64Vector2D Negative()
    {
        return new LinFloat64Vector2D(-Scalar1, -Scalar2);
    }

    /// <summary>
    /// Computes the grade involution.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D GradeInvolution()
    {
        return Negative();
    }

    /// <summary>
    /// Reverses the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D Reverse()
    {
        return this;
    }

    /// <summary>
    /// Computes the Clifford conjugate.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D CliffordConjugate()
    {
        return Negative();
    }

    /// <summary>
    /// Inverts the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D Inverse()
    {
        var normSquared = L2NormSquared();

        return normSquared.IsZero()
            ? throw new InvalidOperationException()
            : this / normSquared;
    }


    /// <summary>
    /// Computes the direction to unit normal 2-D.
    /// </summary>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector2D DirectionToUnitNormal2D(LinFloat64Vector2D? zeroNormal = null)
    {
        var norm = L2Norm();

        if (norm.IsZero())
            return zeroNormal
                   ?? throw new DivideByZeroException();

        var s = 1d / norm;

        return Create(
            Scalar2 * -s,
            Scalar1 * s
        );
    }

    /// <summary>
    /// Computes the direction to normal 2-D.
    /// </summary>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector2D DirectionToNormal2D(LinFloat64Vector2D? zeroNormal = null)
    {
        var normSquared = L2NormSquared();

        if (normSquared.IsZero())
            return zeroNormal
                   ?? throw new DivideByZeroException();

        var s = 1d / normSquared;

        return Create(
            Scalar2 * -s,
            Scalar1 * s
        );
    }

    /// <summary>
    /// Computes the direction to normal 2-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector2D DirectionToNormal2D(double scalingFactor, LinFloat64Vector2D? zeroNormal = null)
    {
        var normSquared = L2NormSquared();

        if (normSquared.IsZero())
            return zeroNormal
                   ?? throw new DivideByZeroException();

        var s = scalingFactor / normSquared;

        return Create(
            Scalar2 * -s,
            Scalar1 * s
        );
    }

    /// <summary>
    /// Computes the normal to unit direction 2-D.
    /// </summary>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector2D NormalToUnitDirection2D(LinFloat64Vector2D? zeroNormal = null)
    {
        var norm = L2Norm();

        if (norm.IsZero())
            return zeroNormal
                   ?? throw new DivideByZeroException();

        var s = 1d / norm;

        return Create(
            Scalar2 * s,
            Scalar1 * -s
        );
    }

    /// <summary>
    /// Computes the normal to direction 2-D.
    /// </summary>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector2D NormalToDirection2D(LinFloat64Vector2D? zeroNormal = null)
    {
        var normSquared = L2NormSquared();

        if (normSquared.IsZero())
            return zeroNormal
                   ?? throw new DivideByZeroException();

        var s = 1d / normSquared;

        return Create(
            Scalar2 * s,
            Scalar1 * -s
        );
    }

    /// <summary>
    /// Computes the normal to direction 2-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector2D NormalToDirection2D(double scalingFactor, LinFloat64Vector2D? zeroNormal = null)
    {
        var normSquared = L2NormSquared();

        if (normSquared.IsZero())
            return zeroNormal
                   ?? throw new DivideByZeroException();

        var s = scalingFactor / normSquared;

        return Create(
            Scalar2 * s,
            Scalar1 * -s
        );
    }


    /// <summary>
    /// Computes the dual 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D Dual2D()
    {
        return Create(Scalar2, -Scalar1);
    }

    /// <summary>
    /// Computes the dual 2-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D Dual2D(double scalingFactor)
    {
        return Create(
            Scalar2 * scalingFactor,
            -Scalar1 * scalingFactor
        );
    }

    /// <summary>
    /// Computes the un dual 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D UnDual2D()
    {
        return Create(-Scalar2, Scalar1);
    }

    /// <summary>
    /// Computes the un dual 2-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D UnDual2D(double scalingFactor)
    {
        return Create(
            -Scalar2 * scalingFactor,
            Scalar1 * scalingFactor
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
        return Scalar1 * mv2.Scalar1 +
               Scalar2 * mv2.Scalar2;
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

        if (!IsZero() && !mv2.KVector1.IsZero())
            mv += Sp(mv2.KVector1);

        return mv;
    }

    
    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D Op(LinFloat64Scalar2D mv2)
    {
        return Create(
            Scalar1 * mv2.Scalar,
            Scalar2 * mv2.Scalar
        );
    }

    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector2D Op(LinFloat64Vector2D mv2)
    {
        return LinFloat64Bivector2D.Create(
            Scalar1 * mv2.Scalar2 - Scalar2 * mv2.Scalar1
        );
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

        if (!mv2.KVector2.IsZero())
            mv += Op(mv2.KVector2);

        return mv;
    }

    /// <summary>
    /// Computes the left contraction.
    /// </summary>
    /// <param name="b2">The second b.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D Lcp(LinFloat64Bivector2D b2)
    {
        var s1 =
            -Scalar2 * b2.Scalar12;

        var s2 =
            Scalar1 * b2.Scalar12;

        return Create(s1, s2);
    }

    /// <summary>
    /// Projects this object on.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D ProjectOn(LinFloat64Bivector2D mv2)
    {
        return Lcp(mv2).Lcp(mv2.Inverse());
    }


    /// <summary>
    /// Computes the geometric product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D Gp(LinFloat64Bivector2D mv2)
    {
        var s1 =
            -Scalar2 * mv2.Scalar12;

        var s2 =
            Scalar1 * mv2.Scalar12;

        return Create(s1, s2);
    }

    
    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="v">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public DenseMatrix OuterProduct(LinFloat64Vector2D v)
    {
        var m = DenseMatrix.Create(2, 2, 0.0);

        m[0, 0] = X * v.X;
        m[0, 1] = X * v.Y;
        
        m[1, 0] = Y * v.X;
        m[1, 1] = Y * v.Y;
        
        return m;
    }


    /// <summary>
    /// Computes the element wise min.
    /// </summary>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector2D ElementWiseMin(LinFloat64Vector2D v2)
    {
        return new LinFloat64Vector2D(
            Math.Min(X, v2.X),
            Math.Min(Y, v2.Y)
        );
    }
    
    /// <summary>
    /// Computes the element wise max.
    /// </summary>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector2D ElementWiseMax(LinFloat64Vector2D v2)
    {
        return new LinFloat64Vector2D(
            Math.Max(X, v2.X),
            Math.Max(Y, v2.Y)
        );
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

    /// <summary>
    /// Converts this object to a tuple string.
    /// </summary>
    /// <param name="decimalPlaces">The decimal places.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public string ToTupleString(int decimalPlaces = 12)
    {
        return $"({double.Round(X, decimalPlaces):G10}, {double.Round(Y, decimalPlaces):G10})";
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return $"({X:G10})<1> + ({Y:G10})<2>";
    }

}
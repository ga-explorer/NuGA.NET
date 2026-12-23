using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Extensions;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space4D;

/// <summary>
/// Gets the i linear Float64 multivector 4-D.
/// </summary>
public readonly record struct LinFloat64Vector4D :
    ILinFloat64Vector4D,
    ILinFloat64Multivector4D
{
    /// <summary>
    /// Represents a tolerance comparer.
    /// </summary>
    public readonly record struct ToleranceComparer :
        IEqualityComparer<LinFloat64Vector4D>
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
        /// <param name="tolerance">The tolerance.</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public ToleranceComparer(double tolerance = Float64Utils.DefaultTolerance)
            : this((int)Math.Ceiling(-Math.Abs(tolerance).Log10()))
        {
        }
        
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
        /// Determines whether this object equals the given one.
        /// </summary>
        /// <param name="a">The a.</param>
        /// <param name="b">The b.</param>
        /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool Equals(LinFloat64Vector4D a, LinFloat64Vector4D b)
        {
            return (a - b).L2NormSquared() < Tolerance * Tolerance;
        }

        /// <summary>
        /// Gets the hash code.
        /// </summary>
        /// <param name="v">The vector.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public int GetHashCode(LinFloat64Vector4D v)
        {
            return HashCode.Combine(
                Math.Round(v.X, DecimalPlaces - 3), 
                Math.Round(v.Y, DecimalPlaces - 3), 
                Math.Round(v.Z, DecimalPlaces - 3), 
                Math.Round(v.W, DecimalPlaces - 3)
            );
        }
    }
    

    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64Vector4D"/> type.
    /// </summary>
    /// <param name="decimalPlaces">The decimal places.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Dictionary<LinFloat64Vector4D, T> CreateToleranceDictionary<T>(int decimalPlaces = 12)
    {
        return new Dictionary<LinFloat64Vector4D, T>(
            new ToleranceComparer(decimalPlaces)
        );
    }
    
    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64Vector4D"/> type.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Dictionary<LinFloat64Vector4D, T> CreateToleranceDictionary<T>(double tolerance = Float64Utils.DefaultTolerance)
    {
        return new Dictionary<LinFloat64Vector4D, T>(
            new ToleranceComparer(tolerance)
        );
    }


    /// <summary>
    /// Gets the zero.
    /// </summary>
    public static LinFloat64Vector4D Zero { get; }
        = Create(0, 0, 0, 0);

    /// <summary>
    /// Gets the basis vector e1.
    /// </summary>
    public static LinFloat64Vector4D E1 { get; }
        = Create(1, 0, 0, 0);

    /// <summary>
    /// Gets the basis vector e2.
    /// </summary>
    public static LinFloat64Vector4D E2 { get; }
        = Create(0, 1, 0, 0);

    /// <summary>
    /// Gets the basis vector e3.
    /// </summary>
    public static LinFloat64Vector4D E3 { get; }
        = Create(0, 0, 1, 0);

    /// <summary>
    /// Gets the basis vector e4.
    /// </summary>
    public static LinFloat64Vector4D E4 { get; }
        = Create(0, 0, 0, 1);

    /// <summary>
    /// Gets the negative basis vector e1.
    /// </summary>
    public static LinFloat64Vector4D NegativeE1 { get; }
        = Create(-1, 0, 0, 0);

    /// <summary>
    /// Gets the negative basis vector e2.
    /// </summary>
    public static LinFloat64Vector4D NegativeE2 { get; }
        = Create(0, -1, 0, 0);

    /// <summary>
    /// Gets the negative basis vector e3.
    /// </summary>
    public static LinFloat64Vector4D NegativeE3 { get; }
        = Create(0, 0, -1, 0);

    /// <summary>
    /// Gets the negative basis vector e4.
    /// </summary>
    public static LinFloat64Vector4D NegativeE4 { get; }
        = Create(0, 0, 0, -1);

    /// <summary>
    /// Gets the symmetric.
    /// </summary>
    public static LinFloat64Vector4D Symmetric { get; }
        = Create(1, 1, 1, 1);

    /// <summary>
    /// Gets the unit symmetric.
    /// </summary>
    public static LinFloat64Vector4D UnitSymmetric { get; }
        = Create(0.5d, 0.5d, 0.5d, 0.5d);

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public static IReadOnlyList<LinFloat64Vector4D> BasisVectors { get; }
        = [E1, E2, E3, E4];

    
    /// <summary>
    /// Creates a vector 4-D.
    /// </summary>
    /// <param name="scalars">The scalars.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D Create(double[] scalars)
    {
        scalars.ValidateLength(4);

        return new LinFloat64Vector4D(
            scalars[0],
            scalars[1],
            scalars[2],
            scalars[3]
        );
    }

    /// <summary>
    /// Creates a vector 4-D.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <param name="w">The w component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D Create(double x, double y, double z, double w)
    {
        return new LinFloat64Vector4D(x, y, z, w);
    }

    /// <summary>
    /// Creates a vector 4-D.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <param name="w">The w component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D Create(int x, int y, int z, int w)
    {
        return new LinFloat64Vector4D(x, y, z, w);
    }

    /// <summary>
    /// Creates a vector 4-D.
    /// </summary>
    /// <param name="v">The vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D Create(ITriplet<double> v, double s)
    {
        return Create(v.Item1, v.Item2, v.Item3, s);
    }

    /// <summary>
    /// Creates a vector 4-D.
    /// </summary>
    /// <param name="v">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D Create(IQuad<double> v)
    {
        return Create(v.Item1, v.Item2, v.Item3, v.Item4);
    }

    /// <summary>
    /// Creates a vector 4-D affine vector.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D CreateAffineVector(double x, double y, double z)
    {
        return Create(x, y, z, 0);
    }

    /// <summary>
    /// Creates a vector 4-D affine point.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D CreateAffinePoint(double x, double y, double z)
    {
        return Create(x, y, z, 1);
    }

    
    /// <summary>
    /// Implements the <c>operator</c> operator.
    /// </summary>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator (double, double, double, double)(LinFloat64Vector4D v)
    {
        return (v.X, v.Y, v.Z, v.W);
    }

    /// <summary>
    /// Implements the <c>LinFloat64Vector4D</c> operator.
    /// </summary>
    /// <param name="v">The vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator LinFloat64Vector4D((double, double, double, double) v)
    {
        return Create(v.Item1, v.Item2, v.Item3, v.Item4);
    }


    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D operator -(LinFloat64Vector4D v1)
    {
        return Create(-v1.X, -v1.Y, -v1.Z, -v1.W);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D operator +(LinFloat64Vector4D v1, ILinFloat64Vector4D v2)
    {
        return Create(v1.X + v2.X, v1.Y + v2.Y, v1.Z + v2.Z, v1.W + v2.W);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D operator +(ILinFloat64Vector4D v1, LinFloat64Vector4D v2)
    {
        return Create(v1.X + v2.X, v1.Y + v2.Y, v1.Z + v2.Z, v1.W + v2.W);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D operator +(LinFloat64Vector4D v1, LinFloat64Vector4D v2)
    {
        return Create(v1.X + v2.X, v1.Y + v2.Y, v1.Z + v2.Z, v1.W + v2.W);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D operator -(LinFloat64Vector4D v1, ILinFloat64Vector4D v2)
    {
        return Create(v1.X - v2.X, v1.Y - v2.Y, v1.Z - v2.Z, v1.W - v2.W);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D operator -(ILinFloat64Vector4D v1, LinFloat64Vector4D v2)
    {
        return Create(v1.X - v2.X, v1.Y - v2.Y, v1.Z - v2.Z, v1.W - v2.W);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D operator -(LinFloat64Vector4D v1, LinFloat64Vector4D v2)
    {
        return Create(v1.X - v2.X, v1.Y - v2.Y, v1.Z - v2.Z, v1.W - v2.W);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D operator *(LinFloat64Vector4D v1, double s)
    {
        return Create(v1.X * s, v1.Y * s, v1.Z * s, v1.W * s);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D operator *(double s, LinFloat64Vector4D v1)
    {
        return Create(v1.X * s, v1.Y * s, v1.Z * s, v1.W * s);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector4D operator /(LinFloat64Vector4D v1, double s)
    {
        Debug.Assert(!s.IsNearZero());

        s = 1.0d / s;
        return Create(v1.X * s, v1.Y * s, v1.Z * s, v1.W * s);
    }


    /// <summary>
    /// Gets the x component.
    /// </summary>
    public double X { get; }

    /// <summary>
    /// Gets the y component.
    /// </summary>
    public double Y { get; }

    /// <summary>
    /// Gets the z component.
    /// </summary>
    public double Z { get; }

    /// <summary>
    /// Gets the w component.
    /// </summary>
    public double W { get; }

    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 4;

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
    /// Gets the fourth item.
    /// </summary>
    public double Item4
        => W;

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
    /// Gets the coefficient of the basis vector e3.
    /// </summary>
    public Float64Scalar Scalar3 
        => Z;

    /// <summary>
    /// Gets the coefficient of the basis vector e4.
    /// </summary>
    public Float64Scalar Scalar4
        => W;

    /// <summary>
    /// Gets the coefficient of the basis blade e12.
    /// </summary>
    public Float64Scalar Scalar12
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e13.
    /// </summary>
    public Float64Scalar Scalar13
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e23.
    /// </summary>
    public Float64Scalar Scalar23
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e14.
    /// </summary>
    public Float64Scalar Scalar14
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e24.
    /// </summary>
    public Float64Scalar Scalar24
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e34.
    /// </summary>
    public Float64Scalar Scalar34
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e123.
    /// </summary>
    public Float64Scalar Scalar123
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e124.
    /// </summary>
    public Float64Scalar Scalar124
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e134.
    /// </summary>
    public Float64Scalar Scalar134
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e234.
    /// </summary>
    public Float64Scalar Scalar234
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the coefficient of the basis blade e1234.
    /// </summary>
    public Float64Scalar Scalar1234
        => Float64Scalar.Zero;

    /// <summary>
    /// Gets the count.
    /// </summary>
    public int Count
        => 16;
    
    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="i">The i.</param>
    public double this[int i] 
        => i switch
        {
            0 => X,
            1 => Y,
            2 => Z,
            3 => W,
            _ => Float64Scalar.Zero
        };


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Vector4D(double x, double y, double z, double w)
    {
        X = x;
        Y = y;
        Z = z;
        W = w;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Splits this object into its components.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <param name="w">The w component.</param>
    public void Deconstruct(out double x, out double y, out double z, out double w)
    {
        x = X;
        y = Y;
        z = Z;
        w = W;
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
               Z.IsValid() &&
               W.IsValid();
    }

    /// <summary>
    /// Determines whether this object is zero.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZero()
    {
        return X.IsZero() &&
               Y.IsZero() &&
               Z.IsZero() &&
               W.IsZero();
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
        return Float64Utils.Hypot(X, Y, Z, W);
    }

    /// <summary>
    /// Computes the squared Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2NormSquared()
    {
        return X.Square() + Y.Square() + Z.Square() + W.Square();
    }

    //public Float64Multivector4D ToMultivector4D()
    //{
    //    throw new NotImplementedException();
    //}

    
    /// <summary>
    /// Multiplies the value.
    /// </summary>
    /// <param name="s">The s.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4D Times(double s)
    {
        Debug.Assert(s.IsValid());

        return Create(X * s, Y * s, Z * s, W * s);
    }

    /// <summary>
    /// Divides the value.
    /// </summary>
    /// <param name="s">The s.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4D Divide(double s)
    {
        Debug.Assert(s.IsValid() && !s.IsNearZero());

        s = 1.0d / s;
        return Create(X * s, Y * s, Z * s, W * s);
    }
    
    /// <summary>
    /// Divides this object by e norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4D DivideByENorm()
    {
        return Divide(L2Norm());
    }
    
    /// <summary>
    /// Divides this object by e norm squared.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4D DivideByENormSquared()
    {
        return Divide(L2NormSquared());
    }

    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="v">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public DenseMatrix OuterProduct(LinFloat64Vector4D v)
    {
        var m = DenseMatrix.Create(4, 4, 0.0);

        m[0, 0] = X * v.X;
        m[0, 1] = X * v.Y;
        m[0, 2] = X * v.Z;
        m[0, 3] = X * v.W;

        m[1, 0] = Y * v.X;
        m[1, 1] = Y * v.Y;
        m[1, 2] = Y * v.Z;
        m[1, 3] = Y * v.W;

        m[2, 0] = Z * v.X;
        m[2, 1] = Z * v.Y;
        m[2, 2] = Z * v.Z;
        m[2, 3] = Z * v.W;

        m[3, 0] = W * v.X;
        m[3, 1] = W * v.Y;
        m[3, 2] = W * v.Z;
        m[3, 3] = W * v.W;

        return m;
    }

    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<Float64Scalar> GetEnumerator()
    {
        yield return Scalar;     //0000
        yield return Scalar1;    //0001
        yield return Scalar2;    //0010
        yield return Scalar12;   //0011
        yield return Scalar3;    //0100
        yield return Scalar13;   //0101
        yield return Scalar23;   //0110
        yield return Scalar123;  //0111
        yield return Scalar4;    //1000
        yield return Scalar14;   //1001
        yield return Scalar24;   //1010
        yield return Scalar124;  //1011
        yield return Scalar34;   //1100
        yield return Scalar134;  //1101
        yield return Scalar234;  //1110
        yield return Scalar1234; //1111
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
    
    /// <summary>
    /// Converts this object to a tuple string.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public string ToTupleString()
    {
        return $"({Scalar1:G10}, {Scalar2:G10}, {Scalar3:G10}, {Scalar4:G10})";
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return $"({X:G})<1> + ({Y:G})<2> + ({Z:G})<4> + ({W:G})<8>";
    }

    Float64Scalar IReadOnlyList<Float64Scalar>.this[int index] => this[index];
}
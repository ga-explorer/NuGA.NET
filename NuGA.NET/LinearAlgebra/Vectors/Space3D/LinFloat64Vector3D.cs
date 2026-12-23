using System.Collections;
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Extensions;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <inheritdoc cref="ILinFloat64Vector3D" />
/// <summary>
/// A 3-tuple of double precision coordinates
/// </summary>
public readonly record struct LinFloat64Vector3D :
    ILinFloat64Vector3D,
    ILinFloat64KVector3D
{
    /// <summary>
    /// Represents a tolerance comparer.
    /// </summary>
    public readonly record struct ToleranceComparer :
        IEqualityComparer<LinFloat64Vector3D>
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
        public bool Equals(LinFloat64Vector3D a, LinFloat64Vector3D b)
        {
            return (a - b).L2Norm() < Tolerance;
        }

        /// <summary>
        /// Gets the hash code.
        /// </summary>
        /// <param name="v">The vector.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public int GetHashCode(LinFloat64Vector3D v)
        {
            return HashCode.Combine(
                Math.Round(v.X, DecimalPlaces - 3), 
                Math.Round(v.Y, DecimalPlaces - 3), 
                Math.Round(v.Z, DecimalPlaces - 3)
            );
        }
    }
    
    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64Vector3D"/> type.
    /// </summary>
    /// <param name="decimalPlaces">The decimal places.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Dictionary<LinFloat64Vector3D, T> CreateToleranceDictionary<T>(int decimalPlaces = 12)
    {
        return new Dictionary<LinFloat64Vector3D, T>(
            new ToleranceComparer(decimalPlaces)
        );
    }
    
    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64Vector3D"/> type.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Dictionary<LinFloat64Vector3D, T> CreateToleranceDictionary<T>(double tolerance = Float64Utils.DefaultTolerance)
    {
        return new Dictionary<LinFloat64Vector3D, T>(
            new ToleranceComparer(tolerance)
        );
    }
    

    /// <summary>
    /// Gets the zero.
    /// </summary>
    public static LinFloat64Vector3D Zero { get; }
        = new LinFloat64Vector3D(
            0d,
            0d,
            0d
        );

    /// <summary>
    /// Gets the basis vector e1.
    /// </summary>
    public static LinFloat64Vector3D E1 { get; }
        = new LinFloat64Vector3D(
            Float64Scalar.One,
            0d,
            0d
        );

    /// <summary>
    /// Gets the basis vector e2.
    /// </summary>
    public static LinFloat64Vector3D E2 { get; }
        = new LinFloat64Vector3D(
            0d,
            Float64Scalar.One,
            0d
        );

    /// <summary>
    /// Gets the basis vector e3.
    /// </summary>
    public static LinFloat64Vector3D E3 { get; }
        = new LinFloat64Vector3D(
            0d,
            0d,
            Float64Scalar.One
        );

    /// <summary>
    /// Gets the negative basis vector e1.
    /// </summary>
    public static LinFloat64Vector3D NegativeE1 { get; }
        = new LinFloat64Vector3D(
            Float64Scalar.NegativeOne,
            0d,
            0d
        );

    /// <summary>
    /// Gets the negative basis vector e2.
    /// </summary>
    public static LinFloat64Vector3D NegativeE2 { get; }
        = new LinFloat64Vector3D(
            0d,
            Float64Scalar.NegativeOne,
            0d
        );

    /// <summary>
    /// Gets the negative basis vector e3.
    /// </summary>
    public static LinFloat64Vector3D NegativeE3 { get; }
        = new LinFloat64Vector3D(
            0d,
            0d,
            Float64Scalar.NegativeOne
        );

    /// <summary>
    /// Gets the symmetric.
    /// </summary>
    public static LinFloat64Vector3D Symmetric { get; }
        = new LinFloat64Vector3D(
            Float64Scalar.One,
            Float64Scalar.One,
            Float64Scalar.One
        );

    /// <summary>
    /// Gets the symmetric npp.
    /// </summary>
    public static LinFloat64Vector3D SymmetricNpp { get; }
        = new LinFloat64Vector3D(
            Float64Scalar.NegativeOne,
            Float64Scalar.One,
            Float64Scalar.One
        );

    /// <summary>
    /// Gets the symmetric pnp.
    /// </summary>
    public static LinFloat64Vector3D SymmetricPnp { get; }
        = new LinFloat64Vector3D(
            Float64Scalar.One,
            Float64Scalar.NegativeOne,
            Float64Scalar.One
        );

    /// <summary>
    /// Gets the symmetric ppn.
    /// </summary>
    public static LinFloat64Vector3D SymmetricPpn { get; }
        = new LinFloat64Vector3D(
            Float64Scalar.One,
            Float64Scalar.One,
            Float64Scalar.NegativeOne
        );

    /// <summary>
    /// Gets the symmetric pnn.
    /// </summary>
    public static LinFloat64Vector3D SymmetricPnn { get; }
        = new LinFloat64Vector3D(
            Float64Scalar.One,
            Float64Scalar.NegativeOne,
            Float64Scalar.NegativeOne
        );

    /// <summary>
    /// Gets the symmetric npn.
    /// </summary>
    public static LinFloat64Vector3D SymmetricNpn { get; }
        = new LinFloat64Vector3D(
            Float64Scalar.NegativeOne,
            Float64Scalar.One,
            Float64Scalar.NegativeOne
        );

    /// <summary>
    /// Gets the symmetric nnp.
    /// </summary>
    public static LinFloat64Vector3D SymmetricNnp { get; }
        = new LinFloat64Vector3D(
            Float64Scalar.NegativeOne,
            Float64Scalar.NegativeOne,
            Float64Scalar.One
        );

    /// <summary>
    /// Gets the negative symmetric.
    /// </summary>
    public static LinFloat64Vector3D NegativeSymmetric { get; }
        = new LinFloat64Vector3D(
            Float64Scalar.NegativeOne,
            Float64Scalar.NegativeOne,
            Float64Scalar.NegativeOne
        );

    /// <summary>
    /// Gets the unit symmetric.
    /// </summary>
    public static LinFloat64Vector3D UnitSymmetric { get; }
        = new LinFloat64Vector3D(
            Float64Scalar.InvSqrt3,
            Float64Scalar.InvSqrt3,
            Float64Scalar.InvSqrt3
        );

    /// <summary>
    /// Gets the negative unit symmetric.
    /// </summary>
    public static LinFloat64Vector3D NegativeUnitSymmetric { get; }
        = new LinFloat64Vector3D(
            -Float64Scalar.InvSqrt3,
            -Float64Scalar.InvSqrt3,
            -Float64Scalar.InvSqrt3
        );

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public static IReadOnlyList<LinFloat64Vector3D> BasisVectors { get; }
        = [E1, E2, E3];


    /// <summary>
    /// Creates a vector 3-D.
    /// </summary>
    /// <param name="scalars">The scalars.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D Create(double[] scalars)
    {
        scalars.ValidateLength(3);

        return new LinFloat64Vector3D(
            scalars[0],
            scalars[1],
            scalars[2]
        );
    }

    /// <summary>
    /// Creates a vector 3-D.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D Create(double x, double y, double z)
    {
        return new LinFloat64Vector3D(x, y, z);
    }

    /// <summary>
    /// Creates a vector 3-D.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D Create(int x, int y, int z)
    {
        return new LinFloat64Vector3D(x, y, z);
    }

    /// <summary>
    /// Creates a vector 3-D.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D Create(float x, float y, float z)
    {
        return new LinFloat64Vector3D(x, y, z);
    }

    /// <summary>
    /// Creates a vector 3-D.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D Create(Float64Scalar x, Float64Scalar y, Float64Scalar z)
    {
        return new LinFloat64Vector3D(x, y, z);
    }

    /// <summary>
    /// Creates a vector 3-D.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D Create(IFloat64Scalar x, IFloat64Scalar y, IFloat64Scalar z)
    {
        return new LinFloat64Vector3D(x.ScalarValue, y.ScalarValue, z.ScalarValue);
    }

    /// <summary>
    /// Creates a vector 3-D.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D Create(ITriplet<double> tuple)
    {
        return new LinFloat64Vector3D(
            tuple.Item1,
            tuple.Item2,
            tuple.Item3
        );
    }

    /// <summary>
    /// Creates a vector 3-D affine vector.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D CreateAffineVector(Float64Scalar x, Float64Scalar y)
    {
        return new LinFloat64Vector3D(x, y, 0);
    }

    /// <summary>
    /// Creates a vector 3-D affine point.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D CreateAffinePoint(Float64Scalar x, Float64Scalar y)
    {
        return new LinFloat64Vector3D(x, y, 1);
    }

    /// <summary>
    /// Creates a vector 3-D equal xyz.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D CreateEqualXyz(double x)
    {
        var scalar = new Float64Scalar(x);

        return new LinFloat64Vector3D(scalar, scalar, scalar);
    }

    /// <summary>
    /// Creates a vector 3-D unit vector.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D CreateUnitVector(double x, double y, double z)
    {
        var s = Float64Utils.Hypot(x, y, z);

        if (s == 0d) return UnitSymmetric;

        return new LinFloat64Vector3D(x / s, y / s, z / s);
    }

    /// <summary>
    /// Computes the vector symmetric.
    /// </summary>
    /// <param name="vectorLength">The vector length.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D VectorSymmetric(double vectorLength)
    {
        var scalar = new Float64Scalar(vectorLength / 3d.Sqrt());

        return new LinFloat64Vector3D(scalar, scalar, scalar);
    }


    /// <summary>
    /// Implements the <c>operator</c> operator.
    /// </summary>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator (double, double, double)(LinFloat64Vector3D v)
    {
        return (v.X, v.Y, v.Z);
    }

    /// <summary>
    /// Implements the <c>LinFloat64Vector3D</c> operator.
    /// </summary>
    /// <param name="v">The vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator LinFloat64Vector3D((double, double, double) v)
    {
        return Create(v.Item1, v.Item2, v.Item3);
    }


    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator -(LinFloat64Vector3D v1)
    {
        return new LinFloat64Vector3D(-v1.X, -v1.Y, -v1.Z);
    }
    
    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator +(LinFloat64Vector3D v1, LinBasisVector v2)
    {
        return v1 + v2.ToLinVector3D();
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator +(LinFloat64Vector3D v1, ILinFloat64Vector3D v2)
    {
        return new LinFloat64Vector3D(v1.X + v2.X, v1.Y + v2.Y, v1.Z + v2.Z);
    }
    
    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator +(LinBasisVector v1, LinFloat64Vector3D v2)
    {
        return v1.ToLinVector3D() + v2;
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator +(ILinFloat64Vector3D v1, LinFloat64Vector3D v2)
    {
        return new LinFloat64Vector3D(v1.X + v2.X, v1.Y + v2.Y, v1.Z + v2.Z);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator +(LinFloat64Vector3D v1, LinFloat64Vector3D v2)
    {
        return new LinFloat64Vector3D(v1.X + v2.X, v1.Y + v2.Y, v1.Z + v2.Z);
    }
    
    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator -(LinFloat64Vector3D v1, LinBasisVector v2)
    {
        return v1 - v2.ToLinVector3D();
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator -(LinFloat64Vector3D v1, ILinFloat64Vector3D v2)
    {
        return new LinFloat64Vector3D(v1.X - v2.X, v1.Y - v2.Y, v1.Z - v2.Z);
    }
    
    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator -(LinBasisVector v1, LinFloat64Vector3D v2)
    {
        return v1.ToLinVector3D() - v2;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator -(ILinFloat64Vector3D v1, LinFloat64Vector3D v2)
    {
        return new LinFloat64Vector3D(v1.X - v2.X, v1.Y - v2.Y, v1.Z - v2.Z);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator -(LinFloat64Vector3D v1, LinFloat64Vector3D v2)
    {
        return new LinFloat64Vector3D(v1.X - v2.X, v1.Y - v2.Y, v1.Z - v2.Z);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator *(LinFloat64Vector3D v1, int s)
    {
        var x = v1.X * s;
        var y = v1.Y * s;
        var z = v1.Z * s;

        return new LinFloat64Vector3D(x, y, z);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator *(int s, LinFloat64Vector3D v1)
    {
        var x = s * v1.X;
        var y = s * v1.Y;
        var z = s * v1.Z;

        return new LinFloat64Vector3D(x, y, z);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator *(LinFloat64Vector3D v1, double s)
    {
        var x = v1.X * s;
        var y = v1.Y * s;
        var z = v1.Z * s;

        return new LinFloat64Vector3D(x, y, z);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator *(double s, LinFloat64Vector3D v1)
    {
        var x = s * v1.X;
        var y = s * v1.Y;
        var z = s * v1.Z;

        return new LinFloat64Vector3D(x, y, z);
    }
    
    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator *(Float64Scalar s, LinFloat64Vector3D v1)
    {
        var x = s.ScalarValue * v1.X;
        var y = s.ScalarValue * v1.Y;
        var z = s.ScalarValue * v1.Z;

        return new LinFloat64Vector3D(x, y, z);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator *(IFloat64Scalar s, LinFloat64Vector3D v1)
    {
        var x = s.ScalarValue * v1.X;
        var y = s.ScalarValue * v1.Y;
        var z = s.ScalarValue * v1.Z;

        return new LinFloat64Vector3D(x, y, z);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinComplexVector3D operator *(LinFloat64Vector3D v1, Complex s)
    {
        return new LinComplexVector3D(v1.X * s, v1.Y * s, v1.Z * s);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinComplexVector3D operator *(Complex s, LinFloat64Vector3D v1)
    {
        return new LinComplexVector3D(v1.X * s, v1.Y * s, v1.Z * s);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator *(LinFloat64Vector3D v1, Float64Scalar s)
    {
        var x = v1.X * s;
        var y = v1.Y * s;
        var z = v1.Z * s;

        return new LinFloat64Vector3D(x, y, z);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator /(LinFloat64Vector3D v1, int s)
    {
        var d = 1.0d / s;

        return new LinFloat64Vector3D(v1.X * d, v1.Y * d, v1.Z * d);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator /(LinFloat64Vector3D v1, double s)
    {
        s = 1.0d / s;

        return new LinFloat64Vector3D(v1.X * s, v1.Y * s, v1.Z * s);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator /(LinFloat64Vector3D v1, Float64Scalar s)
    {
        var d = s.Inverse();

        return new LinFloat64Vector3D(v1.X * d, v1.Y * d, v1.Z * d);
    }
    
    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator /(LinFloat64Vector3D v1, IFloat64Scalar s)
    {
        return new LinFloat64Vector3D(
            v1.X / s.ScalarValue, 
            v1.Y / s.ScalarValue, 
            v1.Z / s.ScalarValue
        );
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator /(int s, LinFloat64Vector3D v1)
    {
        return (double)s * v1.Inverse();
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator /(double s, LinFloat64Vector3D v1)
    {
        return s * v1.Inverse();
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D operator /(Float64Scalar s, LinFloat64Vector3D v1)
    {
        return s * v1.Inverse();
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
        => 1;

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
    /// Gets the scalar.
    /// </summary>
    public double Scalar
        => 0d;

    /// <summary>
    /// Gets the coefficient of the basis vector e1.
    /// </summary>
    public double Scalar1 => X;

    /// <summary>
    /// Gets the coefficient of the basis vector e2.
    /// </summary>
    public double Scalar2 => Y;

    /// <summary>
    /// Gets the coefficient of the basis vector e3.
    /// </summary>
    public double Scalar3 => Z;

    /// <summary>
    /// Gets the coefficient of the basis blade e12.
    /// </summary>
    public double Scalar12
        => 0d;

    /// <summary>
    /// Gets the coefficient of the basis blade e13.
    /// </summary>
    public double Scalar13
        => 0d;

    /// <summary>
    /// Gets the coefficient of the basis blade e23.
    /// </summary>
    public double Scalar23
        => 0d;

    /// <summary>
    /// Gets the coefficient of the basis blade e123.
    /// </summary>
    public double Scalar123
        => 0d;

    /// <summary>
    /// Gets the count.
    /// </summary>
    public int Count
        => 8;

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index">The index.</param>
    public double this[int index] 
        => index switch
        {
            0 => Scalar1,
            1 => Scalar2,
            2 => Scalar3,
            _ => 0d
        };
    
    Float64Scalar IReadOnlyList<Float64Scalar>.this[int index] 
        => this[index];

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="axis">The axis.</param>
    public double this[LinBasisVector axis]
    {
        get
        {
            if (axis == LinBasisVector.Px) return X;
            if (axis == LinBasisVector.Py) return Y;
            if (axis == LinBasisVector.Pz) return Z;
            if (axis == LinBasisVector.Nx) return -X;
            if (axis == LinBasisVector.Ny) return -Y;
            if (axis == LinBasisVector.Nz) return -Z;

            return 0.0d;
        }
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Vector3D(double scalar1, double scalar2, double scalar3)
    {
        X = scalar1;
        Y = scalar2;
        Z = scalar3;

        Debug.Assert(IsValid());
    }
    
    /// <summary>
    /// Splits this object into its components.
    /// </summary>
    /// <param name="x">The x component.</param>
    /// <param name="y">The y component.</param>
    /// <param name="z">The z component.</param>
    public void Deconstruct(out double x, out double y, out double z)
    {
        x = X;
        y = Y;
        z = Z;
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
    /// Determines whether this object is zero.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZero()
    {
        return X.IsZero() &&
               Y.IsZero() &&
               Z.IsZero();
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
        return Float64Utils.Hypot(X, Y, Z);
    }

    /// <summary>
    /// Computes the squared Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2NormSquared()
    {
        return X.Square() + Y.Square() + Z.Square();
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
    public LinFloat64Vector3D Negative()
    {
        return new LinFloat64Vector3D(-Scalar1,
            -Scalar2,
            -Scalar3);
    }

    /// <summary>
    /// Computes the grade involution.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GradeInvolution()
    {
        return Negative();
    }

    /// <summary>
    /// Reverses the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D Reverse()
    {
        return this;
    }

    /// <summary>
    /// Computes the Clifford conjugate.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D CliffordConjugate()
    {
        return Negative();
    }

    /// <summary>
    /// Inverts the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D Inverse()
    {
        var normSquared =
            L2NormSquared();

        return normSquared.IsZero()
            ? throw new DivideByZeroException()
            : this / normSquared;
    }


    /// <summary>
    /// Computes the direction to unit normal 3-D.
    /// </summary>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    public LinFloat64Bivector3D DirectionToUnitNormal3D(LinFloat64Bivector3D? zeroNormal = null)
    {
        var norm = L2Norm();

        if (norm.IsZero())
            return zeroNormal ??
                   throw new DivideByZeroException();

        var s = 1d / norm;

        return LinFloat64Bivector3D.Create(
            Scalar3 * s,
            Scalar2 * -s,
            Scalar1 * s
        );
    }

    /// <summary>
    /// Computes the direction to normal 3-D.
    /// </summary>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    public LinFloat64Bivector3D DirectionToNormal3D(LinFloat64Bivector3D? zeroNormal = null)
    {
        var normSquared = L2NormSquared();

        if (normSquared.IsZero())
            return zeroNormal ??
                   throw new DivideByZeroException();

        var s = 1d / normSquared;

        return LinFloat64Bivector3D.Create(
            Scalar3 * s,
            Scalar2 * -s,
            Scalar1 * s
        );
    }

    /// <summary>
    /// Computes the direction to normal 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    public LinFloat64Bivector3D DirectionToNormal3D(Float64Scalar scalingFactor, LinFloat64Bivector3D? zeroNormal = null)
    {
        var normSquared = L2NormSquared();

        if (normSquared.IsZero())
            return zeroNormal ??
                   throw new DivideByZeroException();

        var s = scalingFactor / normSquared;

        return LinFloat64Bivector3D.Create(
            Scalar3 * s,
            Scalar2 * -s,
            Scalar1 * s
        );
    }

    /// <summary>
    /// Computes the normal to unit direction 3-D.
    /// </summary>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    public LinFloat64Bivector3D NormalToUnitDirection3D(LinFloat64Bivector3D? zeroNormal = null)
    {
        var norm = L2Norm();

        if (norm.IsZero())
            return zeroNormal ??
                   throw new DivideByZeroException();

        var s = 1d / norm;

        return LinFloat64Bivector3D.Create(
            Scalar3 * s,
            Scalar2 * -s,
            Scalar1 * s
        );
    }

    /// <summary>
    /// Computes the normal to direction 3-D.
    /// </summary>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    public LinFloat64Bivector3D NormalToDirection3D(LinFloat64Bivector3D? zeroNormal = null)
    {
        var normSquared = L2NormSquared();

        if (normSquared.IsZero())
            return zeroNormal ??
                   throw new DivideByZeroException();

        var s = 1d / normSquared;

        return LinFloat64Bivector3D.Create(
            Scalar3 * s,
            Scalar2 * -s,
            Scalar1 * s
        );
    }

    /// <summary>
    /// Computes the normal to direction 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    public LinFloat64Bivector3D NormalToDirection3D(Float64Scalar scalingFactor, LinFloat64Bivector3D? zeroNormal = null)
    {
        var normSquared = L2NormSquared();

        if (normSquared.IsZero())
            return zeroNormal ??
                   throw new DivideByZeroException();

        var s = scalingFactor / normSquared;

        return LinFloat64Bivector3D.Create(
            Scalar3 * s,
            Scalar2 * -s,
            Scalar1 * s
        );
    }


    /// <summary>
    /// Computes the dual 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D Dual3D()
    {
        return LinFloat64Bivector3D.Create(
            -Scalar3,
            Scalar2,
            -Scalar1
        );
    }

    /// <summary>
    /// Computes the dual 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D Dual3D(Float64Scalar scalingFactor)
    {
        return LinFloat64Bivector3D.Create(
            -Scalar3 * scalingFactor,
            Scalar2 * scalingFactor,
            -Scalar1 * scalingFactor
        );
    }

    /// <summary>
    /// Computes the un dual 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D UnDual3D()
    {
        return LinFloat64Bivector3D.Create(
            Scalar3,
            -Scalar2,
            Scalar1
        );
    }

    /// <summary>
    /// Computes the un dual 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D UnDual3D(Float64Scalar scalingFactor)
    {
        return LinFloat64Bivector3D.Create(
            Scalar3 * scalingFactor,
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
    public Float64Scalar Sp(LinFloat64Scalar3D mv2)
    {
        return 0d;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Vector3D mv2)
    {
        return Scalar1 * mv2.Scalar1 +
               Scalar2 * mv2.Scalar2 +
               Scalar3 * mv2.Scalar3;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Bivector3D mv2)
    {
        return 0d;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Sp(LinFloat64Trivector3D mv2)
    {
        return 0d;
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
    public LinFloat64Vector3D Op(LinFloat64Scalar3D mv2)
    {
        return Create(
            Scalar1 * mv2.Scalar,
            Scalar2 * mv2.Scalar,
            Scalar3 * mv2.Scalar
        );
    }

    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D Op(LinFloat64Vector3D mv2)
    {
        return LinFloat64Bivector3D.Create(
            Scalar1 * mv2.Scalar2 - Scalar2 * mv2.Scalar1,
            Scalar1 * mv2.Scalar3 - Scalar3 * mv2.Scalar1,
            Scalar2 * mv2.Scalar3 - Scalar3 * mv2.Scalar2
        );
    }

    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D Op(LinFloat64Bivector3D mv2)
    {
        return LinFloat64Trivector3D.Create(
            X * mv2.Yz + Y * mv2.Zx + Z * mv2.Xy
        );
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

        if (!mv2.KVector1.IsZero())
            mv += Op(mv2.KVector1);

        if (!mv2.KVector2.IsZero())
            mv += Op(mv2.KVector2);

        return mv;
    }

    /// <summary>
    /// Computes the left contraction.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D Lcp(LinFloat64Bivector3D mv2)
    {
        var s1 = Y * mv2.Yx + Z * mv2.Zx;
        var s2 = X * mv2.Xy + Z * mv2.Zy;
        var s3 = X * mv2.Xz + Y * mv2.Yz;

        return Create(s1, s2, s3);
    }

    /// <summary>
    /// Projects this object on bivector.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D ProjectOnBivector(LinFloat64Bivector3D mv2)
    {
        return Lcp(mv2).Lcp(mv2.Inverse());
    }


    /// <summary>
    /// Computes the geometric product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector3D Gp(LinFloat64Bivector3D mv2)
    {
        var s1 = Y * mv2.Yx + Z * mv2.Zx;
        var s2 = X * mv2.Xy + Z * mv2.Zy;
        var s3 = X * mv2.Xz + Y * mv2.Yz;

        var s123 = X * mv2.Yz + Y * mv2.Zx + Z * mv2.Xy;

        return LinFloat64Multivector3D.Create(
            LinFloat64Scalar3D.Zero,
            Create(s1, s2, s3),
            LinFloat64Bivector3D.Zero,
            LinFloat64Trivector3D.Create(s123)
        );
    }

    
    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="v">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public DenseMatrix OuterProduct(LinFloat64Vector3D v)
    {
        var m = DenseMatrix.Create(3, 3, 0.0);

        m[0, 0] = X * v.X;
        m[0, 1] = X * v.Y;
        m[0, 2] = X * v.Z;
        
        m[1, 0] = Y * v.X;
        m[1, 1] = Y * v.Y;
        m[1, 2] = Y * v.Z;
        
        m[2, 0] = Z * v.X;
        m[2, 1] = Z * v.Y;
        m[2, 2] = Z * v.Z;

        return m;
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
    

    /// <summary>
    /// Converts this object to a tuple string.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public string ToTupleString()
    {
        return $"({Scalar1:G10}, {Scalar2:G10}, {Scalar3:G10})";
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return $"({Scalar1:G10})<1> + ({Scalar2:G10})<2> + ({Scalar3:G10})<3>";
    }

}
using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <summary>
/// Gets the i linear Float64 k vector 3-D.
/// </summary>
public readonly record struct LinFloat64Bivector3D :
    ITriplet<double>,
    ILinFloat64KVector3D
{
    /// <summary>
    /// GC OPTIMIZATION: Custom Struct Enumerator
    /// Replaces `yield return` to prevent heap allocations on `foreach` loops.
    /// </summary>
    /// <param name="bivector">The bivector.</param>
    [method: MethodImpl(MethodImplOptions.AggressiveInlining)]
    public struct Enumerator(LinFloat64Bivector3D bivector) : 
        IEnumerator<Float64Scalar>
    {
        private int _index = -1;

        /// <summary>
        /// Gets the current.
        /// </summary>
        public Float64Scalar Current
        {
            [MethodImpl(MethodImplOptions.AggressiveInlining)]
            get => _index switch
            {
                0 => bivector.Scalar,
                1 => bivector.Scalar1,
                2 => bivector.Scalar2,
                3 => bivector.Scalar12,
                4 => bivector.Scalar3,
                5 => bivector.Scalar13,
                6 => bivector.Scalar23,
                7 => bivector.Scalar123,
                _ => throw new InvalidOperationException()
            };
        }

        object IEnumerator.Current => Current;

        /// <summary>
        /// Computes the move next.
        /// </summary>
        /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool MoveNext() => ++_index < 8;

        /// <summary>
        /// Resets the value.
        /// </summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public void Reset() => _index = -1;

        /// <summary>
        /// Performs dispose.
        /// </summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public void Dispose() { }
    }
    

    /// <summary>
    /// Gets the zero.
    /// </summary>
    public static LinFloat64Bivector3D Zero { get; }
        = new LinFloat64Bivector3D(
            Float64Scalar.Zero,
            Float64Scalar.Zero,
            Float64Scalar.Zero
        );

    /// <summary>
    /// Gets the basis blade e12.
    /// </summary>
    public static LinFloat64Bivector3D E12 { get; }
        = new LinFloat64Bivector3D(
            Float64Scalar.One,
            Float64Scalar.Zero,
            Float64Scalar.Zero
        );

    /// <summary>
    /// Gets the basis blade e21.
    /// </summary>
    public static LinFloat64Bivector3D E21 { get; }
        = new LinFloat64Bivector3D(
            Float64Scalar.NegativeOne,
            Float64Scalar.Zero,
            Float64Scalar.Zero
        );

    /// <summary>
    /// Gets the basis blade e13.
    /// </summary>
    public static LinFloat64Bivector3D E13 { get; }
        = new LinFloat64Bivector3D(
            Float64Scalar.Zero,
            Float64Scalar.One,
            Float64Scalar.Zero
        );

    /// <summary>
    /// Gets the basis blade e31.
    /// </summary>
    public static LinFloat64Bivector3D E31 { get; }
        = new LinFloat64Bivector3D(
            Float64Scalar.Zero,
            Float64Scalar.NegativeOne,
            Float64Scalar.Zero
        );

    /// <summary>
    /// Gets the basis blade e23.
    /// </summary>
    public static LinFloat64Bivector3D E23 { get; }
        = new LinFloat64Bivector3D(
            Float64Scalar.Zero,
            Float64Scalar.Zero,
            Float64Scalar.One
        );

    /// <summary>
    /// Gets the basis blade e32.
    /// </summary>
    public static LinFloat64Bivector3D E32 { get; }
        = new LinFloat64Bivector3D(
            Float64Scalar.Zero,
            Float64Scalar.Zero,
            Float64Scalar.NegativeOne
        );

    /// <summary>
    /// Gets the symmetric.
    /// </summary>
    public static LinFloat64Bivector3D Symmetric { get; }
        = new LinFloat64Bivector3D(
            Float64Scalar.One,
            Float64Scalar.One,
            Float64Scalar.One
        );

    /// <summary>
    /// Gets the unit symmetric.
    /// </summary>
    public static LinFloat64Bivector3D UnitSymmetric { get; }
        = new LinFloat64Bivector3D(
            Float64Scalar.InvSqrt3,
            Float64Scalar.InvSqrt3,
            Float64Scalar.InvSqrt3
        );

    /// <summary>
    /// Gets the basis bivectors.
    /// </summary>
    public static IReadOnlyList<LinFloat64Bivector3D> BasisBivectors { get; }
        = [E12, E13, E23];


    /// <summary>
    /// Creates a bivector 3-D.
    /// </summary>
    /// <param name="scalar12">The scalar 12.</param>
    /// <param name="scalar13">The scalar 13.</param>
    /// <param name="scalar23">The scalar 23.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector3D Create(double scalar12, double scalar13, double scalar23)
    {
        return new LinFloat64Bivector3D(scalar12, scalar13, scalar23);
    }
    
    /// <summary>
    /// Computes the from normal vector.
    /// </summary>
    /// <param name="normal">The normal.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector3D FromNormalVector(LinFloat64Vector3D normal) =>
        Create(normal.Z, -normal.Y, normal.X);

    /// <summary>
    /// Computes the from normal vector.
    /// </summary>
    /// <param name="normal">The normal.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector3D FromNormalVector(LinFloat64Vector3D normal, double scalingFactor) =>
        Create(normal.Z * scalingFactor, -normal.Y * scalingFactor, normal.X * scalingFactor);

    /// <summary>
    /// Computes the from unit normal vector.
    /// </summary>
    /// <param name="normal">The normal.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector3D FromUnitNormalVector(LinFloat64Vector3D normal)
    {
        var norm = normal.L2Norm();
        return norm == 0d ? UnitSymmetric : FromNormalVector(normal, 1d / norm);
    }


    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector3D operator +(LinFloat64Bivector3D mv1)
    {
        return mv1;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector3D operator -(LinFloat64Bivector3D mv1)
    {
        return new LinFloat64Bivector3D(
            -mv1.Xy,
            -mv1.Xz,
            -mv1.Yz
        );
    }


    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector3D operator +(LinFloat64Bivector3D mv1, LinFloat64Bivector3D mv2)
    {
        return new LinFloat64Bivector3D(
            mv1.Xy + mv2.Xy,
            mv1.Xz + mv2.Xz,
            mv1.Yz + mv2.Yz
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector3D operator -(LinFloat64Bivector3D mv1, LinFloat64Bivector3D mv2)
    {
        return new LinFloat64Bivector3D(
            mv1.Xy - mv2.Xy,
            mv1.Xz - mv2.Xz,
            mv1.Yz - mv2.Yz
        );
    }


    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector3D operator *(LinFloat64Bivector3D mv1, double mv2)
    {
        return new LinFloat64Bivector3D(
            mv1.Xy * mv2,
            mv1.Xz * mv2,
            mv1.Yz * mv2
        );
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector3D operator *(double mv1, LinFloat64Bivector3D mv2)
    {
        return new LinFloat64Bivector3D(
            mv1 * mv2.Xy,
            mv1 * mv2.Xz,
            mv1 * mv2.Yz
        );
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector3D operator /(LinFloat64Bivector3D mv1, double mv2)
    {
        mv2 = 1d / mv2;

        return new LinFloat64Bivector3D(
            mv1.Xy * mv2,
            mv1.Xz * mv2,
            mv1.Yz * mv2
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
        => 2;

    /// <summary>
    /// Gets the first item.
    /// </summary>
    public double Item1
        => Xy;

    /// <summary>
    /// Gets the second item.
    /// </summary>
    public double Item2
        => Xz;

    /// <summary>
    /// Gets the third item.
    /// </summary>
    public double Item3
        => Yz;

    /// <summary>
    /// Gets the xy.
    /// </summary>
    public double Xy { get; }

    /// <summary>
    /// Gets the xz.
    /// </summary>
    public double Xz { get; }

    /// <summary>
    /// Gets the yz.
    /// </summary>
    public double Yz { get; }

    /// <summary>
    /// Gets the yx.
    /// </summary>
    public double Yx
        => -Xy;

    /// <summary>
    /// Gets the zx.
    /// </summary>
    public double Zx
        => -Xz;

    /// <summary>
    /// Gets the zy.
    /// </summary>
    public double Zy
        => -Yz;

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
        => Xy;

    /// <summary>
    /// Gets the coefficient of the basis blade e13.
    /// </summary>
    public double Scalar13 
        => Xz;

    /// <summary>
    /// Gets the coefficient of the basis blade e23.
    /// </summary>
    public double Scalar23 
        => Yz;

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
    /// Get or set the ith component of this multivector
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    public Float64Scalar this[int index]
    {
        get
        {
            if (index is < 0 or > 7)
                throw new IndexOutOfRangeException();

            return index switch
            {
                3 => Xy,
                5 => Xz,
                6 => Yz,
                _ => Float64Scalar.Zero
            };
        }
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Bivector3D(double scalarXy, double scalarXz, double scalarYz)
    {
        Xy = scalarXy;
        Xz = scalarXz;
        Yz = scalarYz;

        Debug.Assert(IsValid());
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return Xy.IsValid() &&
               Xz.IsValid() &&
               Yz.IsValid();
    }

    /// <summary>
    /// Determines whether this object is zero.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZero()
    {
        return Xy.IsZero() &&
               Xz.IsZero() &&
               Yz.IsZero();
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
    /// Copies this object to.
    /// </summary>
    /// <param name="array">The array.</param>
    /// <param name="offset">The offset.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void CopyTo(double[] array, int offset)
    {
        array[offset] = Xy;
        array[offset + 1] = Xz;
        array[offset + 2] = Yz;
    }

    /// <summary>
    /// Converts this object to an array.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double[] ToArray() 
        => [Xy, Xz, Yz];

    /// <summary>
    /// Determines whether this object is nearly equal, within the given tolerance.
    /// </summary>
    /// <param name="other">The other.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearEqual(LinFloat64Bivector3D other, double tolerance = Float64Utils.DefaultTolerance) =>
        Math.Abs(Xy - other.Xy) < tolerance &&
        Math.Abs(Xz - other.Xz) < tolerance &&
        Math.Abs(Yz - other.Yz) < tolerance;

    /// <summary>
    /// Computes the Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2Norm()
    {
        // Robust L2 Norm to prevent floating-point underflow/overflow
        var maxVal = Math.Max(Math.Abs(Xy),
            Math.Max(Math.Abs(Xz), Math.Abs(Yz)));

        if (maxVal == 0.0)
            return 0.0;

        var s12 = Xy / maxVal;
        var s13 = Xz / maxVal;
        var s23 = Yz / maxVal;

        return maxVal * Float64Utils.Hypot(s12, s13, s23);
    }

    /// <summary>
    /// Computes the squared Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2NormSquared()
    {
        // Replaced .Square() extension with native primitives for GC and inline efficiency
        var s12 = Xy;
        var s13 = Xz;
        var s23 = Yz;
        return s12 * s12 + s13 * s13 + s23 * s23;
    }


    /// <summary>
    /// Converts this object to a unit bivector.
    /// </summary>
    /// <param name="zeroAsSymmetric">The zero as symmetric.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D ToUnitBivector(bool zeroAsSymmetric = true)
    {
        // Compute L2Norm directly to avoid double Square Roots from the original implementation
        var norm = L2Norm();

        if (norm == 0d)
            return zeroAsSymmetric ? UnitSymmetric : Zero;

        return this / norm;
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
    public LinFloat64Bivector3D Negative()
    {
        return new LinFloat64Bivector3D(
            -Xy,
            -Xz,
            -Yz
        );
    }

    /// <summary>
    /// Negates the value.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D Negative(double scalingFactor)
    {
        return new LinFloat64Bivector3D(
            -Xy * scalingFactor,
            -Xz * scalingFactor,
            -Yz * scalingFactor
        );
    }

    /// <summary>
    /// Computes the grade involution.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D GradeInvolution()
    {
        return this;
    }

    /// <summary>
    /// Reverses the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D Reverse()
    {
        return Negative();
    }

    /// <summary>
    /// Computes the Clifford conjugate.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D CliffordConjugate()
    {
        return Negative();
    }

    /// <summary>
    /// Inverts the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D Inverse()
    {
        var normSquared = L2NormSquared();

        return normSquared == 0d
            ? throw new DivideByZeroException()
            : Negative(1d / normSquared);
    }
    
    /// <summary>
    /// Computes the direction to normal 3-D.
    /// </summary>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D DirectionToNormal3D(LinFloat64Vector3D? zeroNormal = null)
    {
        return IsZero()
            ? zeroNormal ?? throw new DivideByZeroException()
            : Dual3D();
    }

    /// <summary>
    /// Computes the direction to normal 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D DirectionToNormal3D(double scalingFactor, LinFloat64Vector3D? zeroNormal = null)
    {
        return IsZero()
            ? zeroNormal ?? throw new DivideByZeroException()
            : Dual3D(scalingFactor);
    }

    /// <summary>
    /// Computes the direction to unit normal 3-D.
    /// </summary>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D DirectionToUnitNormal3D(LinFloat64Vector3D? zeroNormal = null)
    {
        var norm = L2Norm();

        return norm == 0d 
            ? zeroNormal ?? throw new DivideByZeroException() 
            : Dual3D(1d / norm);
    }
    
    /// <summary>
    /// Converts a normal vector to the bivector plane perpendicular to it.
    /// This is the inverse of DirectionToNormal3D, using the undual operation.
    /// In 3D: undual(n) = −dual(n) since dual² = −1 for odd dimensions.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D NormalToDirection3D(LinFloat64Vector3D? zeroNormal = null)
    {
        var normSquared = L2NormSquared();

        return normSquared == 0d
            ? zeroNormal ?? throw new DivideByZeroException()
            : UnDual3D(1d / normSquared);
    }

    /// <summary>
    /// Computes the normal to direction 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D NormalToDirection3D(double scalingFactor, LinFloat64Vector3D? zeroNormal = null)
    {
        var normSquared = L2NormSquared();

        return normSquared == 0d
            ? zeroNormal ?? throw new DivideByZeroException()
            : UnDual3D(scalingFactor / normSquared);
    }

    /// <summary>
    /// Computes the normal to unit direction 3-D.
    /// </summary>
    /// <param name="zeroNormal">The zero normal.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D NormalToUnitDirection3D(LinFloat64Vector3D? zeroNormal = null)
    {
        var norm = L2Norm();

        return norm == 0d
            ? zeroNormal ?? throw new DivideByZeroException()
            : UnDual3D(1d / norm);
    }

    /// <summary>
    /// Computes the dual 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D Dual3D()
    {
        return LinFloat64Vector3D.Create(
            Yz,
            -Xz,
            Xy
        );
    }

    /// <summary>
    /// Computes the dual 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D Dual3D(double scalingFactor)
    {
        return LinFloat64Vector3D.Create(
            Yz * scalingFactor,
            -Xz * scalingFactor,
            Xy * scalingFactor
        );
    }

    /// <summary>
    /// Computes the un dual 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D UnDual3D()
    {
        return LinFloat64Vector3D.Create(
            -Yz,
            Xz,
            -Xy
        );
    }

    /// <summary>
    /// Computes the un dual 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D UnDual3D(double scalingFactor)
    {
        return LinFloat64Vector3D.Create(
            -Yz * scalingFactor,
            Xz * scalingFactor,
            -Xy * scalingFactor
        );
    }

    
    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Sp(LinFloat64Scalar3D mv2)
    {
        return LinFloat64Scalar3D.Zero;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Sp(LinFloat64Vector3D mv2)
    {
        return LinFloat64Scalar3D.Zero;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Sp(LinFloat64Bivector3D mv2)
    {
        return LinFloat64Scalar3D.Create(
            - (Xy * mv2.Xy + Xz * mv2.Xz + Yz * mv2.Yz)
        );
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Sp(LinFloat64Trivector3D mv2)
    {
        return LinFloat64Scalar3D.Zero;
    }

    /// <summary>
    /// Computes the scalar product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Sp(LinFloat64Multivector3D mv2)
    {
        var mv = 0d;

        if (!IsZero() && !mv2.KVector2.IsZero())
            mv += Sp(mv2.KVector2).ScalarValue;

        return LinFloat64Scalar3D.Create(mv);
    }
    

    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D Op(LinFloat64Scalar3D mv2)
    {
        return Create(
            Xy * mv2.Scalar,
            Xz * mv2.Scalar,
            Yz * mv2.Scalar
        );
    }
    
    /// <summary>
    /// Computes the outer product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Trivector3D Op(LinFloat64Vector3D mv2)
    {
        return LinFloat64Trivector3D.Create(
            Xy * mv2.Scalar3 -
            Xz * mv2.Scalar2 +
            Yz * mv2.Scalar1
        );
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

        if (!mv2.KVector1.IsZero())
            mv += Op(mv2.KVector1);

        return mv;
    }


    /// <summary>
    /// Computes the left contraction.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Lcp(LinFloat64Scalar3D mv2) 
        => LinFloat64Scalar3D.Zero;

    /// <summary>
    /// Computes the left contraction.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D Lcp(LinFloat64Vector3D mv2) 
        => LinFloat64Vector3D.Zero; // grade 2 > 1

    /// <summary>
    /// Computes the left contraction.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Lcp(LinFloat64Bivector3D mv2) =>
        LinFloat64Scalar3D.Create(
            -(Xy * mv2.Xy + Xz * mv2.Xz + Yz * mv2.Yz)
        );

    /// <summary>
    /// Computes the left contraction.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D Lcp(LinFloat64Trivector3D mv2) => Gp(mv2); // <B*T>_1 = B*T in 3D

    /// <summary>
    /// Computes the left contraction.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector3D Lcp(LinFloat64Multivector3D mv2)
    {
        var mv = LinFloat64Multivector3D.Zero;
        if (!mv2.KVector2.IsZero()) mv += Lcp(mv2.KVector2);
        if (!mv2.KVector3.IsZero()) mv += Lcp(mv2.KVector3);
        return mv;
    }


    /// <summary>
    /// Computes the right contraction.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D Rcp(LinFloat64Scalar3D mv2) => Op(mv2);

    /// <summary>
    /// Computes the right contraction.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D Rcp(LinFloat64Vector3D mv2)
    {
        var s1 =
            Xy * mv2.Scalar2 +
            Xz * mv2.Scalar3;

        var s2 =
            -Xy * mv2.Scalar1 +
            Yz * mv2.Scalar3;

        var s3 =
            -Xz * mv2.Scalar1 -
            Yz * mv2.Scalar2;

        return LinFloat64Vector3D.Create(s1, s2, s3);
    }

    /// <summary>
    /// Computes the right contraction.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Rcp(LinFloat64Bivector3D mv2) 
        => Lcp(mv2); // same scalar for equal grades

    /// <summary>
    /// Computes the right contraction.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Scalar3D Rcp(LinFloat64Trivector3D mv2) 
        => LinFloat64Scalar3D.Zero; // grade 2 < 3

    /// <summary>
    /// Computes the right contraction.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector3D Rcp(LinFloat64Multivector3D mv2)
    {
        var mv = LinFloat64Multivector3D.Zero;
        if (!mv2.KVector0.IsZero()) mv += Rcp(mv2.KVector0);
        if (!mv2.KVector1.IsZero()) mv += Rcp(mv2.KVector1);
        if (!mv2.KVector2.IsZero()) mv += Rcp(mv2.KVector2);
        return mv;
    }


    /// <summary>
    /// Computes the geometric product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector3D Gp(LinFloat64Vector3D mv2)
    {
        // Reuse inner product (right contraction) to eliminate duplicated vector logic
        var vectorPart = Rcp(mv2);

        var s123 =
            Xy * mv2.Scalar3 -
            Xz * mv2.Scalar2 +
            Yz * mv2.Scalar1;

        return LinFloat64Multivector3D.Create(
            LinFloat64Scalar3D.Zero,
            vectorPart,
            Zero,
            LinFloat64Trivector3D.Create(s123)
        );
    }

    /// <summary>
    /// Computes the geometric product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector3D Gp(LinFloat64Bivector3D mv2)
    {
        // Scalar part: <B1*B2>_0 = -(b12*c12 + b13*c13 + b23*c23)
        var scalar = -(Xy * mv2.Xy + Xz * mv2.Xz + Yz * mv2.Yz);

        // Bivector part: <B1*B2>_2 (antisymmetric)
        var s12 = -Xz * mv2.Yz + Yz * mv2.Xz;
        var s13 = Xy * mv2.Yz - Yz * mv2.Xy;
        var s23 = -Xy * mv2.Xz + Xz * mv2.Xy;

        return LinFloat64Multivector3D.Create(
            LinFloat64Scalar3D.Create(scalar),
            LinFloat64Vector3D.Zero,
            Create(s12, s13, s23),
            LinFloat64Trivector3D.Zero
        );
    }

    /// <summary>
    /// Computes the geometric product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D Gp(LinFloat64Trivector3D mv2)
    {
        var t = mv2.Scalar123;
        return LinFloat64Vector3D.Create(
            -Yz * t,
            Xz * t,
            -Xy * t
        );
    }
    
    /// <summary>
    /// Computes the geometric product.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector3D Gp(LinFloat64Multivector3D mv2)
    {
        var mv = LinFloat64Multivector3D.Zero;

        if (!mv2.KVector0.IsZero()) mv += Gp(mv2.KVector0);
        if (!mv2.KVector1.IsZero()) mv += Gp(mv2.KVector1);
        if (!mv2.KVector2.IsZero()) mv += Gp(mv2.KVector2);
        if (!mv2.KVector3.IsZero()) mv += Gp(mv2.KVector3);

        return mv;
    }


    /// <summary>
    /// Computes the Commutator Product (Lie bracket) of two bivectors: 1/2 (B1 B2 - B2 B1). 
    /// This represents the lie algebra of 3D rotations, securely returning a new bivector directly.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D Commutator(LinFloat64Bivector3D mv2)
    {
        // Compute Lie bracket directly using backing fields for GC/inline speed
        var c12 = Yz * mv2.Xz - Xz * mv2.Yz;
        var c13 = Xy * mv2.Yz - Yz * mv2.Xy;
        var c23 = Xz * mv2.Xy - Xy * mv2.Xz;

        return new LinFloat64Bivector3D(c12, c13, c23);
    }


    /// <summary>
    /// Computes the angle with.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double AngleWith(LinFloat64Bivector3D mv2)
    {
        // Use Atan2(sin(theta), cos(theta)) to avoid precision loss at boundaries.
        // Magnitudes cancel out natively, entirely eliminating the need for 2 Sqrt() normalizations!
        var dot = -Sp(mv2).ScalarValue;
        var crossNorm = Commutator(mv2).L2Norm();

        // Math.Abs(dot) ensures acute unoriented angle [0, PI/2] as originally intended
        return Math.Atan2(crossNorm, Math.Abs(dot));
    }

    /// <summary>
    /// Projects the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D ProjectVector(LinFloat64Vector3D vector)
    {
        var normal = Dual3D();
        var normSq = normal.L2NormSquared();
        if (normSq == 0d) return vector;

        var scale = (vector.X * normal.X + vector.Y * normal.Y + vector.Z * normal.Z) / normSq;
        return LinFloat64Vector3D.Create(
            vector.X - scale * normal.X,
            vector.Y - scale * normal.Y,
            vector.Z - scale * normal.Z
        );
    }

    /// <summary>
    /// Rejects the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D RejectVector(LinFloat64Vector3D vector)
    {
        var normal = Dual3D();
        var normSq = normal.L2NormSquared();
        if (normSq == 0d) return LinFloat64Vector3D.Zero;

        var scale = (vector.X * normal.X + vector.Y * normal.Y + vector.Z * normal.Z) / normSq;
        return LinFloat64Vector3D.Create(
            scale * normal.X,
            scale * normal.Y,
            scale * normal.Z
        );
    }
    
    /// <summary>
    /// Linear interpolation between this bivector and another.
    /// result = (1-t)*this + t*mv2
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D Lerp(LinFloat64Bivector3D mv2, double t)
    {
        var s = 1.0d - t;
        return new LinFloat64Bivector3D(
            Xy * s + mv2.Xy * t,
            Xz * s + mv2.Xz * t,
            Yz * s + mv2.Yz * t
        );
    }

    /// <summary>
    /// Spherically interpolates the value.
    /// </summary>
    /// <param name="mv2">The second multivector.</param>
    /// <param name="t">The t.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D Slerp(LinFloat64Bivector3D mv2, double t)
    {
        var u1 = ToUnitBivector();
        var u2 = mv2.ToUnitBivector();

        // Use the shorter path
        if (u1.Xy * u2.Xy + u1.Xz * u2.Xz + u1.Yz * u2.Yz < 0d)
            u2 = -u2;

        var angle = LinFloat64AngleUtils.GetAngleCosSin(
            [u1.Xy, u1.Xz, u1.Yz], 
            [u2.Xy, u2.Xz, u2.Yz]
        );

        var theta = Math.Atan2(angle.Item2, angle.Item1);

        if (theta == 0d) return u1;

        var w1 = Math.Sin((1d - t) * theta) / angle.Item2;
        var w2 = Math.Sin(t * theta) / angle.Item2;

        return new LinFloat64Bivector3D(
            u1.Xy * w1 + u2.Xy * w2,
            u1.Xz * w1 + u2.Xz * w2,
            u1.Yz * w1 + u2.Yz * w2
        ).ToUnitBivector();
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
            .SetBivectorTerm(0, 1, Xy)
            .SetBivectorTerm(0, 2, Xz)
            .SetBivectorTerm(1, 2, Yz)
            .GetBivector();
    }
    
    /// <summary>
    /// Converts this object to a x ga bivector.
    /// </summary>
    /// <param name="processor">The processor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector ToXGaBivector(XGaFloat64Processor processor)
    {
        return processor
            .CreateBivectorComposer()
            .SetBivectorTerm(0, 1, Xy)
            .SetBivectorTerm(0, 2, Xz)
            .SetBivectorTerm(1, 2, Yz)
            .GetBivector();
    }
    

    /// <summary>
    /// Reflects a 3D vector across the plane defined by this Bivector.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D Reflect(LinFloat64Vector3D vector)
    {
        var nNormSq = L2NormSquared();
        if (nNormSq == 0d) return vector;

        // Inline Dual3D vector components (Yz, -Xz, Xy)
        var vDotN = vector.X * Yz - vector.Y * Xz + vector.Z * Xy;
        var scale = 2d * vDotN / nNormSq;

        return LinFloat64Vector3D.Create(
            vector.X - scale * Yz,
            vector.Y + scale * Xz,
            vector.Z - scale * Xy
        );
    }

    /// <summary>
    /// Rotates a 3D vector around the plane of this Bivector by a specific angle.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D Rotate(LinFloat64Vector3D vector, LinFloat64PolarAngle angle)
    {
        var axisNorm = L2Norm();
        if (axisNorm == 0d) return vector;

        // Inline Dual3D vector components (Yz, -Xz, Xy)
        var kx = Yz / axisNorm;
        var ky = -Xz / axisNorm;
        var kz = Xy / axisNorm;

        var cosA = angle.CosValue;
        var sinA = angle.SinValue;
        var oneMinusCosA = 1d - cosA;

        var crossX = ky * vector.Z - kz * vector.Y;
        var crossY = kz * vector.X - kx * vector.Z;
        var crossZ = kx * vector.Y - ky * vector.X;

        var dot = kx * vector.X + ky * vector.Y + kz * vector.Z;

        return LinFloat64Vector3D.Create(
            vector.X * cosA + crossX * sinA + kx * dot * oneMinusCosA,
            vector.Y * cosA + crossY * sinA + ky * dot * oneMinusCosA,
            vector.Z * cosA + crossZ * sinA + kz * dot * oneMinusCosA
        );
    }

    /// <summary>
    /// Projects a 3D vector onto the plane defined by this Bivector.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D Project(LinFloat64Vector3D vector)
    {
        var nNormSq = L2NormSquared();
        if (nNormSq == 0d) return vector;

        // Inline Dual3D vector components (Yz, -Xz, Xy) to prevent struct allocations
        var vDotN = vector.X * Yz - vector.Y * Xz + vector.Z * Xy;
        var scale = vDotN / nNormSq;

        return LinFloat64Vector3D.Create(
            vector.X - scale * Yz,
            vector.Y + scale * Xz,
            vector.Z - scale * Xy
        );
    }

    /// <summary>
    /// Rejects a 3D vector from the plane defined by this Bivector (extracts the orthogonal normal component).
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D Reject(LinFloat64Vector3D vector)
    {
        var nNormSq = L2NormSquared();
        if (nNormSq == 0d) return LinFloat64Vector3D.Zero;

        // Inline Dual3D vector components (Yz, -Xz, Xy)
        var vDotN = vector.X * Yz - vector.Y * Xz + vector.Z * Xy;
        var scale = vDotN / nNormSq;

        return LinFloat64Vector3D.Create(
            scale * Yz,
            -scale * Xz,
            scale * Xy
        );
    }


    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Enumerator GetEnumerator()
    {
        return new Enumerator(this);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator<Float64Scalar> IEnumerable<Float64Scalar>.GetEnumerator()
    {
        return GetEnumerator();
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
        return $"({Xy:G10})<1,2> + ({Xz:G10})<1,3> + ({Yz:G10})<2,3>";
    }




    // MERGED & OPTIMIZED: Replaces `Commutator` and `CommutatorProduct`
    

    // NUMERICALLY STABLE: Avoids Acos, removes prior normalization requirement
    

    // GC OPTIMIZED & MERGED: Replaces `Project` and `ProjectVector`
    

    // GC OPTIMIZED & MERGED: Replaces `Reject` and `RejectVector`
    

    // GC OPTIMIZED: Reflect 
    

    // GC OPTIMIZED: Rotate
    

    /// <summary>
    /// Computes the exponential map of this bivector (e^B), yielding a Rotor (Multivector).
    /// This is highly useful for 3D engineering to apply continuous geometric rotations.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector3D Exp()
    {
        var norm = L2Norm();

        if (norm == 0d)
        {
            return LinFloat64Multivector3D.Create(
                LinFloat64Scalar3D.One,
                LinFloat64Vector3D.Zero,
                Zero,
                LinFloat64Trivector3D.Zero
            );
        }

        var cosNorm = Math.Cos(norm);
        var sinNorm = Math.Sin(norm);
        var scale = sinNorm / norm;

        return LinFloat64Multivector3D.Create(
            LinFloat64Scalar3D.Create(cosNorm),
            LinFloat64Vector3D.Zero,
            Create(Xy * scale, Xz * scale, Yz * scale),
            LinFloat64Trivector3D.Zero
        );
    }

}
using System.Collections;
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

// ReSharper disable CompareOfFloatsByEqualityOperator

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <summary>
/// A quaternion w + x·i + y·j + z·k over <see cref="double"/>, used mainly as a 3-D rotor.
/// </summary>
/// <remarks>
/// Convention: the imaginary parts are the bivector part of a geometric-algebra rotor, so
/// <c>CreateFromAxisAngle(n, θ)</c> stores (cos θ/2, −sin θ/2·n) and <c>RotateVector</c> rotates
/// counter-clockwise by θ about n (it agrees with Rodrigues' formula). q and −q are the same
/// rotation. Angle extraction uses atan2 of the bivector norm and the scalar, so it is accurate
/// near 0 and π and well defined at the identity. <c>ToRotationVector</c> has length θ/2π.
/// See https://en.wikipedia.org/wiki/Quaternion.
/// </remarks>
public readonly record struct LinFloat64Quaternion :
    ILinFloat64Multivector3D
{
    /// <summary>
    /// Gets the zero.
    /// </summary>
    public static LinFloat64Quaternion Zero { get; }
        = new LinFloat64Quaternion(0, 0, 0, 0);

    /// <summary>
    /// Gets the identity.
    /// </summary>
    public static LinFloat64Quaternion Identity { get; }
        = new LinFloat64Quaternion(1, 0, 0, 0);
    
    /// <summary>
    /// Gets the xy to xz.
    /// </summary>
    public static LinFloat64Quaternion XyToXz { get; }
        = LinBasisVectorPair3D.PxPy.VectorPairToVectorPairRotationQuaternion(LinBasisVectorPair3D.PxPz);

    /// <summary>
    /// Gets the xy to yx.
    /// </summary>
    public static LinFloat64Quaternion XyToYx { get; }
        = LinBasisVectorPair3D.PxPy.VectorPairToVectorPairRotationQuaternion(LinBasisVectorPair3D.PyPx);
    
    /// <summary>
    /// Gets the xy to yz.
    /// </summary>
    public static LinFloat64Quaternion XyToYz { get; }
        = LinBasisVectorPair3D.PxPy.VectorPairToVectorPairRotationQuaternion(LinBasisVectorPair3D.PyPz);
    
    /// <summary>
    /// Gets the xy to zx.
    /// </summary>
    public static LinFloat64Quaternion XyToZx { get; }
        = LinBasisVectorPair3D.PxPy.VectorPairToVectorPairRotationQuaternion(LinBasisVectorPair3D.PzPx);

    /// <summary>
    /// Gets the xy to zy.
    /// </summary>
    public static LinFloat64Quaternion XyToZy { get; }
        = LinBasisVectorPair3D.PxPy.VectorPairToVectorPairRotationQuaternion(LinBasisVectorPair3D.PzPy);

    
    /// <summary>
    /// Gets the zx to xy.
    /// </summary>
    public static LinFloat64Quaternion ZxToXy { get; }
        = LinBasisVectorPair3D.PzPx.VectorPairToVectorPairRotationQuaternion(LinBasisVectorPair3D.PxPy);


    /// <summary>
    /// Creates a quaternion.
    /// </summary>
    /// <param name="scalar">The scalar.</param>
    /// <param name="iScalar">The i scalar.</param>
    /// <param name="jScalar">The j scalar.</param>
    /// <param name="kScalar">The k scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion Create(double scalar, double iScalar, double jScalar, double kScalar)
    {
        return new LinFloat64Quaternion(scalar, iScalar, jScalar, kScalar);
    }

    /// <summary>
    /// Creates a quaternion.
    /// </summary>
    /// <param name="scalar">The scalar.</param>
    /// <param name="bivectorPart">The bivector part.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion Create(double scalar, in LinFloat64Bivector3D bivectorPart)
    {
        return new LinFloat64Quaternion(scalar, bivectorPart);
    }

    /// <summary>
    /// Creates a quaternion.
    /// </summary>
    /// <param name="v">The v.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion Create(in Quaternion v)
    {
        return new LinFloat64Quaternion(v.W, -v.X, -v.Y, -v.Z);
    }

    /// <summary>
    /// Computes the from scalar.
    /// </summary>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion FromScalar(double scalar)
    {
        return new LinFloat64Quaternion(scalar, LinFloat64Bivector3D.Zero);
    }

    /// <summary>
    /// Computes the from vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion FromVector(double x, double y, double z)
    {
        return new LinFloat64Quaternion(0d, x, y, z);
    }

    /// <summary>
    /// Computes the from vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion FromVector(in LinFloat64Vector3D vector)
    {
        return new LinFloat64Quaternion(0d, vector.X, vector.Y, vector.Z);
    }

    /// <summary>
    /// Computes the from bivector.
    /// </summary>
    /// <param name="bivectorPart">The bivector part.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion FromBivector(in LinFloat64Bivector3D bivectorPart)
    {
        return new LinFloat64Quaternion(0d, bivectorPart);
    }

    /// <summary>
    /// Creates a quaternion from plane angle.
    /// </summary>
    /// <param name="bivector">The bivector.</param>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion CreateFromPlaneAngle(in LinFloat64Bivector3D bivector, ILinFloat64Angle angle)
    {
        var (halfAngleCos, halfAngleSin) = angle.HalfPolarAngle();

        var bivectorPart = bivector * (halfAngleSin / bivector.L2Norm());

        return new LinFloat64Quaternion(halfAngleCos, bivectorPart);
    }

    /// <summary>
    /// Creates a quaternion from axis angle.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion CreateFromAxisAngle(in LinBasisVector axis, ILinFloat64Angle angle)
    {
        var (halfAngleCos, halfAngleSin) = angle.HalfPolarAngle();

        var vector = axis.ToLinVector3D(-halfAngleSin);

        return new LinFloat64Quaternion(halfAngleCos, vector.X, vector.Y, vector.Z);
    }

    /// <summary>
    /// Creates a quaternion from axis angle.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion CreateFromAxisAngle(ITriplet<double> axis, ILinFloat64Angle angle)
    {
        var (halfAngleCos, halfAngleSin) = angle.HalfPolarAngle();

        var vector = axis.SetLength(-halfAngleSin);

        return new LinFloat64Quaternion(halfAngleCos, vector.X, vector.Y, vector.Z);
    }

    /// <summary>
    /// Creates the unit rotor of a 3×3 rotation matrix in full double precision (Shepperd's
    /// method: the largest of w², x², y², z² is extracted first, so no branch divides by a small
    /// number). The matrix uses the same layout as <see cref="ToSquareMatrix3"/>, so
    /// <c>CreateFromRotationMatrix(q.ToSquareMatrix3())</c> reproduces ±q.
    /// Prefer this overload to the <see cref="Matrix4x4"/> one, whose entries are single precision.
    /// </summary>
    /// <param name="m">A proper rotation matrix (orthogonal, determinant +1).</param>
    public static LinFloat64Quaternion CreateFromRotationMatrix(SquareMatrix3 m)
    {
        double w, x, y, z;
        var trace = m.Scalar00 + m.Scalar11 + m.Scalar22;

        if (trace > 0d)
        {
            var s = Math.Sqrt(trace + 1d);
            var invS = 0.5d / s;
            (w, x, y, z) = (0.5d * s, (m.Scalar12 - m.Scalar21) * invS, (m.Scalar20 - m.Scalar02) * invS, (m.Scalar01 - m.Scalar10) * invS);
        }
        else if (m.Scalar00 >= m.Scalar11 && m.Scalar00 >= m.Scalar22)
        {
            var s = Math.Sqrt(1d + m.Scalar00 - m.Scalar11 - m.Scalar22);
            var invS = 0.5d / s;
            (w, x, y, z) = ((m.Scalar12 - m.Scalar21) * invS, 0.5d * s, (m.Scalar01 + m.Scalar10) * invS, (m.Scalar02 + m.Scalar20) * invS);
        }
        else if (m.Scalar11 > m.Scalar22)
        {
            var s = Math.Sqrt(1d + m.Scalar11 - m.Scalar00 - m.Scalar22);
            var invS = 0.5d / s;
            (w, x, y, z) = ((m.Scalar20 - m.Scalar02) * invS, (m.Scalar10 + m.Scalar01) * invS, 0.5d * s, (m.Scalar21 + m.Scalar12) * invS);
        }
        else
        {
            var s = Math.Sqrt(1d + m.Scalar22 - m.Scalar00 - m.Scalar11);
            var invS = 0.5d / s;
            (w, x, y, z) = ((m.Scalar01 - m.Scalar10) * invS, (m.Scalar20 + m.Scalar02) * invS, (m.Scalar21 + m.Scalar12) * invS, 0.5d * s);
        }

        // Re-normalize to absorb the rounding of a nearly-orthogonal input.
        var norm = Math.Sqrt(w * w + x * x + y * y + z * z);

        return new LinFloat64Quaternion(w / norm, x / norm, y / norm, z / norm);
    }

    /// <summary>
    /// Creates a quaternion from the specified rotation matrix. Note: <see cref="Matrix4x4"/> is single precision, so the result is accurate to about 1e-7; use the <see cref="SquareMatrix3"/> overload for double precision.
    /// </summary>
    /// <param name="matrix">The rotation matrix.</param>
    /// <returns>The newly created quaternion.</returns>
    public static LinFloat64Quaternion CreateFromRotationMatrix(Matrix4x4 matrix)
    {
        var trace = matrix.M11 + matrix.M22 + matrix.M33;

        if (trace > 0.0)
        {
            var s = Math.Sqrt(trace + 1d);
            var invS = 0.5d / s;

            return new LinFloat64Quaternion(s * 0.5, (matrix.M23 - matrix.M32) * invS, (matrix.M31 - matrix.M13) * invS, (matrix.M12 - matrix.M21) * invS);
        }

        if (matrix.M11 >= matrix.M22 && matrix.M11 >= matrix.M33)
        {
            var s = Math.Sqrt(1d + matrix.M11 - matrix.M22 - matrix.M33);
            var invS = 0.5d / s;

            return new LinFloat64Quaternion((matrix.M23 - matrix.M32) * invS, 0.5d * s, (matrix.M12 + matrix.M21) * invS, (matrix.M13 + matrix.M31) * invS);
        }

        if (matrix.M22 > matrix.M33)
        {
            var s = Math.Sqrt(1d + matrix.M22 - matrix.M11 - matrix.M33);
            var invS = 0.5d / s;

            return new LinFloat64Quaternion((matrix.M31 - matrix.M13) * invS, (matrix.M21 + matrix.M12) * invS, 0.5d * s, (matrix.M32 + matrix.M23) * invS);
        }
        else
        {
            var s = Math.Sqrt(1d + matrix.M33 - matrix.M11 - matrix.M22);
            var invS = 0.5d / s;

            return new LinFloat64Quaternion((matrix.M12 - matrix.M21) * invS, (matrix.M31 + matrix.M13) * invS, (matrix.M32 + matrix.M23) * invS, 0.5d * s);
        }
    }

    /// <summary>
    /// Creates a new quaternion from the given yaw, pitch, and roll.
    /// </summary>
    /// <param name="yaw">The yaw angle, in radians, around the Y axis.</param>
    /// <param name="pitch">The pitch angle, in radians, around the X axis.</param>
    /// <param name="roll">The roll angle, in radians, around the Z axis.</param>
    /// <returns>The resulting quaternion.</returns>
    public static LinFloat64Quaternion CreateFromYawPitchRoll(double yaw, double pitch, double roll)
    {
        //  Roll first, about axis the object is facing, then
        //  pitch upward, then yaw to face into the new heading
        var halfRoll = roll * 0.5d;
        var sr = Math.Sin(halfRoll);
        var cr = Math.Cos(halfRoll);

        var halfPitch = pitch * 0.5d;
        var sp = Math.Sin(halfPitch);
        var cp = Math.Cos(halfPitch);

        var halfYaw = yaw * 0.5d;
        var sy = Math.Sin(halfYaw);
        var cy = Math.Cos(halfYaw);

        return new LinFloat64Quaternion(cy * cp * cr + sy * sp * sr, cy * sp * cr + sy * cp * sr, sy * cp * cr - cy * sp * sr, cy * cp * sr - sy * sp * cr);
    }


    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The v 1.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion operator -(LinFloat64Quaternion v1)
    {
        return new LinFloat64Quaternion(-v1.Scalar, -v1.ScalarI, -v1.ScalarJ, -v1.ScalarK);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="v1">The v 1.</param>
    /// <param name="v2">The v 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion operator +(LinFloat64Quaternion v1, LinFloat64Quaternion v2)
    {
        return new LinFloat64Quaternion(v1.Scalar + v2.Scalar, v1.ScalarI + v2.ScalarI, v1.ScalarJ + v2.ScalarJ, v1.ScalarK + v2.ScalarK);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="v1">The v 1.</param>
    /// <param name="v2">The v 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion operator -(LinFloat64Quaternion v1, LinFloat64Quaternion v2)
    {
        return new LinFloat64Quaternion(v1.Scalar - v2.Scalar, v1.ScalarI - v2.ScalarI, v1.ScalarJ - v2.ScalarJ, v1.ScalarK - v2.ScalarK);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The v 1.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion operator *(LinFloat64Quaternion v1, double s)
    {
        return new LinFloat64Quaternion(v1.Scalar * s, v1.ScalarI * s, v1.ScalarJ * s, v1.ScalarK * s);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="s">The s.</param>
    /// <param name="v1">The v 1.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion operator *(double s, LinFloat64Quaternion v1)
    {
        return new LinFloat64Quaternion(v1.Scalar * s, v1.ScalarI * s, v1.ScalarJ * s, v1.ScalarK * s);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="v1">The v 1.</param>
    /// <param name="s">The s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion operator /(LinFloat64Quaternion v1, double s)
    {
        Debug.Assert(!s.IsNearZero());

        s = 1.0d / s;
        return new LinFloat64Quaternion(v1.Scalar * s, v1.ScalarI * s, v1.ScalarJ * s, v1.ScalarK * s);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="value1">The value 1.</param>
    /// <param name="q2">The q 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion operator *(LinFloat64Quaternion value1, LinFloat64Quaternion q2)
    {
        return value1.Times(q2);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="value1">The value 1.</param>
    /// <param name="q2">The q 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion operator /(LinFloat64Quaternion value1, LinFloat64Quaternion q2)
    {
        return value1.Divide(q2);
    }


    /// <summary>
    /// The 1st component of this tuple. If this tuple holds a quaternion, this is the 1st component
    /// of its imaginary (i.e. vector) part
    /// </summary>
    public double ScalarI { get; }

    /// <summary>
    /// The 2nd component of this tuple. If this tuple holds a quaternion, this is the 2nd component
    /// of its imaginary (i.e. vector) part
    /// </summary>
    public double ScalarJ { get; }

    /// <summary>
    /// The 3rd component of this tuple. If this tuple holds a quaternion, this is the 3rd component
    /// of its imaginary (i.e. vector) part
    /// </summary>
    public double ScalarK { get; }

    /// <summary>
    /// The 4th component of this tuple. If this tuple holds a quaternion, this is its scalar part
    /// </summary>
    public double Scalar { get; }

    /// <summary>
    /// Gets the scalar 1.
    /// </summary>
    public double Scalar1
        => 0d;

    /// <summary>
    /// Gets the scalar 2.
    /// </summary>
    public double Scalar2
        => 0d;

    /// <summary>
    /// Gets the scalar 3.
    /// </summary>
    public double Scalar3
        => 0d;

    /// <summary>
    /// Gets the scalar 12.
    /// </summary>
    public double Scalar12
        => -ScalarK;

    /// <summary>
    /// Gets the scalar 13.
    /// </summary>
    public double Scalar13
        => ScalarJ;

    /// <summary>
    /// Gets the scalar 23.
    /// </summary>
    public double Scalar23
        => -ScalarI;

    /// <summary>
    /// Gets the scalar 123.
    /// </summary>
    public double Scalar123
        => 0d;

    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 4;

    /// <summary>
    /// Gets the item 1.
    /// </summary>
    public double Item1
        => ScalarI;

    /// <summary>
    /// Gets the item 2.
    /// </summary>
    public double Item2
        => ScalarJ;

    /// <summary>
    /// Gets the item 3.
    /// </summary>
    public double Item3
        => ScalarK;

    /// <summary>
    /// Gets the item 4.
    /// </summary>
    public double Item4
        => Scalar;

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
                0 => Scalar,
                3 => -ScalarK,
                5 => ScalarK,
                6 => -ScalarI,
                _ => 0d
            };
        }
    }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Quaternion(double scalar, double iScalar, double jScalar, double kScalar)
    {
        ScalarI = iScalar;
        ScalarJ = jScalar;
        ScalarK = kScalar;
        Scalar = scalar;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64Quaternion(double scalar, LinFloat64Bivector3D bivectorPart)
    {
        ScalarI = bivectorPart.Zy;
        ScalarJ = bivectorPart.Xz;
        ScalarK = bivectorPart.Yx;
        Scalar = scalar;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Performs deconstruct.
    /// </summary>
    /// <param name="scalar">The scalar.</param>
    /// <param name="iScalar">The i scalar.</param>
    /// <param name="jScalar">The j scalar.</param>
    /// <param name="kScalar">The k scalar.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Deconstruct(out double scalar, out double iScalar, out double jScalar, out double kScalar)
    {
        scalar = Scalar;
        iScalar = ScalarI;
        jScalar = ScalarJ;
        kScalar = ScalarK;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return ScalarI.IsValid() &&
               ScalarJ.IsValid() &&
               ScalarK.IsValid() &&
               Scalar.IsValid();
    }

    /// <summary>
    /// Determines whether this object is zero.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZero()
    {
        return Scalar.IsZero() &&
               ScalarI.IsZero() &&
               ScalarJ.IsZero() &&
               ScalarK.IsZero();
    }

    /// <summary>
    /// Determines whether this object is nearly zero, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearZero(double tolerance = Float64Utils.DefaultTolerance)
    {
        return Scalar.IsNearZero(tolerance) &&
               ScalarI.IsNearZero(tolerance) &&
               ScalarJ.IsNearZero(tolerance) &&
               ScalarK.IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether this object is normalized.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNormalized()
    {
        return L2NormSquared().IsOne();
    }

    /// <summary>
    /// Determines whether this object is nearly normalized, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearNormalized(double tolerance = Float64Utils.DefaultTolerance)
    {
        return L2NormSquared().IsNearOne(tolerance);
    }

    /// <summary>
    /// Determines whether this object is identity.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsIdentity()
    {
        return ScalarI.IsZero() &&
               ScalarJ.IsZero() &&
               ScalarK.IsZero() &&
               Scalar.IsOne();
    }

    /// <summary>
    /// Determines whether this object is nearly identity, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        return (this - Identity).L2NormSquared().IsNearZero(tolerance);
    }


    /// <summary>
    /// Gets the normal vector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GetNormalVector()
    {
        return LinFloat64Vector3D.Create(
            -ScalarI,
            -ScalarJ,
            -ScalarK
        );
    }
    
    /// <summary>
    /// Extracts the imaginary (vector) part of this quaternion as a 3D vector.
    /// This is typically used when the quaternion represents a vector or 
    /// the dual part of a dual quaternion point/translation.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D VectorPart()
    {
        return LinFloat64Vector3D.Create(ScalarI, ScalarJ, ScalarK);
    }

    /// <summary>Decompose a quaternion into scalar and vector.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public (double scalar, LinFloat64Vector3D vector) GetScalarVector()
    {
        return (Scalar, LinFloat64Vector3D.Create(ScalarI, ScalarJ, ScalarK));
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
    /// Computes the norm inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double NormInverse()
    {
        return L2NormSquared().Sqrt().Inverse();
    }

    /// <summary>
    /// Computes the squared Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double L2NormSquared()
    {
        return ScalarI.Square() +
               ScalarJ.Square() +
               ScalarK.Square() +
               Scalar.Square();
    }

    /// <summary>
    /// Computes the norm squared inverse.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double NormSquaredInverse()
    {
        return L2NormSquared().Inverse();
    }

    /// <summary>
    /// Gets the bivector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D GetBivector()
    {
        return LinFloat64Bivector3D.Create(Scalar12, Scalar13, Scalar23);
    }

    /// <summary>
    /// Gets the scalar and bivector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public (LinFloat64Scalar3D, LinFloat64Bivector3D) GetScalarAndBivector()
    {
        return (
            LinFloat64Scalar3D.Create(Scalar),
            LinFloat64Bivector3D.Create(Scalar12, Scalar13, Scalar23)
        );
    }

    /// <summary>
    /// Converts this object to a multivector 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Multivector3D ToMultivector3D()
    {
        return LinFloat64Multivector3D.Create(
            LinFloat64Scalar3D.Create(Scalar),
            LinFloat64Vector3D.Zero,
            LinFloat64Bivector3D.Create(Scalar12, Scalar13, Scalar23),
            LinFloat64Trivector3D.Zero
        );
    }

    /// <summary>
    /// Computes the Euclidean scalar product.
    /// </summary>
    /// <param name="q2">The q 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double ESp(LinFloat64Quaternion q2)
    {
        return ScalarI * q2.ScalarI +
               ScalarJ * q2.ScalarJ +
               ScalarK * q2.ScalarK +
               Scalar * q2.Scalar;
    }


    /// <summary>
    /// Quaternion product
    /// </summary>
    /// <param name="q2">The q 2.</param>
    /// <returns>The result.</returns>
    public LinFloat64Quaternion Times(LinFloat64Quaternion q2)
    {
        // cross(av, bv)
        var cx = ScalarJ * q2.ScalarK - ScalarK * q2.ScalarJ;
        var cy = ScalarK * q2.ScalarI - ScalarI * q2.ScalarK;
        var cz = ScalarI * q2.ScalarJ - ScalarJ * q2.ScalarI;

        var dot =
            ScalarI * q2.ScalarI +
            ScalarJ * q2.ScalarJ +
            ScalarK * q2.ScalarK;

        return new LinFloat64Quaternion(
            Scalar * q2.Scalar - dot, 
            ScalarI * q2.Scalar + q2.ScalarI * Scalar + cx, 
            ScalarJ * q2.Scalar + q2.ScalarJ * Scalar + cy, 
            ScalarK * q2.Scalar + q2.ScalarK * Scalar + cz
        );
    }

    /// <summary>
    /// Quaternion division
    /// </summary>
    /// <param name="q2">The q 2.</param>
    /// <returns>The result.</returns>
    public LinFloat64Quaternion Divide(LinFloat64Quaternion q2)
    {
        //-------------------------------------
        // Inverse part: conj(q2) / ||q2||^2, so that
        // q2.Divide(q2) == Identity for any non-zero q2
        var invNorm = q2.NormInverse();
        var invNormSquared = invNorm * invNorm;

        var q2X = -q2.ScalarI * invNormSquared;
        var q2Y = -q2.ScalarJ * invNormSquared;
        var q2Z = -q2.ScalarK * invNormSquared;
        var q2W = q2.Scalar * invNormSquared;

        //-------------------------------------
        // Multiply part.

        // cross(av, bv)
        var cx = ScalarJ * q2Z - ScalarK * q2Y;
        var cy = ScalarK * q2X - ScalarI * q2Z;
        var cz = ScalarI * q2Y - ScalarJ * q2X;

        var dot = ScalarI * q2X + ScalarJ * q2Y + ScalarK * q2Z;

        return new LinFloat64Quaternion(
            Scalar * q2W - dot, 
            ScalarI * q2W + q2X * Scalar + cx, 
            ScalarJ * q2W + q2Y * Scalar + cy, 
            ScalarK * q2W + q2Z * Scalar + cz
        );
    }


    /// <summary>
    /// Computes the conjugate.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Quaternion Conjugate()
    {
        return new LinFloat64Quaternion(Scalar, -ScalarI, -ScalarJ, -ScalarK);
    }

    /// <summary>
    /// Reverses the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Quaternion Reverse()
    {
        return new LinFloat64Quaternion(Scalar, -ScalarI, -ScalarJ, -ScalarK);
    }

    /// <summary>
    /// Inverts the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Quaternion Inverse()
    {
        //  -1   (       a              -v       )
        // q   = ( -------------   ------------- )
        //       (  a^2 + |v|^2  ,  a^2 + |v|^2  )
        var invNormSquared = NormSquaredInverse();

        return invNormSquared.IsZero() 
            ? throw new DivideByZeroException() 
            : new LinFloat64Quaternion(Scalar * invNormSquared, -ScalarI * invNormSquared, -ScalarJ * invNormSquared, -ScalarK * invNormSquared);
    }

    /// <summary>
    /// Normalizes the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Quaternion Normalize()
    {
        var invNorm = NormInverse();

        return new LinFloat64Quaternion(Scalar * invNorm, ScalarI * invNorm, ScalarJ * invNorm, ScalarK * invNorm);
    }

    /// <summary>
    /// Linearly interpolates the value.
    /// </summary>
    /// <param name="q2">The q 2.</param>
    /// <param name="t">The t.</param>
    /// <returns>The result.</returns>
    public LinFloat64Quaternion Lerp(LinFloat64Quaternion q2, double t)
    {
        var t1 = 1d - t;

        var dot =
            ScalarI * q2.ScalarI +
            ScalarJ * q2.ScalarJ +
            ScalarK * q2.ScalarK +
            Scalar * q2.Scalar;

        var r =
            dot >= 0d
                ? new LinFloat64Quaternion(t1 * Scalar + t * q2.Scalar, t1 * ScalarI + t * q2.ScalarI, t1 * ScalarJ + t * q2.ScalarJ, t1 * ScalarK + t * q2.ScalarK) :
                new LinFloat64Quaternion(t1 * Scalar - t * q2.Scalar, t1 * ScalarI - t * q2.ScalarI, t1 * ScalarJ - t * q2.ScalarJ, t1 * ScalarK - t * q2.ScalarK);

        // Normalize it.
        return r.Normalize();
    }

    /// <summary>
    /// Performs a Spherical Linear Interpolation between this quaternion and another.
    /// Mathematically robust against division-by-zero on small angles and ensures the shortest rotation path.
    /// </summary>
    public LinFloat64Quaternion Slerp(LinFloat64Quaternion q2, double t, double tolerance = Float64Utils.DefaultTolerance)
    {
        // Compute the cosine of the angle between the two vectors (dot product).
        var cosTheta =
            ScalarI * q2.ScalarI +
            ScalarJ * q2.ScalarJ +
            ScalarK * q2.ScalarK +
            Scalar * q2.Scalar;

        // If the dot product is negative, the quaternions have opposite handedness.
        // Slerp won't take the shorter path automatically. Fix by reversing q2.
        var sign = 1.0d;
        if (cosTheta < 0.0d)
        {
            sign = -1.0d;
            cosTheta = -cosTheta;
        }

        // If the inputs are too close for comfort, linearly interpolate and normalize the result (NLerp).
        // This avoids taking the ArcCos of a value extremely close to 1, which causes numerical instability.
        if (cosTheta > 1.0d - tolerance)
        {
            var s = 1.0d - t;
            var tSign = t * sign;

            var w = s * Scalar + tSign * q2.Scalar;
            var x = s * ScalarI + tSign * q2.ScalarI;
            var y = s * ScalarJ + tSign * q2.ScalarJ;
            var z = s * ScalarK + tSign * q2.ScalarK;

            // Normalize
            var invNorm = 1.0d / Math.Sqrt(x * x + y * y + z * z + w * w);

            return new LinFloat64Quaternion(w * invNorm, x * invNorm, y * invNorm, z * invNorm);
        }

        // Robustness: Clamp to stay strictly within the domain of Math.Acos()
        cosTheta = Math.Clamp(cosTheta, -1.0d, 1.0d);
        var theta = Math.Acos(cosTheta);

        // thetaP = angle between this quaternion and the resulting interpolated quaternion
        var thetaP = theta * t;
        var cosThetaP = Math.Cos(thetaP);
        var sinThetaP = Math.Sin(thetaP);

        // Make { this, qPerp } an orthogonal basis in the quaternion vector space
        var qPerpW = sign * q2.Scalar - Scalar * cosTheta;
        var qPerpX = sign * q2.ScalarI - ScalarI * cosTheta;
        var qPerpY = sign * q2.ScalarJ - ScalarJ * cosTheta;
        var qPerpZ = sign * q2.ScalarK - ScalarK * cosTheta;

        var qPerpInvLength = 1.0d / Math.Sqrt(qPerpX * qPerpX + qPerpY * qPerpY + qPerpZ * qPerpZ + qPerpW * qPerpW);

        // Final result: Combine the parallel and perpendicular components
        return new LinFloat64Quaternion(
            Scalar * cosThetaP + qPerpW * qPerpInvLength * sinThetaP,
            ScalarI * cosThetaP + qPerpX * qPerpInvLength * sinThetaP,
            ScalarJ * cosThetaP + qPerpY * qPerpInvLength * sinThetaP,
            ScalarK * cosThetaP + qPerpZ * qPerpInvLength * sinThetaP
        );
    }


    /// <summary>
    /// Concatenates rotation. Mathematically, applying q1 then q2 is equivalent to q2 * q1.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Quaternion Concatenate(LinFloat64Quaternion q2)
        => q2 * this;

    /// <summary>
    /// Concatenates the value.
    /// </summary>
    /// <param name="q2">The q 2.</param>
    /// <param name="quaternion3">The quaternion 3.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Quaternion Concatenate(LinFloat64Quaternion q2, LinFloat64Quaternion quaternion3)
        => quaternion3 * (q2 * this);

    /// <summary>
    /// Concatenates the value.
    /// </summary>
    /// <param name="quaternionList">The quaternion list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Quaternion Concatenate(params LinFloat64Quaternion[] quaternionList)
    {
        var result = this;
        // Iterate sequentially; standard arrays are fast, but avoids LINQ overhead
        for (var i = 0; i < quaternionList.Length; i++)
        {
            result = quaternionList[i] * result;
        }
        return result;
    }


    /// <summary>
    /// The half rotation angle θ/2 of this (unit) rotor as a cos/sin pair. The sine is taken from
    /// the bivector norm |B| rather than √(1 − cos²), which loses all precision for small angles.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle GetHalfAngleCosSin(bool assumeNormalized = false)
    {
        var bivectorNorm = Math.Sqrt(ScalarI * ScalarI + ScalarJ * ScalarJ + ScalarK * ScalarK);

        return assumeNormalized
            ? LinFloat64PolarAngle.FromCosSin(Scalar, bivectorNorm)
            : LinFloat64PolarAngle.FromVector(Scalar, bivectorNorm);
    }

    /// <summary>
    /// The full rotation angle θ of this rotor, computed with the double-angle formulas
    /// cos θ = s² − |B|², sin θ = 2·s·|B| (then normalized), so it is accurate for every angle,
    /// including θ ≈ 0 and θ ≈ π, and needs no prior normalization.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64PolarAngle GetRotationAngle(out double bivectorNorm)
    {
        bivectorNorm = Math.Sqrt(ScalarI * ScalarI + ScalarJ * ScalarJ + ScalarK * ScalarK);

        return LinFloat64PolarAngle.FromVector(
            Scalar * Scalar - bivectorNorm * bivectorNorm,
            2d * Scalar * bivectorNorm
        );
    }

    /// <summary>
    /// Splits this rotor into its rotation angle θ ∈ [0, 2π) and the unit bivector of the rotation
    /// plane. For the identity rotor (no rotation plane) the angle is 0 and the bivector is zero.
    /// </summary>
    public (LinFloat64PolarAngle, LinFloat64Bivector3D) GetAngleAndBivector(bool assumeNormalized = false)
    {
        var angle = GetRotationAngle(out var bivectorNorm);

        var (_, bivector) = GetScalarAndBivector();

        return bivectorNorm.IsZero()
            ? (angle, bivector)
            : (angle, bivector / bivectorNorm);
    }

    /// <summary>
    /// Splits this rotor into its rotation angle θ ∈ [0, 2π) and the unit normal of the rotation
    /// plane (the rotation axis). For the identity rotor an arbitrary fixed unit normal is returned.
    /// </summary>
    public (LinFloat64PolarAngle, LinFloat64Vector3D) GetAngleAndNormal(bool assumeNormalized = false)
    {
        var angle = GetRotationAngle(out _);

        var (_, bivector) = GetScalarAndBivector();

        var normal =
            bivector.DirectionToUnitNormal3D(LinFloat64Vector3D.UnitSymmetric);

        return (angle, normal);
    }

    /// <summary>
    /// Converts this object to a rotation vector.
    /// </summary>
    /// <param name="assumeNormalized">The assume normalized.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D ToRotationVector(bool assumeNormalized = false)
    {
        var (angle, normal) = GetAngleAndNormal(assumeNormalized);

        var length =
            angle.RadiansValue / Math.Tau;

        return normal.SetLength(length);
    }

    /// <summary>
    /// Converts this object to a square matrix 3.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public SquareMatrix3 ToSquareMatrix3()
    {
        var normSquared = L2NormSquared();

        if (normSquared.IsNearZero())
            throw new InvalidOperationException();

        var s = 2d / normSquared;

        return new SquareMatrix3
        {
            Scalar00 = 1d - s * (ScalarJ * ScalarJ + ScalarK * ScalarK),
            Scalar10 = s * (ScalarI * ScalarJ - Scalar * ScalarK),
            Scalar20 = s * (ScalarI * ScalarK + Scalar * ScalarJ),

            Scalar01 = s * (ScalarI * ScalarJ + Scalar * ScalarK),
            Scalar11 = 1d - s * (ScalarI * ScalarI + ScalarK * ScalarK),
            Scalar21 = s * (ScalarJ * ScalarK - Scalar * ScalarI),

            Scalar02 = s * (ScalarI * ScalarK - Scalar * ScalarJ),
            Scalar12 = s * (ScalarJ * ScalarK + Scalar * ScalarI),
            Scalar22 = 1d - s * (ScalarI * ScalarI + ScalarJ * ScalarJ)
        };
    }
    
    /// <summary>
    /// Converts this object to a square matrix 4.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public SquareMatrix4 ToSquareMatrix4()
    {
        var normSquared = L2NormSquared();

        if (normSquared.IsNearZero())
            throw new InvalidOperationException();

        var s = 2d / normSquared;

        return new SquareMatrix4
        {
            Scalar00 = 1d - s * (ScalarJ * ScalarJ + ScalarK * ScalarK),
            Scalar10 = s * (ScalarI * ScalarJ - Scalar * ScalarK),
            Scalar20 = s * (ScalarI * ScalarK + Scalar * ScalarJ),

            Scalar01 = s * (ScalarI * ScalarJ + Scalar * ScalarK),
            Scalar11 = 1d - s * (ScalarI * ScalarI + ScalarK * ScalarK),
            Scalar21 = s * (ScalarJ * ScalarK - Scalar * ScalarI),

            Scalar02 = s * (ScalarI * ScalarK - Scalar * ScalarJ),
            Scalar12 = s * (ScalarJ * ScalarK + Scalar * ScalarI),
            Scalar22 = 1d - s * (ScalarI * ScalarI + ScalarJ * ScalarJ),

            Scalar33 = 1d
        };
    }


    /// <summary>
    /// Rotates the basis vectors.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Triplet<LinFloat64Vector3D> RotateBasisVectors()
    {
        var normSquared = L2NormSquared();

        if (normSquared.IsNearZero())
            throw new InvalidOperationException();

        var s = 2d / normSquared;

        var v1 = LinFloat64Vector3D.Create(
            1d - s * (ScalarJ * ScalarJ + ScalarK * ScalarK),
            s * (ScalarI * ScalarJ - Scalar * ScalarK),
            s * (ScalarI * ScalarK + Scalar * ScalarJ)
        );

        var v2 = LinFloat64Vector3D.Create(
            s * (ScalarI * ScalarJ + Scalar * ScalarK),
            1d - s * (ScalarI * ScalarI + ScalarK * ScalarK),
            s * (ScalarJ * ScalarK - Scalar * ScalarI)
        );

        var v3 = LinFloat64Vector3D.Create(
            s * (ScalarI * ScalarK - Scalar * ScalarJ),
            s * (ScalarJ * ScalarK + Scalar * ScalarI),
            1d - s * (ScalarI * ScalarI + ScalarJ * ScalarJ)
        );

        return new Triplet<LinFloat64Vector3D>(v1, v2, v3);
    }


    /// <summary>
    /// Rotates the vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D RotateVector(double x, double y, double z)
    {
        return RotateVector(
            LinFloat64Vector3D.Create(x, y, z)
        );
    }

    /// <summary>
    /// Rotates the vector.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D RotateVector(LinBasisVector axis)
    {
        return ToSquareMatrix3() * axis.ToLinVector3D();
    }

    /// <summary>
    /// Rotates the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D RotateVector(ILinFloat64Vector3D vector)
    {
        return ToSquareMatrix3() * vector;
    }


    /// <summary>
    /// Rotates the vectors.
    /// </summary>
    /// <param name="axis1">The axis 1.</param>
    /// <param name="axis2">The axis 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<LinFloat64Vector3D> RotateVectors(LinBasisVector axis1, LinBasisVector axis2)
    {
        var rotationMatrix =
            ToSquareMatrix3();

        return new Pair<LinFloat64Vector3D>(
            rotationMatrix * axis1.ToLinVector3D(),
            rotationMatrix * axis2.ToLinVector3D()
        );
    }
    
    /// <summary>
    /// Rotates the vectors.
    /// </summary>
    /// <param name="axisPair">The axis pair.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<LinFloat64Vector3D> RotateVectors(LinBasisVectorPair3D axisPair)
    {
        var rotationMatrix =
            ToSquareMatrix3();

        return new Pair<LinFloat64Vector3D>(
            rotationMatrix * axisPair.Item1.ToLinVector3D(),
            rotationMatrix * axisPair.Item2.ToLinVector3D()
        );
    }

    /// <summary>
    /// Rotates the vectors.
    /// </summary>
    /// <param name="vector1">The vector 1.</param>
    /// <param name="vector2">The vector 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<LinFloat64Vector3D> RotateVectors(ILinFloat64Vector3D vector1, ILinFloat64Vector3D vector2)
    {
        var rotationMatrix =
            ToSquareMatrix3();

        return new Pair<LinFloat64Vector3D>(
            rotationMatrix * vector1,
            rotationMatrix * vector2
        );
    }

    /// <summary>
    /// Rotates the vectors.
    /// </summary>
    /// <param name="vector1">The vector 1.</param>
    /// <param name="vector2">The vector 2.</param>
    /// <param name="vector3">The vector 3.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Triplet<LinFloat64Vector3D> RotateVectors(ILinFloat64Vector3D vector1, ILinFloat64Vector3D vector2, ILinFloat64Vector3D vector3)
    {
        var rotationMatrix =
            ToSquareMatrix3();

        return new Triplet<LinFloat64Vector3D>(
            rotationMatrix * vector1,
            rotationMatrix * vector2,
            rotationMatrix * vector3
        );
    }

    /// <summary>
    /// Transforms a span of vectors with zero heap allocation. 
    /// Essential for particle systems and mesh deformations.
    /// </summary>
    public void RotateVectors(ReadOnlySpan<LinFloat64Vector3D> input, Span<LinFloat64Vector3D> output)
    {
        if (input.Length != output.Length)
            throw new ArgumentException("Input and output spans must have the same length.");

        var rotationMatrix = ToSquareMatrix3();

        for (var i = 0; i < input.Length; i++)
        {
            output[i] = rotationMatrix * input[i];
        }
    }

    /// <summary>
    /// Rotates an array of vectors. Retained for API compatibility but internally optimized.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IReadOnlyList<LinFloat64Vector3D> RotateVectors(params LinFloat64Vector3D[] vectorArray)
    {
        var result = new LinFloat64Vector3D[vectorArray.Length];
        RotateVectors(vectorArray.AsSpan(), result.AsSpan());
        return result;
    }

    /// <summary>
    /// Rotates a batch of vectors. (Note: Allocates memory per yield/LINQ).
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<LinFloat64Vector3D> RotateVectors(IEnumerable<LinFloat64Vector3D> vectorList)
    {
        var rotationMatrix = ToSquareMatrix3();
        foreach (var vector in vectorList)
            yield return rotationMatrix * vector;
    }


    /// <summary>
    /// Converts this object to a system numerics quaternion.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Quaternion ToSystemNumericsQuaternion()
    {
        return new Quaternion(
            -(float)ScalarI,
            -(float)ScalarJ,
            -(float)ScalarK,
            (float)Scalar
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
        return $"'{Scalar:G}'<> + '{ScalarK:G}'<1,2> + '{ScalarI:G}'<2,3> + '{ScalarJ:G}'<3,1>";
    }
}
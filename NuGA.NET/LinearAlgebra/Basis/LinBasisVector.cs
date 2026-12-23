using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.LinearMaps.Space3D;
using NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Reflection;
using NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Scaling;
using NuGA.NET.LinearAlgebra.LinearMaps.Space4D;
using NuGA.NET.LinearAlgebra.LinearMaps.Space4D.Reflection;
using NuGA.NET.LinearAlgebra.LinearMaps.Space4D.Scaling;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Reflection;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Rotation;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Scaling;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Dictionary;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Basis;

/// <summary>
/// A signed unit basis vector ±eᵢ (index i ≥ 0), or the zero vector, used as a lightweight
/// term in sparse vectors and as an axis in fixed-dimension (2-D/3-D/4-D) code.
/// </summary>
/// <remarks>
/// The 3-D/4-D axes are exposed as <c>Px, Nx, Py, Ny, Pz, Nz, Pw, Nw</c> (positive/negative
/// x, y, z, w). Indices are 0-based component indices (not basis-blade ids).
/// </remarks>
public sealed record LinBasisVector
{
    /// <summary>
    /// Represents an equality comparer.
    /// </summary>
    public sealed class EqualityComparer :
        IEqualityComparer<LinBasisVector>
    {
        /// <summary>
        /// Gets the instance.
        /// </summary>
        public static EqualityComparer Instance { get; }
            = new EqualityComparer();


        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private EqualityComparer()
        {
        }


        /// <summary>
        /// Determines whether equals.
        /// </summary>
        /// <param name="x">The x.</param>
        /// <param name="y">The y.</param>
        /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool Equals(LinBasisVector? x, LinBasisVector? y)
        {
            if (ReferenceEquals(x, null) || ReferenceEquals(y, null))
                return false;

            if (ReferenceEquals(x, y))
                return true;

            return x.IsNegative.Equals(y.IsNegative) && x.Index.Equals(y.Index);
        }

        /// <summary>
        /// Gets the hash code.
        /// </summary>
        /// <param name="obj">The obj.</param>
        /// <returns>The result.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public int GetHashCode(LinBasisVector obj)
        {
            return HashCode.Combine(obj.Sign, obj.Index);
        }
    }


    /// <summary>
    /// Gets the px.
    /// </summary>
    public static LinBasisVector Px { get; }
        = new LinBasisVector(0, false);

    /// <summary>
    /// Gets the py.
    /// </summary>
    public static LinBasisVector Py { get; }
        = new LinBasisVector(1, false);

    /// <summary>
    /// Gets the pz.
    /// </summary>
    public static LinBasisVector Pz { get; }
        = new LinBasisVector(2, false);

    /// <summary>
    /// Gets the pw.
    /// </summary>
    public static LinBasisVector Pw { get; }
        = new LinBasisVector(3, false);

    /// <summary>
    /// Gets the nx.
    /// </summary>
    public static LinBasisVector Nx { get; }
        = new LinBasisVector(0, true);

    /// <summary>
    /// Gets the ny.
    /// </summary>
    public static LinBasisVector Ny { get; }
        = new LinBasisVector(1, true);

    /// <summary>
    /// Gets the nz.
    /// </summary>
    public static LinBasisVector Nz { get; }
        = new LinBasisVector(2, true);

    /// <summary>
    /// Gets the nw.
    /// </summary>
    public static LinBasisVector Nw { get; }
        = new LinBasisVector(3, true);


    /// <summary>
    /// Computes the positive.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinBasisVector Positive(int basisVectorIndex)
    {
        return basisVectorIndex switch
        {
            0 => Px,
            1 => Py,
            2 => Pz,
            3 => Pw,
            _ => new LinBasisVector(basisVectorIndex, false)
        };
    }

    /// <summary>
    /// Negates the value.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinBasisVector Negative(int basisVectorIndex)
    {
        return basisVectorIndex switch
        {
            0 => Nx,
            1 => Ny,
            2 => Nz,
            3 => Nw,
            _ => new LinBasisVector(basisVectorIndex, true)
        };
    }

    /// <summary>
    /// Creates a basis vector.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="isNegative">The is negative.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinBasisVector Create(int basisVectorIndex, bool isNegative)
    {
        return basisVectorIndex switch
        {
            0 => isNegative ? Nx : Px,
            1 => isNegative ? Ny : Py,
            2 => isNegative ? Nz : Pz,
            3 => isNegative ? Nw : Pw,
            _ => new LinBasisVector(basisVectorIndex, isNegative)
        };
    }

    /// <summary>
    /// Creates a basis vector.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="sign">The sign.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinBasisVector Create(int basisVectorIndex, IntegerSign sign)
    {
        return sign == IntegerSign.Zero
            ? throw new InvalidOperationException(nameof(sign))
            : basisVectorIndex switch
            {
                0 => sign.IsNegative ? Nx : Px,
                1 => sign.IsNegative ? Ny : Py,
                2 => sign.IsNegative ? Nz : Pz,
                3 => sign.IsNegative ? Nw : Pw,
                _ => new LinBasisVector(basisVectorIndex, sign.IsNegative)
            };
    }


    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static implicit operator LinBasisVector(int basisVectorIndex)
    //{
    //    return new LinBasisVector(basisVectorIndex, false);
    //}


    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="b1">The b 1.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinBasisVector operator +(LinBasisVector b1)
    {
        return b1;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="b1">The b 1.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinBasisVector operator -(LinBasisVector b1)
    {
        return Create(b1.Index, !b1.IsNegative);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="b1">The b 1.</param>
    /// <param name="s2">The s 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinBasisVector operator *(LinBasisVector b1, IntegerSign s2)
    {
        return Create(b1.Index, b1.IsNegative ? -s2 : s2);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The s 1.</param>
    /// <param name="b2">The b 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinBasisVector operator *(IntegerSign s1, LinBasisVector b2)
    {
        return Create(b2.Index, b2.IsNegative ? -s1 : s1);
    }


    /// <summary>
    /// Gets the sign.
    /// </summary>
    public IntegerSign Sign
        => IsNegative ? IntegerSign.Negative : IntegerSign.Positive;

    /// <summary>
    /// Gets the index.
    /// </summary>
    public int Index { get; }

    /// <summary>
    /// Gets a value indicating whether this object is negative.
    /// </summary>
    public bool IsNegative { get; }

    /// <summary>
    /// Gets a value indicating whether this object is zero.
    /// </summary>
    public bool IsZero
        => false;

    /// <summary>
    /// Gets a value indicating whether this object is positive.
    /// </summary>
    public bool IsPositive
        => !IsNegative;

    /// <summary>
    /// Gets a value indicating whether this object is non negative.
    /// </summary>
    public bool IsNonNegative
        => !IsNegative;

    /// <summary>
    /// Gets a value indicating whether this object is non zero.
    /// </summary>
    public bool IsNonZero
        => true;

    /// <summary>
    /// Gets a value indicating whether this object is non positive.
    /// </summary>
    public bool IsNonPositive
        => IsNegative;

    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => Index + 1;


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinBasisVector(int basisVectorIndex, bool isNegative)
    {
        Index = basisVectorIndex;
        IsNegative = isNegative;
    }
    
    /// <summary>
    /// Performs deconstruct.
    /// </summary>
    /// <param name="basisBladeIndex">The basis blade index.</param>
    /// <param name="sign">The sign.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Deconstruct(out int basisBladeIndex, out IntegerSign sign)
    {
        basisBladeIndex = Index;
        sign = Sign;
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return true;
    }

    
    /// <summary>
    /// Converts this object to a positive basis.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector ToPositiveBasis()
    {
        return IsPositive ? this : Create(Index, false);
    }

    /// <summary>
    /// Converts this object to a negative basis.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector ToNegativeBasis()
    {
        return IsNegative ? this : Create(Index, true);
    }

    /// <summary>
    /// Shifts the index.
    /// </summary>
    /// <param name="offset">The offset.</param>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector ShiftIndex(int offset, int vSpaceDimensions)
    {
        if (vSpaceDimensions < 1)
            throw new InvalidOperationException();

        // Cyclic shift; C#'s % keeps the sign of the dividend, so wrap negative offsets explicitly
        // (Index + offset) % n would give a negative index for offset < -Index.
        var index = (Index + offset) % vSpaceDimensions;
        if (index < 0) index += vSpaceDimensions;

        return Create(
            index,
            IsNegative
        );
    }

    /// <summary>
    /// Negates the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector Negative()
    {
        return Create(Index, !IsNegative);
    }

    /// <summary>
    /// Multiplies the value.
    /// </summary>
    /// <param name="sign">The sign.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector Times(IntegerSign sign)
    {
        if (sign.IsZero)
            throw new InvalidOperationException();

        return sign.IsPositive ? this : Negative();
    }

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public IntegerSign EGpSign(int basisBlade)
    //{
    //    var sign = _basisVector.EGpSign(basisBlade);

    //    return IsNegative ? -sign : sign;
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public IntegerSign EGpSign(LinBasisVector basisBlade)
    //{
    //    var sign = _basisVector.EGpSign(basisBlade);

    //    return IsNegative ? -sign : sign;
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public IntegerSign OpSign(int basisBlade)
    //{
    //    var sign = _basisVector.OpSign(basisBlade);

    //    return IsNegative ? -sign : sign;
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public IntegerSign OpSign(LinBasisVector basisBlade)
    //{
    //    var sign = _basisVector.OpSign(basisBlade);

    //    return IsNegative ? -sign : sign;
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public IntegerSign ESpSign(int basisBlade)
    //{
    //    var sign = _basisVector.ESpSign(basisBlade);

    //    return IsNegative ? -sign : sign;
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public IntegerSign ESpSign(LinBasisVector basisBlade)
    //{
    //    var sign = _basisVector.ESpSign(basisBlade);

    //    return IsNegative ? -sign : sign;
    //}

    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v2">The v 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar GetAngleCos(LinBasisVector v2)
    {
        return GetComponent(v2);
    }

    /// <summary>
    /// Find the angle between this vector and another
    /// </summary>
    /// <param name="v2">The v 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar GetAngleCos(ITriplet<double> v2)
    {
        return (v2.GetComponent(this) / v2.L2Norm()).Clamp(-1d, 1d);
    }

    /// <summary>
    /// Converts this object to a system numerics quaternion.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Quaternion ToSystemNumericsQuaternion()
    {
        if (this == Px) return new Quaternion(1, 0, 0, 0);
        if (this == Nx) return new Quaternion(-1, 0, 0, 0);

        if (this == Py) return new Quaternion(0, 1, 0, 0);
        if (this == Ny) return new Quaternion(0, -1, 0, 0);

        if (this == Pz) return new Quaternion(0, 0, 1, 0);
        if (this == Nz) return new Quaternion(0, 0, -1, 0);

        throw new InvalidOperationException();
    }


    /// <summary>
    /// Determines whether this object is parallel to.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsParallelTo(LinBasisVector axis)
    {
        return Index == axis.Index;
    }

    /// <summary>
    /// Determines whether this object is opposite to.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsOppositeTo(LinBasisVector axis)
    {
        return Index == axis.Index &&
               Sign == -axis.Sign;
    }

    /// <summary>
    /// Determines whether equals.
    /// </summary>
    /// <param name="other">The other.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Equals(LinBasisVector? other)
    {
        if (ReferenceEquals(other, null)) return false;
        if (ReferenceEquals(other, this)) return true;

        return IsNegative == other.IsNegative && 
               Index == other.Index;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override int GetHashCode()
    {
        return HashCode.Combine(Sign, Index);
    }


    /// <summary>
    /// Converts this object to a vector term.
    /// </summary>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm ToVectorTerm(double scalar)
    {
        // The term constructor folds the sign of a negative basis vector into the scalar
        return new LinFloat64VectorTerm(
            this,
            scalar
        );
    }
    
    /// <summary>
    /// Converts this object to a zero vector term.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm ToZeroVectorTerm()
    {
        return new LinFloat64VectorTerm(ToPositiveBasis(), 0d);
    }

    /// <summary>
    /// Converts this object to a positive unit vector term.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm ToPositiveUnitVectorTerm()
    {
        return new LinFloat64VectorTerm(ToPositiveBasis(), 1d);
    }

    /// <summary>
    /// Converts this object to a negative unit vector term.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm ToNegativeUnitVectorTerm()
    {
        return new LinFloat64VectorTerm(ToPositiveBasis(), -1d);
    }


    /// <summary>
    /// Converts this object to a linear vector 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D ToLinVector2D()
    {
        if (IsPositive)
            return Index switch
            {
                0 => LinFloat64Vector2D.E1,
                1 => LinFloat64Vector2D.E2,
                _ => throw new InvalidOperationException()
            };

        return Index switch
        {
            0 => LinFloat64Vector2D.NegativeE1,
            1 => LinFloat64Vector2D.NegativeE2,
            _ => throw new InvalidOperationException()
        };
    }
    
    /// <summary>
    /// Converts this object to a linear vector 2-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector2D ToLinVector2D(double scalingFactor)
    {
        if (IsPositive)
            return Index switch
            {
                0 => LinFloat64Vector2D.Create(scalingFactor, 0),
                1 => LinFloat64Vector2D.Create(0, scalingFactor),
                _ => throw new InvalidOperationException()
            };

        return Index switch
        {
            0 => LinFloat64Vector2D.Create(-scalingFactor, 0),
            1 => LinFloat64Vector2D.Create(0, -scalingFactor),
            _ => throw new InvalidOperationException()
        };
    }

    /// <summary>
    /// Converts this object to a linear vector 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D ToLinVector3D()
    {
        if (IsPositive)
            return Index switch
            {
                0 => LinFloat64Vector3D.E1,
                1 => LinFloat64Vector3D.E2,
                2 => LinFloat64Vector3D.E3,
                _ => throw new InvalidOperationException()
            };

        return Index switch
        {
            0 => LinFloat64Vector3D.NegativeE1,
            1 => LinFloat64Vector3D.NegativeE2,
            2 => LinFloat64Vector3D.NegativeE3,
            _ => throw new InvalidOperationException()
        };
    }

    /// <summary>
    /// Converts this object to a linear vector 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D ToLinVector3D(double scalingFactor)
    {
        if (IsPositive)
            return Index switch
            {
                0 => LinFloat64Vector3D.Create(scalingFactor, 0, 0),
                1 => LinFloat64Vector3D.Create(0, scalingFactor, 0),
                2 => LinFloat64Vector3D.Create(0, 0, scalingFactor),
                _ => throw new InvalidOperationException()
            };

        return Index switch
        {
            0 => LinFloat64Vector3D.Create(-scalingFactor, 0, 0),
            1 => LinFloat64Vector3D.Create(0, -scalingFactor, 0),
            2 => LinFloat64Vector3D.Create(0, 0, -scalingFactor),
            _ => throw new InvalidOperationException()
        };
    }

    /// <summary>
    /// Converts this object to a linear vector 4-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4D ToLinVector4D()
    {
        if (IsPositive)
            return Index switch
            {
                0 => LinFloat64Vector4D.E1,
                1 => LinFloat64Vector4D.E2,
                2 => LinFloat64Vector4D.E3,
                3 => LinFloat64Vector4D.E4,
                _ => throw new InvalidOperationException()
            };

        return Index switch
        {
            0 => LinFloat64Vector4D.NegativeE1,
            1 => LinFloat64Vector4D.NegativeE2,
            2 => LinFloat64Vector4D.NegativeE3,
            3 => LinFloat64Vector4D.NegativeE4,
            _ => throw new InvalidOperationException()
        };
    }
    
    /// <summary>
    /// Converts this object to a linear vector 4-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector4D ToLinVector4D(double scalingFactor)
    {
        if (IsPositive)
            return Index switch
            {
                0 => LinFloat64Vector4D.Create(scalingFactor, 0, 0, 0),
                1 => LinFloat64Vector4D.Create(0, scalingFactor, 0, 0),
                2 => LinFloat64Vector4D.Create(0, 0, scalingFactor, 0),
                3 => LinFloat64Vector4D.Create(0, 0, 0, scalingFactor),
                _ => throw new InvalidOperationException()
            };

        return Index switch
        {
            0 => LinFloat64Vector4D.Create(-scalingFactor, 0, 0, 0),
            1 => LinFloat64Vector4D.Create(0, -scalingFactor, 0, 0),
            2 => LinFloat64Vector4D.Create(0, 0, -scalingFactor, 0),
            3 => LinFloat64Vector4D.Create(0, 0, 0, -scalingFactor),
            _ => throw new InvalidOperationException()
        };
    }

    /// <summary>
    /// Converts this object to a linear vector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector ToLinVector()
    {
        if (IsZero)
            return LinFloat64Vector.Zero;

        var basisScalarDictionary =
            new SingleItemDictionary<int, double>(Index, IsPositive ? 1d : -1d);

        return LinFloat64Vector.Create(basisScalarDictionary);
    }


    /// <summary>
    /// Gets the unit normal vector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetUnitNormalVector()
    {
        var rotatedVector = ToLinVector();

        if (rotatedVector.IsNearVectorBasis(0))
            return 1.ToLinVector();

        // For smoother motions, find the quaternion q that
        // rotates e1 to vector, then use q to rotate e2
        return LinFloat64AxisToVectorRotation
            .CreateFromRotatedVector(0.ToLinBasisVector(), rotatedVector)
            .MapBasisVector(1);
    }

    /// <summary>
    /// Create a rotation quaternion given an axis and angle of rotation
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Quaternion RotationAxisAngleToQuaternion(ILinFloat64Angle angle)
    {
        return LinFloat64Quaternion.CreateFromAxisAngle(this, angle);
    }

    /// <summary>
    /// Converts the vector to vector rotation vector.
    /// </summary>
    /// <param name="dstVector">The dst vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3D VectorToVectorRotationVector(ILinFloat64Vector3D dstVector)
    {
        var (u, a) =
            VectorToVectorRotationAxisAngle(dstVector);

        return u.VectorTimes(a.RadiansValue / Math.Tau);
    }

    /// <summary>
    /// Converts the vector to vector rotation axis angle.
    /// </summary>
    /// <param name="dstVector">The dst vector.</param>
    /// <returns>The result.</returns>
    public Tuple<LinFloat64Vector3D, ILinFloat64Angle> VectorToVectorRotationAxisAngle(ILinFloat64Vector3D dstVector)
    {
        Debug.Assert(
            dstVector.IsNearUnitVector()
        );

        var angleCos = VectorESp(dstVector);

        // The case where the two vectors are almost the same
        if (angleCos.IsNearOne())
            return new Tuple<LinFloat64Vector3D, ILinFloat64Angle>(
                GetUnitNormal(3).ToLinVector3D(),
                LinFloat64PolarAngle.Angle0
            );

        // The case where the two vectors are almost opposite
        if (angleCos.IsNearNegativeOne())
            return new Tuple<LinFloat64Vector3D, ILinFloat64Angle>(
                GetUnitNormal(3).ToLinVector3D(),
                LinFloat64PolarAngle.Angle180
            );

        // The general case
        return new Tuple<LinFloat64Vector3D, ILinFloat64Angle>(
            VectorUnitCross(dstVector),
            angleCos.CosToPolarAngle()
        );
    }

    /// <summary>
    /// Create a rotation quaternion given a vector and its rotated version
    /// </summary>
    /// <param name="dstVector">The dst vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Quaternion VectorToVectorRotationQuaternion(LinBasisVector dstVector)
    {
        return ToLinVector3D().VectorToVectorRotationQuaternion(dstVector.ToLinVector3D());

        //var sqrt2Inv = 1d / Math.Sqrt(2d);

        //return srcVector switch
        //{
        //    LinBasisVector.Px => dstVector switch
        //    {
        //        LinBasisVector.Px => LinFloat64Quaternion.Identity,
        //        LinBasisVector.Py => LinFloat64Quaternion.Create(sqrt2Inv, 0, 0, sqrt2Inv),
        //        LinBasisVector.Pz => LinFloat64Quaternion.Create(sqrt2Inv, 0, -sqrt2Inv, 0),
        //        LinBasisVector.Nx => LinFloat64Quaternion.Create(0, 0, 0, 1),
        //        LinBasisVector.Ny => LinFloat64Quaternion.Create(sqrt2Inv, 0, 0, -sqrt2Inv),
        //        _ => LinFloat64Quaternion.Create(sqrt2Inv, 0, sqrt2Inv, 0),
        //    },

        //    LinBasisVector.Py => dstVector switch
        //    {
        //        LinBasisVector.Px => LinFloat64Quaternion.Create(sqrt2Inv, 0, 0, -sqrt2Inv),
        //        LinBasisVector.Py => LinFloat64Quaternion.Identity,
        //        LinBasisVector.Pz => LinFloat64Quaternion.Create(sqrt2Inv, sqrt2Inv, 0, 0),
        //        LinBasisVector.Nx => LinFloat64Quaternion.Create(sqrt2Inv, 0, 0, sqrt2Inv),
        //        LinBasisVector.Ny => LinFloat64Quaternion.Create(0, 1, 0, 0),
        //        _ => LinFloat64Quaternion.Create(sqrt2Inv, -sqrt2Inv, 0, 0),
        //    },

        //    LinBasisVector.Pz => dstVector switch
        //    {
        //        LinBasisVector.Px => LinFloat64Quaternion.Create(sqrt2Inv, 0, sqrt2Inv, 0),
        //        LinBasisVector.Py => LinFloat64Quaternion.Create(sqrt2Inv, -sqrt2Inv, 0, 0),
        //        LinBasisVector.Pz => LinFloat64Quaternion.Identity,
        //        LinBasisVector.Nx => LinFloat64Quaternion.Create(sqrt2Inv, 0, -sqrt2Inv, 0),
        //        LinBasisVector.Ny => LinFloat64Quaternion.Create(sqrt2Inv, sqrt2Inv, 0, 0),
        //        _ => LinFloat64Quaternion.Create(0, 0, 1, 0),
        //    },

        //    LinBasisVector.Nx => dstVector switch
        //    {
        //        LinBasisVector.Px => LinFloat64Quaternion.Create(0, 0, 0, 1),
        //        LinBasisVector.Py => LinFloat64Quaternion.Create(sqrt2Inv, 0, 0, -sqrt2Inv),
        //        LinBasisVector.Pz => LinFloat64Quaternion.Create(sqrt2Inv, 0, sqrt2Inv, 0),
        //        LinBasisVector.Nx => LinFloat64Quaternion.Identity,
        //        LinBasisVector.Ny => LinFloat64Quaternion.Create(sqrt2Inv, 0, 0, sqrt2Inv),
        //        _ => LinFloat64Quaternion.Create(sqrt2Inv, 0, -sqrt2Inv, 0),
        //    },

        //    LinBasisVector.Ny => dstVector switch
        //    {
        //        LinBasisVector.Px => LinFloat64Quaternion.Create(sqrt2Inv, 0, 0, sqrt2Inv),
        //        LinBasisVector.Py => LinFloat64Quaternion.Create(0, 1, 0, 0),
        //        LinBasisVector.Pz => LinFloat64Quaternion.Create(sqrt2Inv, -sqrt2Inv, 0, 0),
        //        LinBasisVector.Nx => LinFloat64Quaternion.Create(sqrt2Inv, 0, 0, -sqrt2Inv),
        //        LinBasisVector.Ny => LinFloat64Quaternion.Identity,
        //        _ => LinFloat64Quaternion.Create(sqrt2Inv, sqrt2Inv, 0, 0),
        //    },

        //    _ => dstVector switch
        //    {
        //        LinBasisVector.Px => LinFloat64Quaternion.Create(sqrt2Inv, 0, -sqrt2Inv, 0),
        //        LinBasisVector.Py => LinFloat64Quaternion.Create(sqrt2Inv, sqrt2Inv, 0, 0),
        //        LinBasisVector.Pz => LinFloat64Quaternion.Create(0, 0, 1, 0),
        //        LinBasisVector.Nx => LinFloat64Quaternion.Create(sqrt2Inv, 0, sqrt2Inv, 0),
        //        LinBasisVector.Ny => LinFloat64Quaternion.Create(sqrt2Inv, -sqrt2Inv, 0, 0),
        //        _ => LinFloat64Quaternion.Identity,
        //    },
        //};
    }

    /// <summary>
    /// Create a rotation quaternion given a vector and its rotated version
    /// </summary>
    /// <param name="dstVector">The dst vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Quaternion VectorToVectorRotationQuaternion(ILinFloat64Vector3D dstVector, double tolerance = Float64Utils.DefaultTolerance)
    {
        var angleCos = GetAngleCos(dstVector);

        if (angleCos.IsNearOne(tolerance))
            return LinFloat64Quaternion.Identity;

        if (angleCos.IsNearMinusOne(tolerance))
            // Opposite vectors: a half turn about any axis normal to this vector
            // (was Angle0, i.e. the identity, which left the vector unrotated)
            return LinFloat64Quaternion.CreateFromAxisAngle(
                GetUnitNormal3D(),
                LinFloat64PolarAngle.Angle180
            );

        return LinFloat64Quaternion.CreateFromAxisAngle(
            VectorUnitCross(dstVector),
            angleCos.CosToPolarAngle()
        );

        //var (u, a) =
        //    axis.CreateAxisToVectorRotationAxisAngle(unitVector);

        //return u.CreateQuaternion(a);

        ////This gives a correct quaternion but not the simplest one (the one with the smallest angle)
        ////var (nearestAxis, q2) =
        ////    unitVector.CreateNearestAxisToVectorRotationQuaternion();

        ////var q1 =
        ////    axis.CreateAxisToAxisRotationQuaternion(nearestAxis);

        ////return Tuple4D.ConcatenateText(q1, q2);
    }

    /// <summary>
    /// Creates a basis vector directional scaling 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64DirectionalScalingLinearMap3D CreateDirectionalScaling3D(double scalingFactor)
    {
        if (scalingFactor.IsZero())
            throw new ArgumentException(nameof(scalingFactor));

        // An identity map
        if (scalingFactor.IsNearOne())
            return LinFloat64IdentityLinearMap3D.Instance;

        // A hyper plane reflection using a normal basis vector
        if (scalingFactor.IsNearMinusOne())
            return LinFloat64HyperPlaneAxisReflection3D.Create(Index);

        // A general directional scaling using a basis vector
        return LinFloat64AxisDirectionalScaling3D.Create(scalingFactor, this);
    }


    /// <summary>
    /// Creates a basis vector directional scaling 4-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64DirectionalScalingLinearMap4D CreateDirectionalScaling4D(double scalingFactor)
    {
        if (scalingFactor.IsZero())
            throw new ArgumentException(nameof(scalingFactor));

        // An identity map
        if (scalingFactor.IsNearOne())
            return LinFloat64IdentityLinearMap4D.Instance;

        // A hyper plane reflection using a normal basis vector
        if (scalingFactor.IsNearMinusOne())
            return LinFloat64HyperPlaneAxisReflection4D.Create(Index);

        // A general directional scaling using a basis vector
        return LinFloat64AxisDirectionalScaling4D.Create(scalingFactor, this);
    }

    /// <summary>
    /// Creates a basis vector directional scaling.
    /// </summary>
    /// <param name="dimensions">The dimensions.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64DirectionalScalingLinearMap CreateDirectionalScaling(int dimensions, double scalingFactor)
    {
        if (scalingFactor.IsZero())
            throw new ArgumentException(nameof(scalingFactor));

        // An identity map
        if (scalingFactor.IsNearOne())
            return LinFloat64IdentityLinearMap.Create(dimensions);

        // A hyper plane reflection using a normal basis vector
        if (scalingFactor.IsNearMinusOne())
            return LinFloat64HyperPlaneAxisReflection.Create(dimensions, this);

        // A general directional scaling using a basis vector
        return LinFloat64AxisDirectionalScaling.Create(scalingFactor, dimensions, this);
    }

    /// <summary>
    /// Gets the normal.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector GetNormal(int vSpaceDimensions)
    {
        return NextBasisVector(vSpaceDimensions);
    }
    
    /// <summary>
    /// Gets the normal 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector GetNormal3D()
    {
        return NextBasisVector3D();
    }

    /// <summary>
    /// Gets the unit normal.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector GetUnitNormal(int vSpaceDimensions)
    {
        return NextBasisVector(vSpaceDimensions);
    }
    
    /// <summary>
    /// Gets the unit normal 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector GetUnitNormal3D()
    {
        return NextBasisVector3D();
    }

    /// <summary>
    /// Gets the normal pair 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<LinBasisVector> GetNormalPair3D()
    {
        var e1 = NextBasisVector3D();
        var e2 = e1.NextBasisVector3D();

        return new Pair<LinBasisVector>(e1, e2);
    }

    /// <summary>
    /// Gets the unit normal pair 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<LinBasisVector> GetUnitNormalPair3D()
    {
        return GetNormalPair3D();
    }
    
    /// <summary>
    /// Computes the next basis vector.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector NextBasisVector(int vSpaceDimensions)
    {
        if (Index >= vSpaceDimensions)
            throw new InvalidOperationException();

        return new LinBasisVector(
            (Index + 1) % vSpaceDimensions, 
            IsNegative
        );
    }
    
    /// <summary>
    /// Computes the next basis vector 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector NextBasisVector2D()
    {
        if (this == Px) return Py;
        if (this == Py) return Px;
        
        if (this == Nx) return Ny;
        if (this == Ny) return Nx;

        throw new InvalidOperationException();
    }

    /// <summary>
    /// Computes the next basis vector 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector NextBasisVector3D()
    {
        if (this == Px) return Py;
        if (this == Py) return Pz;
        if (this == Pz) return Px;
        if (this == Nx) return Ny;
        if (this == Ny) return Nz;
        if (this == Nz) return Nx;

        throw new InvalidOperationException();
    }

    /// <summary>
    /// Computes the prev basis vector 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector PrevBasisVector3D()
    {
        if (this == Px) return Pz;
        if (this == Py) return Px;
        if (this == Pz) return Py;
        if (this == Nx) return Nz;
        if (this == Ny) return Nx;
        if (this == Nz) return Ny;

        throw new InvalidOperationException();
    }

    /// <summary>
    /// Gets the x.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar GetX()
    {
        if (this == Px) return Float64Scalar.One;
        if (this == Nx) return Float64Scalar.NegativeOne;

        return Float64Scalar.Zero;
    }

    /// <summary>
    /// Gets the y.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar GetY()
    {
        if (this == Py) return Float64Scalar.One;
        if (this == Ny) return Float64Scalar.NegativeOne;

        return Float64Scalar.Zero;
    }

    /// <summary>
    /// Gets the z.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar GetZ()
    {
        if (this == Pz) return Float64Scalar.One;
        if (this == Nz) return Float64Scalar.NegativeOne;

        return Float64Scalar.Zero;
    }

    /// <summary>
    /// Gets the w.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar GetW()
    {
        if (this == Pw) return Float64Scalar.One;
        if (this == Nw) return Float64Scalar.NegativeOne;

        return Float64Scalar.Zero;
    }

    /// <summary>
    /// Gets the component.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar GetComponent(LinBasisVector axis)
    {
        if (axis.Index != Index)
            return Float64Scalar.Zero;

        return axis.Sign == Sign
            ? Float64Scalar.One
            : Float64Scalar.MinusOne;
    }

    /// <summary>
    /// Computes the direction to unit normal 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D DirectionToUnitNormal3D()
    {
        if (this == Px) return LinFloat64Bivector3D.E32;
        if (this == Nx) return LinFloat64Bivector3D.E23;
        if (this == Py) return LinFloat64Bivector3D.E13;
        if (this == Ny) return LinFloat64Bivector3D.E31;
        if (this == Pz) return LinFloat64Bivector3D.E21;
        if (this == Nz) return LinFloat64Bivector3D.E12;

        throw new InvalidOperationException();
    }

    /// <summary>
    /// Computes the direction to unit normal 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D DirectionToUnitNormal3D(Float64Scalar scalingFactor)
    {
        if (this == Px) return LinFloat64Bivector3D.E32 * scalingFactor;
        if (this == Nx) return LinFloat64Bivector3D.E23 * scalingFactor;
        if (this == Py) return LinFloat64Bivector3D.E13 * scalingFactor;
        if (this == Ny) return LinFloat64Bivector3D.E31 * scalingFactor;
        if (this == Pz) return LinFloat64Bivector3D.E21 * scalingFactor;
        if (this == Nz) return LinFloat64Bivector3D.E12 * scalingFactor;

        throw new InvalidOperationException();
    }

    /// <summary>
    /// Computes the normal to unit direction 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D NormalToUnitDirection3D()
    {
        if (this == Px) return LinFloat64Bivector3D.E23;
        if (this == Nx) return LinFloat64Bivector3D.E32;
        if (this == Py) return LinFloat64Bivector3D.E31;
        if (this == Ny) return LinFloat64Bivector3D.E13;
        if (this == Pz) return LinFloat64Bivector3D.E12;
        if (this == Nz) return LinFloat64Bivector3D.E21;

        throw new InvalidOperationException();
    }

    /// <summary>
    /// Computes the normal to unit direction 3-D.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Bivector3D NormalToUnitDirection3D(Float64Scalar scalingFactor)
    {
        if (this == Px) return LinFloat64Bivector3D.E23 * scalingFactor;
        if (this == Nx) return LinFloat64Bivector3D.E32 * scalingFactor;
        if (this == Py) return LinFloat64Bivector3D.E31 * scalingFactor;
        if (this == Ny) return LinFloat64Bivector3D.E13 * scalingFactor;
        if (this == Pz) return LinFloat64Bivector3D.E12 * scalingFactor;
        if (this == Nz) return LinFloat64Bivector3D.E21 * scalingFactor;

        throw new InvalidOperationException();
    }

    /// <summary>
    /// Gets the axis pair 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVectorPair3D GetAxisPair3D()
    {
        if (this == Px) return LinBasisVectorPair3D.PyPz;
        if (this == Nx) return LinBasisVectorPair3D.PzPy;
        if (this == Py) return LinBasisVectorPair3D.PzPx;
        if (this == Ny) return LinBasisVectorPair3D.PxPz;
        if (this == Pz) return LinBasisVectorPair3D.PxPy;
        if (this == Nz) return LinBasisVectorPair3D.PyPx;

        throw new InvalidOperationException();
    }

    /// <summary>
    /// Determines whether this object is x axis.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsXAxis()
    {
        return this == Px || this == Nx;
    }

    /// <summary>
    /// Determines whether this object is y axis.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsYAxis()
    {
        return this == Py || this == Ny;
    }

    /// <summary>
    /// Determines whether this object is z axis.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZAxis()
    {
        return this == Pz || this == Nz;
    }
    
    /// <summary>
    /// Determines whether this object is w axis.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsWAxis()
    {
        return this == Pw || this == Nw;
    }

    /// <summary>
    /// The Euclidean dot product between the given vectors
    /// </summary>
    /// <param name="v2">The v 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar VectorESp(ITriplet<double> v2)
    {
        if (this == Px) return v2.Item1;
        if (this == Nx) return -v2.Item1;

        if (this == Py) return v2.Item2;
        if (this == Ny) return -v2.Item2;

        if (this == Pz) return v2.Item3;
        if (this == Nz) return -v2.Item3;

        return Float64Scalar.Zero;
    }

    /// <summary>
    /// The Euclidean cross product between the given vectors
    /// </summary>
    /// <param name="v2">The v 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D VectorCross(ITriplet<double> v2)
    {
        if (this == Px) return LinFloat64Vector3D.Create(0, -v2.Item3, v2.Item2);
        if (this == Nx) return LinFloat64Vector3D.Create(0, v2.Item3, -v2.Item2);

        if (this == Py) return LinFloat64Vector3D.Create(v2.Item3, 0, -v2.Item1);
        if (this == Ny) return LinFloat64Vector3D.Create(-v2.Item3, 0, v2.Item1);

        if (this == Pz) return LinFloat64Vector3D.Create(-v2.Item2, v2.Item1, 0);
        if (this == Nz) return LinFloat64Vector3D.Create(v2.Item2, -v2.Item1, 0);

        throw new InvalidOperationException();
    }

    /// <summary>
    /// Returns the Euclidean cross product between the given vectors as a unit vector
    /// </summary>
    /// <param name="v2">The v 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D VectorUnitCross(ITriplet<double> v2)
    {
        return VectorCross(v2).ToUnitLinVector3D();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return $"({Sign})<{Index}>";
    }
}
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Basis;

/// <summary>
/// This represents a signed basis blade of arbitrary grade for an extended GA
/// </summary>
public sealed record XGaSignedBasisBlade :
    IXGaSignedBasisBlade
{
    private readonly XGaBasisBlade _basisBlade;

    /// <summary>
    /// Represents an equality comparer.
    /// </summary>
    public sealed class EqualityComparer : 
        IEqualityComparer<XGaSignedBasisBlade>
    {
        /// <summary>
        /// Gets the shared singleton instance.
        /// </summary>
        public static EqualityComparer Instance { get; }
            = new EqualityComparer();


        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private EqualityComparer()
        {
        }


        /// <summary>
        /// Determines whether this object equals the given object.
        /// </summary>
        /// <param name="x">The x.</param>
        /// <param name="y">The y.</param>
        /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool Equals(XGaSignedBasisBlade? x, XGaSignedBasisBlade? y)
        {
            if (ReferenceEquals(x, null) || ReferenceEquals(y, null))
                return false;

            if (ReferenceEquals(x, y))
                return true;

            return x.Sign.Equals(y.Sign) && x.Id.Equals(y.Id);
        }

        /// <summary>
        /// Computes a hash code for this object.
        /// </summary>
        /// <param name="obj">The object to compare with.</param>
        /// <returns>The hash code.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public int GetHashCode(XGaSignedBasisBlade obj)
        {
            return HashCode.Combine(obj.Sign, obj.Id);
            //return obj.Sign.Value ^ obj.Id.GetHashCode();
        }
    }


    /// <summary>
    /// Returns the operand unchanged.
    /// </summary>
    /// <param name="b1">The first b.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaSignedBasisBlade operator +(XGaSignedBasisBlade b1)
    {
        return b1;
    }

    /// <summary>
    /// Negates the operand.
    /// </summary>
    /// <param name="b1">The first b.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaSignedBasisBlade operator -(XGaSignedBasisBlade b1)
    {
        return new XGaSignedBasisBlade(b1.GetBasisBlade(), -b1.Sign);
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="b1">The first b.</param>
    /// <param name="s2">The second s.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaSignedBasisBlade operator *(XGaSignedBasisBlade b1, IntegerSign s2)
    {
        return new XGaSignedBasisBlade(b1.GetBasisBlade(), b1.Sign * s2);
    }
    
    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first s.</param>
    /// <param name="b2">The second b.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaSignedBasisBlade operator *(IntegerSign s1, XGaSignedBasisBlade b2)
    {
        return new XGaSignedBasisBlade(b2.GetBasisBlade(), s1 * b2.Sign);
    }


    /// <summary>
    /// Gets the sign.
    /// </summary>
    public IntegerSign Sign { get; }

    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric 
        => _basisBlade.Metric;

    /// <summary>
    /// Gets the id (index set of basis vectors) of the basis blade.
    /// </summary>
    public IndexSet Id 
        => _basisBlade.Id;

    /// <summary>
    /// Gets a value indicating whether this object is negative.
    /// </summary>
    public bool IsNegative
        => Sign.IsNegative;

    /// <summary>
    /// Gets a value indicating whether this object is exactly zero (has no stored terms).
    /// </summary>
    public bool IsZero
        => Sign.IsZero;

    /// <summary>
    /// Gets a value indicating whether this object is positive.
    /// </summary>
    public bool IsPositive
        => Sign.IsPositive;

    /// <summary>
    /// Gets a value indicating whether this object is non negative.
    /// </summary>
    public bool IsNonNegative 
        => Sign.IsNotNegative;

    /// <summary>
    /// Gets a value indicating whether this object is non zero.
    /// </summary>
    public bool IsNonZero
        => Sign.IsNotZero;

    /// <summary>
    /// Gets a value indicating whether this object is non positive.
    /// </summary>
    public bool IsNonPositive 
        => Sign.IsNotPositive;

    /// <summary>
    /// Gets a value indicating whether this object is scalar.
    /// </summary>
    public bool IsScalar 
        => _basisBlade.IsScalar;

    /// <summary>
    /// Gets a value indicating whether this object is vector.
    /// </summary>
    public bool IsVector 
        => _basisBlade.IsVector;

    /// <summary>
    /// Gets a value indicating whether this object is bivector.
    /// </summary>
    public bool IsBivector 
        => _basisBlade.IsBivector;

    /// <summary>
    /// Gets the dimension of the smallest base vector space containing all basis vectors used by this object.
    /// </summary>
    public int VSpaceDimensions
        => _basisBlade.VSpaceDimensions;

    /// <summary>
    /// Gets the grade of this element.
    /// </summary>
    public int Grade
        => _basisBlade.Grade;

    /// <summary>
    /// Gets the k-vector space dimensions.
    /// </summary>
    public ulong KvSpaceDimensions
        => _basisBlade.KvSpaceDimensions;


    /// <summary>
    /// Initializes a new instance of the <c>XGaSignedBasisBlade</c> type.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade(XGaBasisBlade basisBlade, IntegerSign sign)
    {
        _basisBlade = basisBlade;
        Sign = sign;
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaSignedBasisBlade</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade(XGaMetric metric, IndexSet basisBladeId, IntegerSign sign)
    {
        _basisBlade = new XGaBasisBlade(metric, basisBladeId);
        Sign = sign;
    }
    
    
    /// <summary>
    /// Computes the deconstruct.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Deconstruct(out XGaBasisBlade basisBlade, out IntegerSign sign)
    {
        basisBlade = GetBasisBlade();
        sign = Sign;
    }

    
    /// <summary>
    /// Gets the basis blade.
    /// </summary>
    /// <returns>The basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade GetBasisBlade()
    {
        return _basisBlade;
    }

    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return true;
    }

    /// <summary>
    /// Shifts the indices.
    /// </summary>
    /// <param name="offset">The offset.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ShiftIndices(int offset)
    {
        if (IsScalar || offset == 0) return this;

        return new XGaSignedBasisBlade(
            Metric,
            Id.ShiftIndices(offset),
            Sign
        );
    }

    /// <summary>
    /// Computes the negative of this element.
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Negative()
    {
        return Sign.Value switch
        {
            0 => this,
            > 0 => new XGaSignedBasisBlade(_basisBlade, IntegerSign.Negative),
            _ => _basisBlade
        };
    }

    /// <summary>
    /// Computes the reverse of this element (the order of the basis vectors in every basis blade is reversed: grade k is multiplied by (-1)^(k(k-1)/2)).
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Reverse()
    {
        return _basisBlade.Reverse().Times(Sign);
    }

    /// <summary>
    /// Computes the grade involution of this element (grade k is multiplied by (-1)^k).
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade GradeInvolution()
    {
        return _basisBlade.GradeInvolution().Times(Sign);
    }

    /// <summary>
    /// Computes the Clifford conjugate of this element, the composition of the reverse and the grade involution.
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade CliffordConjugate()
    {
        return _basisBlade.CliffordConjugate().Times(Sign);
    }

    /// <summary>
    /// Computes the Euclidean conjugate.
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EConjugate()
    {
        return _basisBlade.EConjugate().Times(Sign);
    }

    /// <summary>
    /// Computes the conjugate.
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Conjugate()
    {
        return _basisBlade.Conjugate().Times(Sign);
    }
    
    /// <summary>
    /// Multiplies this element by a scalar.
    /// </summary>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Times(IntegerSign sign)
    {
        return (Sign * sign).Value switch
        {
            0 => new XGaSignedBasisBlade(_basisBlade, IntegerSign.Zero),
            < 0 => new XGaSignedBasisBlade(_basisBlade, IntegerSign.Negative),
            _ => _basisBlade
        };
    }

    
    /// <summary>
    /// Computes the Euclidean geometric product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EGp(IndexSet basisBlade)
    {
        return _basisBlade.EGp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the outer (wedge) product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The outer (wedge) product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Op(IndexSet basisBlade)
    {
        return _basisBlade.Op(basisBlade).Times(Sign);
    }
    
    /// <summary>
    /// Computes the Euclidean scalar product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean scalar product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ESp(IndexSet basisBlade)
    {
        return _basisBlade.ESp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the Euclidean left contraction of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean left contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ELcp(IndexSet basisBlade)
    {
        return _basisBlade.ELcp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the Euclidean right contraction of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean right contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ERcp(IndexSet basisBlade)
    {
        return _basisBlade.ERcp(basisBlade).Times(Sign);
    }
    
    /// <summary>
    /// Computes the Euclidean fat-dot product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean fat-dot product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EFdp(IndexSet basisBlade)
    {
        return _basisBlade.EFdp(basisBlade).Times(Sign);
    }
    
    /// <summary>
    /// Computes the Euclidean Hestenes inner product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean Hestenes inner product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EHip(IndexSet basisBlade)
    {
        return _basisBlade.EHip(basisBlade).Times(Sign);
    }
    
    /// <summary>
    /// Computes the Euclidean anti-commutator product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean anti-commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EAcp(IndexSet basisBlade)
    {
        return _basisBlade.EAcp(basisBlade).Times(Sign);
    }
    
    /// <summary>
    /// Computes the Euclidean commutator product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ECp(IndexSet basisBlade)
    {
        return _basisBlade.ECp(basisBlade).Times(Sign);
    }
    

    /// <summary>
    /// Computes the Euclidean geometric product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EGp(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.EGp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the outer (wedge) product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The outer (wedge) product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Op(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.Op(basisBlade).Times(Sign);
    }
    
    /// <summary>
    /// Computes the Euclidean scalar product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean scalar product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ESp(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.ESp(basisBlade.Id).Times(Sign);
    }

    /// <summary>
    /// Computes the Euclidean left contraction of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean left contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ELcp(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.ELcp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the Euclidean right contraction of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean right contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ERcp(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.ERcp(basisBlade).Times(Sign);
    }
    
    /// <summary>
    /// Computes the Euclidean fat-dot product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean fat-dot product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EFdp(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.EFdp(basisBlade).Times(Sign);
    }
    
    /// <summary>
    /// Computes the Euclidean Hestenes inner product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean Hestenes inner product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EHip(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.EHip(basisBlade).Times(Sign);
    }
    
    /// <summary>
    /// Computes the Euclidean anti-commutator product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean anti-commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EAcp(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.EAcp(basisBlade.Id).Times(Sign);
    }
    
    /// <summary>
    /// Computes the Euclidean commutator product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ECp(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.ECp(basisBlade.Id).Times(Sign);
    }
    

    /// <summary>
    /// Computes the geometric product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Gp(IndexSet basisBlade)
    {
        return _basisBlade.Gp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the scalar product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The scalar product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Sp(IndexSet basisBlade)
    {
        return _basisBlade.Sp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the left contraction of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The left contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Lcp(IndexSet basisBlade)
    {
        return _basisBlade.Lcp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the right contraction of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The right contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Rcp(IndexSet basisBlade)
    {
        return _basisBlade.Rcp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the fat-dot product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The fat-dot product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Fdp(IndexSet basisBlade)
    {
        return _basisBlade.Fdp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the Hestenes inner product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Hestenes inner product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Hip(IndexSet basisBlade)
    {
        return _basisBlade.Hip(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the anti-commutator product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The anti-commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Acp(IndexSet basisBlade)
    {
        return _basisBlade.Acp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the commutator product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Cp(IndexSet basisBlade)
    {
        return _basisBlade.Cp(basisBlade).Times(Sign);
    }


    /// <summary>
    /// Computes the geometric product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Gp(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.Gp(basisBlade).Times(Sign * basisBlade.Sign);
    }

    /// <summary>
    /// Computes the scalar product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The scalar product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Sp(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.Sp(basisBlade).Times(Sign * basisBlade.Sign);
    }

    /// <summary>
    /// Computes the left contraction of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The left contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Lcp(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.Lcp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the right contraction of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The right contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Rcp(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.Rcp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the fat-dot product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The fat-dot product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Fdp(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.Fdp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the Hestenes inner product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Hestenes inner product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Hip(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.Hip(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the anti-commutator product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The anti-commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Acp(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.Acp(basisBlade).Times(Sign);
    }

    /// <summary>
    /// Computes the commutator product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Cp(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.Cp(basisBlade).Times(Sign);
    }


    /// <summary>
    /// Computes the signature (product of the basis vector squares: +1, -1 or 0) of the given basis vector or basis blade.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign Signature()
    {
        return Sign.IsZero 
            ? IntegerSign.Zero 
            : _basisBlade.Signature();
    }

    /// <summary>
    /// Computes the negative sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign NegativeSign()
    {
        return -Sign;
    }

    /// <summary>
    /// Computes the reverse of the sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ReverseSign()
    {
        return _basisBlade.ReverseSign() * Sign;
    }

    /// <summary>
    /// Computes the grade involution sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign GradeInvolutionSign()
    {
        return _basisBlade.GradeInvolutionSign() * Sign;
    }

    /// <summary>
    /// Computes the clifford conjugate sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign CliffordConjugateSign()
    {
        return _basisBlade.CliffordConjugateSign() * Sign;
    }

    /// <summary>
    /// Computes the Euclidean conjugate sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EConjugateSign()
    {
        return _basisBlade.EConjugateSign() * Sign;
    }

    /// <summary>
    /// Computes the conjugate sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ConjugateSign()
    {
        return _basisBlade.ConjugateSign() * Sign;
    }

    /// <summary>
    /// Computes the times sign.
    /// </summary>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign TimesSign(IntegerSign sign)
    {
        return Sign * sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean geometric product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EGpSign(IndexSet basisBlade)
    {
        return _basisBlade.EGpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean geometric product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EGpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.EGpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the geometric product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign GpSign(IndexSet basisBlade)
    {
        return _basisBlade.GpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the geometric product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign GpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.GpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the outer (wedge) product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign OpSign(IndexSet basisBlade)
    {
        return _basisBlade.OpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the outer (wedge) product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign OpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.OpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean scalar product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ESpSign(IndexSet basisBlade)
    {
        return _basisBlade.ESpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean scalar product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ESpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.ESpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the scalar product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign SpSign(IndexSet basisBlade)
    {
        return _basisBlade.SpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the scalar product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign SpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.SpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean left contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ELcpSign(IndexSet basisBlade)
    {
        return _basisBlade.ELcpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean left contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ELcpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.ELcpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the left contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign LcpSign(IndexSet basisBlade)
    {
        return _basisBlade.LcpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the left contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign LcpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.LcpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean right contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ERcpSign(IndexSet basisBlade)
    {
        return _basisBlade.ERcpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean right contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ERcpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.ERcpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the right contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign RcpSign(IndexSet basisBlade)
    {
        return _basisBlade.RcpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the right contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign RcpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.RcpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean fat-dot product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EFdpSign(IndexSet basisBlade)
    {
        return _basisBlade.EFdpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean fat-dot product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EFdpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.EFdpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the fat-dot product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign FdpSign(IndexSet basisBlade)
    {
        return _basisBlade.FdpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the fat-dot product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign FdpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.FdpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EHipSign(IndexSet basisBlade)
    {
        return _basisBlade.EHipSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EHipSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.EHipSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign HipSign(IndexSet basisBlade)
    {
        return _basisBlade.HipSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign HipSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.HipSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EAcpSign(IndexSet basisBlade)
    {
        return _basisBlade.EAcpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EAcpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.EAcpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign AcpSign(IndexSet basisBlade)
    {
        return _basisBlade.AcpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign AcpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.AcpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ECpSign(IndexSet basisBlade)
    {
        return _basisBlade.ECpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ECpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.ECpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign CpSign(IndexSet basisBlade)
    {
        return _basisBlade.CpSign(basisBlade) * Sign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign CpSign(IXGaSignedBasisBlade basisBlade)
    {
        return _basisBlade.CpSign(basisBlade) * Sign;
    }

    
    /// <summary>
    /// Converts this object to a k-vector.
    /// </summary>
    /// <returns>The k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector ToKVector()
    {
        var processor = (XGaFloat64Processor)Metric;

        return processor.KVectorTerm(
            Id,
            Sign.ToFloat64()
        );
    }


    /// <summary>
    /// Determines whether this object equals the given object.
    /// </summary>
    /// <param name="other">The object to compare with.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Equals(XGaSignedBasisBlade? other)
    {
        if (ReferenceEquals(other, null)) return false;
        if (ReferenceEquals(other, this)) return true;

        return Sign.Equals(other.Sign) && Id.Equals(other.Id);
    }

    /// <summary>
    /// Determines whether this object equals the given object.
    /// </summary>
    /// <param name="other">The object to compare with.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Equals(IXGaSignedBasisBlade? other)
    {
        if (ReferenceEquals(other, null)) return false;
        if (ReferenceEquals(other, this)) return true;

        return Sign.Equals(other.Sign) && Id.Equals(other.Id);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override int GetHashCode()
    {
        return HashCode.Combine(Sign, Id);
        //return Sign.Value ^ Id.GetHashCode();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return $"({Sign}){_basisBlade}";
    }
}
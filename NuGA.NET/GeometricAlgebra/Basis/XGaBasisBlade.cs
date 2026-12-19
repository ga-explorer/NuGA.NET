using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Text;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Basis;

/// <summary>
/// This represents a basis blade of arbitrary grade for an extended GA
/// </summary>
public readonly record struct XGaBasisBlade : 
    IXGaSignedBasisBlade
{
    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric { get; }

    /// <summary>
    /// Gets the id (index set of basis vectors) of the basis blade.
    /// </summary>
    public IndexSet Id { get; }

    /// <summary>
    /// Gets the sign.
    /// </summary>
    public IntegerSign Sign 
        => IntegerSign.Positive;

    /// <summary>
    /// Gets the basis blade.
    /// </summary>
    /// <returns>The basis blade.</returns>
    public XGaBasisBlade GetBasisBlade() => this;

    /// <summary>
    /// Gets a value indicating whether this object is negative.
    /// </summary>
    public bool IsNegative 
        => false;

    /// <summary>
    /// Gets a value indicating whether this object is exactly zero (has no stored terms).
    /// </summary>
    public bool IsZero 
        => false;

    /// <summary>
    /// Gets a value indicating whether this object is positive.
    /// </summary>
    public bool IsPositive 
        => true;

    /// <summary>
    /// Gets a value indicating whether this object is non negative.
    /// </summary>
    public bool IsNonNegative 
        => true;

    /// <summary>
    /// Gets a value indicating whether this object is non zero.
    /// </summary>
    public bool IsNonZero 
        => true;

    /// <summary>
    /// Gets a value indicating whether this object is non positive.
    /// </summary>
    public bool IsNonPositive 
        => false;

    /// <summary>
    /// Gets a value indicating whether this object is scalar.
    /// </summary>
    public bool IsScalar 
        => Id.IsEmptySet;

    /// <summary>
    /// Gets a value indicating whether this object is vector.
    /// </summary>
    public bool IsVector 
        => Id.IsUnitSet;

    /// <summary>
    /// Gets a value indicating whether this object is bivector.
    /// </summary>
    public bool IsBivector 
        => Id.IsPairSet;

    /// <summary>
    /// Gets the dimension of the smallest base vector space containing all basis vectors used by this object.
    /// </summary>
    public int VSpaceDimensions 
        => Id.IsEmptySet 
            ? 0 
            : Id.VSpaceDimensions();

    /// <summary>
    /// Gets the grade of this element.
    /// </summary>
    public int Grade 
        => Id.Grade();

    /// <summary>
    /// Gets the k-vector space dimensions.
    /// </summary>
    public ulong KvSpaceDimensions 
        => Id.KvSpaceDimensions();


    /// <summary>
    /// Initializes a new instance of the <c>XGaBasisBlade</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaBasisBlade(XGaMetric metric, IndexSet basisBladeId)
    {
        Metric = metric;
        Id = basisBladeId;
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
    /// Determines whether this object is k-vector.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsKVector(int grade)
    {
        return Id.Count == grade;
    }

    
    /// <summary>
    /// Converts this object to a zero basis blade.
    /// </summary>
    /// <returns>The zero basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade ToZeroBasisBlade()
    {
        return new XGaSignedBasisBlade(this, IntegerSign.Zero);
    }

    /// <summary>
    /// Converts this object to a positive basis blade.
    /// </summary>
    /// <returns>The positive basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade ToPositiveBasisBlade()
    {
        return new XGaSignedBasisBlade(this, IntegerSign.Positive);
    }

    /// <summary>
    /// Converts this object to a negative basis blade.
    /// </summary>
    /// <returns>The negative basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade ToNegativeBasisBlade()
    {
        return new XGaSignedBasisBlade(this, IntegerSign.Negative);
    }

    /// <summary>
    /// Converts this object to a signed basis blade.
    /// </summary>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    /// <returns>The signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade ToSignedBasisBlade(IntegerSign sign)
    {
        return new XGaSignedBasisBlade(this, sign);
    }


    /// <summary>
    /// Computes the signature (product of the basis vector squares: +1, -1 or 0) of the given basis vector or basis blade.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign Signature()
    {
        return Metric.Signature(Id);
    }

    /// <summary>
    /// Computes the negative sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign NegativeSign()
    {
        return IntegerSign.Negative;
    }

    /// <summary>
    /// Shifts the indices.
    /// </summary>
    /// <param name="offset">The offset.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    public IXGaSignedBasisBlade ShiftIndices(int offset)
    {
        if (IsScalar || offset == 0) return this;

        return new XGaBasisBlade(
            Metric, 
            Id.ShiftIndices(offset)
        );
    }

    /// <summary>
    /// Computes the negative of this element.
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Negative()
    {
        return new XGaSignedBasisBlade(this, IntegerSign.Negative);
    }

    /// <summary>
    /// Multiplies this element by a scalar.
    /// </summary>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Times(IntegerSign sign)
    {
        return sign.Value switch
        {
            > 0 => this,
            < 0 => new XGaSignedBasisBlade(this, IntegerSign.Negative),
            _ => new XGaSignedBasisBlade(this, IntegerSign.Zero)
        };
    }

    /// <summary>
    /// Computes the reverse of this element (the order of the basis vectors in every basis blade is reversed: grade k is multiplied by (-1)^(k(k-1)/2)).
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Reverse()
    {
        return Grade.ReverseIsNegativeOfGrade() 
            ? Negative()
            : this;
    }

    /// <summary>
    /// Computes the reverse of the sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ReverseSign()
    {
        return Grade.ReverseIsNegativeOfGrade()
            ? IntegerSign.Negative
            : IntegerSign.Positive;
    }

    /// <summary>
    /// Computes the grade involution of this element (grade k is multiplied by (-1)^k).
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade GradeInvolution()
    {
        return Grade.GradeInvolutionIsNegativeOfGrade()
            ? Negative()
            : this;
    }

    /// <summary>
    /// Computes the grade involution sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign GradeInvolutionSign()
    {
        return Grade.GradeInvolutionIsNegativeOfGrade()
            ? IntegerSign.Negative
            : IntegerSign.Positive;
    }

    /// <summary>
    /// Computes the Clifford conjugate of this element, the composition of the reverse and the grade involution.
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade CliffordConjugate()
    {
        return Grade.CliffordConjugateIsNegativeOfGrade()
            ? Negative()
            : this;
    }

    /// <summary>
    /// Computes the clifford conjugate sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign CliffordConjugateSign()
    {
        return Grade.CliffordConjugateIsNegativeOfGrade()
            ? IntegerSign.Negative
            : IntegerSign.Positive;
    }
    
    /// <summary>
    /// Computes the Euclidean conjugate.
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EConjugate()
    {
        return Reverse();
    }

    /// <summary>
    /// Computes the Euclidean conjugate sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EConjugateSign()
    {
        return ReverseSign();
    }

    /// <summary>
    /// Computes the conjugate.
    /// </summary>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Conjugate()
    {
        return Metric.IsEuclidean 
            ? Reverse() 
            : Reverse().Times(Signature());
    }
    
    /// <summary>
    /// Computes the conjugate sign.
    /// </summary>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ConjugateSign()
    {
        return Metric.IsEuclidean 
            ? ReverseSign() 
            : ReverseSign() * Signature();
    }

    /// <summary>
    /// Computes the times sign.
    /// </summary>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign TimesSign(IntegerSign sign)
    {
        return sign;
    }


    /// <summary>
    /// Computes the Euclidean geometric product of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The Euclidean geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EGp(IndexSet id2)
    {
        var (isNegative, id) = 
            Id.EGpIsNegativeId(id2);

        var basisBlade = new XGaBasisBlade(Metric, id);

        return isNegative
            ? basisBlade.Negative()
            : basisBlade;
    }
    
    /// <summary>
    /// Computes the Euclidean geometric product (is negative).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool EGpIsNegative(IndexSet id2)
    {
        return Id.EGpIsNegative(id2);
    }
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean geometric product of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EGpSign(IndexSet id2)
    {
        return Id.EGpSign(id2);
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean geometric product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EGpSign(IXGaSignedBasisBlade basisBlade)
    {
        return basisBlade.IsZero
            ? IntegerSign.Zero 
            : Id.EGpSign(basisBlade.Id, basisBlade.IsNegative);
    }


    /// <summary>
    /// Computes the outer (wedge) product of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The outer (wedge) product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Op(IndexSet id2)
    {
        return Id.OpIsNonZero(id2)
            ? EGp(id2)
            : Metric.ZeroBasisScalar;
    }
    
    /// <summary>
    /// Computes the Euclidean scalar product of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The Euclidean scalar product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ESp(IndexSet id2)
    {
        return Id.ESpIsNonZero(id2)
            ? EGp(id2)
            : Metric.ZeroBasisScalar;
    }
    
    /// <summary>
    /// Computes the Euclidean left contraction of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The Euclidean left contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ELcp(IndexSet id2)
    {
        return Id.ELcpIsNonZero(id2)
            ? EGp(id2)
            : Metric.ZeroBasisScalar;
    }
    
    /// <summary>
    /// Computes the Euclidean right contraction of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The Euclidean right contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ERcp(IndexSet id2)
    {
        return Id.ERcpIsNonZero(id2)
            ? EGp(id2)
            : Metric.ZeroBasisScalar;
    }
    
    /// <summary>
    /// Computes the Euclidean fat-dot product of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The Euclidean fat-dot product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EFdp(IndexSet id2)
    {
        return Id.EFdpIsNonZero(id2)
            ? EGp(id2)
            : Metric.ZeroBasisScalar;
    }
    
    /// <summary>
    /// Computes the Euclidean Hestenes inner product of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The Euclidean Hestenes inner product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EHip(IndexSet id2)
    {
        return Id.EHipIsNonZero(id2)
            ? EGp(id2)
            : Metric.ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the Euclidean anti-commutator product of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The Euclidean anti-commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EAcp(IndexSet id2)
    {
        return Id.EAcpIsNonZero(id2)
            ? EGp(id2)
            : Metric.ZeroBasisScalar;
    }
    
    /// <summary>
    /// Computes the Euclidean commutator product of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The Euclidean commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ECp(IndexSet id2)
    {
        return Id.ECpIsNonZero(id2)
            ? EGp(id2)
            : Metric.ZeroBasisScalar;
    }


    /// <summary>
    /// Computes the geometric product of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The geometric product.</returns>
    public IXGaSignedBasisBlade Gp(IndexSet id2)
    {
        if (Metric.IsEuclidean) 
            return EGp(id2);
        
        var meetBasisBladeSignature = 
            Metric.Signature(
                Id.SetIntersect(id2)
            );

        if (meetBasisBladeSignature.IsZero)
            return Metric.ZeroBasisScalar;

        var egpBasisBlade = EGp(id2);

        return meetBasisBladeSignature.IsPositive
            ? egpBasisBlade
            : egpBasisBlade.Negative();
    }
    
    /// <summary>
    /// Computes the scalar product of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The scalar product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Sp(IndexSet id2)
    {
        return Id.ESpIsNonZero(id2)
            ? Gp(id2)
            : Metric.ZeroBasisScalar;
    }
    
    /// <summary>
    /// Computes the left contraction of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The left contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Lcp(IndexSet id2)
    {
        return Id.ELcpIsNonZero(id2)
            ? Gp(id2)
            : Metric.ZeroBasisScalar;
    }
    
    /// <summary>
    /// Computes the right contraction of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The right contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Rcp(IndexSet id2)
    {
        return Id.ERcpIsNonZero(id2)
            ? Gp(id2)
            : Metric.ZeroBasisScalar;
    }
    
    /// <summary>
    /// Computes the fat-dot product of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The fat-dot product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Fdp(IndexSet id2)
    {
        return Id.EFdpIsNonZero(id2)
            ? Gp(id2)
            : Metric.ZeroBasisScalar;
    }
    
    /// <summary>
    /// Computes the Hestenes inner product of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The Hestenes inner product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Hip(IndexSet id2)
    {
        return Id.EHipIsNonZero(id2)
            ? Gp(id2)
            : Metric.ZeroBasisScalar;
    }
    
    /// <summary>
    /// Computes the anti-commutator product of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The anti-commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Acp(IndexSet id2)
    {
        return Id.EAcpIsNonZero(id2)
            ? Gp(id2)
            : Metric.ZeroBasisScalar;
    }
    
    /// <summary>
    /// Computes the commutator product of this element with <paramref name="id2"/> (this is the left operand).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Cp(IndexSet id2)
    {
        return Id.ECpIsNonZero(id2)
            ? Gp(id2)
            : Metric.ZeroBasisScalar;
    }
    

    /// <summary>
    /// Computes the Euclidean geometric product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EGp(IXGaSignedBasisBlade basisBlade)
    {
        return EGp(basisBlade.Id).Times(basisBlade.Sign);
    }
    
    /// <summary>
    /// Computes the Euclidean scalar product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean scalar product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ESp(IXGaSignedBasisBlade basisBlade)
    {
        return ESp(basisBlade.Id).Times(basisBlade.Sign);
    }

    /// <summary>
    /// Computes the outer (wedge) product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The outer (wedge) product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Op(IXGaSignedBasisBlade basisBlade)
    {
        return Op(basisBlade.Id).Times(basisBlade.Sign);
    }

    /// <summary>
    /// Computes the Euclidean left contraction of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean left contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ELcp(IXGaSignedBasisBlade basisBlade)
    {
        return ELcp(basisBlade.Id).Times(basisBlade.Sign);
    }

    /// <summary>
    /// Computes the Euclidean right contraction of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean right contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ERcp(IXGaSignedBasisBlade basisBlade)
    {
        return ERcp(basisBlade.Id).Times(basisBlade.Sign);
    }

    /// <summary>
    /// Computes the Euclidean fat-dot product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean fat-dot product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EFdp(IXGaSignedBasisBlade basisBlade)
    {
        return EFdp(basisBlade.Id).Times(basisBlade.Sign);
    }

    /// <summary>
    /// Computes the Euclidean Hestenes inner product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean Hestenes inner product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EHip(IXGaSignedBasisBlade basisBlade)
    {
        return EHip(basisBlade.Id).Times(basisBlade.Sign);
    }

    /// <summary>
    /// Computes the Euclidean anti-commutator product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean anti-commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EAcp(IXGaSignedBasisBlade basisBlade)
    {
        return EAcp(basisBlade.Id).Times(basisBlade.Sign);
    }

    /// <summary>
    /// Computes the Euclidean commutator product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Euclidean commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ECp(IXGaSignedBasisBlade basisBlade)
    {
        return ECp(basisBlade.Id).Times(basisBlade.Sign);
    }


    /// <summary>
    /// Computes the geometric product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Gp(IXGaSignedBasisBlade basisBlade)
    {
        return Gp(basisBlade.Id).Times(basisBlade.Sign);
    }

    /// <summary>
    /// Computes the scalar product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The scalar product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Sp(IXGaSignedBasisBlade basisBlade)
    {
        return Sp(basisBlade.Id).Times(basisBlade.Sign);
    }

    /// <summary>
    /// Computes the left contraction of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The left contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Lcp(IXGaSignedBasisBlade basisBlade)
    {
        return Lcp(basisBlade.Id).Times(basisBlade.Sign);
    }

    /// <summary>
    /// Computes the right contraction of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The right contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Rcp(IXGaSignedBasisBlade basisBlade)
    {
        return Rcp(basisBlade.Id).Times(basisBlade.Sign);
    }

    /// <summary>
    /// Computes the fat-dot product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The fat-dot product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Fdp(IXGaSignedBasisBlade basisBlade)
    {
        return Fdp(basisBlade.Id).Times(basisBlade.Sign);
    }

    /// <summary>
    /// Computes the Hestenes inner product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The Hestenes inner product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Hip(IXGaSignedBasisBlade basisBlade)
    {
        return Hip(basisBlade.Id).Times(basisBlade.Sign);
    }

    /// <summary>
    /// Computes the anti-commutator product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The anti-commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Acp(IXGaSignedBasisBlade basisBlade)
    {
        return Acp(basisBlade.Id).Times(basisBlade.Sign);
    }

    /// <summary>
    /// Computes the commutator product of this element with <paramref name="basisBlade"/> (this is the left operand).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Cp(IXGaSignedBasisBlade basisBlade)
    {
        return Cp(basisBlade.Id).Times(basisBlade.Sign);
    }

    
    /// <summary>
    /// Computes the Euclidean geometric product (reverse sign).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EGpReverseSign(IndexSet id2)
    {
        var reverseSign = id2.ReverseSignOfBasisBladeId();

        return Id.EGpIsNegative(id2) 
            ? -reverseSign 
            : reverseSign;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the geometric product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    public IntegerSign GpSign(IXGaSignedBasisBlade basisBlade)
    {
        if (Metric.IsEuclidean) 
            return EGpSign(basisBlade);

        if (basisBlade.IsZero)
            return IntegerSign.Zero;

        var id2 = basisBlade.Id;

        var meetSignature = 
            Metric.Signature(
                Id.SetIntersect(id2)
            );

        return meetSignature.IsZero
            ? IntegerSign.Zero
            : Id.EGpSign(
                id2,
                (basisBlade.Sign * meetSignature).IsNegative
            );
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the outer (wedge) product of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign OpSign(IndexSet id2)
    {
        return Id.OpIsNonZero(id2) 
            ? EGpSign(id2) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the outer (wedge) product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign OpSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.OpIsNonZero(basisBlade.Id) 
            ? EGpSign(basisBlade) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean scalar product of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ESpSign(IndexSet id2)
    {
        return Id.ESpIsNonZero(id2) 
            ? EGpSign(id2) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean scalar product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ESpSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.ESpIsNonZero(basisBlade.Id) 
            ? EGpSign(basisBlade) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the scalar product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign SpSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.ESpIsNonZero(basisBlade.Id) 
            ? GpSign(basisBlade) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean left contraction of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ELcpSign(IndexSet id2)
    {
        return Id.ELcpIsNonZero(id2) 
            ? EGpSign(id2) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean left contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ELcpSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.ELcpIsNonZero(basisBlade.Id) 
            ? EGpSign(basisBlade) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the left contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign LcpSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.ELcpIsNonZero(basisBlade.Id) 
            ? GpSign(basisBlade) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean right contraction of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ERcpSign(IndexSet id2)
    {
        return Id.ERcpIsNonZero(id2) 
            ? EGpSign(id2) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean right contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ERcpSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.ERcpIsNonZero(basisBlade.Id) 
            ? EGpSign(basisBlade) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the right contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign RcpSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.ERcpIsNonZero(basisBlade.Id) 
            ? GpSign(basisBlade) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean fat-dot product of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EFdpSign(IndexSet id2)
    {
        return Id.EFdpIsNonZero(id2) 
            ? EGpSign(id2) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean fat-dot product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EFdpSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.EFdpIsNonZero(basisBlade.Id) 
            ? EGpSign(basisBlade) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the fat-dot product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign FdpSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.EFdpIsNonZero(basisBlade.Id) 
            ? GpSign(basisBlade) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EHipSign(IndexSet id2)
    {
        return Id.EHipIsNonZero(id2) 
            ? EGpSign(id2) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EHipSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.EHipIsNonZero(basisBlade.Id) 
            ? EGpSign(basisBlade) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign HipSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.EHipIsNonZero(basisBlade.Id) 
            ? GpSign(basisBlade) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EAcpSign(IndexSet id2)
    {
        return Id.EAcpIsNonZero(id2) 
            ? EGpSign(id2) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EAcpSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.EAcpIsNonZero(basisBlade.Id) 
            ? EGpSign(basisBlade) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign AcpSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.EAcpIsNonZero(basisBlade.Id) 
            ? GpSign(basisBlade) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean commutator product of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ECpSign(IndexSet id2)
    {
        return Id.ECpIsNonZero(id2) 
            ? EGpSign(id2) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ECpSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.ECpIsNonZero(basisBlade.Id) 
            ? EGpSign(basisBlade) 
            : IntegerSign.Zero;
    }
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign CpSign(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero) 
            return IntegerSign.Zero;

        return Id.ECpIsNonZero(basisBlade.Id) 
            ? GpSign(basisBlade) 
            : IntegerSign.Zero;
    }
    

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the geometric product of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign GpSign(IndexSet id2)
    {
        if (Metric.IsEuclidean) return EGpSign(id2);
        
        var meetBladeSignature = 
            GetMeetBladeSignature(id2);

        return EGpIsNegative(id2) 
            ? -meetBladeSignature 
            : meetBladeSignature;
    }
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the scalar product of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign SpSign(IndexSet id2)
    {
        return Id.ESpIsNonZero(id2) 
            ? GpSign(id2) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the left contraction of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign LcpSign(IndexSet id2)
    {
        return Id.ELcpIsNonZero(id2) 
            ? GpSign(id2) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the right contraction of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign RcpSign(IndexSet id2)
    {
        return Id.ERcpIsNonZero(id2) 
            ? GpSign(id2) 
            : IntegerSign.Zero;
    }
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the fat-dot product of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign FdpSign(IndexSet id2)
    {
        return Id.EFdpIsNonZero(id2) 
            ? GpSign(id2) 
            : IntegerSign.Zero;
    }
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign HipSign(IndexSet id2)
    {
        return Id.EHipIsNonZero(id2) 
            ? GpSign(id2) 
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign AcpSign(IndexSet id2)
    {
        return Id.EAcpIsNonZero(id2) 
            ? GpSign(id2) 
            : IntegerSign.Zero;
    }
    
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the commutator product of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign CpSign(IndexSet id2)
    {
        return Id.ECpIsNonZero(id2) 
            ? GpSign(id2) 
            : IntegerSign.Zero;
    }

    
    /// <summary>
    /// Gets the meet blade signature.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The meet blade signature.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign GetMeetBladeSignature(IndexSet id2)
    {
        return Metric.Signature(
            Id.SetIntersect(id2)
        );
    }
    
    /// <summary>
    /// Gets the meet blade.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The meet blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade GetMeetBlade(IndexSet id2)
    {
        return new XGaBasisBlade(
            Metric,
            Id.SetIntersect(id2)
        );
    }

    /// <summary>
    /// Gets the join blade.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The join blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade GetJoinBlade(IndexSet id2)
    {
        return new XGaBasisBlade(
            Metric,
            Id.SetUnion(id2)
        );
    }
    
    /// <summary>
    /// Gets the Euclidean geometric product blade.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The Euclidean geometric product blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade GetEGpBlade(IndexSet id2)
    {
        return new XGaBasisBlade(
            Metric,
            Id.SetMerge(id2)
        );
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
            1d
        );
    }


    
    /// <summary>
    /// Gets the basis blade text.
    /// </summary>
    /// <returns>The basis blade text.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public string GetBasisBladeText()
    {
        return Id.GetBasisBladeText();
    }

    /// <summary>
    /// Determines whether this object equals the given object.
    /// </summary>
    /// <param name="other">The object to compare with.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Equals(XGaBasisBlade? other)
    {
        if (ReferenceEquals(null, other)) return false;
        if (ReferenceEquals(this, other)) return true;

        return Equals(Id, other.Value.Id);
    }
    
    /// <summary>
    /// Determines whether this object equals the given object.
    /// </summary>
    /// <param name="other">The object to compare with.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool Equals(IXGaSignedBasisBlade? other)
    {
        if (ReferenceEquals(null, other)) return false;
        if (ReferenceEquals(this, other)) return true;

        return other.Sign.IsPositive && Equals(Id, other.Id);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override int GetHashCode()
    {
        return HashCode.Combine(Sign, Id);
    }

    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        return Id
            .Select(i => (i + 1).ToString())
            .ConcatenateText(", ", "<", ">");
    }

}
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Dictionary;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra;

/// <summary>
/// This class holds information about a metric of a set of
/// GA basis blades with orthonormal signature (p, q, r) where
/// p is the number of basis vectors with +1 signature (arbitrary and not specified),
/// q is the number of basis vectors with -1 signature, and
/// r is the number of basis vectors with 0 signature.
/// </summary>
public abstract class XGaMetric
{
    //public static XGaMetric Euclidean { get; }
    //    = new XGaMetric(0, 0);

    //public static XGaMetric Projective { get; }
    //    = new XGaMetric(0, 1);

    //public static XGaMetric Conformal { get; }
    //    = new XGaMetric(1, 0);

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static XGaMetric Create(int negativeCount, int zeroCount)
    //{
    //    return negativeCount switch
    //    {
    //        0 when zeroCount == 0 => Euclidean,
    //        0 when zeroCount == 1 => Projective,
    //        1 when zeroCount == 0 => Conformal,
    //        _ => new XGaMetric(negativeCount, zeroCount)
    //    };
    //}


    /// <summary>
    /// Bit mask of the basis vectors (among the first 64) with signature -1.
    /// </summary>
    private readonly ulong _negativeSignatureMask;

    /// <summary>
    /// Bit mask of the basis vectors (among the first 64) with signature 0.
    /// </summary>
    private readonly ulong _zeroSignatureMask;

    private static ulong MaskOfFirst(int count)
    {
        return count >= 64 ? ulong.MaxValue : (1UL << count) - 1UL;
    }

    /// <summary>
    /// The number of basis vectors with signature equal to -1
    /// </summary>
    public int NegativeSignatureBasisCount { get; }

    /// <summary>
    /// The number of basis vectors with signature equal to 0
    /// </summary>
    public int ZeroSignatureBasisCount { get; }

    /// <summary>
    /// Gets the non Euclidean basis count.
    /// </summary>
    public int NonEuclideanBasisCount { get; }

    /// <summary>
    /// Gets a value indicating whether this object is Euclidean.
    /// </summary>
    public bool IsEuclidean { get; }

    /// <summary>
    /// Gets a value indicating whether this object is non Euclidean.
    /// </summary>
    public bool IsNonEuclidean { get; }
    
    /// <summary>
    /// Gets a value indicating whether this object is degenerate.
    /// </summary>
    public bool IsDegenerate
        => ZeroSignatureBasisCount > 0;

    /// <summary>
    /// Gets a value indicating whether this object is projective.
    /// </summary>
    public bool IsProjective
        => NegativeSignatureBasisCount == 0 &&
           ZeroSignatureBasisCount == 1;

    /// <summary>
    /// Gets a value indicating whether this object is conformal.
    /// </summary>
    public bool IsConformal
        => NegativeSignatureBasisCount == 1 &&
           ZeroSignatureBasisCount == 0;

    /// <summary>
    /// Gets the unit basis scalar.
    /// </summary>
    public XGaBasisBlade UnitBasisScalar { get; }

    /// <summary>
    /// Gets the zero basis scalar.
    /// </summary>
    public XGaSignedBasisBlade ZeroBasisScalar { get; }

    /// <summary>
    /// Gets the positive basis scalar.
    /// </summary>
    public IXGaSignedBasisBlade PositiveBasisScalar
        => UnitBasisScalar;

    /// <summary>
    /// Gets the negative basis scalar.
    /// </summary>
    public IXGaSignedBasisBlade NegativeBasisScalar { get; }


    /// <summary>
    /// Initializes a new instance of the <c>XGaMetric</c> type.
    /// </summary>
    /// <param name="negativeCount">The number of basis vectors with signature -1.</param>
    /// <param name="zeroCount">The number of basis vectors with signature 0.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    protected XGaMetric(int negativeCount, int zeroCount)
    {
        if (negativeCount < 0 || zeroCount < 0)
            throw new ArgumentException();

        NegativeSignatureBasisCount = negativeCount;
        ZeroSignatureBasisCount = zeroCount;
        NonEuclideanBasisCount = negativeCount + zeroCount;

        _negativeSignatureMask = MaskOfFirst(negativeCount);
        _zeroSignatureMask = MaskOfFirst(negativeCount + zeroCount) & ~_negativeSignatureMask;

        IsEuclidean = NonEuclideanBasisCount == 0;
        IsNonEuclidean = !IsEuclidean;

        UnitBasisScalar = new XGaBasisBlade(this, IndexSet.EmptySet);
        ZeroBasisScalar = new XGaSignedBasisBlade(UnitBasisScalar, IntegerSign.Zero);
        NegativeBasisScalar = new XGaSignedBasisBlade(UnitBasisScalar, IntegerSign.Negative);
    }


    /// <summary>
    /// Determines whether this object has same signature.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool HasSameSignature(XGaMetric metric)
    {
        return NegativeSignatureBasisCount == metric.NegativeSignatureBasisCount &&
               ZeroSignatureBasisCount == metric.ZeroSignatureBasisCount;
    }

    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid(int index)
    {
        return index >= 0;
    }

    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid(int index1, int index2)
    {
        return index1 >= 0 && index1 < index2;
    }

    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <param name="indexArray">The index array.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid(params int[] indexArray)
    {
        return indexArray.All(IsValid);
    }

    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid(IEnumerable<int> indexList)
    {
        return indexList.All(IsValid);
    }


    /// <summary>
    /// Computes the basis scalar id.
    /// </summary>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IndexSet BasisScalarId()
    {
        return IndexSet.EmptySet;
    }

    /// <summary>
    /// Gets the basis vector ids.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis vector ids.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<IndexSet> GetBasisVectorIds(int vSpaceDimensions)
    {
        return vSpaceDimensions.GetBasisVectorIds();
    }
        
    /// <summary>
    /// Gets the basis bivector ids.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis bivector ids.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<IndexSet> GetBasisBivectorIds(int vSpaceDimensions)
    {
        return vSpaceDimensions.GetBasisBivectorIds();
    }
        
    /// <summary>
    /// Gets the basis k-vector ids.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="grade">The grade.</param>
    /// <returns>The basis k-vector ids.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<IndexSet> GetBasisKVectorIds(int vSpaceDimensions, int grade)
    {
        return vSpaceDimensions.GetBasisKVectorIds(grade);
    }
        
    /// <summary>
    /// Gets the basis pseudo-scalar id.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis pseudo-scalar id.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IndexSet GetBasisPseudoScalarId(int vSpaceDimensions)
    {
        return vSpaceDimensions.GetBasisPseudoScalarId();
    }

    /// <summary>
    /// Gets the basis blade ids.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis blade ids.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<IndexSet> GetBasisBladeIds(int vSpaceDimensions)
    {
        return vSpaceDimensions.BasisBladeIds();
    }


    /// <summary>
    /// Computes the signature is positive.
    /// </summary>
    /// <param name="indexSet">The index set of basis vectors.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public bool SignatureIsPositive(IndexSet indexSet)
    {
        if (IsEuclidean) return true;

        var signature = 1;
        foreach (var index in indexSet)
        {
            if (index >= NegativeSignatureBasisCount)
                return index >= NonEuclideanBasisCount && signature > 0;

            signature = -signature;
        }

        return signature > 0;
    }
    
    /// <summary>
    /// Computes the signature is negative.
    /// </summary>
    /// <param name="indexSet">The index set of basis vectors.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public bool SignatureIsNegative(IndexSet indexSet)
    {
        if (IsEuclidean) return false;

        var signature = 1;
        foreach (var index in indexSet)
        {
            if (index >= NegativeSignatureBasisCount)
                return index >= NonEuclideanBasisCount && signature < 0;

            signature = -signature;
        }

        return signature < 0;
    }

    /// <summary>
    /// Computes the signature is zero.
    /// </summary>
    /// <param name="indexSet">The index set of basis vectors.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public bool SignatureIsZero(IndexSet indexSet)
    {
        if (IsEuclidean) return false;

        var signature = 1;
        foreach (var index in indexSet)
        {
            if (index >= NegativeSignatureBasisCount)
                return index < NonEuclideanBasisCount;

            signature = -signature;
        }

        return false;
    }
    

    /// <summary>
    /// Computes the signature (product of the basis vector squares: +1, -1 or 0) of the given basis vector or basis blade.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign Signature(int index)
    {
        Debug.Assert(IsValid(index));

        if (index >= NonEuclideanBasisCount)
            return IntegerSign.Positive;

        if (index < NegativeSignatureBasisCount)
            return IntegerSign.Negative;

        return IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the signature (product of the basis vector squares: +1, -1 or 0) of the given basis vector or basis blade.
    /// </summary>
    /// <param name="indexSet">The index set of basis vectors.</param>
    /// <returns>The resulting integer sign.</returns>
    public IntegerSign Signature(IndexSet indexSet)
    {
        if (IsEuclidean)
            return IntegerSign.Positive;

        if (indexSet.IsUInt64Set)
        {
            var bits = indexSet.Index.BitPattern;

            if ((bits & _zeroSignatureMask) != 0)
                return IntegerSign.Zero;

            return (BitOperations.PopCount(bits & _negativeSignatureMask) & 1) == 0
                ? IntegerSign.Positive
                : IntegerSign.Negative;
        }

        var isNegative = false;
        foreach (var index in indexSet)
        {
            if (index >= NegativeSignatureBasisCount)
                return index >= NonEuclideanBasisCount
                    ? isNegative
                        ? IntegerSign.Negative
                        : IntegerSign.Positive
                    : IntegerSign.Zero;

            isNegative = !isNegative;
        }

        return isNegative
            ? IntegerSign.Negative
            : IntegerSign.Positive;
    }

    /// <summary>
    /// Computes the meet of the signature.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign MeetSignature(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        if (IsEuclidean) return IntegerSign.Positive;

        return Signature(
            basisBlade1.SetIntersect(basisBlade2)
        );
    }

    
    /// <summary>
    /// Creates the processor.
    /// </summary>
    /// <param name="scalarProcessor">The scalar processor used for scalar arithmetic.</param>
    /// <returns>The processor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Processor CreateProcessor(IXGaFloat64ProcessorContainer scalarProcessor)
    {
        var processor = XGaFloat64Processor.Create(
            NegativeSignatureBasisCount, 
            ZeroSignatureBasisCount
        );

        scalarProcessor.AttachXGaProcessor(processor);

        return processor;
    }
    
    
    /// <summary>
    /// Computes the grade involution sign.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign GradeInvolutionSign(IndexSet basisBlade)
    {
        return basisBlade.Count.GradeInvolutionSignOfGrade();
    }

    /// <summary>
    /// Computes the reverse of the sign.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ReverseSign(IndexSet basisBlade)
    {
        return basisBlade.Count.ReverseSignOfGrade();
    }

    /// <summary>
    /// Computes the Clifford conjugate sign.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign CliffordConjugateSign(IndexSet basisBlade)
    {
        return basisBlade.Count.CliffordConjugateSignOfGrade();
    }
    
    /// <summary>
    /// See paper: "On SVD and Polar Decomposition in Real and Complexified Clifford Algebras"
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign HermitianConjugateSign(IndexSet basisBlade)
    {
        var signature = Signature(basisBlade);

        if (signature.IsZero)
            throw new DivideByZeroException();

        return signature * basisBlade.Count.ReverseSignOfGrade();
    }


    /// <summary>
    /// Computes the Euclidean geometric product (squared sign).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EGpSquaredSign(IndexSet basisBlade)
    {
        return basisBlade.EGpSquaredIsNegative()
            ? IntegerSign.Negative
            : IntegerSign.Positive;
    }

    /// <summary>
    /// Computes the Euclidean geometric product (reverse sign).
    /// </summary>
    /// <param name="_">The _.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EGpReverseSign(IndexSet _)
    {
        return IntegerSign.Positive;
    }

    /// <summary>
    /// Computes the geometric product (squared sign).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign GpSquaredSign(IndexSet basisBlade)
    {
        if (IsEuclidean) return EGpSquaredSign(basisBlade);

        var signature = Signature(basisBlade);

        if (signature.IsZero)
            return IntegerSign.Zero;

        var euclideanSignature =
            EGpSquaredSign(basisBlade);

        return signature.IsPositive
            ? euclideanSignature
            : -euclideanSignature;
    }
    
    /// <summary>
    /// Computes the geometric product (reverse sign).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign GpReverseSign(IndexSet basisBlade)
    {
        return Signature(basisBlade);
    }


    /// <summary>
    /// Computes the Euclidean scalar product (squared sign).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ESpSquaredSign(IndexSet basisBlade)
    {
        return EGpSquaredSign(basisBlade);
    }

    /// <summary>
    /// Computes the Euclidean norm squared sign.
    /// </summary>
    /// <param name="_">The _.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ENormSquaredSign(IndexSet _)
    {
        return IntegerSign.Positive;
    }

    /// <summary>
    /// Computes the scalar product (squared sign).
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign SpSquaredSign(IndexSet basisBlade)
    {
        return GpSquaredSign(basisBlade);
    }

    /// <summary>
    /// Computes the norm squared sign.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign NormSquaredSign(IndexSet basisBlade)
    {
        return Signature(basisBlade);
    }


    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean geometric product of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EGpSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.EGpSign(basisBlade2);
    }

    /// <summary>
    /// Computes the Euclidean geometric product (reverse sign).
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EGpReverseSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.EGpReverseSign(basisBlade2);
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the geometric product of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign GpSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        if (IsEuclidean) return basisBlade1.EGpSign(basisBlade2);

        var meetBasisBladeSignature =
            MeetSignature(basisBlade1, basisBlade2);

        return meetBasisBladeSignature.IsZero
            ? IntegerSign.Zero
            : basisBlade1.EGpSign(basisBlade2) *
              meetBasisBladeSignature;
    }

    /// <summary>
    /// Computes the geometric product (reverse sign).
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign GpReverseSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        if (IsEuclidean) return basisBlade1.EGpReverseSign(basisBlade2);

        var meetBasisBladeSignature =
            MeetSignature(basisBlade1, basisBlade2);

        return meetBasisBladeSignature.IsZero
            ? IntegerSign.Zero
            : basisBlade1.EGpReverseSign(basisBlade2) *
              meetBasisBladeSignature;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the outer (wedge) product of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign OpSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.OpSign(basisBlade2);
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the scalar product of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign SpSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.ESpIsNonZero(basisBlade2)
            ? GpSquaredSign(basisBlade1)
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean left contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ELcpSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.ELcpSign(basisBlade2);
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the left contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign LcpSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.ELcpIsNonZero(basisBlade2)
            ? GpSign(basisBlade1, basisBlade2)
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean right contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ERcpSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.ERcpSign(basisBlade2);
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the right contraction of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign RcpSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.ERcpIsNonZero(basisBlade2)
            ? GpSign(basisBlade1, basisBlade2)
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean fat-dot product of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EFdpSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.EFdpSign(basisBlade2);
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the fat-dot product of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign FdpSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.EFdpIsNonZero(basisBlade2)
            ? GpSign(basisBlade1, basisBlade2)
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EHipSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.EHipSign(basisBlade2);
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign HipSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.EHipIsNonZero(basisBlade2)
            ? GpSign(basisBlade1, basisBlade2)
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EAcpSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.EAcpSign(basisBlade2);
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign AcpSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.EAcpIsNonZero(basisBlade2)
            ? GpSign(basisBlade1, basisBlade2)
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign ECpSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.ECpSign(basisBlade2);
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the commutator product of two basis blades.
    /// </summary>
    /// <param name="basisBlade1">The first (left) basis blade.</param>
    /// <param name="basisBlade2">The second (right) basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign CpSign(IndexSet basisBlade1, IndexSet basisBlade2)
    {
        return basisBlade1.ECpIsNonZero(basisBlade2)
            ? GpSign(basisBlade1, basisBlade2)
            : IntegerSign.Zero;
    }
    

    /// <summary>
    /// Computes the Euclidean dual A ⌋ I⁻¹ of this element, ignoring the metric (all basis vectors square to +1).
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EDual(IndexSet basisBladeId, int vSpaceDimensions)
    {
        Debug.Assert(
            basisBladeId.IsEmptySet || 
            basisBladeId.LastIndex < vSpaceDimensions
        );

        // The Euclidean inverse of the pseudo-scalar is its reverse:
        // A ⌋ I^-1 = (-1)^(n(n-1)/2) A I
        var pseudoScalarId = GetBasisPseudoScalarId(vSpaceDimensions);
        var unDual = EGp(basisBladeId, pseudoScalarId);

        return vSpaceDimensions.ReverseIsNegativeOfGrade()
            ? unDual.Negative()
            : unDual;
    }

    /// <summary>
    /// Computes the Euclidean dual A ⌋ I⁻¹ of this element, ignoring the metric (all basis vectors square to +1).
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EDual(IndexSet basisBladeId, uint vSpaceDimensions)
    {
        return EDual(basisBladeId, (int)vSpaceDimensions);
    }

    /// <summary>
    /// Computes the dual A ⌋ I⁻¹ of this element with respect to the pseudo-scalar I of the given dimension, using the metric of the algebra.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Dual(IndexSet basisBladeId, int vSpaceDimensions)
    {
        Debug.Assert(
            basisBladeId.IsEmptySet || 
            basisBladeId.LastIndex < vSpaceDimensions
        );

        var pseudoScalarId = GetBasisPseudoScalarId(vSpaceDimensions);
        var pseudoScalarSignature = Signature(pseudoScalarId);

        if (pseudoScalarSignature.IsZero)
            throw new DivideByZeroException();

        // I^-1 = reverse(I) / (I reverse(I)) = (-1)^(n(n-1)/2) signature(I) I, so
        // A ⌋ I^-1 = (-1)^(n(n-1)/2) signature(I) A I
        var unDual = Gp(basisBladeId, pseudoScalarId);

        return pseudoScalarSignature.IsPositive == vSpaceDimensions.ReverseIsPositiveOfGrade()
            ? unDual
            : unDual.Negative();
    }
    
    /// <summary>
    /// Computes the dual A ⌋ I⁻¹ of this element with respect to the pseudo-scalar I of the given dimension, using the metric of the algebra.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Dual(IndexSet basisBladeId, uint vSpaceDimensions)
    {
        return Dual(basisBladeId, (int)vSpaceDimensions);
    }

    /// <summary>
    /// Computes the Euclidean un-dual A ⌋ I of this element, ignoring the metric.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EUnDual(IndexSet basisBladeId, int vSpaceDimensions)
    {
        Debug.Assert(
            basisBladeId.IsEmptySet || 
            basisBladeId.LastIndex < vSpaceDimensions
        );

        var pseudoScalarId = GetBasisPseudoScalarId(vSpaceDimensions);

        return EGp(basisBladeId, pseudoScalarId);
    }
    
    /// <summary>
    /// Computes the Euclidean un-dual A ⌋ I of this element, ignoring the metric.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EUnDual(IndexSet basisBladeId, uint vSpaceDimensions)
    {
        return EUnDual(basisBladeId, (int)vSpaceDimensions);
    }

    /// <summary>
    /// Computes the un-dual A ⌋ I of this element (the inverse of <c>Dual</c>), using the metric of the algebra.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade UnDual(IndexSet basisBladeId, int vSpaceDimensions)
    {
        Debug.Assert(
            basisBladeId.IsEmptySet || 
            basisBladeId.LastIndex < vSpaceDimensions
        );

        var pseudoScalarId = GetBasisPseudoScalarId(vSpaceDimensions);

        return Gp(basisBladeId, pseudoScalarId);
    }
    
    /// <summary>
    /// Computes the un-dual A ⌋ I of this element (the inverse of <c>Dual</c>), using the metric of the algebra.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade UnDual(IndexSet basisBladeId, uint vSpaceDimensions)
    {
        return UnDual(basisBladeId, (int)vSpaceDimensions);
    }


    /// <summary>
    /// Bit j of the result is the parity of the number of basis vectors of a blade with index greater than j.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static ulong HigherIndexParities(ulong bits)
    {
        bits >>= 1;
        bits ^= bits >> 1;
        bits ^= bits >> 2;
        bits ^= bits >> 4;
        bits ^= bits >> 8;
        bits ^= bits >> 16;
        bits ^= bits >> 32;

        return bits;
    }

    /// <summary>
    /// Computes the parity (0 or 1) of the number of swaps that sort the basis vectors of two concatenated basis blades:
    /// the pairs with an index of the first blade greater than an index of the second.
    /// </summary>
    /// <param name="bits1">The bit pattern of the first blade.</param>
    /// <param name="bits2">The bit pattern of the second blade.</param>
    /// <returns>The parity of the number of swaps.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static int CanonicalSwapsParity(ulong bits1, ulong bits2)
    {
        return BitOperations.PopCount(HigherIndexParities(bits1) & bits2) & 1;
    }

    /// <summary>
    /// Adds the products of all pairs of terms of two multivectors to an array indexed by the bit pattern of the
    /// resulting basis blades.
    /// </summary>
    /// <param name="ids1">The bit patterns of the terms of the first multivector.</param>
    /// <param name="scalars1">The scalars of the terms of the first multivector.</param>
    /// <param name="ids2">The bit patterns of the terms of the second multivector.</param>
    /// <param name="scalars2">The scalars of the terms of the second multivector.</param>
    /// <param name="useEuclideanMetric">True for the Euclidean product, false for the product of this metric.</param>
    /// <param name="products">The array that receives the products.</param>
    internal void AccumulateGp(ReadOnlySpan<ulong> ids1, ReadOnlySpan<double> scalars1, ReadOnlySpan<ulong> ids2, ReadOnlySpan<double> scalars2, bool useEuclideanMetric, Span<double> products)
    {
        var zeroMask = useEuclideanMetric || IsEuclidean ? 0UL : _zeroSignatureMask;
        var negativeMask = useEuclideanMetric || IsEuclidean ? 0UL : _negativeSignatureMask;

        for (var i = 0; i < ids1.Length; i++)
        {
            var id1 = ids1[i];
            var scalar1 = scalars1[i];

            // The sign is the parity of the swaps plus the number of common basis vectors that square to -1
            var signMask = HigherIndexParities(id1) ^ (id1 & negativeMask);

            for (var j = 0; j < ids2.Length; j++)
            {
                var id2 = ids2[j];

                if ((id1 & id2 & zeroMask) != 0) continue;

                var scalar = scalar1 * scalars2[j];

                products[(int)(id1 ^ id2)] += (BitOperations.PopCount(signMask & id2) & 1) == 0 ? scalar : -scalar;
            }
        }
    }

    /// <summary>
    /// Allocation-free kernel for the Euclidean geometric product of two basis blades.
    /// Returns the sign (+1 or -1) of the product and outputs the id of the resulting
    /// basis blade (the symmetric difference of the two index sets).
    /// </summary>
    /// <remarks>
    /// When both index sets fit in 64 bits the sign is computed with bit operations only;
    /// otherwise the general <see cref="IndexSet"/> merge algorithm is used.
    /// </remarks>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int EGpSignAndId(IndexSet basisBladeId1, IndexSet basisBladeId2, out IndexSet id)
    {
        if (basisBladeId1.IsUInt64Set && basisBladeId2.IsUInt64Set)
        {
            var bits1 = basisBladeId1.Index.BitPattern;
            var bits2 = basisBladeId2.Index.BitPattern;

            id = IndexSet.CreateFromUInt64Pattern(bits1 ^ bits2);

            return (CanonicalSwapsParity(bits1, bits2) & 1) == 0 ? 1 : -1;
        }

        var (swapCount, id1) =
            basisBladeId1.SetMergeCountSwaps(basisBladeId2);

        id = id1;

        return swapCount.IsOdd() ? -1 : 1;
    }

    /// <summary>
    /// Allocation-free kernel for the metric geometric product of two basis blades.
    /// Returns the sign of the product (+1, -1, or 0 when a shared basis vector is null)
    /// and outputs the id of the resulting basis blade.
    /// </summary>
    /// <remarks>
    /// The sign is (-1)^(swaps + number of shared negative basis vectors), and zero
    /// if any shared basis vector has zero signature. When both index sets fit in
    /// 64 bits the computation uses bit operations only.
    /// </remarks>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int GpSignAndId(IndexSet basisBladeId1, IndexSet basisBladeId2, out IndexSet id)
    {
        if (IsEuclidean)
            return EGpSignAndId(basisBladeId1, basisBladeId2, out id);

        if (basisBladeId1.IsUInt64Set && basisBladeId2.IsUInt64Set)
        {
            var bits1 = basisBladeId1.Index.BitPattern;
            var bits2 = basisBladeId2.Index.BitPattern;
            var meet = bits1 & bits2;

            if ((meet & _zeroSignatureMask) != 0)
            {
                id = IndexSet.EmptySet;
                return 0;
            }

            id = IndexSet.CreateFromUInt64Pattern(bits1 ^ bits2);

            var parity =
                CanonicalSwapsParity(bits1, bits2) +
                BitOperations.PopCount(meet & _negativeSignatureMask);

            return (parity & 1) == 0 ? 1 : -1;
        }

        var (swapCount, id1, meetSet) =
            basisBladeId1.SetMergeCountSwapsTrackCommon(basisBladeId2);

        var meetSignature = Signature(meetSet);

        if (meetSignature.IsZero)
        {
            id = IndexSet.EmptySet;
            return 0;
        }

        id = id1;

        return swapCount.IsOdd() == meetSignature.IsNegative ? 1 : -1;
    }

    /// <summary>
    /// Computes the Euclidean geometric product of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The Euclidean geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EGp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        var (swapCount, id) = 
            basisBladeId1.SetMergeCountSwaps(basisBladeId2);

        var basisBlade = new XGaBasisBlade(this, id);

        return swapCount.IsOdd()
            ? new XGaSignedBasisBlade(basisBlade, IntegerSign.Negative)
            : basisBlade;
    }

    /// <summary>
    /// Computes the geometric product of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Gp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        if (IsEuclidean)
            return EGp(basisBladeId1, basisBladeId2);

        var (swapCount, id, meetSet) = 
            basisBladeId1.SetMergeCountSwapsTrackCommon(basisBladeId2);

        var meetBasisBladeSignature = 
            Signature(meetSet);
        
        if (meetBasisBladeSignature.IsZero)
            return ZeroBasisScalar;

        var basisBlade = new XGaBasisBlade(this, id);

        return swapCount.IsOdd() == meetBasisBladeSignature.IsNegative
            ? basisBlade
            : new XGaSignedBasisBlade(basisBlade, IntegerSign.Negative);
    }

    /// <summary>
    /// Computes the outer (wedge) product of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The outer (wedge) product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Op(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.OpIsNonZero(basisBladeId2)
            ? EGp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the Euclidean scalar product of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The Euclidean scalar product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ESp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.ESpIsNonZero(basisBladeId2)
            ? EGp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the scalar product of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The scalar product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Sp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.ESpIsNonZero(basisBladeId2)
            ? Gp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }
    
    /// <summary>
    /// Hermitian Scalar Product
    /// See paper "On SVD and Polar Decomposition in Real and Complexified Clifford Algebras"
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade HSp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.ESpIsNonZero(basisBladeId2)
            ? Gp(basisBladeId1, basisBladeId2).Times(HermitianConjugateSign(basisBladeId1))
            : ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the Euclidean left contraction of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The Euclidean left contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ELcp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.ELcpIsNonZero(basisBladeId2)
            ? EGp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the left contraction of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The left contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Lcp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.ELcpIsNonZero(basisBladeId2)
            ? Gp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the Euclidean right contraction of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The Euclidean right contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ERcp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.ERcpIsNonZero(basisBladeId2)
            ? EGp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the right contraction of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The right contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Rcp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.ERcpIsNonZero(basisBladeId2)
            ? Gp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the Euclidean fat-dot product of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The Euclidean fat-dot product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EFdp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.EFdpIsNonZero(basisBladeId2)
            ? EGp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the fat-dot product of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The fat-dot product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Fdp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.EFdpIsNonZero(basisBladeId2)
            ? Gp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the Euclidean Hestenes inner product of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The Euclidean Hestenes inner product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EHip(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.EHipIsNonZero(basisBladeId2)
            ? EGp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the Hestenes inner product of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The Hestenes inner product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Hip(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.EHipIsNonZero(basisBladeId2)
            ? Gp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the Euclidean anti-commutator product of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The Euclidean anti-commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EAcp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.EAcpIsNonZero(basisBladeId2)
            ? EGp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the anti-commutator product of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The anti-commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Acp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.EAcpIsNonZero(basisBladeId2)
            ? Gp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the Euclidean commutator product of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The Euclidean commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade ECp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.ECpIsNonZero(basisBladeId2)
            ? EGp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }

    /// <summary>
    /// Computes the commutator product of <paramref name="basisBladeId1"/> and <paramref name="basisBladeId2"/>.
    /// </summary>
    /// <param name="basisBladeId1">The id of the first basis blade.</param>
    /// <param name="basisBladeId2">The id of the second basis blade.</param>
    /// <returns>The commutator product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Cp(IndexSet basisBladeId1, IndexSet basisBladeId2)
    {
        return basisBladeId1.ECpIsNonZero(basisBladeId2)
            ? Gp(basisBladeId1, basisBladeId2)
            : ZeroBasisScalar;
    }
    
    
    /// <summary>
    /// Creates the basis scalar.
    /// </summary>
    /// <returns>The basis scalar.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade CreateBasisScalar()
    {
        return UnitBasisScalar;
    }

    /// <summary>
    /// Computes the basis vector.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade BasisVector(int index)
    {
        return new XGaBasisBlade(
            this, 
            index.ToUnitIndexSet()
        );
    }
        
    /// <summary>
    /// Computes the basis bivector.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The resulting basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade BasisBivector(int index1, int index2)
    {
        if (index1 >= index2)
            throw new InvalidOperationException();

        return new XGaBasisBlade(
            this, 
            IndexSet.Pair(index1, index2)
        );
    }
    
    /// <summary>
    /// Computes the basis bivector.
    /// </summary>
    /// <param name="indexPair">The index pair.</param>
    /// <returns>The resulting basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade BasisBivector(IPair<int> indexPair)
    {
        return BasisBivector(indexPair.Item1, indexPair.Item2);
    }

    /// <summary>
    /// Computes the basis trivector.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <param name="index3">The zero-based index of the third basis vector.</param>
    /// <returns>The resulting basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade BasisTrivector(int index1, int index2, int index3)
    {
        if (index1 >= index2 || index2 >= index3)
            throw new InvalidOperationException();

        return new XGaBasisBlade(
            this, 
            IndexSet.Triplet(index1, index2, index3)
        );
    }
    
    /// <summary>
    /// Computes the basis trivector.
    /// </summary>
    /// <param name="indexTriplet">The index triplet.</param>
    /// <returns>The resulting basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade BasisTrivector(ITriplet<int> indexTriplet)
    {
        return BasisTrivector(
            indexTriplet.Item1,
            indexTriplet.Item2,
            indexTriplet.Item3
        );
    }

    /// <summary>
    /// Creates a basis blade.
    /// </summary>
    /// <param name="basisVectorIndexList">The basis vector index list.</param>
    /// <returns>The resulting basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade BasisBlade(params int[] basisVectorIndexList)
    {
        if (basisVectorIndexList.Length == 0)
            return UnitBasisScalar;

        if (basisVectorIndexList.Length == 1)
            return BasisVector(basisVectorIndexList[0]);
        
        if (basisVectorIndexList.Length == 2)
            return BasisBivector(basisVectorIndexList[0], basisVectorIndexList[1]);

        var (indexSet, sign) = 
            basisVectorIndexList.GetBasisBladeIdSign();

        return sign.IsPositive 
            ? new XGaBasisBlade(this, indexSet) 
            : throw new InvalidOperationException();
    }

    /// <summary>
    /// Creates a basis blade.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade BasisBlade(IndexSet id)
    {
        return new XGaBasisBlade(
            this, 
            id
        );
    }

    /// <summary>
    /// Creates a basis blade.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade BasisBlade(int grade, int index)
    {
        var indexSet = 
            BasisBladeUtils.BasisBladeGradeIndexToId((uint) grade, (ulong) index);

        return new XGaBasisBlade(this, indexSet);
    }
          
    /// <summary>
    /// Creates a basis blade.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade BasisBlade(int grade, ulong index)
    {
        var indexSet = 
            BasisBladeUtils.BasisBladeGradeIndexToId((uint) grade, index);

        return new XGaBasisBlade(this, indexSet);
    }
    
    /// <summary>
    /// Creates a basis blade.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade BasisBlade(uint grade, ulong index)
    {
        var indexSet = 
            BasisBladeUtils.BasisBladeGradeIndexToId(grade, index);

        return new XGaBasisBlade(this, indexSet);
    }
    
    /// <summary>
    /// Computes the basis pseudo-scalar.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade BasisPseudoScalar(int vSpaceDimensions)
    {
        var id = GetBasisPseudoScalarId(vSpaceDimensions);

        return new XGaBasisBlade(this, id);
    }
    
    /// <summary>
    /// Computes the basis pseudo-scalar.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade BasisPseudoScalar(int vSpaceDimensions, IntegerSign sign)
    {
        var id = GetBasisPseudoScalarId(vSpaceDimensions);

        return sign.IsPositive
            ? new XGaBasisBlade(this, id)
            : new XGaSignedBasisBlade(this, id, sign);
    }

    /// <summary>
    /// Computes the basis pseudo-scalar reverse.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade BasisPseudoScalarReverse(int vSpaceDimensions)
    {
        var id = GetBasisPseudoScalarId(vSpaceDimensions);

        return vSpaceDimensions.ReverseIsNegativeOfGrade()
            ? new XGaSignedBasisBlade(this, id, IntegerSign.Negative)
            : new XGaBasisBlade(this, id);
    }
    
    /// <summary>
    /// Computes the basis pseudo-scalar conjugate.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade BasisPseudoScalarConjugate(int vSpaceDimensions)
    {
        var id = GetBasisPseudoScalarId(vSpaceDimensions);
        var sign = HermitianConjugateSign(id);

        if (sign.IsZero)
            throw new DivideByZeroException();

        return sign.IsNegative
            ? new XGaSignedBasisBlade(this, id, IntegerSign.Negative)
            : new XGaBasisBlade(this, id);
    }

    /// <summary>
    /// Computes the basis pseudo-scalar e inverse.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade BasisPseudoScalarEInverse(int vSpaceDimensions)
    {
        var id = GetBasisPseudoScalarId(vSpaceDimensions);
        var sign = EGpSquaredSign(id);
        
        return sign.IsNegative
            ? new XGaSignedBasisBlade(this, id, IntegerSign.Negative)
            : new XGaBasisBlade(this, id);
    }

    /// <summary>
    /// Computes the basis pseudo-scalar inverse.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade BasisPseudoScalarInverse(int vSpaceDimensions)
    {
        var id = GetBasisPseudoScalarId(vSpaceDimensions);
        var sign = GpSquaredSign(id);

        if (sign.IsZero)
            throw new DivideByZeroException();

        return sign.IsNegative
            ? new XGaSignedBasisBlade(this, id, IntegerSign.Negative)
            : new XGaBasisBlade(this, id);
    }


    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis vectors.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<XGaBasisBlade> GetBasisVectors(int vSpaceDimensions)
    {
        return GetBasisVectorIds(vSpaceDimensions)
            .Select(id => new XGaBasisBlade(this, id));
    }
    
    /// <summary>
    /// Gets the basis bivectors.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis bivectors.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<XGaBasisBlade> GetBasisBivectors(int vSpaceDimensions)
    {
        return GetBasisBivectorIds(vSpaceDimensions)
            .Select(id => new XGaBasisBlade(this, id));
    }

    /// <summary>
    /// Gets the basis k-vectors.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="grade">The grade.</param>
    /// <returns>The basis k-vectors.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<XGaBasisBlade> GetBasisKVectors(int vSpaceDimensions, int grade)
    {
        return GetBasisKVectorIds(vSpaceDimensions, grade)
            .Select(id => new XGaBasisBlade(this, id));
    }

    /// <summary>
    /// Gets the basis blades.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis blades.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<XGaBasisBlade> GetBasisBlades(int vSpaceDimensions)
    {
        return GetBasisBladeIds(vSpaceDimensions)
            .Select(id => new XGaBasisBlade(this, id));
    }


    /// <summary>
    /// Computes the signed basis scalar.
    /// </summary>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade SignedBasisScalar(IntegerSign sign)
    {
        return sign.Value switch
        {
            0 => ZeroBasisScalar,
            > 0 => UnitBasisScalar,
            _ => NegativeBasisScalar
        };
    }


    /// <summary>
    /// Computes the zero basis vector.
    /// </summary>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade ZeroBasisVector()
    {
        var basisBlade = BasisVector(0);

        return new XGaSignedBasisBlade(basisBlade, IntegerSign.Zero);
    }

    /// <summary>
    /// Computes the zero basis vector.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade ZeroBasisVector(int index)
    {
        var basisBlade = BasisVector(index);

        return new XGaSignedBasisBlade(basisBlade, IntegerSign.Zero);
    }

    /// <summary>
    /// Computes the positive basis vector.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade PositiveBasisVector(int index)
    {
        var basisBlade = BasisVector(index);

        return new XGaSignedBasisBlade(basisBlade, IntegerSign.Positive);
    }

    /// <summary>
    /// Computes the negative basis vector.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade NegativeBasisVector(int index)
    {
        var basisBlade = BasisVector(index);

        return new XGaSignedBasisBlade(basisBlade, IntegerSign.Negative);
    }

    /// <summary>
    /// Computes the signed basis vector.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade SignedBasisVector(int index, IntegerSign sign)
    {
        return new XGaSignedBasisBlade(
            BasisVector(index),
            sign
        );
    }


    /// <summary>
    /// Computes the zero basis bivector.
    /// </summary>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade ZeroBasisBivector()
    {
        var basisBlade = BasisBivector(0, 1);

        return new XGaSignedBasisBlade(basisBlade, IntegerSign.Zero);
    }

    /// <summary>
    /// Computes the zero basis bivector.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade ZeroBasisBivector(int index1, int index2)
    {
        var basisBlade = index1 < index2
            ? BasisBivector(index1, index2)
            : BasisBivector(index2, index1);

        return new XGaSignedBasisBlade(basisBlade, IntegerSign.Zero);
    }

    /// <summary>
    /// Computes the positive basis bivector.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade PositiveBasisBivector(int index1, int index2)
    {
        var sign = index1 < index2 
            ? IntegerSign.Positive 
            : IntegerSign.Negative;

        var basisBlade = index1 < index2
            ? BasisBivector(index1, index2)
            : BasisBivector(index2, index1);

        return new XGaSignedBasisBlade(basisBlade, sign);
    }

    /// <summary>
    /// Computes the negative basis bivector.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade NegativeBasisBivector(int index1, int index2)
    {
        var sign = index1 < index2 
            ? IntegerSign.Negative 
            : IntegerSign.Positive;

        var basisBlade = index1 < index2
            ? BasisBivector(index1, index2)
            : BasisBivector(index2, index1);

        return new XGaSignedBasisBlade(basisBlade, sign);
    }

    /// <summary>
    /// Computes the signed basis bivector.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade SignedBasisBivector(int index1, int index2, IntegerSign sign)
    {
        if (index1 > index2) sign = -sign;

        var basisBlade = index1 < index2
            ? BasisBivector(index1, index2)
            : BasisBivector(index2, index1);

        return new XGaSignedBasisBlade(basisBlade, sign);
    }


    /// <summary>
    /// Computes the zero basis k-vector.
    /// </summary>
    /// <param name="indexSet">The index set of basis vectors.</param>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade ZeroBasisKVector(IndexSet indexSet)
    {
        var basisBlade = BasisBlade(indexSet);

        return new XGaSignedBasisBlade(basisBlade, IntegerSign.Zero);
    }

    /// <summary>
    /// Computes the positive basis k-vector.
    /// </summary>
    /// <param name="indexSet">The index set of basis vectors.</param>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade PositiveBasisKVector(IndexSet indexSet)
    {
        var basisBlade = BasisBlade(indexSet);

        return new XGaSignedBasisBlade(basisBlade, IntegerSign.Positive);
    }

    /// <summary>
    /// Computes the negative basis k-vector.
    /// </summary>
    /// <param name="indexSet">The index set of basis vectors.</param>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade NegativeBasisKVector(IndexSet indexSet)
    {
        var basisBlade = BasisBlade(indexSet);

        return new XGaSignedBasisBlade(basisBlade, IntegerSign.Negative);
    }

    /// <summary>
    /// Computes the signed basis k-vector.
    /// </summary>
    /// <param name="indexSet">The index set of basis vectors.</param>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade SignedBasisKVector(IndexSet indexSet, IntegerSign sign)
    {
        var basisBlade = BasisBlade(indexSet);

        return new XGaSignedBasisBlade(basisBlade, sign);
    }


    /// <summary>
    /// Computes the zero basis blade.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The resulting signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade ZeroBasisBlade(int grade)
    {
        return grade switch
        {
            < 0 => throw new ArgumentOutOfRangeException(nameof(grade)),
            0 => ZeroBasisScalar,
            1 => ZeroBasisVector(),
            2 => ZeroBasisBivector(),
            _ => new XGaSignedBasisBlade(
                BasisBlade(grade.ToDenseIndexSet()), 
                IntegerSign.Zero
            )
        };
    }

    
    /// <summary>
    /// Computes the Euclidean geometric product of <paramref name="index1"/> and <paramref name="index2"/>.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The Euclidean geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade EGp(int index1, int index2)
    {
        return BasisVector(index1).EGp(
            BasisVector(index2)
        );
    }
    
    /// <summary>
    /// Computes the Euclidean geometric product of this element with <paramref name="indexList"/> (this is the left operand).
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <returns>The Euclidean geometric product.</returns>
    public IXGaSignedBasisBlade EGp(params int[] indexList)
    {
        IXGaSignedBasisBlade basisBlade = 
            BasisVector(indexList[0]);

        foreach (var index in indexList.Skip(1))
        {
            basisBlade = basisBlade.EGp(
                BasisVector(index)
            );

            //if (basisBlade.IsZero) 
            //    return this.ZeroBasisScalar;
        }
        
        return basisBlade;
    }
    
    /// <summary>
    /// Computes the Euclidean geometric product of this element with <paramref name="indexList"/> (this is the left operand).
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <returns>The Euclidean geometric product.</returns>
    public IXGaSignedBasisBlade EGp(IReadOnlyList<int> indexList)
    {
        IXGaSignedBasisBlade basisBlade = 
            BasisVector(indexList[0]);

        foreach (var index in indexList.Skip(1))
        {
            basisBlade = basisBlade.EGp(
                BasisVector(index)
            );

            //if (basisBlade.IsZero) 
            //    return this.ZeroBasisScalar;
        }
        
        return basisBlade;
    }
        

    /// <summary>
    /// Computes the geometric product of <paramref name="index1"/> and <paramref name="index2"/>.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Gp(int index1, int index2)
    {
        return BasisVector(index1).Gp(
            BasisVector(index2)
        );
    }

    /// <summary>
    /// Computes the geometric product of this element with <paramref name="indexList"/> (this is the left operand).
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <returns>The geometric product.</returns>
    public IXGaSignedBasisBlade Gp(params int[] indexList)
    {
        IXGaSignedBasisBlade basisBlade = 
            BasisVector(indexList[0]);

        foreach (var index in indexList.Skip(1))
        {
            basisBlade = basisBlade.Gp(
                BasisVector(index)
            );

            if (basisBlade.IsZero) 
                return ZeroBasisScalar;
        }
        
        return basisBlade;
    }

    /// <summary>
    /// Computes the geometric product of this element with <paramref name="indexList"/> (this is the left operand).
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <returns>The geometric product.</returns>
    public IXGaSignedBasisBlade Gp(IReadOnlyList<int> indexList)
    {
        IXGaSignedBasisBlade basisBlade = 
            BasisVector(indexList[0]);

        foreach (var index in indexList.Skip(1))
        {
            basisBlade = basisBlade.Gp(
                BasisVector(index)
            );

            if (basisBlade.IsZero) 
                return ZeroBasisScalar;
        }
        
        return basisBlade;
    }
        
    
    /// <summary>
    /// Computes the outer (wedge) product.
    /// </summary>
    /// <returns>The outer (wedge) product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Op()
    {
        return UnitBasisScalar;
    }

    /// <summary>
    /// Computes the outer (wedge) product of this element with <paramref name="index"/> (this is the left operand).
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The outer (wedge) product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Op(int index)
    {
        return BasisVector(index);
    }

    /// <summary>
    /// Computes the outer (wedge) product of <paramref name="index1"/> and <paramref name="index2"/>.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The outer (wedge) product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Op(int index1, int index2)
    {
        if (index1 == index2)
            return ZeroBasisScalar;

        if (index1 < index2)
            return new XGaBasisBlade(
                this, 
                IndexSet.Pair(index1, index2)
            );

        return new XGaSignedBasisBlade(
            new XGaBasisBlade(
                this, 
                IndexSet.Pair(index2, index1)
            ),
            IntegerSign.Negative
        );
    }
    
    /// <summary>
    /// Computes the outer (wedge) product of this element with <paramref name="indexList"/> (this is the left operand).
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <returns>The outer (wedge) product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Op(params int[] indexList)
    {
        if (indexList.Length == 0)
            return UnitBasisScalar;

        if (indexList.Length == 1)
            return BasisVector(indexList[0]);
        
        if (indexList.Length == 2)
            return Op(indexList[0], indexList[1]);

        if (!indexList.TryGetBasisBladeIdSign(out var indexSet, out var sign))
            return ZeroBasisScalar;

        var basisBlade = new XGaBasisBlade(this, indexSet);

        return sign.IsPositive
            ? basisBlade
            : new XGaSignedBasisBlade(
                basisBlade,
                IntegerSign.Negative
            );
    }

    /// <summary>
    /// Computes the outer (wedge) product (1).
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <returns>The resulting IX GA signed basis blade.</returns>
    public IXGaSignedBasisBlade Op1(params int[] indexList)
    {
        if (indexList.Length == 0)
            return UnitBasisScalar;

        IXGaSignedBasisBlade basisBlade =
            BasisVector(indexList[0]);

        foreach (var index in indexList.Skip(1))
        {
            basisBlade = basisBlade.Op(
                BasisVector(index)
            );

            if (basisBlade.IsZero)
                return ZeroBasisScalar;
        }

        return basisBlade;
    }

    /// <summary>
    /// Computes the outer (wedge) product of this element with <paramref name="indexList"/> (this is the left operand).
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <returns>The outer (wedge) product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade Op(IReadOnlyList<int> indexList)
    {
        return Op(indexList.ToArray());
    }


    
    /// <summary>
    /// Determines whether this object is valid multivector dictionary.
    /// </summary>
    /// <param name="gradeKVectorDictionary">The grade k-vector dictionary.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValidMultivectorDictionary(IReadOnlyDictionary<int, XGaFloat64KVector> gradeKVectorDictionary)
    {
        return gradeKVectorDictionary.Count switch
        {
            0 => gradeKVectorDictionary is EmptyDictionary<int, XGaFloat64KVector>,

            1 => gradeKVectorDictionary is SingleItemDictionary<int, XGaFloat64KVector> dict &&
                 dict.Key >= 0 &&
                 dict.Value.Metric.HasSameSignature(this) &&
                 dict.Value.IsValid(),

            _ => gradeKVectorDictionary.All(p =>
                p.Key >= 0 &&
                p.Value.Metric.HasSameSignature(this) &&
                p.Value.IsValid()
            )
        };
    }

}
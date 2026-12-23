using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.LinearAlgebra.Basis;

/// <summary>
/// Extension and helper methods for basis vector values.
/// </summary>
public static class LinBasisVectorUtils
{
    

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static EGaTerm<T> ToTerm<T>(this EGaBasisBlade basisBlade, Scalar<T> scalar)
    //{
    //    return GaTermComposerUtils.ToTerm(basisBlade, scalar);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static EGaTerm<T> ToTerm<T>(this EGaBasisBlade basisBlade, IScalarProcessor<T> scalarProcessor, T scalarValue)
    //{
    //    return GaTermComposerUtils.ToTerm(basisBlade, scalarProcessor, scalarValue);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static EGaTerm<T> ToTerm<T>(this EGaSignedBasisBlade term, IScalarProcessor<T> scalarProcessor)
    //{
    //    var scalar = term.Sign switch
    //    {
    //        0 => scalarProcessor.CreateScalarZero(),
    //        > 0 => scalarProcessor.CreateScalarOne(),
    //        _ => scalarProcessor.CreateScalarMinusOne()
    //    };

    //    return GaTermComposerUtils.ToTerm(term.BasisBlade, scalar);
    //}
    
    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static EGaTerm<T> ToTerm<T>(this EGaSignedBasisBlade term, IScalarProcessor<T> scalarProcessor, T scalarValue)
    //{
    //    var scalar = term.Sign switch
    //    {
    //        0 => scalarProcessor.CreateScalarZero(),
    //        > 0 => scalarProcessor.CreateScalar(scalarValue),
    //        _ => scalarProcessor.CreateScalar(scalarProcessor.Negative(scalarValue))
    //    };

    //    return GaTermComposerUtils.ToTerm(term.BasisBlade, scalar);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static EGaTerm<T> ToTerm<T>(this EGaSignedBasisBlade term, Scalar<T> scalar)
    //{
    //    return GaTermComposerUtils.ToTerm(term.BasisBlade, scalar * term.Sign);
    //}
    

    /// <summary>
    /// Determines whether this object is valid basis vector index.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisVectorIndex(int basisVectorIndex)
    {
        return basisVectorIndex >= 0;
    }

    /// <summary>
    /// Determines whether this object is valid basis bivector indices.
    /// </summary>
    /// <param name="basisBivectorIndex1">The first basis bivector index.</param>
    /// <param name="basisBivectorIndex2">The second basis bivector index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisBivectorIndices(int basisBivectorIndex1, int basisBivectorIndex2)
    {
        return basisBivectorIndex1 >= 0 && 
               basisBivectorIndex1 < basisBivectorIndex2;
    }
    
    /// <summary>
    /// Determines whether this object is valid basis blade index set.
    /// </summary>
    /// <param name="basisBladeIndexSet">The basis blade index set.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public static bool IsValidBasisBladeIndexSet(IEnumerable<int> basisBladeIndexSet)
    {
        if (basisBladeIndexSet is IndexSet set)
            return set.IsValid();

        var i = -1;
        foreach (var index in basisBladeIndexSet)
        {
            if (i >= index)
                return false;

            i = index;
        }

        return true;
    }


    /// <summary>
    /// Determines whether this object is zero vector vector op.
    /// </summary>
    /// <param name="basisVector1Index">The basis vector 1 index.</param>
    /// <param name="basisVector2Index">The basis vector 2 index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroVectorVectorOp(int basisVector1Index, int basisVector2Index)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVector1Index) &&
            IsValidBasisVectorIndex(basisVector2Index)
        );

        return basisVector1Index == basisVector2Index;
    }
    
    /// <summary>
    /// Determines whether this object is zero vector bivector op.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="basisBivectorIndex1">The first basis bivector index.</param>
    /// <param name="basisBivectorIndex2">The second basis bivector index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroVectorBivectorOp(int basisVectorIndex, int basisBivectorIndex1, int basisBivectorIndex2)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVectorIndex) &&
            IsValidBasisBivectorIndices(basisBivectorIndex1, basisBivectorIndex2)
        );

        return basisVectorIndex == basisBivectorIndex1 ||
               basisVectorIndex == basisBivectorIndex2;
    }
    
    /// <summary>
    /// Determines whether this object is zero vector blade op.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="basisBladeIndexSet">The basis blade index set.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroVectorBladeOp(int basisVectorIndex, IndexSet basisBladeIndexSet)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVectorIndex) &&
            IsValidBasisBladeIndexSet(basisBladeIndexSet)
        );

        return basisBladeIndexSet.Contains(basisVectorIndex);
    }
    
    /// <summary>
    /// Determines whether this object is zero bivector vector op.
    /// </summary>
    /// <param name="basisBivectorIndex1">The first basis bivector index.</param>
    /// <param name="basisBivectorIndex2">The second basis bivector index.</param>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroBivectorVectorOp(int basisBivectorIndex1, int basisBivectorIndex2, int basisVectorIndex)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVectorIndex) &&
            IsValidBasisBivectorIndices(basisBivectorIndex1, basisBivectorIndex2)
        );

        return basisVectorIndex == basisBivectorIndex1 ||
               basisVectorIndex == basisBivectorIndex2;
    }
    
    /// <summary>
    /// Determines whether this object is zero bivector bivector op.
    /// </summary>
    /// <param name="basisBivector1Index1">The basis bivector 1 index 1.</param>
    /// <param name="basisBivector1Index2">The basis bivector 1 index 2.</param>
    /// <param name="basisBivector2Index1">The basis bivector 2 index 1.</param>
    /// <param name="basisBivector2Index2">The basis bivector 2 index 2.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroBivectorBivectorOp(int basisBivector1Index1, int basisBivector1Index2, int basisBivector2Index1, int basisBivector2Index2)
    {
        Debug.Assert(
            IsValidBasisBivectorIndices(basisBivector1Index1, basisBivector1Index2) &&
            IsValidBasisBivectorIndices(basisBivector2Index1, basisBivector2Index2)
        );

        return basisBivector1Index1 == basisBivector2Index1 ||
               basisBivector1Index1 == basisBivector2Index2 ||
               basisBivector1Index2 == basisBivector2Index1 ||
               basisBivector1Index2 == basisBivector2Index2;
    }

    /// <summary>
    /// Determines whether this object is zero bivector blade op.
    /// </summary>
    /// <param name="basisBivectorIndex1">The first basis bivector index.</param>
    /// <param name="basisBivectorIndex2">The second basis bivector index.</param>
    /// <param name="basisBladeIndexSet">The basis blade index set.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroBivectorBladeOp(int basisBivectorIndex1, int basisBivectorIndex2, IndexSet basisBladeIndexSet)
    {
        Debug.Assert(
            IsValidBasisBivectorIndices(basisBivectorIndex1, basisBivectorIndex2) &&
            IsValidBasisBladeIndexSet(basisBladeIndexSet)
        );

        return basisBladeIndexSet.Contains(basisBivectorIndex1) ||
               basisBladeIndexSet.Contains(basisBivectorIndex2);
    }
    
    /// <summary>
    /// Determines whether this object is zero blade vector op.
    /// </summary>
    /// <param name="basisBladeIndexSet">The basis blade index set.</param>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroBladeVectorOp(IndexSet basisBladeIndexSet, int basisVectorIndex)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVectorIndex) &&
            IsValidBasisBladeIndexSet(basisBladeIndexSet)
        );

        return basisBladeIndexSet.Contains(basisVectorIndex);
    }
    
    /// <summary>
    /// Determines whether this object is zero blade bivector op.
    /// </summary>
    /// <param name="basisBladeIndexSet">The basis blade index set.</param>
    /// <param name="basisBivectorIndex1">The first basis bivector index.</param>
    /// <param name="basisBivectorIndex2">The second basis bivector index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroBladeBivectorOp(IndexSet basisBladeIndexSet, int basisBivectorIndex1, int basisBivectorIndex2)
    {
        Debug.Assert(
            IsValidBasisBivectorIndices(basisBivectorIndex1, basisBivectorIndex2) &&
            IsValidBasisBladeIndexSet(basisBladeIndexSet)
        );

        return basisBladeIndexSet.Contains(basisBivectorIndex1) ||
               basisBladeIndexSet.Contains(basisBivectorIndex2);
    }

    /// <summary>
    /// Determines whether this object is zero blade blade op.
    /// </summary>
    /// <param name="basisBlade1IndexSet">The basis blade 1 index set.</param>
    /// <param name="basisBlade2IndexSet">The basis blade 2 index set.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroBladeBladeOp(IndexSet basisBlade1IndexSet, IndexSet basisBlade2IndexSet)
    {
        Debug.Assert(
            IsValidBasisBladeIndexSet(basisBlade1IndexSet) &&
            IsValidBasisBladeIndexSet(basisBlade1IndexSet)
        );

        return basisBlade1IndexSet.SetOverlaps(basisBlade2IndexSet);
    }
    

    /// <summary>
    /// Determines whether this object is zero vector vector Euclidean scalar product.
    /// </summary>
    /// <param name="basisVector1Index">The basis vector 1 index.</param>
    /// <param name="basisVector2Index">The basis vector 2 index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroVectorVectorESp(int basisVector1Index, int basisVector2Index)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVector1Index) &&
            IsValidBasisVectorIndex(basisVector2Index)
        );

        return basisVector1Index != basisVector2Index;
    }
    
    /// <summary>
    /// Determines whether this object is zero vector blade Euclidean scalar product.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="basisBladeIndexSet">The basis blade index set.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroVectorBladeESp(int basisVectorIndex, IndexSet basisBladeIndexSet)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVectorIndex) &&
            IsValidBasisBladeIndexSet(basisBladeIndexSet)
        );

        return basisBladeIndexSet.Count != 1 || 
               basisBladeIndexSet.First() != basisVectorIndex;
    }

    /// <summary>
    /// Determines whether this object is zero blade vector Euclidean scalar product.
    /// </summary>
    /// <param name="basisBladeIndexSet">The basis blade index set.</param>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroBladeVectorESp(IndexSet basisBladeIndexSet, int basisVectorIndex)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVectorIndex) &&
            IsValidBasisBladeIndexSet(basisBladeIndexSet)
        );

        return basisBladeIndexSet.Count != 1 || 
               basisBladeIndexSet.First() != basisVectorIndex;
    }
    
    /// <summary>
    /// Determines whether this object is zero blade blade Euclidean scalar product.
    /// </summary>
    /// <param name="basisBlade1IndexSet">The basis blade 1 index set.</param>
    /// <param name="basisBlade2IndexSet">The basis blade 2 index set.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroBladeBladeESp(IndexSet basisBlade1IndexSet, IndexSet basisBlade2IndexSet)
    {
        Debug.Assert(
            IsValidBasisBladeIndexSet(basisBlade1IndexSet) &&
            IsValidBasisBladeIndexSet(basisBlade2IndexSet)
        );

        return !basisBlade1IndexSet.Equals(basisBlade2IndexSet);
    }
    

    /// <summary>
    /// Determines whether this object is zero vector vector e lcp.
    /// </summary>
    /// <param name="basisVector1Index">The basis vector 1 index.</param>
    /// <param name="basisVector2Index">The basis vector 2 index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroVectorVectorELcp(int basisVector1Index, int basisVector2Index)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVector1Index) &&
            IsValidBasisVectorIndex(basisVector2Index)
        );

        return basisVector1Index != basisVector2Index;
    }
    
    /// <summary>
    /// Determines whether this object is zero vector blade e lcp.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="basisBladeIndexSet">The basis blade index set.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroVectorBladeELcp(int basisVectorIndex, IndexSet basisBladeIndexSet)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVectorIndex) &&
            IsValidBasisBladeIndexSet(basisBladeIndexSet)
        );

        return !basisBladeIndexSet.Contains(basisVectorIndex);
    }

    /// <summary>
    /// Determines whether this object is zero blade vector e lcp.
    /// </summary>
    /// <param name="basisBladeIndexSet">The basis blade index set.</param>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroBladeVectorELcp(IndexSet basisBladeIndexSet, int basisVectorIndex)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVectorIndex) &&
            IsValidBasisBladeIndexSet(basisBladeIndexSet)
        );

        return basisBladeIndexSet.Count switch
        {
            0 => false,
            1 => basisBladeIndexSet.First() != basisVectorIndex,
            _ => true
        };
    }
    
    /// <summary>
    /// Determines whether this object is zero blade blade e lcp.
    /// </summary>
    /// <param name="basisBlade1IndexSet">The basis blade 1 index set.</param>
    /// <param name="basisBlade2IndexSet">The basis blade 2 index set.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroBladeBladeELcp(IndexSet basisBlade1IndexSet, IndexSet basisBlade2IndexSet)
    {
        Debug.Assert(
            IsValidBasisBladeIndexSet(basisBlade1IndexSet) &&
            IsValidBasisBladeIndexSet(basisBlade2IndexSet)
        );

        return !basisBlade2IndexSet.SetIsSupersetOf(basisBlade1IndexSet);
    }
    

    /// <summary>
    /// Determines whether this object is zero vector vector e rcp.
    /// </summary>
    /// <param name="basisVector1Index">The basis vector 1 index.</param>
    /// <param name="basisVector2Index">The basis vector 2 index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroVectorVectorERcp(int basisVector1Index, int basisVector2Index)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVector1Index) &&
            IsValidBasisVectorIndex(basisVector2Index)
        );

        return basisVector1Index != basisVector2Index;
    }

    /// <summary>
    /// Determines whether this object is zero vector blade e rcp.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="basisBladeIndexSet">The basis blade index set.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroVectorBladeERcp(int basisVectorIndex, IndexSet basisBladeIndexSet)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVectorIndex) &&
            IsValidBasisBladeIndexSet(basisBladeIndexSet)
        );

        return basisBladeIndexSet.Count switch
        {
            0 => false,
            1 => basisBladeIndexSet.First() != basisVectorIndex,
            _ => true
        };
    }
    
    /// <summary>
    /// Determines whether this object is zero blade vector e rcp.
    /// </summary>
    /// <param name="basisBladeIndexSet">The basis blade index set.</param>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroBladeVectorERcp(IndexSet basisBladeIndexSet, int basisVectorIndex)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVectorIndex) &&
            IsValidBasisBladeIndexSet(basisBladeIndexSet)
        );

        return !basisBladeIndexSet.Contains(basisVectorIndex);
    }

    /// <summary>
    /// Determines whether this object is zero blade blade e rcp.
    /// </summary>
    /// <param name="basisBlade1IndexSet">The basis blade 1 index set.</param>
    /// <param name="basisBlade2IndexSet">The basis blade 2 index set.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZeroBladeBladeERcp(IndexSet basisBlade1IndexSet, IndexSet basisBlade2IndexSet)
    {
        Debug.Assert(
            IsValidBasisBladeIndexSet(basisBlade1IndexSet) &&
            IsValidBasisBladeIndexSet(basisBlade2IndexSet)
        );

        return !basisBlade1IndexSet.SetIsSupersetOf(basisBlade2IndexSet);
    }


    /// <summary>
    /// Determines whether this object is negative vector vector e gp.
    /// </summary>
    /// <param name="basisVector1Index">The basis vector 1 index.</param>
    /// <param name="basisVector2Index">The basis vector 2 index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNegativeVectorVectorEGp(int basisVector1Index, int basisVector2Index)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVector1Index) &&
            IsValidBasisVectorIndex(basisVector2Index)
        );

        return basisVector1Index > basisVector2Index;
    }
    
    /// <summary>
    /// Determines whether this object is negative vector blade e gp.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="basisBladeIndexSet">The basis blade index set.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNegativeVectorBladeEGp(int basisVectorIndex, IndexSet basisBladeIndexSet)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVectorIndex) &&
            IsValidBasisBladeIndexSet(basisBladeIndexSet)
        );

        if (basisBladeIndexSet.Count == 1)
            return basisVectorIndex > basisBladeIndexSet.First();

        return basisBladeIndexSet
            .TakeWhile(index2 => basisVectorIndex > index2)
            .Aggregate(false, (current, _) => !current);
    }
    
    /// <summary>
    /// Determines whether this object is negative blade vector e gp.
    /// </summary>
    /// <param name="basisBladeIndexSet">The basis blade index set.</param>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNegativeBladeVectorEGp(IndexSet basisBladeIndexSet, int basisVectorIndex)
    {
        Debug.Assert(
            IsValidBasisVectorIndex(basisVectorIndex) &&
            IsValidBasisBladeIndexSet(basisBladeIndexSet)
        );

        if (basisBladeIndexSet.Count == 1)
            return basisBladeIndexSet.First() > basisVectorIndex;

        return basisBladeIndexSet
            .Aggregate(false, (current, index1) => current ^ (index1 > basisVectorIndex));
    }

    /// <summary>
    /// Determines whether this object is negative blade blade e gp.
    /// </summary>
    /// <param name="basisBlade1IndexSet">The basis blade 1 index set.</param>
    /// <param name="basisBlade2IndexSet">The basis blade 2 index set.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNegativeBladeBladeEGp(IndexSet basisBlade1IndexSet, IndexSet basisBlade2IndexSet)
    {
        Debug.Assert(
            IsValidBasisBladeIndexSet(basisBlade1IndexSet) &&
            IsValidBasisBladeIndexSet(basisBlade2IndexSet)
        );

        if (basisBlade1IndexSet.Count == 0)
            return false;

        if (basisBlade2IndexSet.Count == 0)
            return false;

        if (basisBlade1IndexSet.Count == 1)
            return IsNegativeVectorBladeEGp(basisBlade1IndexSet.First(), basisBlade2IndexSet);

        if (basisBlade2IndexSet.Count == 1)
            return IsNegativeBladeVectorEGp(basisBlade1IndexSet, basisBlade2IndexSet.First());

        return basisBlade1IndexSet
            .Reverse()
            .Aggregate(
                false, 
                (isNegative, index1) => isNegative ^ IsNegativeVectorBladeEGp(index1, basisBlade2IndexSet)
            );
    }

    
}
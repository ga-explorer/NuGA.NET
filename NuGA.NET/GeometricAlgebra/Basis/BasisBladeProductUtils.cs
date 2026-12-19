using System.Runtime.CompilerServices;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Basis;

/// <summary>
/// Extension methods and helper functions for basis blade product operations.
/// </summary>
public static class BasisBladeProductUtils
{
    /// <summary>
    /// True if the outer product of the given euclidean basis blades is non-zero
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool OpIsNonZero(this IndexSet id1, IndexSet id2)
    {
        return !id1.SetOverlaps(id2);
    }

    /// <summary>
    /// True if the outer product of the given euclidean basis blades is non-zero
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <param name="id3">The third id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool OpIsNonZero(IndexSet id1, IndexSet id2, IndexSet id3)
    {
        return !id1.SetOverlaps(id2) && 
               !id2.SetOverlaps(id3) &&
               !id3.SetOverlaps(id1);
    }

    /// <summary>
    /// True if the Euclidean geometric product of the given euclidean basis blades is non-zero
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool EGpIsNonZero(this IndexSet id1, IndexSet id2)
    {
        return true;
    }

    /// <summary>
    /// True if the scalar product of the given Euclidean basis blades is non-zero
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ESpIsNonZero(this IndexSet id1, IndexSet id2)
    {
        return id1.Equals(id2);
    }
    
    /// <summary>
    /// True if the left contraction product of the given Euclidean basis blades is non-zero
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ELcpIsNonZero(this IndexSet id1, IndexSet id2)
    {
        return id2.SetIsSupersetOf(id1);
    }

    /// <summary>
    /// True if the right contraction product of the given Euclidean basis blades is non-zero
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ERcpIsNonZero(this IndexSet id1, IndexSet id2)
    {
        return id1.SetIsSupersetOf(id2);
    }
    
    /// <summary>
    /// True if the fat-dot product of the given Euclidean basis blades is non-zero
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool EFdpIsNonZero(this IndexSet id1, IndexSet id2)
    {
        return id1.SetIsSupersetOf(id2) || 
               id2.SetIsSupersetOf(id1);
    }

    /// <summary>
    /// True if the Hestenes inner product of the given Euclidean basis blades is non-zero
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool EHipIsNonZero(this IndexSet id1, IndexSet id2)
    {
        return !id1.IsEmptySet && 
               !id2.IsEmptySet && 
               (id1.SetIsSupersetOf(id2) || id2.SetIsSupersetOf(id1));
    }

    /// <summary>
    /// True if the anti-commutator product of the given Euclidean basis blades is non-zero
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool EAcpIsNonZero(this IndexSet id1, IndexSet id2)
    {
        //A acp B = (AB + BA) / 2
        return EGpIsNegative(id1, id2) == EGpIsNegative(id2, id1);
    }

    /// <summary>
    /// True if the commutator product of the given Euclidean basis blades is non-zero
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ECpIsNonZero(this IndexSet id1, IndexSet id2)
    {
        //A cp B = (AB - BA) / 2
        return EGpIsNegative(id1, id2) != EGpIsNegative(id2, id1);
    }

    /// <summary>
    /// Determines whether this object is non zero tri product left associative.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <param name="id3">The third id.</param>
    /// <param name="isNonZeroProductFunc1">The first is non zero product func.</param>
    /// <param name="isNonZeroProductFunc2">The second is non zero product func.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNonZeroTriProductLeftAssociative(IndexSet id1, IndexSet id2, IndexSet id3, Func<IndexSet, IndexSet, bool> isNonZeroProductFunc1, Func<IndexSet, IndexSet, bool> isNonZeroProductFunc2)
    {
        return isNonZeroProductFunc1(id1, id2) && isNonZeroProductFunc2(id1 ^ id2, id3);
    }

    /// <summary>
    /// Determines whether this object is non zero tri product right associative.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <param name="id3">The third id.</param>
    /// <param name="isNonZeroProductFunc1">The first is non zero product func.</param>
    /// <param name="isNonZeroProductFunc2">The second is non zero product func.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNonZeroTriProductRightAssociative(IndexSet id1, IndexSet id2, IndexSet id3, Func<IndexSet, IndexSet, bool> isNonZeroProductFunc1, Func<IndexSet, IndexSet, bool> isNonZeroProductFunc2)
    {
        return isNonZeroProductFunc1(id1, id2 ^ id3) && isNonZeroProductFunc2(id2, id3);
    }

    /// <summary>
    /// Determines whether this object is non zero Euclidean left contraction Euclidean left contraction la.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <param name="id3">The third id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNonZeroELcpELcpLa(IndexSet id1, IndexSet id2, IndexSet id3)
    {
        return IsNonZeroTriProductLeftAssociative(id1, id2, id3, ELcpIsNonZero, ELcpIsNonZero);
    }

    /// <summary>
    /// Determines whether this object is non zero Euclidean left contraction Euclidean left contraction ra.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <param name="id3">The third id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNonZeroELcpELcpRa(IndexSet id1, IndexSet id2, IndexSet id3)
    {
        return IsNonZeroTriProductRightAssociative(id1, id2, id3, ELcpIsNonZero, ELcpIsNonZero);
    }


    /// <summary>
    /// Given a bit pattern in id1 and id2 this shifts id2 by MaxVSpaceDimension bits to the left and 
    /// appends id1 to combine the two patterns using an OR bitwise operation
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet JoinIDs(IndexSet id1, IndexSet id2)
    {
        return id1 | (id2 << (int) BasisBladeDataLookup.MaxVSpaceDimension);
    }

    /// <summary>
    /// Given a bit pattern in id1 and id2 this shifts id2 by VSpaceDim bits to the left and 
    /// appends id1 to combine the two patterns using an OR bitwise operation
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet JoinIDs(uint vSpaceDimensions, IndexSet id1, IndexSet id2)
    {
        return id1 | (id2 << (int) vSpaceDimensions);
    }


    /// <summary>
    /// Computes the Euclidean geometric product (squared sign).
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign EGpSquaredSign(this IndexSet id)
    {
        return id.SetCountSwapsWithSelf().IsEven()
            ? IntegerSign.Positive 
            : IntegerSign.Negative;
    }
    
    /// <summary>
    /// Find if the Euclidean Geometric Product of two basis blades is -1.
    /// For GAs with dimension less or equal to 16 this is 4 to 24 times faster than computing.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool EGpIsPositive(this IndexSet id1, IndexSet id2)
    {
        return id1.SetCountSwaps(id2).IsEven();
    }

    /// <summary>
    /// Find if the Euclidean Geometric Product of two basis blades is -1.
    /// For GAs with dimension less or equal to 16 this is 4 to 24 times faster than computing.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool EGpIsNegative(this IndexSet id1, IndexSet id2)
    {
        return id1.SetCountSwaps(id2).IsOdd();
    }
    
    /// <summary>
    /// Find if the Euclidean Geometric Product of two basis blades is -1.
    /// For GAs with dimension less or equal to 16 this is 4 to 24 times faster than computing.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool EGpSquaredIsPositive(this IndexSet id)
    {
        return id.SetCountSwapsWithSelf().IsEven();
    }

    /// <summary>
    /// Find if the Euclidean Geometric Product of a basis blade with itself is -1.
    /// For GAs with dimension less or equal to 16 this is 4 to 24 times faster than computing.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool EGpSquaredIsNegative(this IndexSet id1)
    {
        return id1.SetCountSwapsWithSelf().IsOdd();
    }
    
    /// <summary>
    /// Computes the Euclidean geometric product (is positive id).
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting tuple.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Tuple<bool, IndexSet> EGpIsPositiveId(this IndexSet id1, IndexSet id2)
    {
        var (swapCount, indexSet) = id1.SetMergeCountSwaps(id2);

        return new Tuple<bool, IndexSet>(
            swapCount.IsEven(),
            indexSet
        );
    }

    /// <summary>
    /// Computes the Euclidean geometric product (is negative id).
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting tuple.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Tuple<bool, IndexSet> EGpIsNegativeId(this IndexSet id1, IndexSet id2)
    {
        var (swapCount, indexSet) = id1.SetMergeCountSwaps(id2);

        return new Tuple<bool, IndexSet>(
            swapCount.IsOdd(),
            indexSet
        );
    }
 
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean geometric product of two basis blades.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign EGpSign(this IndexSet id1, IndexSet id2)
    {
        return EGpIsNegative(id1, id2) 
            ? IntegerSign.Negative 
            : IntegerSign.Positive;
    }
        
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean geometric product of two basis blades.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <param name="isNegative">If true, the term is negated.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign EGpSign(this IndexSet id1, IndexSet id2, bool isNegative)
    {
        return EGpIsNegative(id1, id2) == isNegative
            ? IntegerSign.Positive
            : IntegerSign.Negative;
    }

    /// <summary>
    /// Computes the Euclidean geometric product (reverse sign).
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign EGpReverseSign(this IndexSet id1, IndexSet id2)
    {
        return EGpSign(id1, id2) * id2.Count.ReverseSignOfGrade();
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the outer (wedge) product of two basis blades.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign OpSign(this IndexSet id1, IndexSet id2)
    {
        return id1.SetOverlaps(id2)
            ? IntegerSign.Zero
            : EGpSign(id1, id2);
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean scalar product of two basis blades.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign ESpSign(this IndexSet id1, IndexSet id2)
    {
        return id1.Equals(id2)
            ? EGpSign(id1, id2)
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean left contraction of two basis blades.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign ELcpSign(this IndexSet id1, IndexSet id2)
    {
        return id2.SetIsSupersetOf(id1)
            ? EGpSign(id1, id2)
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean right contraction of two basis blades.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign ERcpSign(this IndexSet id1, IndexSet id2)
    {
        return id1.SetIsSupersetOf(id2)
            ? EGpSign(id1, id2)
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean fat-dot product of two basis blades.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign EFdpSign(this IndexSet id1, IndexSet id2)
    {
        return id2.SetIsSupersetOf(id1) || id1.SetIsSupersetOf(id2)
            ? EGpSign(id1, id2)
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean Hestenes inner product of two basis blades.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign EHipSign(this IndexSet id1, IndexSet id2)
    {
        return !id1.IsEmptySet && 
               !id2.IsEmptySet && 
               (id2.SetIsSupersetOf(id1) || id1.SetIsSupersetOf(id2))
            ? EGpSign(id1, id2)
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean anti-commutator product of two basis blades.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign EAcpSign(this IndexSet id1, IndexSet id2)
    {
        //A acp B = (AB + BA) / 2
        return EGpIsNegative(id1, id2) == EGpIsNegative(id2, id1)
            ? EGpSign(id1, id2)
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean commutator product of two basis blades.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign ECpSign(this IndexSet id1, IndexSet id2)
    {
        //A cp B = (AB - BA) / 2
        return EGpIsNegative(id1, id2) != EGpIsNegative(id2, id1)
            ? EGpSign(id1, id2)
            : IntegerSign.Zero;
    }

    /// <summary>
    /// Find if the Euclidean Geometric Product of the given basis blades is -1.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <param name="id3">The third id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool EGpIsNegative(IndexSet id1, IndexSet id2, IndexSet id3)
    {
        return EGpIsNegative(id1, id2) != EGpIsNegative(id1 ^ id2, id3);
    }
}
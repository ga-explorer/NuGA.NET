using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.Structures.Combinations;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Basis;

/// <summary>
/// This class include some useful general utilities for computing Combinations
/// of the form C(n, 2)
/// </summary>
public static class BasisBivectorUtils
{
    /// <summary>
    /// Gets the basis bivector ids.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis bivector ids.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> GetBasisBivectorIds(this int vSpaceDimensions)
    {
        if (vSpaceDimensions < 2)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        for (var i2 = 1; i2 < vSpaceDimensions; i2++)
        for (var i1 = 0; i1 < i2; i1++)
            yield return IndexSet.Pair(i1, i2);
    }

    /// <summary>
    /// Gets the basis bivector indices.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis bivector indices.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<ulong> GetBasisBivectorIndices(this int vSpaceDimensions)
    {
        if (vSpaceDimensions < 2)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        return Enumerable.Range(0, vSpaceDimensions * (vSpaceDimensions - 1)).Select(i => (ulong) i);
    }
        
    /// <summary>
    /// Gets the basis bivector vector indices.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis bivector vector indices.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<Pair<ulong>> GetBasisBivectorVectorIndices(this int vSpaceDimensions)
    {
        if (vSpaceDimensions < 2)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        for (var i1 = 0; i1 < vSpaceDimensions - 1; i1++)
        for (var i2 = i1 + 1; i2 < vSpaceDimensions; i2++)
            yield return new Pair<ulong>((ulong)i1, (ulong)i2);
    }

    /// <summary>
    /// Computes the basis bivector index to min v space dimension.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting int.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int BasisBivectorIndexToMinVSpaceDimension(this ulong index)
    {
        return 1 + (int) (0.5d * (1d + Math.Sqrt(1UL + 8UL * index)));
    }

    /// <summary>
    /// Determines whether this object is basis bivector id.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsBasisBivectorId(this IndexSet basisBladeId)
    {
        return basisBladeId.IsPairSet;
    }
    
    /// <summary>
    /// Computes the index pair to bivector id.
    /// </summary>
    /// <param name="indexPair">The index pair.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet IndexPairToBivectorId(this IPair<int> indexPair)
    {
        var index1 = indexPair.Item1;
        var index2 = indexPair.Item2;

        Debug.Assert(index1 >= 0 && index2 >= 0 && index1 != index2);

        return IndexSet.Pair(index1, index2);
    }

    /// <summary>
    /// Computes the index pair to bivector id.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet IndexPairToBivectorId(int index1, int index2)
    {
        Debug.Assert(index1 >= 0 && index2 >= 0 && index1 != index2);

        return IndexSet.Pair(index1, index2);
    }

    /// <summary>
    /// Computes the index pair to bivector id.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet IndexPairToBivectorId(ulong index1, ulong index2)
    {
        Debug.Assert(index1 != index2);

        return IndexSet.Pair((int) index1, (int) index2);
    }
    
    /// <summary>
    /// Computes the basis bivector index to vector indices.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting pair.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<ulong> BasisBivectorIndexToVectorIndices(this ulong index)
    {
        var n2 = (ulong)(0.5d * (1d + Math.Sqrt(1UL + 8UL * index)));
        var n1 = index - ((n2 * (n2 - 1UL)) >> 1);

        return new Pair<ulong>(n1, n2);
    }
        
    /// <summary>
    /// Computes the basis bivector index to vector index 1.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong BasisBivectorIndexToVectorIndex1(this ulong index)
    {
        var n2 = (ulong)(0.5d * (1d + Math.Sqrt(1UL + 8UL * index)));
        var n1 = index - ((n2 * (n2 - 1UL)) >> 1);

        return n1;
    }
        
    /// <summary>
    /// Computes the basis bivector index to vector index 2.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong BasisBivectorIndexToVectorIndex2(this ulong index)
    {
        var n2 = (ulong)(0.5d * (1d + Math.Sqrt(1UL + 8UL * index)));
        //var n1 = index - ((n2 * (n2 - 1UL)) >> 1);

        return n2;
    }
        
    /// <summary>
    /// Computes the basis bivector index to id.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet BasisBivectorIndexToId(this int index)
    {
        var n2 = (ulong)(0.5d * (1d + Math.Sqrt(1UL + 8UL * (ulong)index)));
        var n1 = (ulong)index - ((n2 * (n2 - 1UL)) >> 1);

        return IndexSet.Pair((int) n1, (int) n2);
    }

    /// <summary>
    /// Computes the basis bivector index to id.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet BasisBivectorIndexToId(this ulong index)
    {
        var n2 = (ulong)(0.5d * (1d + Math.Sqrt(1UL + 8UL * index)));
        var n1 = index - ((n2 * (n2 - 1UL)) >> 1);

        return IndexSet.Pair((int) n1, (int) n2);
    }

    /// <summary>
    /// Computes the basis vector indices to bivector index.
    /// </summary>
    /// <param name="basisVectorIndexPair">The basis vector index pair.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong BasisVectorIndicesToBivectorIndex(this Pair<ulong> basisVectorIndexPair)
    {
        var (n1, n2) = basisVectorIndexPair;

        Debug.Assert(n1 != n2);

        return n1 < n2
            ? n1 + ((n2 * (n2 - 1UL)) >> 1)
            : n2 + ((n1 * (n1 - 1UL)) >> 1);
    }

    /// <summary>
    /// Computes the basis vector indices to bivector index.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong BasisVectorIndicesToBivectorIndex(int index1, int index2)
    {
        Debug.Assert(index1 >= 0 && index2 >= 0 && index1 != index2);

        var n1 = (ulong) index1;
        var n2 = (ulong) index2;

        return n1 < n2
            ? n1 + ((n2 * (n2 - 1UL)) >> 1)
            : n2 + ((n1 * (n1 - 1UL)) >> 1);
    }

    /// <summary>
    /// Computes the basis vector indices to bivector index.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong BasisVectorIndicesToBivectorIndex(ulong index1, ulong index2)
    {
        Debug.Assert(index1 != index2);

        return index1 < index2
            ? index1 + ((index2 * (index2 - 1UL)) >> 1)
            : index2 + ((index1 * (index1 - 1UL)) >> 1);
    }

    /// <summary>
    /// Computes the basis bivector id to index.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong BasisBivectorIdToIndex(this IndexSet basisBladeId)
    {
        //var n2 = (ulong) Math.Log(basisBladeId, 2);
        //var n1 = (ulong) Math.Log(basisBladeId - (1UL << (int)n2), 2);
            
        //return n1 + ((n2 * (n2 - 1UL)) >> 1);
        
        return basisBladeId.DecodeCombinadicToUInt64();
    }


        
    /// <summary>
    /// Determines whether this object is valid basis bivector id.
    /// </summary>
    /// <param name="basisBivectorId">The basis bivector id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisBivectorId(this IndexSet basisBivectorId)
    {
        return basisBivectorId.IsPairSet;
    }
        
    /// <summary>
    /// Determines whether this object is valid basis bivector id.
    /// </summary>
    /// <param name="basisBivectorId">The basis bivector id.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisBivectorId(this IndexSet basisBivectorId, uint vSpaceDimensions)
    {
        return basisBivectorId.IsPairSet &&
               basisBivectorId.LastIndex < (int)vSpaceDimensions;
    }
    
    /// <summary>
    /// Determines whether this object is valid basis bivector index.
    /// </summary>
    /// <param name="basisBivectorIndex">The basis bivector index.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisBivectorIndex(ulong basisBivectorIndex, uint vSpaceDimensions)
    {
        var kvDim = vSpaceDimensions.GetBinomialCoefficient(2);

        return basisBivectorIndex < kvDim;
    }
}
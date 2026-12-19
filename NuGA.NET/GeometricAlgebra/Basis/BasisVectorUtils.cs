using System.Runtime.CompilerServices;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Basis;

/// <summary>
/// Extension methods and helper functions for basis vector operations.
/// </summary>
public static class BasisVectorUtils
{
    /// <summary>
    /// Gets the basis vector IDs.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis vector IDs.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> GetBasisVectorIDs(this int vSpaceDimensions)
    {
        return vSpaceDimensions.GetRange(IndexSet.Unit);
    }

    /// <summary>
    /// Gets the basis vector indices.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis vector indices.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<ulong> GetBasisVectorIndices(this int vSpaceDimensions)
    {
        return vSpaceDimensions.GetRange(i => (ulong)i);
    }

    /// <summary>
    /// Computes the basis vector index to min v space dimension.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting uint.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static uint BasisVectorIndexToMinVSpaceDimension(this ulong index)
    {
        return 1U + (uint) index;
    }

    /// <summary>
    /// Find the ID of a basis vector given its index
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet BasisVectorIndexToId(this int index)
    {
        return IndexSet.Unit(index);
    }

    /// <summary>
    /// Find the ID of a basis vector given its index
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet BasisVectorIndexToId(this uint index)
    {
        return IndexSet.Unit((int) index);
    }

    /// <summary>
    /// Find the ID of a basis vector given its index
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet BasisVectorIndexToId(this ulong index)
    {
        return IndexSet.Unit((int) index);
    }
    
    /// <summary>
    /// Computes the basis vector id to index.
    /// </summary>
    /// <param name="basisVectorId">The basis vector id.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong BasisVectorIdToIndex(this IndexSet basisVectorId)
    {
        return basisVectorId.IsUInt64Set
            ? (ulong) basisVectorId.FirstIndex
            : throw new InvalidOperationException();
    }

    /// <summary>
    /// Determines whether this object is basis vector id.
    /// </summary>
    /// <param name="basisVectorId">The basis vector id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsBasisVectorId(this IndexSet basisVectorId)
    {
        return basisVectorId.IsUInt64Set;
    }

    /// <summary>
    /// Determines whether this object is valid basis vector id.
    /// </summary>
    /// <param name="basisVectorId">The basis vector id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisVectorId(this IndexSet basisVectorId)
    {
        return basisVectorId.IsUInt64Set;
    }
        
    /// <summary>
    /// Determines whether this object is valid basis vector id.
    /// </summary>
    /// <param name="basisVectorId">The basis vector id.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisVectorId(this IndexSet basisVectorId, uint vSpaceDimensions)
    {
        return basisVectorId.IsUInt64Set &&
               basisVectorId.FirstIndex < vSpaceDimensions;
    }
        
    /// <summary>
    /// Determines whether this object is valid basis vector index.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisVectorIndex(this int index)
    {
        return index >= 0;
    }
    
    /// <summary>
    /// Determines whether this object is valid basis vector index.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisVectorIndex(this int basisVectorIndex, uint vSpaceDimensions)
    {
        return basisVectorIndex >= 0 && basisVectorIndex < vSpaceDimensions;
    }
    
    /// <summary>
    /// Determines whether this object is valid basis vector index.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisVectorIndex(this ulong basisVectorIndex, uint vSpaceDimensions)
    {
        return basisVectorIndex < vSpaceDimensions;
    }
}
using System.Collections.Immutable;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Dictionary;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra;

/// <summary>
/// Extension methods and helper functions for metric operations.
/// </summary>
public static class XGaMetricUtils
{
    /// <summary>
    /// Determines whether this object is valid vector dictionary.
    /// </summary>
    /// <param name="basisScalarDictionary">The basis scalar dictionary.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidVectorDictionary(this IReadOnlyDictionary<IndexSet, double> basisScalarDictionary)
    {
        return basisScalarDictionary.Count switch
        {
            0 => basisScalarDictionary is EmptyDictionary<IndexSet, double>,

            1 => basisScalarDictionary is SingleItemDictionary<IndexSet, double> dict &&
                 dict.Key.Count == 1 &&
                 dict.Value.IsValid() &&
                 !dict.Value.IsZero(),

            _ => basisScalarDictionary.All(p =>
                p.Key.Count == 1 &&
                p.Value.IsValid() &&
                !p.Value.IsZero()
            )
        };
    }

    /// <summary>
    /// Determines whether this object is valid bivector dictionary.
    /// </summary>
    /// <param name="basisScalarDictionary">The basis scalar dictionary.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBivectorDictionary(this IReadOnlyDictionary<IndexSet, double> basisScalarDictionary)
    {
        return basisScalarDictionary.Count switch
        {
            0 => basisScalarDictionary is EmptyDictionary<IndexSet, double>,

            1 => basisScalarDictionary is SingleItemDictionary<IndexSet, double> dict &&
                 dict.Key.Count == 2 &&
                 dict.Value.IsValid() &&
                 !dict.Value.IsZero(),

            _ => basisScalarDictionary.All(p =>
                p.Key.Count == 2 &&
                p.Value.IsValid() &&
                !p.Value.IsZero()
            )
        };
    }

    /// <summary>
    /// Determines whether this object is valid k-vector dictionary.
    /// </summary>
    /// <param name="basisScalarDictionary">The basis scalar dictionary.</param>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidKVectorDictionary(this IReadOnlyDictionary<IndexSet, double> basisScalarDictionary, int grade)
    {
        if (grade < 3)
            throw new ArgumentOutOfRangeException(nameof(grade));

        return basisScalarDictionary.Count switch
        {
            0 => basisScalarDictionary is EmptyDictionary<IndexSet, double>,

            1 => basisScalarDictionary is SingleItemDictionary<IndexSet, double> dict &&
                 dict.Key.Count == grade &&
                 dict.Value.IsValid() &&
                 !dict.Value.IsZero(),

            _ => basisScalarDictionary.All(p =>
                p.Key.Count == grade &&
                p.Value.IsValid() &&
                !p.Value.IsZero()
            )
        };
    }

    /// <summary>
    /// Determines whether this object is valid multivector dictionary.
    /// </summary>
    /// <param name="basisScalarDictionary">The basis scalar dictionary.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidMultivectorDictionary(this IReadOnlyDictionary<IndexSet, double> basisScalarDictionary)
    {
        return basisScalarDictionary.Count switch
        {
            0 => basisScalarDictionary is EmptyDictionary<IndexSet, double>,

            1 => basisScalarDictionary is SingleItemDictionary<IndexSet, double> dict &&
                 dict.Value.IsValid() &&
                 !dict.Value.IsZero(),

            _ => basisScalarDictionary.All(p =>
                p.Value.IsValid() &&
                !p.Value.IsZero()
            )
        };
    }

    
    /// <summary>
    /// Computes the order by grade index.
    /// </summary>
    /// <typeparam name="T">The scalar type.</typeparam>
    /// <param name="termsList">The terms list.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<KeyValuePair<ulong, T>> OrderByGradeIndex<T>(this IEnumerable<KeyValuePair<ulong, T>> termsList)
    {
        var termsArray = termsList.ToArray();

        if (termsArray.Length == 0)
            return termsArray;

        var bitsCount = termsArray
            .Max(t => t.Key)
            .LastOneBitPosition() + 1;

        if (bitsCount == 0)
            return termsArray;

        return termsArray
            .OrderBy(t => t.Key.Grade())
            .ThenByDescending(t => t.Key.ReversePrefixBits(bitsCount));
    }

    /// <summary>
    /// Computes the order by grade index.
    /// </summary>
    /// <typeparam name="T">The scalar type.</typeparam>
    /// <param name="termsList">The terms list.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<KeyValuePair<IndexSet, T>> OrderByGradeIndex<T>(this IEnumerable<KeyValuePair<IndexSet, T>> termsList)
    {
        var termsArray = 
            termsList.ToImmutableArray();

        if (termsArray.Length == 0)
            return termsArray;

        var maxIndex = 
            termsArray.Max(t => 
                t.Key.VSpaceDimensions()
            ) - 1;

        if (maxIndex <= 0)
            return termsArray;

        return termsArray
            .OrderBy(t => t.Key.Grade())
            .ThenByDescending(t => t.Key.MapIndicesByValue(i => maxIndex - i));
    }

    /// <summary>
    /// Computes the order by id.
    /// </summary>
    /// <typeparam name="T">The scalar type.</typeparam>
    /// <param name="termsList">The terms list.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<KeyValuePair<ulong, T>> OrderById<T>(this IEnumerable<KeyValuePair<ulong, T>> termsList)
    {
        return termsList.OrderBy(
            t => t.Key
        );
    }
        
    /// <summary>
    /// Computes the order by id.
    /// </summary>
    /// <typeparam name="T">The scalar type.</typeparam>
    /// <param name="termsList">The terms list.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<KeyValuePair<IndexSet, T>> OrderById<T>(this IEnumerable<KeyValuePair<IndexSet, T>> termsList)
    {
        return termsList.OrderBy(
            t => t.Key
        );
    }
}
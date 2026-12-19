using System.Runtime.CompilerServices;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

/// <summary>
/// Extension methods and helper functions for bivector operations.
/// </summary>
public static class XGaFloat64BivectorUtils
{
    /// <summary>
    /// Creates the bivector dictionary.
    /// </summary>
    /// <param name="inputDictionary">The input dictionary.</param>
    /// <returns>The bivector dictionary.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static Dictionary<IndexSet, double> CreateBivectorDictionary(this IReadOnlyDictionary<IndexPair, double> inputDictionary)
    {
        var basisScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (key, value) in inputDictionary)
            basisScalarDictionary.Add(key.ToPairIndexSet(), value);

        return basisScalarDictionary;
    }

    /// <summary>
    /// Creates the bivector dictionary.
    /// </summary>
    /// <param name="inputDictionary">The input dictionary.</param>
    /// <returns>The bivector dictionary.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static Dictionary<IndexSet, double> CreateBivectorDictionary(this IReadOnlyDictionary<Int32Pair, double> inputDictionary)
    {
        var basisScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (key, value) in inputDictionary)
            basisScalarDictionary.Add(key.ToPairIndexSet(), value);

        return basisScalarDictionary;
    }

    

}
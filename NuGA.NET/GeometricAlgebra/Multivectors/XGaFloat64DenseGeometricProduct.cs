using System.Numerics;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

/// <summary>
/// A fast path for geometric products with many pairs of terms and few basis vectors. The products of the pairs are
/// accumulated in an array indexed by the bit pattern of the resulting basis blade, instead of a dictionary. The terms
/// are added in the same order as in the general path, so both give the same results.
/// </summary>
internal static class XGaFloat64DenseGeometricProduct
{
    /// <summary>The largest number of basis vectors: the array has 2ⁿ items.</summary>
    private const int MaxDimensions = 12;

    /// <summary>Below this number of pairs, the general path is used.</summary>
    private const int MinPairCount = 48;

    /// <summary>
    /// Adds the terms of the geometric product of two multivectors to a composer, if the fast path is worthwhile.
    /// </summary>
    /// <param name="composer">The composer that receives the terms.</param>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <param name="useEuclideanMetric">True for the Euclidean product, false for the metric of the composer.</param>
    /// <param name="grade">The only grade to add, or -1 for all grades.</param>
    /// <returns>True if the terms were added, false if the caller has to use the general path.</returns>
    public static bool TryAddTerms(XGaFloat64MultivectorComposer composer, XGaFloat64Multivector mv1, XGaFloat64Multivector mv2, bool useEuclideanMetric, int grade = -1)
    {
        var pairCount = (long)mv1.Count * mv2.Count;

        if (pairCount < MinPairCount || !TryGetTerms(mv1, out var ids1, out var scalars1, out var union1) || !TryGetTerms(mv2, out var ids2, out var scalars2, out var union2))
            return false;

        var dimensions = 64 - BitOperations.LeadingZeroCount(union1 | union2);

        if (dimensions > MaxDimensions || 1L << dimensions > 4 * pairCount)
            return false;

        var products = new double[1 << dimensions];

        composer.Metric.AccumulateGp(ids1, scalars1, ids2, scalars2, useEuclideanMetric, products);

        for (var id = 0; id < products.Length; id++)
            if (!products[id].IsZero() && (grade < 0 || BitOperations.PopCount((uint)id) == grade))
                composer.AddTerm(IndexSet.CreateFromUInt64Pattern((ulong)id), products[id]);

        return true;
    }

    private static bool TryGetTerms(XGaFloat64Multivector mv, out ulong[] ids, out double[] scalars, out ulong union)
    {
        ids = new ulong[mv.Count];
        scalars = new double[mv.Count];
        union = 0;

        var i = 0;
        foreach (var (id, scalar) in mv.IdScalarPairs)
        {
            if (!id.IsUInt64Set)
                return false;

            ids[i] = id.Index.BitPattern;
            scalars[i] = scalar;
            union |= ids[i];
            i++;
        }

        return true;
    }
}

using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Random;

namespace NuGA.NET.GeometricAlgebra;

/// <summary>
/// Extension methods and helper functions for random operations.
/// </summary>
public static class XGaRandomUtils
{
    /// <summary>
    /// Gets the basis vector id.
    /// </summary>
    /// <param name="randomGenerator">The random number generator.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis vector id.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet GetBasisVectorId(this Random randomGenerator, int vSpaceDimensions)
    {
        return randomGenerator.GetInt32(0, vSpaceDimensions).ToUnitIndexSet();
    }

    /// <summary>
    /// Gets the distinct basis vector IDs.
    /// </summary>
    /// <param name="randomGenerator">The random number generator.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="count">The number of items.</param>
    /// <returns>The distinct basis vector IDs.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet[] GetDistinctBasisVectorIDs(this Random randomGenerator, int vSpaceDimensions, int count)
    {
        return randomGenerator
            .GetDistinctIndices(count, vSpaceDimensions)
            .Select(i => i.ToUnitIndexSet())
            .ToArray();
    }


    /// <summary>
    /// Gets the vector.
    /// </summary>
    /// <param name="randomGenerator">The random number generator.</param>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Vector GetXGaVector(this Random randomGenerator, XGaFloat64Processor processor, int vSpaceDimensions)
    {
        var count = randomGenerator.GetInt32(0, vSpaceDimensions);

        return processor.Vector(
            randomGenerator
                .GetDistinctBasisVectorIDs(vSpaceDimensions, count)
                .ToDictionary(
                    id => id, 
                    _ => randomGenerator.GetFloat64()
                )
            );
    }


    /// <summary>
    /// Gets the bivector blade.
    /// </summary>
    /// <param name="randomGenerator">The random number generator.</param>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The bivector blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Bivector GetXGaBivectorBlade(this Random randomGenerator, XGaFloat64Processor processor, int vSpaceDimensions)
    {
        var v1 = randomGenerator.GetXGaVector(processor, vSpaceDimensions);
        var v2 = randomGenerator.GetXGaVector(processor, vSpaceDimensions);

        return v1.Op(v2);
    }
    
    
    /// <summary>
    /// Gets the trivector blade.
    /// </summary>
    /// <param name="randomGenerator">The random number generator.</param>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The trivector blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64KVector GetXGaTrivectorBlade(this Random randomGenerator, XGaFloat64Processor processor, int vSpaceDimensions)
    {
        var v1 = randomGenerator.GetXGaVector(processor, vSpaceDimensions);
        var v2 = randomGenerator.GetXGaVector(processor, vSpaceDimensions);
        var v3 = randomGenerator.GetXGaVector(processor, vSpaceDimensions);

        return v1.Op(v2).Op(v3);
    }
    
}
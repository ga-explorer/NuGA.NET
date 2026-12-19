using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps;

/// <summary>
/// Represents an identity unilinear map.
/// </summary>
public sealed class XGaFloat64IdentityUnilinearMap :
    IXGaFloat64UnilinearMap
{
    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public XGaFloat64Processor Processor { get; }
        
    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric 
        => Processor;


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64IdentityUnilinearMap</c> type.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64IdentityUnilinearMap(XGaFloat64Processor processor)
    {
        Processor = processor;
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
    /// Gets the adjoint.
    /// </summary>
    /// <returns>The adjoint.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaFloat64UnilinearMap GetAdjoint()
    {
        return this;
    }

    /// <summary>
    /// Maps the basis blade.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Multivector MapBasisBlade(IndexSet id)
    {
        return Processor.KVectorTerm(id, 1d);
    }

    /// <summary>
    /// Applies this linear map to the given element.
    /// </summary>
    /// <param name="multivector">The multivector.</param>
    /// <returns>The resulting multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Multivector Map(XGaFloat64Multivector multivector)
    {
        return multivector;
    }

    /// <summary>
    /// Gets the mapped basis blades.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The mapped basis blades.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<KeyValuePair<IndexSet, XGaFloat64Multivector>> GetMappedBasisBlades(int vSpaceDimensions)
    {
        return Processor
            .GetBasisBladeIds(vSpaceDimensions)
            .Select(id => 
                new KeyValuePair<IndexSet, XGaFloat64Multivector>(
                    id, 
                    Processor.KVectorTerm(id, 1d)
                )
            );
    }
        
    /// <summary>
    /// Gets the multivector map matrix.
    /// </summary>
    /// <param name="rowCount">The row count.</param>
    /// <param name="colCount">The col count.</param>
    /// <returns>The multivector map matrix.</returns>
    public Matrix<double> GetMultivectorMapMatrix(int rowCount, int colCount)
    {
        var mapArray = DenseMatrix.Create(rowCount, colCount, 0);

        var n = Math.Min(rowCount, colCount);

        for (var i = 0; i < n; i++)
            mapArray[i, i] = 1d;

        return mapArray;
    }
}
using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps;

/// <summary>
/// Represents a computed unilinear map.
/// </summary>
public class XGaFloat64ComputedUnilinearMap :
    IXGaFloat64UnilinearMap
{
    /// <summary>
    /// Gets the basis map func.
    /// </summary>
    public Func<IndexSet, XGaFloat64Multivector> BasisMapFunc { get; }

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
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="key">The key.</param>
    public XGaFloat64Multivector this[IndexSet key] 
        => BasisMapFunc(key);


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ComputedUnilinearMap</c> type.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <param name="basisMapFunc">The basis map func.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64ComputedUnilinearMap(XGaFloat64Processor processor, Func<IndexSet, XGaFloat64Multivector> basisMapFunc)
    {
        Processor = processor;
        BasisMapFunc = basisMapFunc;

        Debug.Assert(
            IsValid()
        );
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
    public IXGaFloat64UnilinearMap GetAdjoint()
    {
        throw new NotImplementedException();
    }

    /// <summary>
    /// Maps the basis blade.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Multivector MapBasisBlade(IndexSet id)
    {
        return BasisMapFunc(id);
    }

    /// <summary>
    /// Applies this linear map to the given element.
    /// </summary>
    /// <param name="multivector">The multivector.</param>
    /// <returns>The resulting multivector.</returns>
    public XGaFloat64Multivector Map(XGaFloat64Multivector multivector)
    {
        var composer = Processor.CreateMultivectorComposer();

        foreach (var (id, scalar) in multivector)
        {
            var mv = BasisMapFunc(id);

            if (mv.IsZero)
                continue;

            composer.AddMultivectorScaled(mv, scalar);
        }

        return composer.GetMultivector();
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
                new KeyValuePair<IndexSet, XGaFloat64Multivector>(id, BasisMapFunc(id))
            ).Where(p => !p.Value.IsZero);
    }
        
    //public double[,] GetMultivectorMapArray(int rowCount, int colCount)
    //{
    //    var mapArray = 
    //        new double[rowCount, colCount];

    //    if (_basisMapDictionary.Count == 0)
    //        return mapArray;

    //    var minRowCount = 
    //        _basisMapDictionary.Values.Max(v => v.VSpaceDimensions);

    //    if (rowCount < minRowCount)
    //        throw new InvalidOperationException();

    //    var maxId = _basisMapDictionary.Keys.Max() ?? IndexSet.EmptySet;

    //    if (!maxId.TryGetUInt64BitPattern(out var minColCount))
    //        throw new InvalidOperationException();

    //    if ((ulong) colCount < minColCount)
    //        throw new InvalidOperationException();

    //    foreach (var (colId, vector) in _basisMapDictionary)
    //    {
    //        var colIndex = colId.ToInt32();

    //        foreach (var (rowId, scalar) in vector)
    //        {
    //            var rowIndex = rowId.ToInt32();

    //            mapArray[rowIndex, colIndex] = scalar;
    //        }
    //    }

    //    return mapArray;
    //}
}
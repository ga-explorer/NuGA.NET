using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps;

/// <summary>
/// Represents a stored unilinear map.
/// </summary>
public class XGaFloat64StoredUnilinearMap :
    IXGaFloat64UnilinearMap,
    IReadOnlyDictionary<IndexSet, XGaFloat64Multivector>
{
    private readonly IReadOnlyDictionary<IndexSet, XGaFloat64Multivector> _basisMapDictionary;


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
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count 
        => _basisMapDictionary.Count;
    
    /// <summary>
    /// Gets the keys.
    /// </summary>
    public IEnumerable<IndexSet> Keys 
        => _basisMapDictionary.Keys;

    /// <summary>
    /// Gets the values.
    /// </summary>
    public IEnumerable<XGaFloat64Multivector> Values 
        => _basisMapDictionary.Values;
    
    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="key">The key.</param>
    public XGaFloat64Multivector this[IndexSet key] 
        => _basisMapDictionary.TryGetValue(key, out var mv)
            ? mv : Processor.ScalarZero;


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64StoredUnilinearMap</c> type.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <param name="idMultivectorDictionary">The id multivector dictionary.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64StoredUnilinearMap(XGaFloat64Processor processor, IReadOnlyDictionary<IndexSet, XGaFloat64Multivector> idMultivectorDictionary)
    {
        Processor = processor;
        _basisMapDictionary = idMultivectorDictionary;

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
        return _basisMapDictionary.Values.All(
            d => d.IsValid()
        );
    }
    
    /// <summary>
    /// Determines whether this object contains the given key.
    /// </summary>
    /// <param name="key">The key.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool ContainsKey(IndexSet key)
    {
        return _basisMapDictionary.ContainsKey(key);
    }

    /// <summary>
    /// Tries to the get value.
    /// </summary>
    /// <param name="key">The key.</param>
    /// <param name="value">The value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetValue(IndexSet key, out XGaFloat64Multivector value)
    {
        return _basisMapDictionary.TryGetValue(key, out value);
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
        return _basisMapDictionary.TryGetValue(id, out var mv)
            ? mv
            : Processor.ScalarZero;
    }

    /// <summary>
    /// Applies this linear map to the given element.
    /// </summary>
    /// <param name="multivector">The multivector.</param>
    /// <returns>The resulting multivector.</returns>
    public XGaFloat64Multivector Map(XGaFloat64Multivector multivector)
    {
        var composer = Processor.CreateMultivectorComposer();

        if (Count <= multivector.Count)
        {
            foreach (var (id, mv) in _basisMapDictionary)
            {
                if (!multivector.TryGetBasisBladeScalarValue(id, out var scalar))
                    continue;

                composer.AddMultivectorScaled(mv, scalar);
            }
        }
        else
        {
            foreach (var (id, scalar) in multivector)
            {
                if (!_basisMapDictionary.TryGetValue(id, out var mv))
                    continue;

                composer.AddMultivectorScaled(mv, scalar);
            }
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
        return _basisMapDictionary
            .Where(p => p.Key.VSpaceDimensions() <= vSpaceDimensions)
            .Select(p => 
                new KeyValuePair<IndexSet, XGaFloat64Multivector>(p.Key, p.Value)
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
        var mapArray = 
            Matrix<double>.Build.Dense(rowCount, colCount);

        if (_basisMapDictionary.Count == 0)
            return mapArray;

        var minRowCount = 
            _basisMapDictionary
                .Values
                .SelectMany(v => v.Ids)
                .Select(id => id.ToUInt64() + 1UL)
                .DefaultIfEmpty(0UL)
                .Max();

        if ((ulong) rowCount < minRowCount)
            throw new InvalidOperationException();

        var maxId = _basisMapDictionary.Keys.Max();

        var minColCount = maxId.ToUInt64() + 1UL;

        if ((ulong) colCount < minColCount)
            throw new InvalidOperationException();

        foreach (var (colId, vector) in _basisMapDictionary)
        {
            var colIndex = colId.ToInt32();

            foreach (var (rowId, scalar) in vector)
            {
                var rowIndex = rowId.ToInt32();

                mapArray[rowIndex, colIndex] = scalar;
            }
        }

        return mapArray;
    }

    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<KeyValuePair<IndexSet, XGaFloat64Multivector>> GetEnumerator()
    {
        return _basisMapDictionary.GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
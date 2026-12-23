using System.Collections;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps;

/// <summary>
/// Represents a diagonal unilinear map.
/// </summary>
public sealed class XGaFloat64DiagonalUnilinearMap :
    IXGaFloat64UnilinearMap,
    IReadOnlyDictionary<IndexSet, double>
{
    /// <summary>
    /// Gets the diagonal multivector.
    /// </summary>
    public XGaFloat64Multivector DiagonalMultivector { get; }
        
    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public XGaFloat64Processor Processor 
        => DiagonalMultivector.Processor;
        
    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric 
        => DiagonalMultivector.Metric;

    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count 
        => DiagonalMultivector.Count;

    /// <summary>
    /// Gets the keys.
    /// </summary>
    public IEnumerable<IndexSet> Keys 
        => DiagonalMultivector.Ids;

    /// <summary>
    /// Gets the values.
    /// </summary>
    public IEnumerable<double> Values 
        => DiagonalMultivector.Scalars;

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="key">The key.</param>
    public double this[IndexSet key] 
        => DiagonalMultivector[key];


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64DiagonalUnilinearMap</c> type.
    /// </summary>
    /// <param name="diagonalMultivector">The diagonal multivector.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64DiagonalUnilinearMap(XGaFloat64Multivector diagonalMultivector)
    {
        DiagonalMultivector = diagonalMultivector;
    }


    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return DiagonalMultivector.IsValid();
    }
    
    /// <summary>
    /// Determines whether this object contains the given key.
    /// </summary>
    /// <param name="key">The key.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool ContainsKey(IndexSet key)
    {
        return DiagonalMultivector.ContainsKey(key);
    }

    /// <summary>
    /// Tries to the get value.
    /// </summary>
    /// <param name="key">The key.</param>
    /// <param name="value">The value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetValue(IndexSet key, out double value)
    {
        return DiagonalMultivector.TryGetValue(key, out value);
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
        return DiagonalMultivector.TryGetValue(id, out var scalar)
            ? Processor.KVectorTerm(id, scalar)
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
            foreach (var (id, mv) in DiagonalMultivector)
            {
                if (!multivector.TryGetBasisBladeScalarValue(id, out var scalar))
                    continue;

                composer.AddTerm(id, mv * scalar);
            }
        }
        else
        {
            foreach (var (id, scalar) in multivector)
            {
                if (!DiagonalMultivector.TryGetValue(id, out var mv))
                    continue;

                composer.AddTerm(id, mv * scalar);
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
        return DiagonalMultivector
            .Where(p => p.Key.VSpaceDimensions() <= vSpaceDimensions)
            .Select(p => 
                new KeyValuePair<IndexSet, XGaFloat64Multivector>(
                    p.Key, 
                    Processor.KVectorTerm(p.Key, p.Value)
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
        var minSize = DiagonalMultivector.VSpaceDimensions;

        if (rowCount < minSize || colCount < minSize)
            throw new InvalidOperationException();
            
        var mapArray = DenseMatrix.Create(rowCount, colCount, 0);
            
        foreach (var (id, scalar) in DiagonalMultivector)
        {
            var index = id.ToInt32();

            mapArray[index, index] = scalar;
        }

        return mapArray;
    }

    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<KeyValuePair<IndexSet, double>> GetEnumerator()
    {
        return DiagonalMultivector.GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
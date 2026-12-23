using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

/// <summary>
/// Represents a repeated scalar vector dictionary.
/// </summary>
public sealed record XGaFloat64RepeatedScalarVectorDictionary :
    IReadOnlyDictionary<IndexSet, double>
{
    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count { get; }
        
    /// <summary>
    /// Gets the value.
    /// </summary>
    public double Value { get; }
    
    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="key">The key.</param>
    public double this[IndexSet key]
    {
        get
        {
            Debug.Assert(key.Count == 1);

            var index = key.FirstIndex;

            return index >= 0 && index < Count 
                ? Value 
                : throw new KeyNotFoundException();
        }
    }

    /// <summary>
    /// Gets the keys.
    /// </summary>
    public IEnumerable<IndexSet> Keys 
        => Count.GetRange().Select(index => index.ToUnitIndexSet());

    /// <summary>
    /// Gets the values.
    /// </summary>
    public IEnumerable<double> Values
        => Enumerable.Repeat(Value, Count);


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64RepeatedScalarVectorDictionary</c> type.
    /// </summary>
    /// <param name="count">The number of items.</param>
    /// <param name="value">The value.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64RepeatedScalarVectorDictionary(int count, double value)
    {
        Count = count;
        Value = value;
    }

    /// <summary>
    /// Computes the deconstruct.
    /// </summary>
    /// <param name="count">The number of items.</param>
    /// <param name="value">The value.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Deconstruct(out int count, out double value)
    {
        count = Count;
        value = Value;
    }

        
    /// <summary>
    /// Determines whether this object contains the given key.
    /// </summary>
    /// <param name="key">The key.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool ContainsKey(IndexSet key)
    {
        if (key.Count != 1) return false;

        var index = key.FirstIndex;

        return index >= 0 && index < Count;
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
        if (ContainsKey(key))
        {
            value = Value;
            return true;
        }

        value = default;
        return false;
    }

        
    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<KeyValuePair<IndexSet, double>> GetEnumerator()
    {
        return Count
            .GetRange()
            .Select(index => new KeyValuePair<IndexSet,double>(
                    index.ToUnitIndexSet(), 
                    Value
                )
            ).GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
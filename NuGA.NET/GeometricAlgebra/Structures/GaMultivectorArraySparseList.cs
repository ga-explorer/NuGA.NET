using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Structures;

/// <summary>
/// Represents a GA multivector array sparse list.
/// </summary>
public sealed class GaMultivectorArraySparseList : 
    IReadOnlyCollection<double>
{
    private readonly Dictionary<Pair<ulong>, double> _numbersDictionary
        = new Dictionary<Pair<ulong>, double>();


    /// <summary>
    /// Gets the GA space dimension 1.
    /// </summary>
    public ulong GaSpaceDimension1 { get; }

    /// <summary>
    /// Gets the GA space dimension 2.
    /// </summary>
    public ulong GaSpaceDimension2 { get; }

    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count 
        => _numbersDictionary.Count;

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    public double this[ulong index1, ulong index2]
    {
        get
        {
            if (index1 >= GaSpaceDimension1)
                throw new IndexOutOfRangeException();

            if (index2 >= GaSpaceDimension2)
                throw new IndexOutOfRangeException();

            var index = new Pair<ulong>(index1, index2);

            return _numbersDictionary.TryGetValue(index, out var number) 
                ? number : 0d;
        }
        set
        {
            if (index1 >= GaSpaceDimension1)
                throw new IndexOutOfRangeException();

            if (index2 >= GaSpaceDimension2)
                throw new IndexOutOfRangeException();

            Debug.Assert(!double.IsNaN(value));

            var index = new Pair<ulong>(index1, index2);

            if (value == 0)
                _numbersDictionary.Remove(index);

            else if (_numbersDictionary.ContainsKey(index))
                _numbersDictionary[index] = value;

            else
                _numbersDictionary.Add(index, value);
        }
    }
        
    /// <summary>
    /// Gets the stored IDs.
    /// </summary>
    public IEnumerable<Pair<ulong>> StoredIDs
        => _numbersDictionary.Keys;

    /// <summary>
    /// Gets the stored numbers.
    /// </summary>
    public IEnumerable<double> StoredNumbers 
        => _numbersDictionary.Values;

    /// <summary>
    /// Gets the stored id scalar pairs.
    /// </summary>
    public IEnumerable<KeyValuePair<Pair<ulong>, double>> StoredIdScalarPairs
        => _numbersDictionary;


    /// <summary>
    /// Initializes a new instance of the <c>GaMultivectorArraySparseList</c> type.
    /// </summary>
    /// <param name="gaSpaceDimension1">The first GA space dimension.</param>
    /// <param name="gaSpaceDimension2">The second GA space dimension.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorArraySparseList(ulong gaSpaceDimension1, ulong gaSpaceDimension2)
    {
        GaSpaceDimension1 = gaSpaceDimension1;
        GaSpaceDimension2 = gaSpaceDimension2;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private GaMultivectorArraySparseList(ulong gaSpaceDimension1, ulong gaSpaceDimension2, Dictionary<Pair<ulong>, double> numbersDictionary)
    {
        GaSpaceDimension1 = gaSpaceDimension1;
        GaSpaceDimension2 = gaSpaceDimension2;
        _numbersDictionary = numbersDictionary;
    }


    /// <summary>
    /// Clears the given operand.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Clear()
    {
        _numbersDictionary.Clear();
    }
        
    /// <summary>
    /// Determines whether this object contains stored id.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool ContainsStoredId(ulong id1, ulong id2)
    {
        var id = new Pair<ulong>(id1, id2);

        return _numbersDictionary.ContainsKey(id);
    }

    /// <summary>
    /// Tries to the get stored number.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <param name="number">The number.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetStoredNumber(ulong id1, ulong id2, out double number)
    {
        var id = new Pair<ulong>(id1, id2);

        return _numbersDictionary.TryGetValue(id, out number);
    }


    /// <summary>
    /// Maps the numbers.
    /// </summary>
    /// <param name="numberMapping">The number mapping.</param>
    /// <returns>The resulting GA multivector array sparse list.</returns>
    public GaMultivectorArraySparseList MapNumbers(Func<double, double> numberMapping)
    {
        var numbersDictionary = new Dictionary<Pair<ulong>, double>();

        foreach (var (id, scalar) in _numbersDictionary)
        {
            var scalar1 = numberMapping(scalar);

            if (scalar1 != 0)
                numbersDictionary.Add(id, scalar1);
        }

        return new GaMultivectorArraySparseList(GaSpaceDimension1, GaSpaceDimension2, numbersDictionary);
    }
        
    /// <summary>
    /// Maps the numbers.
    /// </summary>
    /// <param name="numberMapping">The number mapping.</param>
    /// <returns>The resulting GA multivector array sparse list.</returns>
    public GaMultivectorArraySparseList MapNumbers(Func<ulong, ulong, double, double> numberMapping)
    {
        var numbersDictionary = new Dictionary<Pair<ulong>, double>();

        foreach (var (id, scalar) in _numbersDictionary)
        {
            var scalar1 = numberMapping(id.Item1, id.Item2, scalar);

            if (scalar1 != 0)
                numbersDictionary.Add(id, scalar1);
        }

        return new GaMultivectorArraySparseList(GaSpaceDimension1, GaSpaceDimension2, numbersDictionary);
    }


    /// <summary>
    /// Filters by id.
    /// </summary>
    /// <param name="filterPredicate">The filter predicate.</param>
    /// <returns>The resulting GA multivector array sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorArraySparseList FilterById(Func<ulong, ulong, bool> filterPredicate)
    {
        var numbersDictionary =
            _numbersDictionary
                .Where(p => filterPredicate(p.Key.Item1, p.Key.Item2))
                .ToDictionary(p => p.Key, p => p.Value);

        return new GaMultivectorArraySparseList(GaSpaceDimension1, GaSpaceDimension2, numbersDictionary);
    }
        
    /// <summary>
    /// Filters by number.
    /// </summary>
    /// <param name="filterPredicate">The filter predicate.</param>
    /// <returns>The resulting GA multivector array sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorArraySparseList FilterByNumber(Predicate<double> filterPredicate)
    {
        var numbersDictionary =
            _numbersDictionary
                .Where(p => filterPredicate(p.Value))
                .ToDictionary(p => p.Key, p => p.Value);

        return new GaMultivectorArraySparseList(GaSpaceDimension1, GaSpaceDimension2, numbersDictionary);
    }
        
    /// <summary>
    /// Filters by id number.
    /// </summary>
    /// <param name="filterPredicate">The filter predicate.</param>
    /// <returns>The resulting GA multivector array sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorArraySparseList FilterByIdNumber(Func<ulong, ulong, double, bool> filterPredicate)
    {
        var numbersDictionary =
            _numbersDictionary
                .Where(p => filterPredicate(p.Key.Item1, p.Key.Item2, p.Value))
                .ToDictionary(p => p.Key, p => p.Value);

        return new GaMultivectorArraySparseList(GaSpaceDimension1, GaSpaceDimension2, numbersDictionary);
    }


    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<double> GetEnumerator()
    {
        for (var j = 0UL; j < GaSpaceDimension2; j++)
        for (var i = 0UL; i < GaSpaceDimension1; i++)
            yield return this[i, j];
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
using System.Collections;
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Structures;

/// <summary>
/// Represents a GA multivector sparse list.
/// </summary>
public sealed class GaMultivectorSparseList :
    IReadOnlyCollection<double>
{
    private readonly Dictionary<ulong, double> _numbersDictionary
        = new Dictionary<ulong, double>();


    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count 
        => _numbersDictionary.Count;

    /// <summary>
    /// Gets the dimension of the smallest base vector space containing all basis vectors used by this object.
    /// </summary>
    public uint VSpaceDimensions 
        => (uint) BitOperations.TrailingZeroCount(GaSpaceDimensions);

    /// <summary>
    /// Gets the GA space dimensions.
    /// </summary>
    public ulong GaSpaceDimensions { get; }

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    public double this[uint grade, ulong index]
    {
        get
        {
            var id = BasisBladeDataLookup.BasisBladeId(grade, index);

            return this[id];
        }
        set
        {
            var id = BasisBladeDataLookup.BasisBladeId(grade, index);

            this[id] = value;
        }
    }

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    public double this[ulong id]
    {
        get
        {
            Debug.Assert(id < GaSpaceDimensions);

            return _numbersDictionary.TryGetValue(id, out var number) 
                ? number : 0d;
        }
        set
        {
            Debug.Assert(value.IsValid() && id < GaSpaceDimensions);

            if (_numbersDictionary.ContainsKey(id))
            {
                if (value == 0)
                    _numbersDictionary.Remove(id);
                else
                    _numbersDictionary[id] = value;
            }

            else if (value != 0)
                _numbersDictionary.Add(id, value);
        }
    }

    /// <summary>
    /// Gets the stored pairs count.
    /// </summary>
    public int StoredPairsCount 
        => _numbersDictionary.Count;

    /// <summary>
    /// Gets the stored IDs.
    /// </summary>
    public IEnumerable<ulong> StoredIDs 
        => _numbersDictionary.Keys;

    /// <summary>
    /// Gets the stored numbers.
    /// </summary>
    public IEnumerable<double> StoredNumbers 
        => _numbersDictionary.Values;

    /// <summary>
    /// Gets the stored id number pairs.
    /// </summary>
    public IEnumerable<KeyValuePair<ulong, double>> StoredIdNumberPairs
        => _numbersDictionary;


    /// <summary>
    /// Initializes a new instance of the <c>GaMultivectorSparseList</c> type.
    /// </summary>
    /// <param name="gaSpaceDimensions">The GA space dimensions.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorSparseList(ulong gaSpaceDimensions)
    {
        if (BitOperations.PopCount(gaSpaceDimensions) != 1)
            throw new ArgumentException(nameof(gaSpaceDimensions));

        GaSpaceDimensions = gaSpaceDimensions;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private GaMultivectorSparseList(ulong gaSpaceDimensions, Dictionary<ulong, double> numbersDictionary)
    {
        if (BitOperations.PopCount(gaSpaceDimensions) != 1)
            throw new ArgumentException(nameof(gaSpaceDimensions));

        GaSpaceDimensions = gaSpaceDimensions;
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
        
    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public GaFloat64SparseMultivectorList RemoveNumbers()
    //{
    //    var keys = 
    //        _numbersDictionary
    //            .Where(p => p.Value == 0d)
    //            .Select(p => p.Key)
    //            .ToArray();

    //    foreach (var key in keys)
    //        _numbersDictionary.Remove(key);

    //    return this;
    //}

    /// <summary>
    /// Removes the near zero numbers.
    /// </summary>
    /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
    /// <returns>The resulting GA multivector sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorSparseList RemoveNearZeroNumbers(double tolerance)
    {
        var keys = 
            _numbersDictionary
                .Where(p => p.Value.IsNearZero(tolerance))
                .Select(p => p.Key)
                .ToArray();

        foreach (var key in keys)
            _numbersDictionary.Remove(key);

        return this;
    }

    /// <summary>
    /// Determines whether this object contains stored id.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool ContainsStoredId(ulong id)
    {
        return _numbersDictionary.ContainsKey(id);
    }

    /// <summary>
    /// Tries to the get stored number.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="number">The number.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetStoredNumber(ulong id, out double number)
    {
        return _numbersDictionary.TryGetValue(id, out number);
    }

    /// <summary>
    /// Gets the id scalar records.
    /// </summary>
    /// <returns>The id scalar records.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<Tuple<ulong, double>> GetIdScalarRecords()
    {
        return _numbersDictionary.Select(
            p => new Tuple<ulong, double>(p.Key, p.Value)
        );
    }


    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="idScalarRecord">The id scalar record.</param>
    /// <returns>The resulting GA multivector sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorSparseList AddTerm(Tuple<ulong, double> idScalarRecord)
    {
        var (id, scalar) = idScalarRecord;

        Debug.Assert(scalar.IsValid() && id < GaSpaceDimensions);

        if (scalar == 0d) return this;

        if (_numbersDictionary.TryGetValue(id, out var scalar1))
        {
            scalar1 += scalar;

            if (scalar1 == 0d)
                _numbersDictionary.Remove(id);
            else
                _numbersDictionary[id] = scalar1;
        }
        else
            _numbersDictionary.Add(id, scalar);

        return this;
    }
        
    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="idScalarRecord">The id scalar record.</param>
    /// <returns>The resulting GA multivector sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorSparseList SubtractTerm(Tuple<ulong, double> idScalarRecord)
    {
        var (id, scalar) = idScalarRecord;

        Debug.Assert(scalar.IsValid() && id < GaSpaceDimensions);

        if (scalar == 0d) return this;

        if (_numbersDictionary.TryGetValue(id, out var scalar1))
        {
            scalar1 -= scalar;

            if (scalar1 == 0d)
                _numbersDictionary.Remove(id);
            else
                _numbersDictionary[id] = scalar1;
        }
        else
            _numbersDictionary.Add(id, -scalar);

        return this;
    }

    /// <summary>
    /// Adds the terms.
    /// </summary>
    /// <param name="idScalarRecords">The id scalar records.</param>
    /// <returns>The resulting GA multivector sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorSparseList AddTerms(IEnumerable<Tuple<ulong, double>> idScalarRecords)
    {
        foreach (var (id, scalar) in idScalarRecords)
        {
            Debug.Assert(scalar.IsValid() && id < GaSpaceDimensions);

            if (scalar == 0) return this;

            if (_numbersDictionary.TryGetValue(id, out var scalar1))
            {
                scalar1 += scalar;

                if (scalar1 == 0d)
                    _numbersDictionary.Remove(id);
                else
                    _numbersDictionary[id] = scalar1;
            }
            else
                _numbersDictionary.Add(id, scalar);
        }

        return this;
    }
        
    /// <summary>
    /// Subtracts the terms.
    /// </summary>
    /// <param name="idScalarRecords">The id scalar records.</param>
    /// <returns>The resulting GA multivector sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorSparseList SubtractTerms(IEnumerable<Tuple<ulong, double>> idScalarRecords)
    {
        foreach (var (id, scalar) in idScalarRecords)
        {
            Debug.Assert(scalar.IsValid() && id < GaSpaceDimensions);

            if (scalar == 0) return this;

            if (_numbersDictionary.TryGetValue(id, out var scalar1))
            {
                scalar1 -= scalar;

                if (scalar1 == 0d)
                    _numbersDictionary.Remove(id);
                else
                    _numbersDictionary[id] = scalar1;
            }
            else
                _numbersDictionary.Add(id, -scalar);
        }

        return this;
    }


    /// <summary>
    /// Maps the numbers.
    /// </summary>
    /// <param name="numberMapping">The number mapping.</param>
    /// <returns>The resulting GA multivector sparse list.</returns>
    public GaMultivectorSparseList MapNumbers(Func<double, double> numberMapping)
    {
        var numbersDictionary = new Dictionary<ulong, double>();

        foreach (var (id, scalar) in _numbersDictionary)
        {
            var scalar1 = numberMapping(scalar);

            if (scalar1 != 0)
                numbersDictionary.Add(id, scalar1);
        }

        return new GaMultivectorSparseList(GaSpaceDimensions, numbersDictionary);
    }
        
    /// <summary>
    /// Maps the numbers.
    /// </summary>
    /// <param name="numberMapping">The number mapping.</param>
    /// <returns>The resulting GA multivector sparse list.</returns>
    public GaMultivectorSparseList MapNumbers(Func<ulong, double, double> numberMapping)
    {
        var numbersDictionary = new Dictionary<ulong, double>();

        foreach (var (id, scalar) in _numbersDictionary)
        {
            var scalar1 = numberMapping(id, scalar);

            if (scalar1 != 0)
                numbersDictionary.Add(id, scalar1);
        }

        return new GaMultivectorSparseList(GaSpaceDimensions, numbersDictionary);
    }


    /// <summary>
    /// Filters by id.
    /// </summary>
    /// <param name="filterPredicate">The filter predicate.</param>
    /// <returns>The resulting GA multivector sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorSparseList FilterById(Predicate<ulong> filterPredicate)
    {
        var numbersDictionary =
            _numbersDictionary
                .Where(p => filterPredicate(p.Key))
                .ToDictionary(p => p.Key, p => p.Value);

        return new GaMultivectorSparseList(GaSpaceDimensions, numbersDictionary);
    }
        
    /// <summary>
    /// Filters by number.
    /// </summary>
    /// <param name="filterPredicate">The filter predicate.</param>
    /// <returns>The resulting GA multivector sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorSparseList FilterByNumber(Predicate<double> filterPredicate)
    {
        var numbersDictionary =
            _numbersDictionary
                .Where(p => filterPredicate(p.Value))
                .ToDictionary(p => p.Key, p => p.Value);

        return new GaMultivectorSparseList(GaSpaceDimensions, numbersDictionary);
    }
        
    /// <summary>
    /// Filters by id number.
    /// </summary>
    /// <param name="filterPredicate">The filter predicate.</param>
    /// <returns>The resulting GA multivector sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorSparseList FilterByIdNumber(Func<ulong, double, bool> filterPredicate)
    {
        var numbersDictionary =
            _numbersDictionary
                .Where(p => filterPredicate(p.Key, p.Value))
                .ToDictionary(p => p.Key, p => p.Value);

        return new GaMultivectorSparseList(GaSpaceDimensions, numbersDictionary);
    }

    /// <summary>
    /// Gets the max number magnitude id.
    /// </summary>
    /// <returns>The max number magnitude id.</returns>
    public ulong GetMaxNumberMagnitudeId()
    {
        if (_numbersDictionary.Count == 0)
            throw new InvalidOperationException();

        var (maxValueId, maxValue) = _numbersDictionary.First();
        maxValue = maxValue.Abs();

        foreach (var (id, number) in _numbersDictionary)
        {
            var absNumber = number.Abs();

            if (absNumber <= maxValue) continue;

            maxValue = absNumber;
            maxValueId = id;
        }

        return maxValueId;
    }
        
    /// <summary>
    /// Gets the min number magnitude id.
    /// </summary>
    /// <returns>The min number magnitude id.</returns>
    public ulong GetMinNumberMagnitudeId()
    {
        if (_numbersDictionary.Count == 0)
            throw new InvalidOperationException();

        var (minValueId, minValue) = _numbersDictionary.First();
        minValue = minValue.Abs();

        if (minValue == 0d) return minValueId;

        foreach (var (id, number) in _numbersDictionary)
        {
            var absNumber = number.Abs();

            if (absNumber >= minValue) continue;

            minValue = absNumber;
            minValueId = id;

            if (minValue == 0d) return minValueId;
        }

        return minValueId;
    }


    /// <summary>
    /// Creates the binary trie.
    /// </summary>
    /// <returns>The binary trie.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaMultivectorBinaryTrie CreateBinaryTrie()
    {
        return new GaMultivectorBinaryTrie(
            (int) VSpaceDimensions,
            _numbersDictionary
        );
    }


    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<double> GetEnumerator()
    {
        for (var i = 0UL; i < GaSpaceDimensions; i++)
            yield return this[i];
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
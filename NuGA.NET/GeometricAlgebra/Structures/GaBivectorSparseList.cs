using System.Collections;
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Structures;

/// <summary>
/// Represents a GA bivector sparse list.
/// </summary>
public sealed class GaBivectorSparseList :
    IReadOnlyCollection<double>
{
    private readonly Dictionary<Pair<ulong>, double> _numbersDictionary
        = new Dictionary<Pair<ulong>, double>();


    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count 
        => _numbersDictionary.Count;

    /// <summary>
    /// Gets the GA space dimensions.
    /// </summary>
    public ulong GaSpaceDimensions { get; }

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    public double this[ulong index1, ulong index2]
    {
        get
        {
            Debug.Assert(
                index1 < GaSpaceDimensions && 
                index2 < GaSpaceDimensions
            );

            if (index1 < index2)
            {
                var index = new Pair<ulong>(index1, index2);

                return _numbersDictionary.TryGetValue(index, out var number)
                    ? number
                    : 0d;
            }
                
            if (index1 > index2)
            {
                var index = new Pair<ulong>(index2, index1);

                return _numbersDictionary.TryGetValue(index, out var number)
                    ? -number
                    : 0d;
            }

            return 0;
        }
        set
        {
            Debug.Assert(
                index1 < GaSpaceDimensions && 
                index2 < GaSpaceDimensions && 
                value.IsValid()
            );

            if (index1 < index2)
            {
                var index = new Pair<ulong>(index1, index2);

                if (_numbersDictionary.ContainsKey(index))
                {
                    if (value == 0d)
                        _numbersDictionary.Remove(index);
                    else
                        _numbersDictionary[index] = value;
                }
                else if (value != 0d)
                    _numbersDictionary.Add(index, value);
            }
            else if (index1 > index2)
            {
                var index = new Pair<ulong>(index2, index1);

                if (_numbersDictionary.ContainsKey(index))
                {
                    if (value == 0d)
                        _numbersDictionary.Remove(index);
                    else
                        _numbersDictionary[index] = -value;
                }
                else if (value != 0d)
                    _numbersDictionary.Add(index, -value);
            }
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
        => _numbersDictionary.Keys.Select(
            indexPair => 
                (1UL << (int) indexPair.Item1) | 
                (1UL << (int) indexPair.Item2)
        );

    /// <summary>
    /// Gets the stored numbers.
    /// </summary>
    public IEnumerable<double> StoredNumbers 
        => _numbersDictionary.Values;

    /// <summary>
    /// Gets the stored id number pairs.
    /// </summary>
    public IEnumerable<KeyValuePair<ulong, double>> StoredIdNumberPairs
        => _numbersDictionary.Select(
            p => 
                new KeyValuePair<ulong, double>(
                    (1UL << (int) p.Key.Item1) | 
                    (1UL << (int) p.Key.Item2),
                    p.Value
                )
        );


    /// <summary>
    /// Initializes a new instance of the <c>GaBivectorSparseList</c> type.
    /// </summary>
    /// <param name="gaSpaceDimensions">The GA space dimensions.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaBivectorSparseList(ulong gaSpaceDimensions)
    {
        if (BitOperations.PopCount(gaSpaceDimensions) != 1)
            throw new ArgumentException(nameof(gaSpaceDimensions));

        GaSpaceDimensions = gaSpaceDimensions;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private GaBivectorSparseList(ulong gaSpaceDimensions, Dictionary<Pair<ulong>, double> numbersDictionary)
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

    /// <summary>
    /// Removes the near zero numbers.
    /// </summary>
    /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
    /// <returns>The resulting GA bivector sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaBivectorSparseList RemoveNearZeroNumbers(double tolerance)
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
    public bool ContainsStoredId(Pair<ulong> id)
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
    public bool TryGetStoredNumber(Pair<ulong> id, out double number)
    {
        return _numbersDictionary.TryGetValue(id, out number);
    }


    /// <summary>
    /// Maps the numbers.
    /// </summary>
    /// <param name="numberMapping">The number mapping.</param>
    /// <returns>The resulting GA bivector sparse list.</returns>
    public GaBivectorSparseList MapNumbers(Func<double, double> numberMapping)
    {
        var numbersDictionary = new Dictionary<Pair<ulong>, double>();

        foreach (var (id, scalar) in _numbersDictionary)
        {
            var scalar1 = numberMapping(scalar);

            if (scalar1 != 0)
                numbersDictionary.Add(id, scalar1);
        }

        return new GaBivectorSparseList(GaSpaceDimensions, numbersDictionary);
    }
        
    /// <summary>
    /// Maps the numbers.
    /// </summary>
    /// <param name="numberMapping">The number mapping.</param>
    /// <returns>The resulting GA bivector sparse list.</returns>
    public GaBivectorSparseList MapNumbers(Func<ulong, ulong, double, double> numberMapping)
    {
        var numbersDictionary = new Dictionary<Pair<ulong>, double>();

        foreach (var (id, scalar) in _numbersDictionary)
        {
            var scalar1 = numberMapping(id.Item1, id.Item2, scalar);

            if (scalar1 != 0)
                numbersDictionary.Add(id, scalar1);
        }

        return new GaBivectorSparseList(GaSpaceDimensions, numbersDictionary);
    }


    /// <summary>
    /// Filters by id.
    /// </summary>
    /// <param name="filterPredicate">The filter predicate.</param>
    /// <returns>The resulting GA bivector sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaBivectorSparseList FilterById(Func<ulong, ulong, bool> filterPredicate)
    {
        var numbersDictionary =
            _numbersDictionary
                .Where(p => filterPredicate(p.Key.Item1, p.Key.Item2))
                .ToDictionary(p => p.Key, p => p.Value);

        return new GaBivectorSparseList(GaSpaceDimensions, numbersDictionary);
    }
        
    /// <summary>
    /// Filters by number.
    /// </summary>
    /// <param name="filterPredicate">The filter predicate.</param>
    /// <returns>The resulting GA bivector sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaBivectorSparseList FilterByNumber(Predicate<double> filterPredicate)
    {
        var numbersDictionary =
            _numbersDictionary
                .Where(p => filterPredicate(p.Value))
                .ToDictionary(p => p.Key, p => p.Value);

        return new GaBivectorSparseList(GaSpaceDimensions, numbersDictionary);
    }
        
    /// <summary>
    /// Filters by id number.
    /// </summary>
    /// <param name="filterPredicate">The filter predicate.</param>
    /// <returns>The resulting GA bivector sparse list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public GaBivectorSparseList FilterByIdNumber(Func<ulong, ulong, double, bool> filterPredicate)
    {
        var numbersDictionary =
            _numbersDictionary
                .Where(p => filterPredicate(p.Key.Item1, p.Key.Item2, p.Value))
                .ToDictionary(p => p.Key, p => p.Value);

        return new GaBivectorSparseList(GaSpaceDimensions, numbersDictionary);
    }

    /// <summary>
    /// Gets the max number magnitude id.
    /// </summary>
    /// <returns>The max number magnitude id.</returns>
    public Pair<ulong> GetMaxNumberMagnitudeId()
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
    public Pair<ulong> GetMinNumberMagnitudeId()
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
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<double> GetEnumerator()
    {
        for (var i = 0UL; i < GaSpaceDimensions - 1; i++)
        for (var j = i + 1; j < GaSpaceDimensions; j++)
            yield return this[i, j];
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
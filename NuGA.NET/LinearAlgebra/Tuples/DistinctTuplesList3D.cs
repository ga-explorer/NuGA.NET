using System.Collections;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Structures.Dictionary;

namespace NuGA.NET.LinearAlgebra.Tuples;

/// <summary>
/// Represents a distinct tuples list 3-D.
/// </summary>
public class DistinctTuplesList3D
    : IReadOnlyList<LinFloat64Vector3D>
{
    private readonly Dictionary3Keys<double, int> _tupleIndicesTable =
        new Dictionary3Keys<double, int>();

    private readonly List<LinFloat64Vector3D> _tuplesList;


    /// <summary>
    /// Gets the count.
    /// </summary>
    public int Count 
        => _tupleIndicesTable.Count;

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index">The index.</param>
    public LinFloat64Vector3D this[int index]
    {
        get => _tuplesList[index];
        set
        {
            var oldTuple = _tuplesList[index];

            if (_tupleIndicesTable.TryGetValue(value.Item1, value.Item2, value.Item3, out var tupleIndex) && tupleIndex != index)
                throw new InvalidOperationException();

            _tuplesList[index] = value;

            _tupleIndicesTable.Remove(oldTuple.Item1, oldTuple.Item2, oldTuple.Item3);
            _tupleIndicesTable.Add(value.Item1, value.Item2, value.Item3, index);
        }
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="DistinctTuplesList3D"/> type.
    /// </summary>
    public DistinctTuplesList3D()
    {
        _tuplesList = [];
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="DistinctTuplesList3D"/> type.
    /// </summary>
    /// <param name="capacity">The capacity.</param>
    public DistinctTuplesList3D(int capacity)
    {
        _tuplesList = new List<LinFloat64Vector3D>(capacity);
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="DistinctTuplesList3D"/> type.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    public DistinctTuplesList3D(LinFloat64Vector3D tuple)
    {
        _tuplesList = [];

        AddTuple(tuple);
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="DistinctTuplesList3D"/> type.
    /// </summary>
    /// <param name="tuplesList">The tuples list.</param>
    public DistinctTuplesList3D(params LinFloat64Vector3D[] tuplesList)
    {
        _tuplesList = new List<LinFloat64Vector3D>(tuplesList.Length);

        AddTuples(tuplesList);
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="DistinctTuplesList3D"/> type.
    /// </summary>
    /// <param name="tuplesList">The tuples list.</param>
    public DistinctTuplesList3D(IEnumerable<LinFloat64Vector3D> tuplesList)
    {
        _tuplesList = [];

        AddTuples(tuplesList);
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="DistinctTuplesList3D"/> type.
    /// </summary>
    /// <param name="tuplesList">The tuples list.</param>
    public DistinctTuplesList3D(DistinctTuplesList3D tuplesList)
    {
        foreach (var pair in tuplesList._tupleIndicesTable)
            _tupleIndicesTable.Add(
                pair.Key.Item1,
                pair.Key.Item2,
                pair.Key.Item3,
                pair.Value
            );

        _tuplesList = new List<LinFloat64Vector3D>(tuplesList._tuplesList);
    }


    /// <summary>
    /// Clears the value.
    /// </summary>
    /// <returns>The result.</returns>
    public DistinctTuplesList3D Clear()
    {
        _tupleIndicesTable.Clear();
        _tuplesList.Clear();

        return this;
    }

    /// <summary>
    /// Adds the tuple.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The result.</returns>
    public KeyValuePair<int, LinFloat64Vector3D> AddTuple(double x, double y, double z)
    {
        if (_tupleIndicesTable.TryGetValue(x, y, z, out var tupleIndex))
            return new KeyValuePair<int, LinFloat64Vector3D>(
                tupleIndex,
                _tuplesList[tupleIndex]
            );

        tupleIndex = _tuplesList.Count;
        var tuple = LinFloat64Vector3D.Create(x, y, z);

        _tuplesList.Add(tuple);
        _tupleIndicesTable.Add(x, y, z, tupleIndex);

        return new KeyValuePair<int, LinFloat64Vector3D>(
            tupleIndex,
            tuple
        );
    }

    /// <summary>
    /// Adds the tuple.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public KeyValuePair<int, LinFloat64Vector3D> AddTuple(LinFloat64Vector3D tuple)
    {
        if (_tupleIndicesTable.TryGetValue(tuple.Item1, tuple.Item2, tuple.Item3, out var tupleIndex))
            return new KeyValuePair<int, LinFloat64Vector3D>(
                tupleIndex,
                _tuplesList[tupleIndex]
            );

        tupleIndex = _tuplesList.Count;

        _tuplesList.Add(tuple);
        _tupleIndicesTable.Add(tuple.Item1, tuple.Item2, tuple.Item3, tupleIndex);

        return new KeyValuePair<int, LinFloat64Vector3D>(
            tupleIndex,
            tuple
        );
    }

    /// <summary>
    /// Adds the tuples.
    /// </summary>
    /// <param name="tuplesList">The tuples list.</param>
    /// <returns>The result.</returns>
    public IEnumerable<KeyValuePair<int, LinFloat64Vector3D>> AddTuples(IEnumerable<LinFloat64Vector3D> tuplesList)
    {
        return tuplesList.Select(AddTuple).ToArray();
    }

    /// <summary>
    /// Adds the tuples.
    /// </summary>
    /// <param name="tuplesList">The tuples list.</param>
    /// <returns>The result.</returns>
    public KeyValuePair<int, LinFloat64Vector3D>[] AddTuples(params LinFloat64Vector3D[] tuplesList)
    {
        return tuplesList.Select(AddTuple).ToArray();
    }

    /// <summary>
    /// Gets the tuple.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3D GetTuple(double x, double y, double z)
    {
        var tupleIndex = _tupleIndicesTable[x, y, z];

        return _tuplesList[tupleIndex];
    }

    /// <summary>
    /// Gets the tuple.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector3D GetTuple(LinFloat64Vector3D tuple)
    {
        var tupleIndex = _tupleIndicesTable[tuple.Item1, tuple.Item2, tuple.Item3];

        return _tuplesList[tupleIndex];
    }

    /// <summary>
    /// Gets the tuple index.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The result.</returns>
    public int GetTupleIndex(double x, double y, double z)
    {
        return _tupleIndicesTable[x, y, z];
    }

    /// <summary>
    /// Gets the tuple index.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public int GetTupleIndex(LinFloat64Vector3D tuple)
    {
        return _tupleIndicesTable[tuple.Item1, tuple.Item2, tuple.Item3];
    }

    /// <summary>
    /// Gets the tuple with index.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The result.</returns>
    public KeyValuePair<int, LinFloat64Vector3D> GetTupleWithIndex(double x, double y, double z)
    {
        var tupleIndex = _tupleIndicesTable[x, y, z];

        return new KeyValuePair<int, LinFloat64Vector3D>(
            tupleIndex,
            _tuplesList[tupleIndex]
        );
    }

    /// <summary>
    /// Gets the tuple with index.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public KeyValuePair<int, LinFloat64Vector3D> GetTupleWithIndex(LinFloat64Vector3D tuple)
    {
        var tupleIndex = _tupleIndicesTable[tuple.Item1, tuple.Item2, tuple.Item3];

        return new KeyValuePair<int, LinFloat64Vector3D>(
            tupleIndex,
            _tuplesList[tupleIndex]
        );
    }

    /// <summary>
    /// Gets the or add tuple index.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The result.</returns>
    public int GetOrAddTupleIndex(double x, double y, double z)
    {
        if (_tupleIndicesTable.TryGetValue(x, y, z, out var tupleIndex))
            return tupleIndex;

        tupleIndex = _tuplesList.Count;
        var tuple = LinFloat64Vector3D.Create(x, y, z);

        _tuplesList.Add(tuple);
        _tupleIndicesTable.Add(x, y, z, tupleIndex);

        return tupleIndex;
    }

    /// <summary>
    /// Gets the or add tuple index.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public int GetOrAddTupleIndex(LinFloat64Vector3D tuple)
    {
        if (_tupleIndicesTable.TryGetValue(tuple.Item1, tuple.Item2, tuple.Item3, out var tupleIndex))
            return tupleIndex;

        tupleIndex = _tuplesList.Count;

        _tuplesList.Add(tuple);
        _tupleIndicesTable.Add(tuple.Item1, tuple.Item2, tuple.Item3, tupleIndex);

        return tupleIndex;
    }

    /// <summary>
    /// Gets the or add tuple with index.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <returns>The result.</returns>
    public KeyValuePair<int, LinFloat64Vector3D> GetOrAddTupleWithIndex(double x, double y, double z)
    {
        if (_tupleIndicesTable.TryGetValue(x, y, z, out var tupleIndex))
            return new KeyValuePair<int, LinFloat64Vector3D>(
                tupleIndex,
                _tuplesList[tupleIndex]
            );

        tupleIndex = _tuplesList.Count;
        var tuple = LinFloat64Vector3D.Create(x, y, z);

        _tuplesList.Add(tuple);
        _tupleIndicesTable.Add(x, y, z, tupleIndex);

        return new KeyValuePair<int, LinFloat64Vector3D>(
            tupleIndex,
            tuple
        );
    }

    /// <summary>
    /// Gets the or add tuple with index.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public KeyValuePair<int, LinFloat64Vector3D> GetOrAddTupleWithIndex(LinFloat64Vector3D tuple)
    {
        if (_tupleIndicesTable.TryGetValue(tuple.Item1, tuple.Item2, tuple.Item3, out var tupleIndex))
            return new KeyValuePair<int, LinFloat64Vector3D>(
                tupleIndex,
                _tuplesList[tupleIndex]
            );

        tupleIndex = _tuplesList.Count;

        _tuplesList.Add(tuple);
        _tupleIndicesTable.Add(tuple.Item1, tuple.Item2, tuple.Item3, tupleIndex);

        return new KeyValuePair<int, LinFloat64Vector3D>(
            tupleIndex,
            tuple
        );
    }

    /// <summary>
    /// Tries to get tuple; returns whether it succeeded.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <param name="outputTuple">The output tuple.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool TryGetTuple(double x, double y, double z, out LinFloat64Vector3D outputTuple)
    {
        if (_tupleIndicesTable.TryGetValue(x, y, z, out var tupleIndex))
        {
            outputTuple = _tuplesList[tupleIndex];
            return true;
        }

        outputTuple = LinFloat64Vector3D.Zero;
        return false;
    }

    /// <summary>
    /// Tries to get tuple; returns whether it succeeded.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <param name="outputTuple">The output tuple.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool TryGetTuple(LinFloat64Vector3D tuple, out LinFloat64Vector3D outputTuple)
    {
        if (_tupleIndicesTable.TryGetValue(tuple.Item1, tuple.Item2, tuple.Item3, out var tupleIndex))
        {
            outputTuple = _tuplesList[tupleIndex];
            return true;
        }

        outputTuple = LinFloat64Vector3D.Zero;
        return false;
    }

    /// <summary>
    /// Tries to get tuple index; returns whether it succeeded.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <param name="tupleIndex">The tuple index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool TryGetTupleIndex(double x, double y, double z, out int tupleIndex)
    {
        return _tupleIndicesTable.TryGetValue(x, y, z, out tupleIndex);
    }

    /// <summary>
    /// Tries to get tuple index; returns whether it succeeded.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <param name="tupleIndex">The tuple index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool TryGetTupleIndex(LinFloat64Vector3D tuple, out int tupleIndex)
    {
        return _tupleIndicesTable.TryGetValue(tuple.Item1, tuple.Item2, tuple.Item3, out tupleIndex);
    }

    /// <summary>
    /// Tries to get tuple with index; returns whether it succeeded.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="z">The z.</param>
    /// <param name="tupleWithIndex">The tuple with index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool TryGetTupleWithIndex(double x, double y, double z, out KeyValuePair<int, LinFloat64Vector3D> tupleWithIndex)
    {
        if (_tupleIndicesTable.TryGetValue(x, y, z, out var tupleIndex))
        {
            tupleWithIndex = new KeyValuePair<int, LinFloat64Vector3D>(
                tupleIndex,
                _tuplesList[tupleIndex]
            );

            return true;
        }

        tupleWithIndex = new KeyValuePair<int, LinFloat64Vector3D>(-1, LinFloat64Vector3D.Zero);
        return false;
    }

    /// <summary>
    /// Tries to get tuple with index; returns whether it succeeded.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <param name="tupleWithIndex">The tuple with index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool TryGetTupleWithIndex(LinFloat64Vector3D tuple, out KeyValuePair<int, LinFloat64Vector3D> tupleWithIndex)
    {
        if (_tupleIndicesTable.TryGetValue(tuple.Item1, tuple.Item2, tuple.Item3, out var tupleIndex))
        {
            tupleWithIndex = new KeyValuePair<int, LinFloat64Vector3D>(
                tupleIndex,
                _tuplesList[tupleIndex]
            );

            return true;
        }

        tupleWithIndex = new KeyValuePair<int, LinFloat64Vector3D>(-1, LinFloat64Vector3D.Zero);
        return false;
    }

    /// <summary>
    /// Determines whether contains index.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool ContainsIndex(int index)
    {
        return index >= 0 && index < _tuplesList.Count;
    }

    /// <summary>
    /// Determines whether this object contains the given indices.
    /// </summary>
    /// <param name="index1">The first index.</param>
    /// <param name="index2">The second index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool ContainsIndices(int index1, int index2)
    {
        return index1 >= 0 && index1 < _tuplesList.Count &&
               index2 >= 0 && index2 < _tuplesList.Count;
    }

    /// <summary>
    /// Determines whether this object contains the given indices.
    /// </summary>
    /// <param name="index1">The first index.</param>
    /// <param name="index2">The second index.</param>
    /// <param name="index3">The third index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool ContainsIndices(int index1, int index2, int index3)
    {
        return index1 >= 0 && index1 < _tuplesList.Count &&
               index2 >= 0 && index2 < _tuplesList.Count &&
               index3 >= 0 && index3 < _tuplesList.Count;
    }


    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    public IEnumerator<LinFloat64Vector3D> GetEnumerator()
    {
        return _tuplesList.GetEnumerator();
    }

    IEnumerator IEnumerable.GetEnumerator()
    {
        return _tuplesList.GetEnumerator();
    }
}
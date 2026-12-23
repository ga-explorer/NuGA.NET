using System.Collections;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Dictionary;

namespace NuGA.NET.LinearAlgebra.Tuples;

/// <summary>
/// Represents a distinct tuples list 2-D.
/// </summary>
public class DistinctTuplesList2D : IReadOnlyCollection<ILinFloat64Vector2D>
{
    private readonly Dictionary2Keys<double, int> _tupleIndicesTable =
        new Dictionary2Keys<double, int>();

    private readonly List<ILinFloat64Vector2D> _tuplesList;


    /// <summary>
    /// Gets the count.
    /// </summary>
    public int Count
    {
        get { return _tupleIndicesTable.Count; }
    }

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index">The index.</param>
    public ILinFloat64Vector2D this[int index]
    {
        get { return _tuplesList[index]; }
        set
        {
            if (ReferenceEquals(value, null))
                throw new ArgumentNullException(nameof(value));

            var oldTuple = _tuplesList[index];

            int tupleIndex;
            if (_tupleIndicesTable.TryGetValue(value.X, value.Y, out tupleIndex) && tupleIndex != index)
                throw new InvalidOperationException();

            _tuplesList[index] = value;

            _tupleIndicesTable.Remove(oldTuple.X, oldTuple.Y);
            _tupleIndicesTable.Add(value.X, value.Y, index);
        }
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="DistinctTuplesList2D"/> type.
    /// </summary>
    public DistinctTuplesList2D()
    {
        _tuplesList = [];
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="DistinctTuplesList2D"/> type.
    /// </summary>
    /// <param name="capacity">The capacity.</param>
    public DistinctTuplesList2D(int capacity)
    {
        _tuplesList = new List<ILinFloat64Vector2D>(capacity);
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="DistinctTuplesList2D"/> type.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    public DistinctTuplesList2D(ILinFloat64Vector2D tuple)
    {
        _tuplesList = [];

        AddTuple(tuple);
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="DistinctTuplesList2D"/> type.
    /// </summary>
    /// <param name="tuplesList">The tuples list.</param>
    public DistinctTuplesList2D(params ILinFloat64Vector2D[] tuplesList)
    {
        _tuplesList = new List<ILinFloat64Vector2D>(tuplesList.Length);

        AddTuples(tuplesList);
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="DistinctTuplesList2D"/> type.
    /// </summary>
    /// <param name="tuplesList">The tuples list.</param>
    public DistinctTuplesList2D(IEnumerable<ILinFloat64Vector2D> tuplesList)
    {
        _tuplesList = [];

        AddTuples(tuplesList);
    }


    /// <summary>
    /// Clears the value.
    /// </summary>
    /// <returns>The result.</returns>
    public DistinctTuplesList2D Clear()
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
    /// <returns>The result.</returns>
    public KeyValuePair<int, ILinFloat64Vector2D> AddTuple(double x, double y)
    {
        int tupleIndex;
        if (_tupleIndicesTable.TryGetValue(x, y, out tupleIndex))
            return new KeyValuePair<int, ILinFloat64Vector2D>(
                tupleIndex,
                _tuplesList[tupleIndex]
            );

        tupleIndex = _tuplesList.Count;
        var tuple = LinFloat64Vector2D.Create((Float64Scalar)x, (Float64Scalar)y);

        _tuplesList.Add(tuple);
        _tupleIndicesTable.Add(x, y, tupleIndex);

        return new KeyValuePair<int, ILinFloat64Vector2D>(
            tupleIndex,
            tuple
        );
    }

    /// <summary>
    /// Adds the tuple.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public KeyValuePair<int, ILinFloat64Vector2D> AddTuple(ILinFloat64Vector2D tuple)
    {
        if (ReferenceEquals(tuple, null))
            throw new ArgumentNullException(nameof(tuple));

        int tupleIndex;
        if (_tupleIndicesTable.TryGetValue(tuple.X, tuple.Y, out tupleIndex))
            return new KeyValuePair<int, ILinFloat64Vector2D>(
                tupleIndex,
                _tuplesList[tupleIndex]
            );

        tupleIndex = _tuplesList.Count;

        _tuplesList.Add(tuple);
        _tupleIndicesTable.Add(tuple.X, tuple.Y, tupleIndex);

        return new KeyValuePair<int, ILinFloat64Vector2D>(
            tupleIndex,
            tuple
        );
    }

    /// <summary>
    /// Adds the tuples.
    /// </summary>
    /// <param name="tuplesList">The tuples list.</param>
    /// <returns>The result.</returns>
    public IEnumerable<KeyValuePair<int, ILinFloat64Vector2D>> AddTuples(IEnumerable<ILinFloat64Vector2D> tuplesList)
    {
        return tuplesList.Select(AddTuple).ToArray();
    }

    /// <summary>
    /// Adds the tuples.
    /// </summary>
    /// <param name="tuplesList">The tuples list.</param>
    /// <returns>The result.</returns>
    public KeyValuePair<int, ILinFloat64Vector2D>[] AddTuples(params ILinFloat64Vector2D[] tuplesList)
    {
        return tuplesList.Select(AddTuple).ToArray();
    }

    /// <summary>
    /// Gets the tuple.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    public ILinFloat64Vector2D GetTuple(double x, double y)
    {
        var tupleIndex = _tupleIndicesTable[x, y];

        return _tuplesList[tupleIndex];
    }

    /// <summary>
    /// Gets the tuple.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public ILinFloat64Vector2D GetTuple(ILinFloat64Vector2D tuple)
    {
        var tupleIndex = _tupleIndicesTable[tuple.X, tuple.Y];

        return _tuplesList[tupleIndex];
    }

    /// <summary>
    /// Gets the tuple index.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    public int GetTupleIndex(double x, double y)
    {
        return _tupleIndicesTable[x, y];
    }

    /// <summary>
    /// Gets the tuple index.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public int GetTupleIndex(ILinFloat64Vector2D tuple)
    {
        return _tupleIndicesTable[tuple.X, tuple.Y];
    }

    /// <summary>
    /// Gets the or add tuple index.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    public int GetOrAddTupleIndex(double x, double y)
    {
        int tupleIndex;
        if (_tupleIndicesTable.TryGetValue(x, y, out tupleIndex))
            return tupleIndex;

        tupleIndex = _tuplesList.Count;
        var tuple = LinFloat64Vector2D.Create((Float64Scalar)x, (Float64Scalar)y);

        _tuplesList.Add(tuple);
        _tupleIndicesTable.Add(x, y, tupleIndex);

        return tupleIndex;
    }

    /// <summary>
    /// Gets the or add tuple index.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public int GetOrAddTupleIndex(ILinFloat64Vector2D tuple)
    {
        int tupleIndex;
        if (_tupleIndicesTable.TryGetValue(tuple.X, tuple.Y, out tupleIndex))
            return tupleIndex;

        tupleIndex = _tuplesList.Count;

        _tuplesList.Add(tuple);
        _tupleIndicesTable.Add(tuple.X, tuple.Y, tupleIndex);

        return tupleIndex;
    }

    /// <summary>
    /// Gets the tuple with index.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    public KeyValuePair<int, ILinFloat64Vector2D> GetTupleWithIndex(double x, double y)
    {
        var tupleIndex = _tupleIndicesTable[x, y];

        return new KeyValuePair<int, ILinFloat64Vector2D>(
            tupleIndex,
            _tuplesList[tupleIndex]
        );
    }

    /// <summary>
    /// Gets the tuple with index.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public KeyValuePair<int, ILinFloat64Vector2D> GetTupleWithIndex(ILinFloat64Vector2D tuple)
    {
        var tupleIndex = _tupleIndicesTable[tuple.X, tuple.Y];

        return new KeyValuePair<int, ILinFloat64Vector2D>(
            tupleIndex,
            _tuplesList[tupleIndex]
        );
    }

    /// <summary>
    /// Gets the or add tuple with index.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    public KeyValuePair<int, ILinFloat64Vector2D> GetOrAddTupleWithIndex(double x, double y)
    {
        int tupleIndex;
        if (_tupleIndicesTable.TryGetValue(x, y, out tupleIndex))
            return new KeyValuePair<int, ILinFloat64Vector2D>(
                tupleIndex,
                _tuplesList[tupleIndex]
            );

        tupleIndex = _tuplesList.Count;
        var tuple = LinFloat64Vector2D.Create((Float64Scalar)x, (Float64Scalar)y);

        _tuplesList.Add(tuple);
        _tupleIndicesTable.Add(x, y, tupleIndex);

        return new KeyValuePair<int, ILinFloat64Vector2D>(
            tupleIndex,
            tuple
        );
    }

    /// <summary>
    /// Gets the or add tuple with index.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <returns>The result.</returns>
    public KeyValuePair<int, ILinFloat64Vector2D> GetOrAddTupleWithIndex(ILinFloat64Vector2D tuple)
    {
        int tupleIndex;
        if (_tupleIndicesTable.TryGetValue(tuple.X, tuple.Y, out tupleIndex))
            return new KeyValuePair<int, ILinFloat64Vector2D>(
                tupleIndex,
                _tuplesList[tupleIndex]
            );

        tupleIndex = _tuplesList.Count;

        _tuplesList.Add(tuple);
        _tupleIndicesTable.Add(tuple.X, tuple.Y, tupleIndex);

        return new KeyValuePair<int, ILinFloat64Vector2D>(
            tupleIndex,
            tuple
        );
    }

    /// <summary>
    /// Tries to get tuple; returns whether it succeeded.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="outputTuple">The output tuple.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool TryGetTuple(double x, double y, out ILinFloat64Vector2D outputTuple)
    {
        int tupleIndex;
        if (_tupleIndicesTable.TryGetValue(x, y, out tupleIndex))
        {
            outputTuple = _tuplesList[tupleIndex];
            return true;
        }

        outputTuple = null;
        return false;
    }

    /// <summary>
    /// Tries to get tuple; returns whether it succeeded.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <param name="outputTuple">The output tuple.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool TryGetTuple(ILinFloat64Vector2D tuple, out ILinFloat64Vector2D outputTuple)
    {
        int tupleIndex;
        if (_tupleIndicesTable.TryGetValue(tuple.X, tuple.Y, out tupleIndex))
        {
            outputTuple = _tuplesList[tupleIndex];
            return true;
        }

        outputTuple = null;
        return false;
    }

    /// <summary>
    /// Tries to get tuple index; returns whether it succeeded.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="tupleIndex">The tuple index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool TryGetTupleIndex(double x, double y, out int tupleIndex)
    {
        return _tupleIndicesTable.TryGetValue(x, y, out tupleIndex);
    }

    /// <summary>
    /// Tries to get tuple index; returns whether it succeeded.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <param name="tupleIndex">The tuple index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool TryGetTupleIndex(ILinFloat64Vector2D tuple, out int tupleIndex)
    {
        return _tupleIndicesTable.TryGetValue(tuple.X, tuple.Y, out tupleIndex);
    }

    /// <summary>
    /// Tries to get tuple with index; returns whether it succeeded.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="tupleWithIndex">The tuple with index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool TryGetTupleWithIndex(double x, double y, out KeyValuePair<int, ILinFloat64Vector2D> tupleWithIndex)
    {
        int tupleIndex;
        if (_tupleIndicesTable.TryGetValue(x, y, out tupleIndex))
        {
            tupleWithIndex = new KeyValuePair<int, ILinFloat64Vector2D>(
                tupleIndex,
                _tuplesList[tupleIndex]
            );

            return true;
        }

        tupleWithIndex = new KeyValuePair<int, ILinFloat64Vector2D>(-1, LinFloat64Vector2D.Zero);
        return false;
    }

    /// <summary>
    /// Tries to get tuple with index; returns whether it succeeded.
    /// </summary>
    /// <param name="tuple">The tuple.</param>
    /// <param name="tupleWithIndex">The tuple with index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public bool TryGetTupleWithIndex(ILinFloat64Vector2D tuple, out KeyValuePair<int, ILinFloat64Vector2D> tupleWithIndex)
    {
        int tupleIndex;
        if (_tupleIndicesTable.TryGetValue(tuple.X, tuple.Y, out tupleIndex))
        {
            tupleWithIndex = new KeyValuePair<int, ILinFloat64Vector2D>(
                tupleIndex,
                _tuplesList[tupleIndex]
            );

            return true;
        }

        tupleWithIndex = new KeyValuePair<int, ILinFloat64Vector2D>(-1, LinFloat64Vector2D.Zero);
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
    public IEnumerator<ILinFloat64Vector2D> GetEnumerator()
    {
        return _tuplesList.GetEnumerator();
    }

    IEnumerator IEnumerable.GetEnumerator()
    {
        return _tuplesList.GetEnumerator();
    }
}
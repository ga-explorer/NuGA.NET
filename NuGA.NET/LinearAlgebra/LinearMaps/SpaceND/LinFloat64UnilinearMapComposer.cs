using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Dictionary;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;

/// <summary>
/// A mutable builder of <see cref="LinFloat64UnilinearMap"/> that stores entries as
/// (row, column) → scalar pairs (COO format); <c>GetMap()</c> converts them to the column-major map.
/// </summary>
/// <remarks>
/// <c>AddTerm</c>/<c>SubtractTerm</c> accumulate into existing entries and drop entries that
/// become zero. <c>Times(map)</c> replaces the stored map A by A·B.
/// </remarks>
public class LinFloat64UnilinearMapComposer :
    IReadOnlyDictionary<IndexPair, double>
{
    private Dictionary<IndexPair, double> _indexPairScalarDictionary
        = new Dictionary<IndexPair, double>();


    /// <summary>
    /// Gets the count.
    /// </summary>
    public int Count
        => _indexPairScalarDictionary.Count;

    /// <summary>
    /// Gets the keys.
    /// </summary>
    public IEnumerable<IndexPair> Keys
        => _indexPairScalarDictionary.Keys;

    /// <summary>
    /// Gets the values.
    /// </summary>
    public IEnumerable<double> Values
        => _indexPairScalarDictionary.Values;

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="key">The key.</param>
    public double this[IndexPair key]
    {
        get => _indexPairScalarDictionary.TryGetValue(key, out var mv)
            ? mv : 0d;

        set => SetTerm(key.Index1, key.Index2, value);
    }

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="index1">The first index.</param>
    /// <param name="index2">The second index.</param>
    public double this[int index1, int index2]
    {
        get => _indexPairScalarDictionary.TryGetValue(
                new IndexPair(index1, index2),
                out var mv
            ) ? mv : 0d;

        set => SetTerm(index1, index2, value);
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64UnilinearMapComposer"/> type.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal LinFloat64UnilinearMapComposer()
    {
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return _indexPairScalarDictionary.Values.All(
            d => d.IsValid()
        );
    }

    /// <summary>
    /// Clears the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer Clear()
    {
        _indexPairScalarDictionary.Clear();

        return this;
    }

    /// <summary>
    /// Removes the term.
    /// </summary>
    /// <param name="index1">The first index.</param>
    /// <param name="index2">The second index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer RemoveTerm(int index1, int index2)
    {
        var index = new IndexPair(index1, index2);

        _indexPairScalarDictionary.Remove(index);

        return this;
    }

    /// <summary>
    /// Determines whether contains key.
    /// </summary>
    /// <param name="key">The key.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool ContainsKey(IndexPair key)
    {
        return _indexPairScalarDictionary.ContainsKey(key);
    }

    /// <summary>
    /// Tries to get value; returns whether it succeeded.
    /// </summary>
    /// <param name="key">The key.</param>
    /// <param name="value">The value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetValue(IndexPair key, out double value)
    {
        return _indexPairScalarDictionary.TryGetValue(key, out value);
    }


    /// <summary>
    /// Gets the term scalar value.
    /// </summary>
    /// <param name="index1">The first index.</param>
    /// <param name="index2">The second index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetTermScalarValue(int index1, int index2)
    {
        var index = new IndexPair(index1, index2);

        return _indexPairScalarDictionary.TryGetValue(index, out var scalarValue)
            ? scalarValue
            : 0d;
    }

    /// <summary>
    /// Gets the term scalar.
    /// </summary>
    /// <param name="index1">The first index.</param>
    /// <param name="index2">The second index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetTermScalar(int index1, int index2)
    {
        return GetTermScalarValue(index1, index2);
    }


    /// <summary>
    /// Sets the term.
    /// </summary>
    /// <param name="index1">The first index.</param>
    /// <param name="index2">The second index.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SetTerm(int index1, int index2, double scalar)
    {
        Debug.Assert(scalar.IsValid());

        var index = new IndexPair(index1, index2);

        if (scalar.IsZero())
        {
            _indexPairScalarDictionary.Remove(index);
            return this;
        }

        if (_indexPairScalarDictionary.ContainsKey(index))
            _indexPairScalarDictionary[index] = scalar;
        else
            _indexPairScalarDictionary.Add(index, scalar);

        return this;
    }

    /// <summary>
    /// Sets the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="basisVector">The basis vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SetColumnTerm(int index2, LinBasisVector basisVector)
    {
        if (basisVector.IsZero)
            return RemoveTerm(basisVector.Index, index2);

        var scalar = basisVector.IsPositive
            ? 1d
            : -1d;

        return SetTerm(
            basisVector.Index,
            index2,
            scalar
        );
    }

    /// <summary>
    /// Sets the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="basisVector">The basis vector.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SetColumnTerm(int index2, LinBasisVector basisVector, double scalar)
    {
        if (basisVector.IsZero || scalar.IsZero())
            return RemoveTerm(basisVector.Index, index2);

        var scalar1 = basisVector.IsPositive
            ? scalar
            : -scalar;

        return SetTerm(
            basisVector.Index,
            index2,
            scalar1
        );
    }

    /// <summary>
    /// Sets the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="term">The term.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SetColumnTerm(int index2, LinFloat64VectorTerm term)
    {
        return SetTerm(
            term.Index,
            index2,
            term.ScalarValue
        );
    }

    /// <summary>
    /// Sets the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="term">The term.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SetColumnTerm(int index2, LinFloat64VectorTerm term, IntegerSign scalar)
    {
        if (scalar.IsZero || term.IsZero)
            return RemoveTerm(term.Index, index2);

        var scalar1 = scalar.IsPositive
            ? term.ScalarValue
            : -term.ScalarValue;

        return SetTerm(term.Index, index2, scalar1);
    }

    /// <summary>
    /// Sets the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="term">The term.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SetColumnTerm(int index2, LinFloat64VectorTerm term, double scalar)
    {
        var scalar1 = term.ScalarValue * scalar;

        return SetTerm(term.Index, index2, scalar1);
    }

    /// <summary>
    /// Sets the column term negative.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="term">The term.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SetColumnTermNegative(int index2, LinFloat64VectorTerm term)
    {
        return SetTerm(
            term.Index,
            index2,
            -term.ScalarValue
        );
    }

    /// <summary>
    /// Sets the terms.
    /// </summary>
    /// <param name="terms">The terms.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SetTerms(IEnumerable<KeyValuePair<IndexPair, double>> terms)
    {
        foreach (var term in terms)
            SetTerm(term.Key.Index1, term.Key.Index2, term.Value);

        return this;
    }

    /// <summary>
    /// Sets the column terms.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SetColumnTerms(int index2, IEnumerable<KeyValuePair<int, double>> termList)
    {
        foreach (var (index1, scalar) in termList)
            SetTerm(index1, index2, scalar);

        return this;
    }

    /// <summary>
    /// Sets the column terms.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SetColumnTerms(int index2, IEnumerable<KeyValuePair<LinBasisVector, double>> termList)
    {
        foreach (var (basisVector, scalar) in termList)
            SetColumnTerm(index2, basisVector, scalar);

        return this;
    }

    /// <summary>
    /// Sets the column terms.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SetColumnTerms(int index2, IEnumerable<LinFloat64VectorTerm> termList)
    {
        foreach (var (basisVector, scalar) in termList)
            SetTerm(basisVector.Index, index2, scalar);

        return this;
    }

    /// <summary>
    /// Sets the column vector.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SetColumnVector(int index2, LinFloat64Vector vector)
    {
        foreach (var (index1, scalar) in vector.IndexScalarPairs)
            SetTerm(index1, index2, scalar);

        return this;
    }

    /// <summary>
    /// Sets the column vector negative.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SetColumnVectorNegative(int index2, LinFloat64Vector vector)
    {
        foreach (var (index1, scalar) in vector.IndexScalarPairs)
            SetTerm(index1, index2, -scalar);

        return this;
    }

    /// <summary>
    /// Sets the column vector.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SetColumnVector(int index2, LinFloat64Vector vector, double scalingFactor)
    {
        foreach (var (index1, scalar) in vector.IndexScalarPairs)
            SetTerm(index1, index2, scalar * scalingFactor);

        return this;
    }

    /// <summary>
    /// Sets the column vector.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SetColumnVector(int index2, IReadOnlyList<double> vector)
    {
        for (var index1 = 0; index1 < vector.Count; index1++)
            SetTerm(index1, index2, vector[index1]);

        return this;
    }

    /// <summary>
    /// Sets the column vector.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SetColumnVector(int index2, IReadOnlyList<double> vector, double scalingFactor)
    {
        for (var index1 = 0; index1 < vector.Count; index1++)
            SetTerm(
                index1,
                index2,
                vector[index1] * scalingFactor
            );

        return this;
    }

    /// <summary>
    /// Sets the column vector negative.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SetColumnVectorNegative(int index2, IReadOnlyList<double> vector)
    {
        for (var index1 = 0; index1 < vector.Count; index1++)
            SetTerm(
                index1,
                index2,
                -vector[index1]
            );

        return this;
    }

    /// <summary>
    /// Sets the identity map.
    /// </summary>
    /// <param name="count">The count.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SetIdentityMap(int count)
    {
        _indexPairScalarDictionary =
            count
                .GetRange()
                .ToDictionary(
                    i => new IndexPair(i),
                    _ => 1d
                );

        return this;
    }

    /// <summary>
    /// Sets the diagonal map.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SetDiagonalMap(IReadOnlyList<double> vector)
    {
        _indexPairScalarDictionary = new Dictionary<IndexPair, double>();

        for (var i = 0; i < vector.Count; i++)
        {
            var scalar = vector[i];

            if (scalar.IsZero())
                continue;

            _indexPairScalarDictionary.Add(
                new IndexPair(i),
                scalar
            );
        }

        return this;
    }

    /// <summary>
    /// Sets the diagonal map.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SetDiagonalMap(LinFloat64Vector vector)
    {
        _indexPairScalarDictionary = new Dictionary<IndexPair, double>();

        foreach (var (i, scalar) in vector.IndexScalarPairs)
        {
            _indexPairScalarDictionary.Add(
                new IndexPair(i),
                scalar
            );
        }

        return this;
    }

    /// <summary>
    /// Sets the map.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SetMap(LinFloat64UnilinearMap map)
    {
        foreach (var ((index1, index2), scalar) in map.IndexScalarPairs)
            SetTerm(index1, index2, scalar);

        return this;
    }

    /// <summary>
    /// Sets the map.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SetMap(LinFloat64UnilinearMap map, double scalingFactor)
    {
        foreach (var ((index1, index2), scalar) in map.IndexScalarPairs)
            SetTerm(
                index1,
                index2,
                scalar * scalingFactor
            );

        return this;
    }

    /// <summary>
    /// Sets the map negative.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SetMapNegative(LinFloat64UnilinearMap map)
    {
        foreach (var ((index1, index2), scalar) in map.IndexScalarPairs)
            SetTerm(
                index1,
                index2,
                -scalar
            );

        return this;
    }


    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="index1">The first index.</param>
    /// <param name="index2">The second index.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer AddTerm(int index1, int index2, double scalar)
    {
        Debug.Assert(scalar.IsValid());

        if (scalar.IsZero())
            return this;

        var index = new IndexPair(index1, index2);

        if (_indexPairScalarDictionary.TryGetValue(index, out var scalar1))
        {
            var scalar2 = scalar1 + scalar;

            Debug.Assert(scalar2.IsValid());

            if (scalar2.IsZero())
                _indexPairScalarDictionary.Remove(index);
            else
                _indexPairScalarDictionary[index] = scalar2;
        }
        else
            _indexPairScalarDictionary.Add(index, scalar);

        return this;
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="index1">The first index.</param>
    /// <param name="index2">The second index.</param>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer AddTerm(int index1, int index2, double scalar1, double scalar2)
    {
        var scalar = scalar1 * scalar2;

        if (scalar.IsZero())
            return this;

        return AddTerm(
            index1,
            index2,
            scalar
        );
    }

    /// <summary>
    /// Adds the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="basisVector">The basis vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer AddColumnTerm(int index2, LinBasisVector basisVector)
    {
        if (basisVector.IsZero)
            return this;

        var scalar = basisVector.IsPositive
            ? 1d
            : -1d;

        return AddTerm(
            basisVector.Index,
            index2,
            scalar
        );
    }

    /// <summary>
    /// Adds the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="index">The index.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer AddColumnTerm(int index2, LinBasisVector index, double scalar)
    {
        if (index.IsZero || scalar.IsZero())
            return this;

        var scalar1 = index.IsPositive
            ? scalar
            : -scalar;

        return AddTerm(
            index.Index,
            index2,
            scalar1
        );
    }

    /// <summary>
    /// Adds the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="index">The index.</param>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer AddColumnTerm(int index2, LinBasisVector index, double scalar1, double scalar2)
    {
        var scalar = scalar1 * scalar2;

        if (index.IsZero || scalar.IsZero())
            return this;

        return AddTerm(
            index.Index,
            index2,
            index.IsPositive ? scalar : -scalar
        );
    }

    /// <summary>
    /// Adds the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="term">The term.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer AddColumnTerm(int index2, LinFloat64VectorTerm term)
    {
        if (term.IsZero)
            return this;

        return AddTerm(
            term.Index,
            index2,
            term.ScalarValue
        );
    }

    /// <summary>
    /// Adds the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="term">The term.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer AddColumnTerm(int index2, LinFloat64VectorTerm term, int scalar)
    {
        if (scalar == 0 || term.IsZero)
            return this;

        var scalar1 = scalar == 1
            ? term.ScalarValue
            : term.ScalarValue * scalar;

        return AddTerm(
            term.Index,
            index2,
            scalar1
        );
    }

    /// <summary>
    /// Adds the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="term">The term.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer AddColumnTerm(int index2, LinFloat64VectorTerm term, double scalar)
    {
        var scalar1 = term.ScalarValue * scalar;

        if (scalar1.IsZero())
            return this;

        return AddTerm(
            term.Index,
            index2,
            scalar1
        );
    }

    /// <summary>
    /// Adds the column term negative.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="term">The term.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer AddColumnTermNegative(int index2, LinFloat64VectorTerm term)
    {
        if (term.IsZero)
            return this;

        return AddTerm(
            term.Index,
            index2,
            -term.ScalarValue
        );
    }

    /// <summary>
    /// Adds the column terms.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddColumnTerms(int index2, IEnumerable<KeyValuePair<LinBasisVector, double>> termList)
    {
        foreach (var (basisVector, scalar) in termList)
            AddColumnTerm(index2, basisVector, scalar);

        return this;
    }

    /// <summary>
    /// Adds the column terms.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddColumnTerms(int index2, IEnumerable<LinFloat64VectorTerm> termList)
    {
        foreach (var (basisVector, scalar) in termList)
            AddTerm(basisVector.Index, index2, scalar);

        return this;
    }

    /// <summary>
    /// Adds the column terms.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddColumnTerms(int index2, IEnumerable<KeyValuePair<int, double>> termList)
    {
        foreach (var (index1, scalar) in termList)
            AddTerm(index1, index2, scalar);

        return this;
    }

    /// <summary>
    /// Adds the column vector.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddColumnVector(int index2, LinFloat64Vector vector)
    {
        foreach (var (index1, scalar) in vector.IndexScalarPairs)
            AddTerm(index1, index2, scalar);

        return this;
    }

    /// <summary>
    /// Adds the column vector.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddColumnVector(int index2, LinFloat64Vector vector, double scalingFactor)
    {
        foreach (var (index1, scalar) in vector.IndexScalarPairs)
            AddTerm(
                index1,
                index2,
                scalar * scalingFactor
            );

        return this;
    }

    /// <summary>
    /// Adds the column vector negative.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddColumnVectorNegative(int index2, LinFloat64Vector vector)
    {
        foreach (var (index1, scalar) in vector)
            AddTerm(
                index1,
                index2,
                -scalar
            );

        return this;
    }

    /// <summary>
    /// Adds the column vector.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddColumnVector(int index2, IReadOnlyList<double> vector)
    {
        for (var index1 = 0; index1 < vector.Count; index1++)
            AddTerm(index1, index2, vector[index1]);

        return this;
    }

    /// <summary>
    /// Adds the column vector.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddColumnVector(int index2, IReadOnlyList<double> vector, double scalingFactor)
    {
        for (var index1 = 0; index1 < vector.Count; index1++)
            AddTerm(
                index1,
                index2,
                vector[index1] * scalingFactor
            );

        return this;
    }

    /// <summary>
    /// Adds the column vector negative.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddColumnVectorNegative(int index2, IReadOnlyList<double> vector)
    {
        for (var index1 = 0; index1 < vector.Count; index1++)
            AddTerm(
                index1,
                index2,
                -vector[index1]
            );

        return this;
    }

    /// <summary>
    /// Adds the identity map.
    /// </summary>
    /// <param name="count">The count.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddIdentityMap(int count)
    {
        for (var i = 0; i < count; i++)
            AddTerm(i, i, 1d);

        return this;
    }

    /// <summary>
    /// Adds the diagonal map.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddDiagonalMap(IReadOnlyList<double> vector)
    {
        for (var i = 0; i < vector.Count; i++)
        {
            var scalar = vector[i];

            if (scalar.IsZero())
                continue;

            AddTerm(i, i, scalar);
        }

        return this;
    }

    /// <summary>
    /// Adds the diagonal map.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddDiagonalMap(LinFloat64Vector vector)
    {
        foreach (var (i, scalar) in vector)
            AddTerm(i, i, scalar);

        return this;
    }

    /// <summary>
    /// Adds the map.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddMap(LinFloat64UnilinearMap map)
    {
        foreach (var ((index1, index2), scalar) in map)
            AddTerm(index1, index2, scalar);

        return this;
    }

    /// <summary>
    /// Adds the map.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddMap(LinFloat64UnilinearMap map, double scalingFactor)
    {
        foreach (var ((index1, index2), scalar) in map)
            AddTerm(
                index1,
                index2,
                scalar * scalingFactor
            );

        return this;
    }

    /// <summary>
    /// Adds the map negative.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer AddMapNegative(LinFloat64UnilinearMap map)
    {
        foreach (var ((index1, index2), scalar) in map)
            AddTerm(
                index1,
                index2,
                -scalar
            );

        return this;
    }


    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="index1">The first index.</param>
    /// <param name="index2">The second index.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SubtractTerm(int index1, int index2, double scalar)
    {
        Debug.Assert(scalar.IsValid());

        if (scalar.IsZero())
            return this;

        var index = new IndexPair(index1, index2);

        if (_indexPairScalarDictionary.TryGetValue(index, out var scalar1))
        {
            var scalar2 = scalar1 - scalar;

            Debug.Assert(scalar2.IsValid());

            if (scalar2.IsZero())
                _indexPairScalarDictionary.Remove(index);
            else
                _indexPairScalarDictionary[index] = scalar2;
        }
        else
            _indexPairScalarDictionary.Add(index, -scalar);

        return this;
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="index1">The first index.</param>
    /// <param name="index2">The second index.</param>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SubtractTerm(int index1, int index2, double scalar1, double scalar2)
    {
        var scalar = scalar1 * scalar2;

        if (scalar.IsZero())
            return this;

        return SubtractTerm(
            index1,
            index2,
            scalar
        );
    }

    /// <summary>
    /// Subtracts the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SubtractColumnTerm(int index2, LinBasisVector index)
    {
        if (index.IsZero)
            return this;

        var scalar = index.IsPositive
            ? 1d
            : -1d;

        return SubtractTerm(
            index.Index,
            index2,
            scalar
        );
    }

    /// <summary>
    /// Subtracts the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="index">The index.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SubtractColumnTerm(int index2, LinBasisVector index, double scalar)
    {
        if (index.IsZero || scalar.IsZero())
            return this;

        var scalar1 = index.IsPositive
            ? scalar
            : -scalar;

        return SubtractTerm(
            index.Index,
            index2,
            scalar1
        );
    }

    /// <summary>
    /// Subtracts the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="index">The index.</param>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SubtractColumnTerm(int index2, LinBasisVector index, double scalar1, double scalar2)
    {
        var scalar = scalar1 * scalar2;

        if (index.IsZero || scalar.IsZero())
            return this;

        if (index.IsNegative)
            scalar = -scalar;

        return SubtractTerm(
            index.Index,
            index2,
            scalar
        );
    }

    /// <summary>
    /// Subtracts the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="term">The term.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SubtractColumnTerm(int index2, LinFloat64VectorTerm term)
    {
        if (term.IsZero)
            return this;

        return SubtractTerm(
            term.Index,
            index2,
            term.ScalarValue
        );
    }

    /// <summary>
    /// Subtracts the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="term">The term.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SubtractColumnTerm(int index2, LinFloat64VectorTerm term, int scalar)
    {
        if (scalar == 0 || term.IsZero)
            return this;

        var scalar1 = scalar == 1
            ? term.ScalarValue
            : term.ScalarValue * scalar;

        return SubtractTerm(term.Index, index2, scalar1);
    }

    /// <summary>
    /// Subtracts the column term.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="term">The term.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SubtractColumnTerm(int index2, LinFloat64VectorTerm term, double scalar)
    {
        var scalar1 = term.ScalarValue * scalar;

        if (scalar1.IsZero())
            return this;

        return SubtractTerm(term.Index, index2, scalar1);
    }

    /// <summary>
    /// Subtracts the column term negative.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="term">The term.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer SubtractColumnTermNegative(int index2, LinFloat64VectorTerm term)
    {
        if (term.IsZero)
            return this;

        return SubtractTerm(
            term.Index,
            index2,
            -term.ScalarValue
        );
    }

    /// <summary>
    /// Subtracts the column terms.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractColumnTerms(int index2, IEnumerable<KeyValuePair<LinBasisVector, double>> termList)
    {
        foreach (var (basisVector, scalar) in termList)
            SubtractColumnTerm(index2, basisVector, scalar);

        return this;
    }

    /// <summary>
    /// Subtracts the column terms.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractColumnTerms(int index2, IEnumerable<LinFloat64VectorTerm> termList)
    {
        foreach (var (basisVector, scalar) in termList)
            SubtractTerm(basisVector.Index, index2, scalar);

        return this;
    }

    /// <summary>
    /// Subtracts the column terms.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="termList">The term list.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractColumnTerms(int index2, IEnumerable<KeyValuePair<int, double>> termList)
    {
        foreach (var (index1, scalar) in termList)
            SubtractTerm(index1, index2, scalar);

        return this;
    }

    /// <summary>
    /// Subtracts the column vector.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractColumnVector(int index2, LinFloat64Vector vector)
    {
        foreach (var (index1, scalar) in vector.IndexScalarPairs)
            SubtractTerm(index1, index2, scalar);

        return this;
    }

    /// <summary>
    /// Subtracts the column vector.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractColumnVector(int index2, LinFloat64Vector vector, double scalingFactor)
    {
        foreach (var (index1, scalar) in vector.IndexScalarPairs)
            SubtractTerm(
                index1,
                index2,
                scalar * scalingFactor
            );

        return this;
    }

    /// <summary>
    /// Subtracts the column vector negative.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractColumnVectorNegative(int index2, LinFloat64Vector vector)
    {
        foreach (var (index1, scalar) in vector)
            SubtractTerm(
                index1,
                index2,
                -scalar
            );

        return this;
    }

    /// <summary>
    /// Subtracts the column vector.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractColumnVector(int index2, IReadOnlyList<double> vector)
    {
        for (var index1 = 0; index1 < vector.Count; index1++)
            SubtractTerm(index1, index2, vector[index1]);

        return this;
    }

    /// <summary>
    /// Subtracts the column vector.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractColumnVector(int index2, IReadOnlyList<double> vector, double scalingFactor)
    {
        for (var index1 = 0; index1 < vector.Count; index1++)
            SubtractTerm(
                index1,
                index2,
                vector[index1] * scalingFactor
            );

        return this;
    }

    /// <summary>
    /// Subtracts the column vector negative.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractColumnVectorNegative(int index2, IReadOnlyList<double> vector)
    {
        for (var index1 = 0; index1 < vector.Count; index1++)
            SubtractTerm(
                index1,
                index2,
                -vector[index1]
            );

        return this;
    }

    /// <summary>
    /// Subtracts the identity map.
    /// </summary>
    /// <param name="count">The count.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractIdentityMap(int count)
    {
        for (var i = 0; i < count; i++)
            SubtractTerm(i, i, 1d);

        return this;
    }

    /// <summary>
    /// Subtracts the diagonal map.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractDiagonalMap(IReadOnlyList<double> vector)
    {
        for (var i = 0; i < vector.Count; i++)
        {
            var scalar = vector[i];

            if (scalar.IsZero())
                continue;

            SubtractTerm(i, i, scalar);
        }

        return this;
    }

    /// <summary>
    /// Subtracts the diagonal map.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractDiagonalMap(LinFloat64Vector vector)
    {
        foreach (var (i, scalar) in vector)
            SubtractTerm(i, i, scalar);

        return this;
    }

    /// <summary>
    /// Subtracts the map.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractMap(LinFloat64UnilinearMap map)
    {
        foreach (var ((index1, index2), scalar) in map)
            SubtractTerm(index1, index2, scalar);

        return this;
    }

    /// <summary>
    /// Subtracts the map.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractMap(LinFloat64UnilinearMap map, double scalingFactor)
    {
        foreach (var ((index1, index2), scalar) in map.IndexScalarPairs)
            SubtractTerm(
                index1,
                index2,
                scalar * scalingFactor
            );

        return this;
    }

    /// <summary>
    /// Subtracts the map negative.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer SubtractMapNegative(LinFloat64UnilinearMap map)
    {
        foreach (var ((index1, index2), scalar) in map)
            SubtractTerm(
                index1,
                index2,
                -scalar
            );

        return this;
    }


    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer MapScalars(Func<double, double> mappingFunction)
    {
        if (_indexPairScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<IndexPair, double>();

        foreach (var (id, scalar) in _indexPairScalarDictionary)
        {
            var scalar1 = mappingFunction(scalar);

            if (!scalar1.IsValid())
                throw new InvalidOperationException();

            if (!scalar1.IsZero())
                idScalarDictionary.Add(id, scalar1);
        }

        _indexPairScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer MapScalars(Func<int, int, double, double> mappingFunction)
    {
        if (_indexPairScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<IndexPair, double>();

        foreach (var (id, scalar) in _indexPairScalarDictionary)
        {
            var (index1, index2) = id;
            var scalar1 = mappingFunction(index1, index2, scalar);

            if (!scalar1.IsValid())
                throw new InvalidOperationException();

            if (!scalar1.IsZero())
                idScalarDictionary.Add(id, scalar1);
        }

        _indexPairScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer MapScalars(Func<IndexPair, double, double> mappingFunction)
    {
        if (_indexPairScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<IndexPair, double>();

        foreach (var (id, scalar) in _indexPairScalarDictionary)
        {
            var scalar1 = mappingFunction(id, scalar);

            if (!scalar1.IsValid())
                throw new InvalidOperationException();

            if (!scalar1.IsZero())
                idScalarDictionary.Add(id, scalar1);
        }

        _indexPairScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the basis vectors.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer MapBasisVectors(Func<int, int> mappingFunction)
    {
        if (_indexPairScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<IndexPair, double>();

        foreach (var (id, scalar) in _indexPairScalarDictionary)
        {
            var index1 = mappingFunction(id.Index1);
            var index2 = mappingFunction(id.Index2);

            var index = new IndexPair(index1, index2);

            if (idScalarDictionary.TryGetValue(index, out var scalar2))
            {
                var scalar1 = scalar2 + scalar;

                if (!scalar1.IsValid())
                    throw new InvalidOperationException();

                if (scalar1.IsZero())
                    idScalarDictionary.Remove(index);
                else
                    idScalarDictionary[index] = scalar1;
            }
            else
            {
                idScalarDictionary.Add(index, scalar);
            }
        }

        _indexPairScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the basis vectors.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer MapBasisVectors(Func<int, int, IndexPair> mappingFunction)
    {
        if (_indexPairScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<IndexPair, double>();

        foreach (var (id, scalar) in _indexPairScalarDictionary)
        {
            var index = mappingFunction(id.Index1, id.Index2);

            if (idScalarDictionary.TryGetValue(index, out var scalar2))
            {
                var scalar1 = scalar2 + scalar;

                if (!scalar1.IsValid())
                    throw new InvalidOperationException();

                if (scalar1.IsZero())
                    idScalarDictionary.Remove(index);
                else
                    idScalarDictionary[index] = scalar1;
            }
            else
            {
                idScalarDictionary.Add(index, scalar);
            }
        }

        _indexPairScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the basis vectors.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer MapBasisVectors(Func<IndexPair, IndexPair> mappingFunction)
    {
        if (_indexPairScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<IndexPair, double>();

        foreach (var (id, scalar) in _indexPairScalarDictionary)
        {
            var index = mappingFunction(id);

            if (idScalarDictionary.TryGetValue(index, out var scalar2))
            {
                var scalar1 = scalar2 + scalar;

                if (!scalar1.IsValid())
                    throw new InvalidOperationException();

                if (scalar1.IsZero())
                    idScalarDictionary.Remove(index);
                else
                    idScalarDictionary[index] = scalar1;
            }
            else
            {
                idScalarDictionary.Add(index, scalar);
            }
        }

        _indexPairScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the basis vectors.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer MapBasisVectors(Func<int, double, int> mappingFunction)
    {
        if (_indexPairScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<IndexPair, double>();

        foreach (var (id, scalar) in _indexPairScalarDictionary)
        {
            var index1 = mappingFunction(id.Index1, scalar);
            var index2 = mappingFunction(id.Index2, scalar);

            var index = new IndexPair(index1, index2);

            if (idScalarDictionary.TryGetValue(index, out var scalar2))
            {
                var scalar1 = scalar2 + scalar;

                if (!scalar1.IsValid())
                    throw new InvalidOperationException();

                if (scalar1.IsZero())
                    idScalarDictionary.Remove(index);
                else
                    idScalarDictionary[index] = scalar1;
            }
            else
            {
                idScalarDictionary.Add(index, scalar);
            }
        }

        _indexPairScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the basis vectors.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer MapBasisVectors(Func<IndexPair, double, IndexPair> mappingFunction)
    {
        if (_indexPairScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<IndexPair, double>();

        foreach (var (id, scalar) in _indexPairScalarDictionary)
        {
            var index = mappingFunction(id, scalar);

            if (idScalarDictionary.TryGetValue(index, out var scalar2))
            {
                var scalar1 = scalar2 + scalar;

                if (!scalar1.IsValid())
                    throw new InvalidOperationException();

                if (scalar1.IsZero())
                    idScalarDictionary.Remove(index);
                else
                    idScalarDictionary[index] = scalar1;
            }
            else
            {
                idScalarDictionary.Add(index, scalar);
            }
        }

        _indexPairScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the terms.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer MapTerms(Func<int, int, double, KeyValuePair<IndexPair, double>> mappingFunction)
    {
        if (_indexPairScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<IndexPair, double>();

        foreach (var (id, scalar) in _indexPairScalarDictionary)
        {
            var (termIndex, termScalar) = mappingFunction(id.Index1, id.Index2, scalar);

            if (termScalar.IsZero())
                continue;

            if (idScalarDictionary.TryGetValue(termIndex, out var scalar2))
            {
                var scalar1 = scalar2 + termScalar;

                if (!scalar1.IsValid())
                    throw new InvalidOperationException();

                if (scalar1.IsZero())
                    idScalarDictionary.Remove(termIndex);
                else
                    idScalarDictionary[termIndex] = scalar1;
            }
            else
            {
                idScalarDictionary.Add(termIndex, termScalar);
            }
        }

        _indexPairScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the terms.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMapComposer MapTerms(Func<IndexPair, double, KeyValuePair<IndexPair, double>> mappingFunction)
    {
        if (_indexPairScalarDictionary.Count == 0) return this;

        var idScalarDictionary = new Dictionary<IndexPair, double>();

        foreach (var (id, scalar) in _indexPairScalarDictionary)
        {
            var (termIndex, termScalar) = mappingFunction(id, scalar);

            if (termScalar.IsZero())
                continue;

            if (idScalarDictionary.TryGetValue(termIndex, out var scalar2))
            {
                var scalar1 = scalar2 + termScalar;

                if (!scalar1.IsValid())
                    throw new InvalidOperationException();

                if (scalar1.IsZero())
                    idScalarDictionary.Remove(termIndex);
                else
                    idScalarDictionary[termIndex] = scalar1;
            }
            else
            {
                idScalarDictionary.Add(termIndex, termScalar);
            }
        }

        _indexPairScalarDictionary = idScalarDictionary;

        return this;
    }


    /// <summary>
    /// Negates the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer Negative()
    {
        return MapScalars(s => -s);
    }

    /// <summary>
    /// Multiplies the value.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer Times(double scalarFactor)
    {
        return MapScalars(s => s * scalarFactor);
    }

    /// <summary>
    /// Divides the value.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer Divide(double scalarFactor)
    {
        return MapScalars(s => s / scalarFactor);
    }

    /// <summary>
    /// Replaces the stored map A by the product A·B. A is first converted to column-major form,
    /// so the cost is O(Σ over B's entries of the matching column size of A) instead of scanning
    /// all of A's entries once per column of B.
    /// </summary>
    public LinFloat64UnilinearMapComposer Times(LinFloat64UnilinearMap map2)
    {
        var product = GetMapFromColumns().Map(map2);

        var indexPairScalarDictionary = new Dictionary<IndexPair, double>(product.Count);

        foreach (var (index, scalar) in product.IndexScalarPairs)
            indexPairScalarDictionary.Add(index, scalar);

        _indexPairScalarDictionary = indexPairScalarDictionary;

        return this;
    }

    /// <summary>
    /// Transposes the value.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMapComposer Transpose()
    {
        return MapBasisVectors(index => index.Transpose());
    }


    /// <summary>
    /// Gets the mapped basis vector.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector GetMappedBasisVector(int index)
    {
        var composer = LinFloat64VectorComposer.Create();

        foreach (var ((index1, index2), scalar1) in _indexPairScalarDictionary)
        {
            if (index2 != index || scalar1.IsZero())
                continue;

            composer.AddTerm(index1, scalar1);
        }

        return composer.GetLinVector();
    }

    /// <summary>
    /// Gets the mapped column vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector GetMappedColumnVector(IReadOnlyList<double> vector)
    {
        var composer = LinFloat64VectorComposer.Create();

        foreach (var ((index1, index2), scalar1) in _indexPairScalarDictionary)
        {
            if (index2 >= vector.Count || scalar1.IsZero())
                continue;

            var scalar2 = vector[index2];

            if (scalar2.IsZero())
                continue;

            composer.AddTerm(
                index1,
                scalar1 * scalar2
            );
        }

        return composer.GetLinVector();
    }

    /// <summary>
    /// Gets the mapped column vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector GetMappedColumnVector(LinFloat64Vector vector)
    {
        var composer = LinFloat64VectorComposer.Create();

        foreach (var ((index1, index2), scalar1) in _indexPairScalarDictionary)
        {
            if (!vector.TryGetTermScalar(index2, out var scalar2))
                continue;

            composer.AddTerm(
                index1,
                scalar1 * scalar2
            );
        }

        return composer.GetLinVector();
    }

    /// <summary>
    /// Gets the map.
    /// </summary>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMap GetMap()
    {
        return GetMapFromColumns();
    }

    /// <summary>
    /// Builds a map whose column k holds the stored entries of row k (the transpose of
    /// <see cref="GetMapFromColumns"/>).
    /// </summary>
    public LinFloat64UnilinearMap GetMapFromRows()
    {
        return GetMapGrouped(byRow: true);
    }

    /// <summary>
    /// Builds the column-major sparse map from the stored (row, column) → scalar entries.
    /// </summary>
    public LinFloat64UnilinearMap GetMapFromColumns()
    {
        return GetMapGrouped(byRow: false);
    }

    /// <summary>
    /// Single-pass scatter of the COO entries into per-column (or per-row) dictionaries, each of
    /// which is handed to its vector without a second copy (replaces GroupBy + ToDictionary +
    /// defensive copy).
    /// </summary>
    private LinFloat64UnilinearMap GetMapGrouped(bool byRow)
    {
        if (_indexPairScalarDictionary.Count == 0)
            return new LinFloat64UnilinearMap(
                new EmptyDictionary<int, LinFloat64Vector>()
            );

        var groups = new Dictionary<int, Dictionary<int, double>>();

        foreach (var ((rowIndex, colIndex), scalar) in _indexPairScalarDictionary)
        {
            var (outer, inner) = byRow ? (rowIndex, colIndex) : (colIndex, rowIndex);

            if (!groups.TryGetValue(outer, out var dictionary))
            {
                dictionary = new Dictionary<int, double>();
                groups.Add(outer, dictionary);
            }

            dictionary.Add(inner, scalar);
        }

        var indexVectorDictionary = new Dictionary<int, LinFloat64Vector>(groups.Count);

        foreach (var (index, dictionary) in groups)
            indexVectorDictionary.Add(index, LinFloat64Vector.Create(dictionary));

        return new LinFloat64UnilinearMap(indexVectorDictionary);
    }

    /// <summary>
    /// Converts this object to a matrix.
    /// </summary>
    /// <param name="rowCount">The row count.</param>
    /// <param name="colCount">The col count.</param>
    /// <returns>The result.</returns>
    public Matrix<double> ToMatrix(int rowCount, int colCount)
    {
        var mapArray = Matrix<double>.Build.Dense(rowCount, colCount);

        if (_indexPairScalarDictionary.Count == 0)
            return mapArray;

        foreach (var ((rowIndex, colIndex), scalar) in _indexPairScalarDictionary)
        {
            if (!scalar.IsValid())
                throw new InvalidOperationException();

            mapArray[rowIndex, colIndex] = scalar;
        }

        return mapArray;
    }

    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<KeyValuePair<IndexPair, double>> GetEnumerator()
    {
        return _indexPairScalarDictionary.GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
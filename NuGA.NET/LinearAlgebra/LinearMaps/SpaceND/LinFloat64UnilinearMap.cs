using System.Collections;
using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Dictionary;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;

/// <summary>
/// An immutable sparse linear map (matrix) of arbitrary dimension, stored column-major: a
/// dictionary from column index j to the sparse image <c>M·eⱼ</c>.
/// </summary>
/// <remarks>
/// Zero columns are not stored. <see cref="Count"/> (stored entries) and
/// <see cref="VSpaceDimensions"/> (one more than the largest row or column index) are cached at
/// construction. <c>MapVector</c> iterates over the smaller of the stored columns and the vector's
/// terms, so its cost is independent of the ambient dimension. Determinant-based members
/// (<c>SwapsHandedness</c>, inverses) densify the map and are meant for moderate dimensions.
/// Build maps entry by entry with <see cref="LinFloat64UnilinearMapComposer"/>.
/// </remarks>
public class LinFloat64UnilinearMap :
    ILinFloat64UnilinearMap,
    IReadOnlyDictionary<IndexPair, double>
{
    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="map1">The first map.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap operator -(LinFloat64UnilinearMap map1)
    {
        var indexVectorDictionary =
            map1._indexVectorDictionary.ToDictionary(
                p => p.Key,
                p => p.Value.Negative()
            );

        return indexVectorDictionary.ToLinUnilinearMap();
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="map1">The first map.</param>
    /// <param name="map2">The second map.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap operator +(LinFloat64UnilinearMap map1, LinFloat64UnilinearMap map2)
    {
        return new LinFloat64UnilinearMapComposer()
            .SetMap(map1)
            .AddMap(map2)
            .GetMap();
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="map1">The first map.</param>
    /// <param name="map2">The second map.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap operator -(LinFloat64UnilinearMap map1, LinFloat64UnilinearMap map2)
    {
        return new LinFloat64UnilinearMapComposer()
            .SetMap(map1)
            .SubtractMap(map2)
            .GetMap();
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="map2">The second map.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap operator *(double scalar1, LinFloat64UnilinearMap map2)
    {
        var indexVectorDictionary =
            map2._indexVectorDictionary.ToDictionary(
                p => p.Key,
                p => p.Value.Times(scalar1)
            );

        return indexVectorDictionary.ToLinUnilinearMap();
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="map1">The first map.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap operator *(LinFloat64UnilinearMap map1, double scalar2)
    {
        var indexVectorDictionary =
            map1._indexVectorDictionary.ToDictionary(
                p => p.Key,
                p => p.Value.Times(scalar2)
            );

        return indexVectorDictionary.ToLinUnilinearMap();
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="map1">The first map.</param>
    /// <param name="map2">The second map.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap operator *(LinFloat64UnilinearMap map1, LinFloat64UnilinearMap map2)
    {
        return map1.Map(map2);
    }


    private readonly IReadOnlyDictionary<int, LinFloat64Vector> _indexVectorDictionary;

    /// <summary>
    /// The number of stored (non-zero) matrix entries.
    /// </summary>
    public int Count { get; }

    /// <summary>
    /// Gets the keys.
    /// </summary>
    public IEnumerable<IndexPair> Keys
    {
        get
        {
            foreach (var (index2, vector) in _indexVectorDictionary)
                foreach (var index1 in vector.Keys)
                    yield return new IndexPair(index1, index2);
        }
    }

    /// <summary>
    /// Gets the values.
    /// </summary>
    public IEnumerable<double> Values
        => _indexVectorDictionary
            .Values
            .SelectMany(v => v.Values);

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="key">The key.</param>
    public double this[IndexPair key]
        => _indexVectorDictionary.TryGetValue(key.Index2, out var vector) &&
           vector.TryGetValue(key.Index1, out var scalar)
            ? scalar
            : 0d;

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="key">The key.</param>
    public LinFloat64Vector this[int key]
        => _indexVectorDictionary.TryGetValue(key, out var mv)
            ? mv : LinFloat64Vector.Zero;

    /// <summary>
    /// The smallest dimension n such that this map is fully described by an n x n
    /// matrix: one more than the largest stored row or column index (0 for the zero map).
    /// </summary>
    public int VSpaceDimensions { get; }

    /// <summary>
    /// The number of stored (non-zero) columns.
    /// </summary>
    public int ColumnCount
        => _indexVectorDictionary.Count;

    /// <summary>
    /// True if the determinant of the map (as a VSpaceDimensions x VSpaceDimensions
    /// matrix) is negative. Computed on first use with a dense LU decomposition.
    /// </summary>
    public bool SwapsHandedness
        => GetDeterminant() < 0d;

    private double? _determinant;

    /// <summary>
    /// The determinant of the map as a VSpaceDimensions x VSpaceDimensions matrix,
    /// computed on first use with a dense LU decomposition (1 for the zero-dimensional
    /// map).
    /// </summary>
    public double GetDeterminant()
    {
        if (_determinant.HasValue)
            return _determinant.Value;

        var n = VSpaceDimensions;

        _determinant = n == 0 ? 1d : ToMatrix(n, n).Determinant();

        return _determinant.Value;
    }

    /// <summary>
    /// True if this map is exactly the identity map (on the dimensions it touches).
    /// </summary>
    public bool IsIdentity()
    {
        foreach (var (index, vector) in _indexVectorDictionary)
        {
            if (vector.Count != 1 || !vector.TryGetValue(index, out var scalar) || scalar != 1d)
                return false;
        }

        // Every column index must be present: a missing column maps a basis vector to zero
        return _indexVectorDictionary.Count == VSpaceDimensions;
    }

    /// <summary>
    /// True if this map is an orthogonal map (M^T M = I, a rotation or a
    /// rotation-reflection), compared exactly.
    /// </summary>
    public bool IsReflection()
    {
        return IsNearReflection(0d);
    }

    /// <summary>
    /// True if this map is the identity within the given tolerance (the largest
    /// absolute entry of M - I is at most the tolerance).
    /// </summary>
    public bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        var n = VSpaceDimensions;

        for (var j = 0; j < n; j++)
        {
            var column = MapBasisVector(j);

            if (column.IsZero) return false;

            foreach (var (i, scalar) in column)
            {
                var expected = i == j ? 1d : 0d;

                if (Math.Abs(scalar - expected) > tolerance)
                    return false;
            }

            if (!column.ContainsKey(j)) return false;
        }

        return true;
    }

    /// <summary>
    /// True if this map is orthogonal (M^T M = I) within the given tolerance, i.e. its
    /// columns form an orthonormal set spanning all VSpaceDimensions dimensions.
    /// </summary>
    public bool IsNearReflection(double tolerance = Float64Utils.DefaultTolerance)
    {
        var n = VSpaceDimensions;

        if (_indexVectorDictionary.Count != n)
            return false;

        for (var i = 0; i < n; i++)
        {
            var ci = MapBasisVector(i);

            if (Math.Abs(ci.L2NormSquared() - 1d) > tolerance)
                return false;

            for (var j = i + 1; j < n; j++)
                if (Math.Abs(ci.ESp(MapBasisVector(j))) > tolerance)
                    return false;
        }

        return true;
    }

    /// <summary>
    /// Computes the inverse map. The map is treated as a VSpaceDimensions x
    /// VSpaceDimensions matrix and inverted with a dense LU decomposition; the
    /// result is returned in sparse form (exact zeros dropped).
    /// </summary>
    /// <exception cref="InvalidOperationException">The map is singular.</exception>
    public ILinFloat64UnilinearMap GetInverseMap()
    {
        return GetInverse();
    }

    /// <summary>
    /// Computes the inverse map. The map is treated as a VSpaceDimensions x
    /// VSpaceDimensions matrix and inverted with a dense LU decomposition; the
    /// result is returned in sparse form (exact zeros dropped).
    /// </summary>
    /// <exception cref="InvalidOperationException">The map is singular.</exception>
    public LinFloat64UnilinearMap GetInverse()
    {
        var n = VSpaceDimensions;

        if (n == 0 || _indexVectorDictionary.Count < n)
            throw new InvalidOperationException("The linear map is singular");

        var lu = ToMatrix(n, n).LU();

        if (lu.Determinant == 0d)
            throw new InvalidOperationException("The linear map is singular");

        return lu.Inverse().ToLinUnilinearMap();
    }

    /// <summary>
    /// Gets the index vector pairs.
    /// </summary>
    public IEnumerable<KeyValuePair<int, LinFloat64Vector>> IndexVectorPairs
        => _indexVectorDictionary;

    /// <summary>
    /// Gets the index scalar pairs.
    /// </summary>
    public IEnumerable<KeyValuePair<IndexPair, double>> IndexScalarPairs
    {
        get
        {
            foreach (var (index2, vector) in _indexVectorDictionary)
            {
                foreach (var (index1, scalar) in vector)
                    yield return new KeyValuePair<IndexPair, double>(
                        new IndexPair(index1, index2),
                        scalar
                    );
            }
        }
    }

    /// <summary>
    /// Gets the transposed index scalar pairs.
    /// </summary>
    public IEnumerable<KeyValuePair<IndexPair, double>> TransposedIndexScalarPairs
    {
        get
        {
            foreach (var (index1, vector) in _indexVectorDictionary)
            {
                foreach (var (index2, scalar) in vector)
                    yield return new KeyValuePair<IndexPair, double>(
                        new IndexPair(index1, index2),
                        scalar
                    );
            }
        }
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64UnilinearMap"/> type.
    /// </summary>
    /// <param name="indexVectorDictionary">The index vector dictionary.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal LinFloat64UnilinearMap(IReadOnlyDictionary<int, LinFloat64Vector> indexVectorDictionary)
    {
        // Zero columns are never stored, so the number of stored columns can be used
        // to pick the cheapest evaluation order and the sparse structure is canonical.
        if (indexVectorDictionary.Values.Any(v => v.IsZero))
            indexVectorDictionary =
                indexVectorDictionary
                    .Where(p => !p.Value.IsZero)
                    .ToDictionary(p => p.Key, p => p.Value)
                    .ToSimpleDictionary();
        else
            indexVectorDictionary = indexVectorDictionary.ToSimpleDictionary();

        _indexVectorDictionary = indexVectorDictionary;

        var count = 0;
        var dimensions = 0;
        foreach (var (index, vector) in indexVectorDictionary)
        {
            count += vector.Count;

            dimensions = Math.Max(
                dimensions,
                Math.Max(index + 1, vector.VSpaceDimensions)
            );
        }

        Count = count;
        VSpaceDimensions = dimensions;

        Debug.Assert(
            IsValid()
        );
    }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return _indexVectorDictionary.All(
            p => p.Key >= 0 && p.Value.IsValid()
        );
    }

    /// <summary>
    /// Determines whether contains key.
    /// </summary>
    /// <param name="key">The key.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool ContainsKey(IndexPair key)
    {
        return _indexVectorDictionary.TryGetValue(key.Index2, out var vector) &&
               vector.ContainsKey(key.Index1);
    }

    /// <summary>
    /// Determines whether contains vector.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool ContainsVector(int index)
    {
        return _indexVectorDictionary.ContainsKey(index);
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
        if (_indexVectorDictionary.TryGetValue(key.Index2, out var vector))
        {
            if (vector.TryGetValue(key.Index1, out value))
                return true;
        }

        value = 0d;
        return false;
    }

    /// <summary>
    /// Tries to get vector; returns whether it succeeded.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <param name="vector">The vector.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetVector(int index, out LinFloat64Vector vector)
    {
        return _indexVectorDictionary.TryGetValue(index, out vector);
    }

    /// <summary>
    /// Determines whether contains column vector.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool ContainsColumnVector(int index2)
    {
        return _indexVectorDictionary.ContainsKey(index2);
    }

    /// <summary>
    /// Tries to get column vector; returns whether it succeeded.
    /// </summary>
    /// <param name="index2">The second index.</param>
    /// <param name="vector">The vector.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetColumnVector(int index2, out LinFloat64Vector? vector)
    {
        return _indexVectorDictionary.TryGetValue(index2, out vector);
    }

    /// <summary>
    /// Gets the adjoint.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap GetAdjoint()
    {
        if (_indexVectorDictionary.Count == 0)
            return this;

        // Scatter the entries (i, j) of each column j into row i of the transpose
        var rowDictionary = new Dictionary<int, Dictionary<int, double>>();

        foreach (var (index2, vector) in _indexVectorDictionary)
        foreach (var (index1, scalar) in vector)
        {
            if (!rowDictionary.TryGetValue(index1, out var row))
            {
                row = new Dictionary<int, double>();
                rowDictionary.Add(index1, row);
            }

            row.Add(index2, scalar);
        }

        var indexVectorDictionary = new Dictionary<int, LinFloat64Vector>(rowDictionary.Count);

        foreach (var (index, row) in rowDictionary)
            indexVectorDictionary.Add(index, LinFloat64Vector.Create(row));

        return new LinFloat64UnilinearMap(indexVectorDictionary);
    }

    /// <summary>
    /// Maps the basis vector.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector MapBasisVector(int index)
    {
        return _indexVectorDictionary.TryGetValue(index, out var mv)
            ? mv
            : LinFloat64Vector.Zero;
    }

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector MapVector(LinFloat64Vector vector)
    {
        if (vector.IsZero || _indexVectorDictionary.Count == 0)
            return LinFloat64Vector.Zero;

        var composer = LinFloat64VectorComposer.Create();

        // Iterate over the smaller of (stored columns, vector terms) and look up the other
        if (_indexVectorDictionary.Count <= vector.Count)
        {
            foreach (var (index, mv) in _indexVectorDictionary)
            {
                if (!vector.TryGetTermScalar(index, out var scalar))
                    continue;

                composer.AddVector(mv, scalar);
            }
        }
        else
        {
            foreach (var (index, scalar) in vector)
            {
                if (!_indexVectorDictionary.TryGetValue(index, out var mv))
                    continue;

                composer.AddVector(mv, scalar);
            }
        }

        return composer.GetLinVector();
    }

    /// <summary>
    /// Maps the value.
    /// </summary>
    /// <param name="map2">The second map.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap Map(LinFloat64UnilinearMap map2)
    {
        // Composition this ∘ map2: column j of the result is this·(column j of map2).
        var indexVectorDictionary = new Dictionary<int, LinFloat64Vector>(map2.ColumnCount);

        foreach (var (index, column) in map2.GetMappedBasisVectors())
        {
            var mappedColumn = MapVector(column);

            if (!mappedColumn.IsZero)
                indexVectorDictionary.Add(index, mappedColumn);
        }

        return new LinFloat64UnilinearMap(indexVectorDictionary);
    }

    /// <summary>
    /// Gets the mapped basis vectors.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<KeyValuePair<int, LinFloat64Vector>> GetMappedBasisVectors()
    {
        return _indexVectorDictionary;
    }

    /// <summary>
    /// Gets the mapped basis vectors.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<KeyValuePair<int, LinFloat64Vector>> GetMappedBasisVectors(int vSpaceDimensions)
    {
        return _indexVectorDictionary
            .Where(p => p.Key < vSpaceDimensions)
            .Select(p =>
                new KeyValuePair<int, LinFloat64Vector>(p.Key, p.Value)
            );
    }

    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunc">The mapping func.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap MapScalars(Func<double, double> mappingFunc)
    {
        var indexVectorDictionary = new Dictionary<int, LinFloat64Vector>();

        foreach (var (index, vector) in _indexVectorDictionary)
        {
            var vector1 = vector.MapScalars(mappingFunc);

            if (vector1.IsZero)
                continue;

            indexVectorDictionary.Add(index, vector1);
        }

        return indexVectorDictionary.ToLinUnilinearMap();
    }

    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunc">The mapping func.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap MapScalars(Func<int, int, double, double> mappingFunc)
    {
        var indexVectorDictionary = new Dictionary<int, LinFloat64Vector>();

        foreach (var (index, vector) in _indexVectorDictionary)
        {
            var vector1 = vector.MapScalars((i, s) => mappingFunc(i, index, s));

            if (vector1.IsZero)
                continue;

            indexVectorDictionary.Add(index, vector1);
        }

        return indexVectorDictionary.ToLinUnilinearMap();
    }

    /// <summary>
    /// Gets the sub map.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    public LinFloat64UnilinearMap GetSubMap(int vSpaceDimensions)
    {
        var indexVectorDictionary = new Dictionary<int, LinFloat64Vector>();

        foreach (var (index, vector) in _indexVectorDictionary)
        {
            if (index >= vSpaceDimensions)
                continue;

            var vector1 = vector.GetSubVector(vSpaceDimensions);

            if (vector1.IsZero)
                continue;

            indexVectorDictionary.Add(index, vector1);
        }

        return indexVectorDictionary.ToLinUnilinearMap();
    }

    /// <summary>
    /// Converts this object to an array.
    /// </summary>
    /// <param name="size">The size.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Matrix<double> ToArray(int size)
    {
        return ToArray(size, size);
    }

    /// <summary>
    /// Converts this map into a dense MathNet matrix with the given size.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">
    /// A stored entry lies outside the requested size.
    /// </exception>
    public Matrix<double> ToArray(int rowCount, int colCount)
    {
        var mapArray = Matrix<double>.Build.Dense(rowCount, colCount);

        foreach (var (colIndex, vector) in _indexVectorDictionary)
        {
            if (colIndex >= colCount || vector.VSpaceDimensions > rowCount)
                throw new ArgumentOutOfRangeException(
                    nameof(rowCount),
                    $"The linear map does not fit in a {rowCount} x {colCount} matrix"
                );

            foreach (var (rowIndex, scalar) in vector)
                mapArray[rowIndex, colIndex] = scalar;
        }

        return mapArray;
    }

    /// <summary>
    /// Converts this map into a dense MathNet matrix with the given size
    /// (same as <see cref="ToArray(int, int)"/>).
    /// </summary>
    public Matrix<double> ToMatrix(int rowCount, int colCount)
    {
        return ToArray(rowCount, colCount);
    }

    /// <summary>
    /// Converts this object to a unilinear map.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap ToUnilinearMap(int vSpaceDimensions)
    {
        return GetSubMap(vSpaceDimensions);
    }

    /// <summary>
    /// Converts this object to an outermorphism.
    /// </summary>
    /// <param name="metric">The metric.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64LinearMapOutermorphism ToOutermorphism(XGaFloat64Processor metric)
    {
        return new XGaFloat64LinearMapOutermorphism(metric, this);
    }

    /// <summary>
    /// Gets the map array.
    /// </summary>
    /// <param name="size">The size.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Matrix<double> GetMapArray(int size)
    {
        return ToArray(size, size);
    }

    /// <summary>
    /// Gets the columns.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<KeyValuePair<int, LinFloat64Vector>> GetColumns()
    {
        return GetMappedBasisVectors();
    }

    /// <summary>
    /// Gets the column.
    /// </summary>
    /// <param name="colIndex">The col index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetColumn(int colIndex)
    {
        return MapBasisVector(colIndex);
    }

    /// <summary>
    /// Gets the scaled column.
    /// </summary>
    /// <param name="colIndex">The col index.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetScaledColumn(int colIndex, double scalingFactor)
    {
        return MapBasisVector(colIndex).Times(scalingFactor);
    }

    /// <summary>
    /// Gets the mapped column.
    /// </summary>
    /// <param name="colIndex">The col index.</param>
    /// <param name="scalarMapping">The scalar mapping.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetMappedColumn(int colIndex, Func<double, double> scalarMapping)
    {
        return MapBasisVector(colIndex).MapScalars(scalarMapping);
    }

    /// <summary>
    /// Gets the mapped column.
    /// </summary>
    /// <param name="colIndex">The col index.</param>
    /// <param name="indexScalarMapping">The index scalar mapping.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetMappedColumn(int colIndex, Func<int, double, double> indexScalarMapping)
    {
        return MapBasisVector(colIndex).MapScalars(indexScalarMapping);
    }


    /// <summary>
    /// Computes the combine columns.
    /// </summary>
    /// <param name="scalarList">The scalar list.</param>
    /// <param name="scalingFunc">The scaling func.</param>
    /// <param name="reducingFunc">The reducing func.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector CombineColumns(IReadOnlyList<double> scalarList, Func<double, LinFloat64Vector, LinFloat64Vector> scalingFunc, Func<LinFloat64Vector, LinFloat64Vector, LinFloat64Vector> reducingFunc)
    {
        var vector = LinFloat64Vector.Zero;

        var count = scalarList.Count;
        for (var columnIndex = 0; columnIndex < count; columnIndex++)
        {
            if (!TryGetColumnVector(columnIndex, out var columnVector) || columnVector is null)
                continue;

            var scalingFactor = scalarList[columnIndex];
            var scaledVector = scalingFunc(scalingFactor, columnVector);

            vector = reducingFunc(vector, scaledVector);
        }

        return vector;
    }

    /// <summary>
    /// Computes the combine columns.
    /// </summary>
    /// <param name="scalingVector">The scaling vector.</param>
    /// <param name="scalingFunc">The scaling func.</param>
    /// <param name="reducingFunc">The reducing func.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector CombineColumns(LinFloat64Vector scalingVector, Func<double, LinFloat64Vector, LinFloat64Vector> scalingFunc, Func<LinFloat64Vector, LinFloat64Vector, LinFloat64Vector> reducingFunc)
    {

        var vector = LinFloat64Vector.Zero;

        foreach (var (columnIndex, scalingFactor) in scalingVector)
        {
            if (!TryGetColumnVector(columnIndex, out var columnVector) || columnVector is null)
                continue;

            var scaledVector = scalingFunc(scalingFactor, columnVector);

            vector = reducingFunc(vector, scaledVector);
        }

        return vector;
    }

    /// <summary>
    /// Computes the combine columns.
    /// </summary>
    /// <param name="map2">The second map.</param>
    /// <param name="scalingFunc">The scaling func.</param>
    /// <param name="reducingFunc">The reducing func.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap CombineColumns(LinFloat64UnilinearMap map2, Func<double, LinFloat64Vector, LinFloat64Vector> scalingFunc, Func<LinFloat64Vector, LinFloat64Vector, LinFloat64Vector> reducingFunc)
    {
        var vectorsDictionary = new Dictionary<int, LinFloat64Vector>();

        foreach (var (index, vector) in map2.GetColumns())
            vectorsDictionary.Add(
                index,
                CombineColumns(vector, scalingFunc, reducingFunc)
            );

        return vectorsDictionary.ToLinUnilinearMap();
    }

    
    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector MapVector(IReadOnlyList<double> vector)
    {
        var composer = LinFloat64VectorComposer.Create();

        if (_indexVectorDictionary.Count <= vector.Count)
        {
            foreach (var (index, mv) in IndexVectorPairs)
            {
                if (index >= vector.Count)
                    continue;

                composer.AddVector(mv, vector[index]);
            }
        }
        else
        {
            for (var index = 0; index < vector.Count; index++)
            {
                if (!TryGetVector(index, out var mv))
                    continue;

                composer.AddVector(mv, vector[index]);
            }
        }

        return composer.GetLinVector();
    }

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public LinFloat64Vector MapVector(IReadOnlyDictionary<int, double> vector)
    {
        var composer = LinFloat64VectorComposer.Create();

        if (_indexVectorDictionary.Count <= vector.Count)
        {
            foreach (var (index, mv) in IndexVectorPairs)
            {
                if (!vector.TryGetValue(index, out var scalar))
                    continue;

                composer.AddVector(mv, scalar);
            }
        }
        else
        {
            foreach (var (index, scalar) in vector)
            {
                if (!TryGetVector(index, out var mv))
                    continue;

                composer.AddVector(mv, scalar);
            }
        }

        return composer.GetLinVector();
    }

    
    /// <summary>
    /// Computes the abs scalars.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap AbsScalars()
    {
        return MapScalars(Math.Abs);
    }

    /// <summary>
    /// Computes the sqrt.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap Sqrt()
    {
        return MapScalars(Math.Sqrt);
    }

    /// <summary>
    /// Computes the sqrt of abs.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap SqrtOfAbs()
    {
        return MapScalars(s => s.SqrtOfAbs());
    }

    /// <summary>
    /// Computes the exp.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap Exp()
    {
        return MapScalars(Math.Exp);
    }

    /// <summary>
    /// Computes the log e.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap LogE()
    {
        return MapScalars(s => s.LogE());
    }

    /// <summary>
    /// Computes the log 2.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap Log2()
    {
        return MapScalars(Math.Log2);
    }

    /// <summary>
    /// Computes the log 10.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap Log10()
    {
        return MapScalars(Math.Log10);
    }

    /// <summary>
    /// Computes the log.
    /// </summary>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap Log(double scalar)
    {
        return MapScalars(s => Math.Log(s, scalar));
    }

    /// <summary>
    /// Computes the power.
    /// </summary>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap Power(double scalar)
    {
        return MapScalars(s => Math.Pow(s, scalar));
    }

    /// <summary>
    /// Computes the cosine of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap Cos()
    {
        return MapScalars(Math.Cos);
    }

    /// <summary>
    /// Computes the sine of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap Sin()
    {
        return MapScalars(Math.Sin);
    }

    /// <summary>
    /// Computes the tangent of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap Tan()
    {
        return MapScalars(Math.Tan);
    }

    /// <summary>
    /// Computes the arc cos.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap ArcCos()
    {
        return MapScalars(s => s.ArcCos());
    }

    /// <summary>
    /// Computes the arc sin.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap ArcSin()
    {
        return MapScalars(s => s.ArcSin());
    }

    /// <summary>
    /// Computes the arc tan.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap ArcTan()
    {
        return MapScalars(s => s.ArcTan());
    }

    /// <summary>
    /// Computes the cosh.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap Cosh()
    {
        return MapScalars(Math.Cosh);
    }

    /// <summary>
    /// Computes the sinh.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap Sinh()
    {
        return MapScalars(Math.Sinh);
    }

    /// <summary>
    /// Computes the tanh.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap Tanh()
    {
        return MapScalars(Math.Tanh);
    }

    
    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public double[,] GetMapArray(int size)
    //{
    //    return map.ToArray(size, size);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public IEnumerable<KeyValuePair<int, Float64Tuple3D>> GetColumns()
    //{
    //    return map.GetMappedBasisVectors();
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public Float64Tuple3D GetColumn(int colIndex)
    //{
    //    return map.MapBasisVector(colIndex);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public Float64Tuple3D GetScaledColumn(int colIndex, double scalingFactor)
    //{
    //    return map.MapBasisVector(colIndex).Times(scalingFactor);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public Float64Tuple3D GetMappedColumn(int colIndex, Func<double, double> scalarMapping)
    //{
    //    return map.MapBasisVector(colIndex).MapScalars(scalarMapping);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public Float64Tuple3D GetMappedColumn(int colIndex, Func<int, double, double> indexScalarMapping)
    //{
    //    return map.MapBasisVector(colIndex).MapScalars(indexScalarMapping);
    //}


    //public Float64Tuple3D CombineColumns(IReadOnlyList<double> scalarList, Func<double, Float64Tuple3D, Float64Tuple3D> scalingFunc, Func<Float64Tuple3D, Float64Tuple3D, Float64Tuple3D> reducingFunc)
    //{
    //    var vector = Float64Tuple3D.Zero;

    //    var count = scalarList.Count;
    //    for (var columnIndex = 0; columnIndex < count; columnIndex++)
    //    {
    //        if (!map.TryGetColumnVector(columnIndex, out var columnVector) || columnVector is null)
    //            continue;

    //        var scalingFactor = scalarList[columnIndex];
    //        var scaledVector = scalingFunc(scalingFactor, columnVector);

    //        vector = reducingFunc(vector, scaledVector);
    //    }

    //    return vector;
    //}

    //public Float64Tuple3D CombineColumns(Float64Tuple3D scalingVector, Func<double, Float64Tuple3D, Float64Tuple3D> scalingFunc, Func<Float64Tuple3D, Float64Tuple3D, Float64Tuple3D> reducingFunc)
    //{

    //    var vector = Float64Tuple3D.VectorZero;

    //    foreach (var (columnIndex, scalingFactor) in scalingVector)
    //    {
    //        if (!map.TryGetColumnVector(columnIndex, out var columnVector) || columnVector is null)
    //            continue;

    //        var scaledVector = scalingFunc(scalingFactor, columnVector);

    //        vector = reducingFunc(vector, scaledVector);
    //    }

    //    return vector;
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap CombineColumns(LinFloat64UnilinearMap map2, Func<double, Float64Tuple3D, Float64Tuple3D> scalingFunc, Func<Float64Tuple3D, Float64Tuple3D, Float64Tuple3D> reducingFunc)
    //{
    //    var vectorsDictionary = new Dictionary<int, Float64Tuple3D>();

    //    foreach (var (index, vector) in map2.GetColumns())
    //        vectorsDictionary.Add(
    //            index,
    //            map1.CombineColumns(vector, scalingFunc, reducingFunc)
    //        );

    //    return vectorsDictionary.ToLinUnilinearMap();
    //}

    
    //public Float64Tuple3D MapVector(IReadOnlyList<double> vector)
    //{
    //    var composer = new Float64Tuple3DComposer();

    //    if (map.Count <= vector.Count)
    //    {
    //        foreach (var (index, mv) in map.IndexVectorPairs)
    //        {
    //            if (index >= vector.Count)
    //                continue;

    //            composer.AddVector(mv, vector[index]);
    //        }
    //    }
    //    else
    //    {
    //        for (var index = 0; index < vector.Count; index++)
    //        {
    //            if (!map.TryGetVector(index, out var mv))
    //                continue;

    //            composer.AddVector(mv, vector[index]);
    //        }
    //    }

    //    return composer.GetVector();
    //}

    //public Float64Tuple3D MapVector(IReadOnlyDictionary<int, double> vector)
    //{
    //    var composer = new Float64Tuple3DComposer();

    //    if (map.Count <= vector.Count)
    //    {
    //        foreach (var (index, mv) in map.IndexVectorPairs)
    //        {
    //            if (!vector.TryGetValue(index, out var scalar))
    //                continue;

    //            composer.AddVector(mv, scalar);
    //        }
    //    }
    //    else
    //    {
    //        foreach (var (index, scalar) in vector)
    //        {
    //            if (!map.TryGetVector(index, out var mv))
    //                continue;

    //            composer.AddVector(mv, scalar);
    //        }
    //    }

    //    return composer.GetVector();
    //}

    
    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap AbsScalars()
    //{
    //    return v1.MapScalars(Math.Abs);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Sqrt()
    //{
    //    return v1.MapScalars(Math.Sqrt);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap SqrtOfAbs()
    //{
    //    return v1.MapScalars(s => s.SqrtOfAbs());
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Exp()
    //{
    //    return v1.MapScalars(Math.Exp);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap LogE()
    //{
    //    return v1.MapScalars(s => s.LogE());
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Log2()
    //{
    //    return v1.MapScalars(Math.Log2);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Log10()
    //{
    //    return v1.MapScalars(Math.Log10);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Log(, double scalar)
    //{
    //    return v1.MapScalars(s => Math.Log(s, scalar));
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Log(this double scalar, LinFloat64UnilinearMap v1)
    //{
    //    return v1.MapScalars(s => Math.Log(scalar, s));
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Power(, double scalar)
    //{
    //    return v1.MapScalars(s => Math.Pow(s, scalar));
    //}

    
    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Cos()
    //{
    //    return v1.MapScalars(Math.Cos);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Sin()
    //{
    //    return v1.MapScalars(Math.Sin);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Tan()
    //{
    //    return v1.MapScalars(Math.Tan);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap ArcCos()
    //{
    //    return v1.MapScalars(Math.Acos);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap ArcSin()
    //{
    //    return v1.MapScalars(Math.Asin);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap ArcTan()
    //{
    //    return v1.MapScalars(Math.Atan);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Cosh()
    //{
    //    return v1.MapScalars(Math.Cosh);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Sinh()
    //{
    //    return v1.MapScalars(Math.Sinh);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Tanh()
    //{
    //    return v1.MapScalars(Math.Tanh);
    //}

    
    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public double[,] GetMapArray(int size)
    //{
    //    return map.ToArray(size, size);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public IEnumerable<KeyValuePair<int, Float64Tuple4D>> GetColumns()
    //{
    //    return map.GetMappedBasisVectors();
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public Float64Tuple4D GetColumn(int colIndex)
    //{
    //    return map.MapBasisVector(colIndex);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public Float64Tuple4D GetScaledColumn(int colIndex, double scalingFactor)
    //{
    //    return map.MapBasisVector(colIndex).Times(scalingFactor);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public Float64Tuple4D GetMappedColumn(int colIndex, Func<double, double> scalarMapping)
    //{
    //    return map.MapBasisVector(colIndex).MapScalars(scalarMapping);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public Float64Tuple4D GetMappedColumn(int colIndex, Func<int, double, double> indexScalarMapping)
    //{
    //    return map.MapBasisVector(colIndex).MapScalars(indexScalarMapping);
    //}


    //public Float64Tuple4D CombineColumns(IReadOnlyList<double> scalarList, Func<double, Float64Tuple4D, Float64Tuple4D> scalingFunc, Func<Float64Tuple4D, Float64Tuple4D, Float64Tuple4D> reducingFunc)
    //{
    //    var vector = Float64Tuple4D.Zero;

    //    var count = scalarList.Count;
    //    for (var columnIndex = 0; columnIndex < count; columnIndex++)
    //    {
    //        if (!map.TryGetColumnVector(columnIndex, out var columnVector) || columnVector is null)
    //            continue;

    //        var scalingFactor = scalarList[columnIndex];
    //        var scaledVector = scalingFunc(scalingFactor, columnVector);

    //        vector = reducingFunc(vector, scaledVector);
    //    }

    //    return vector;
    //}

    //public Float64Tuple4D CombineColumns(Float64Tuple4D scalingVector, Func<double, Float64Tuple4D, Float64Tuple4D> scalingFunc, Func<Float64Tuple4D, Float64Tuple4D, Float64Tuple4D> reducingFunc)
    //{

    //    var vector = Float64Tuple4D.VectorZero;

    //    foreach (var (columnIndex, scalingFactor) in scalingVector)
    //    {
    //        if (!map.TryGetColumnVector(columnIndex, out var columnVector) || columnVector is null)
    //            continue;

    //        var scaledVector = scalingFunc(scalingFactor, columnVector);

    //        vector = reducingFunc(vector, scaledVector);
    //    }

    //    return vector;
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap CombineColumns(LinFloat64UnilinearMap map2, Func<double, Float64Tuple4D, Float64Tuple4D> scalingFunc, Func<Float64Tuple4D, Float64Tuple4D, Float64Tuple4D> reducingFunc)
    //{
    //    var vectorsDictionary = new Dictionary<int, Float64Tuple4D>();

    //    foreach (var (index, vector) in map2.GetColumns())
    //        vectorsDictionary.Add(
    //            index,
    //            map1.CombineColumns(vector, scalingFunc, reducingFunc)
    //        );

    //    return vectorsDictionary.ToLinUnilinearMap();
    //}

    
    //public Float64Tuple4D MapVector(IReadOnlyList<double> vector)
    //{
    //    var composer = new Float64Tuple4DComposer();

    //    if (map.Count <= vector.Count)
    //    {
    //        foreach (var (index, mv) in map.IndexVectorPairs)
    //        {
    //            if (index >= vector.Count)
    //                continue;

    //            composer.AddVector(mv, vector[index]);
    //        }
    //    }
    //    else
    //    {
    //        for (var index = 0; index < vector.Count; index++)
    //        {
    //            if (!map.TryGetVector(index, out var mv))
    //                continue;

    //            composer.AddVector(mv, vector[index]);
    //        }
    //    }

    //    return composer.GetVector();
    //}

    //public Float64Tuple4D MapVector(IReadOnlyDictionary<int, double> vector)
    //{
    //    var composer = new Float64Tuple4DComposer();

    //    if (map.Count <= vector.Count)
    //    {
    //        foreach (var (index, mv) in map.IndexVectorPairs)
    //        {
    //            if (!vector.TryGetValue(index, out var scalar))
    //                continue;

    //            composer.AddVector(mv, scalar);
    //        }
    //    }
    //    else
    //    {
    //        foreach (var (index, scalar) in vector)
    //        {
    //            if (!map.TryGetVector(index, out var mv))
    //                continue;

    //            composer.AddVector(mv, scalar);
    //        }
    //    }

    //    return composer.GetVector();
    //}

    
    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap AbsScalars()
    //{
    //    return v1.MapScalars(Math.Abs);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Sqrt()
    //{
    //    return v1.MapScalars(Math.Sqrt);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap SqrtOfAbs()
    //{
    //    return v1.MapScalars(s => s.SqrtOfAbs());
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Exp()
    //{
    //    return v1.MapScalars(Math.Exp);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap LogE()
    //{
    //    return v1.MapScalars(s => s.LogE());
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Log2()
    //{
    //    return v1.MapScalars(Math.Log2);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Log10()
    //{
    //    return v1.MapScalars(Math.Log10);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Log(, double scalar)
    //{
    //    return v1.MapScalars(s => Math.Log(s, scalar));
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Log(this double scalar, LinFloat64UnilinearMap v1)
    //{
    //    return v1.MapScalars(s => Math.Log(scalar, s));
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Power(, double scalar)
    //{
    //    return v1.MapScalars(s => Math.Pow(s, scalar));
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Power(this double scalar, LinFloat64UnilinearMap v1)
    //{
    //    return v1.MapScalars(s => Math.Log(scalar, s));
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Cos()
    //{
    //    return v1.MapScalars(Math.Cos);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Sin()
    //{
    //    return v1.MapScalars(Math.Sin);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Tan()
    //{
    //    return v1.MapScalars(Math.Tan);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap ArcCos()
    //{
    //    return v1.MapScalars(Math.Acos);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap ArcSin()
    //{
    //    return v1.MapScalars(Math.Asin);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap ArcTan()
    //{
    //    return v1.MapScalars(Math.Atan);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Cosh()
    //{
    //    return v1.MapScalars(Math.Cosh);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Sinh()
    //{
    //    return v1.MapScalars(Math.Sinh);
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public LinFloat64UnilinearMap Tanh()
    //{
    //    return v1.MapScalars(Math.Tanh);
    //}

    /// <summary>
    /// Gets the enumerator.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<KeyValuePair<IndexPair, double>> GetEnumerator()
    {
        foreach (var (index2, vector) in _indexVectorDictionary)
            foreach (var (index1, scalar) in vector)
                yield return new KeyValuePair<IndexPair, double>(
                    new IndexPair(index1, index2),
                    scalar
                );
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Dictionary;

namespace NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;

using RealMatrix = Matrix<double>;

/// <summary>
/// Extension and helper methods for vector composer values.
/// </summary>
public static class LinFloat64VectorComposerUtils
{
    /// <summary>
    /// Copies the non-zero terms of a dictionary into a new index-scalar dictionary
    /// suitable for a <see cref="LinFloat64Vector"/>: zero scalars are dropped, NaN
    /// scalars and negative indices are rejected, and 0 or 1 terms are stored in the
    /// compact <see cref="EmptyDictionary{TKey,TValue}"/> /
    /// <see cref="SingleItemDictionary{TKey,TValue}"/> forms.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static IReadOnlyDictionary<int, double> CreateLinVectorDictionary(this IReadOnlyDictionary<int, double> inputDictionary)
    {
        var basisScalarDictionary = new Dictionary<int, double>(inputDictionary.Count);

        foreach (var (key, value) in inputDictionary)
        {
            if (key < 0)
                throw new ArgumentOutOfRangeException(nameof(inputDictionary), "Basis vector indices must be non-negative");

            if (!value.IsValid())
                throw new InvalidOperationException("NaN scalars are not allowed in a vector");

            if (value != 0d)
                basisScalarDictionary.Add(key, value);
        }

        return basisScalarDictionary.ToSimpleDictionary();
    }

    /// <summary>
    /// Converts a dense list of scalars (entry i is the coefficient of basis vector i)
    /// into an index-scalar dictionary suitable for a <see cref="LinFloat64Vector"/>.
    /// Zero scalars are not stored; NaN scalars are rejected.
    /// </summary>
    internal static IReadOnlyDictionary<int, double> CreateValidLinVectorDictionary(this IEnumerable<double> scalarList)
    {
        var basisScalarDictionary = new Dictionary<int, double>();

        var index = 0;
        foreach (var scalar in scalarList)
        {
            if (!scalar.IsValid())
                throw new InvalidOperationException("NaN scalars are not allowed in a vector");

            if (scalar != 0d)
                basisScalarDictionary.Add(index, scalar);

            index++;
        }

        return basisScalarDictionary.ToSimpleDictionary();
    }

    /// <summary>
    /// Converts a dense list of <see cref="Float64Scalar"/> values into an index-scalar
    /// dictionary suitable for a <see cref="LinFloat64Vector"/>. Zero scalars are not
    /// stored; NaN scalars are rejected.
    /// </summary>
    internal static IReadOnlyDictionary<int, double> CreateValidLinVectorDictionary(this IEnumerable<Float64Scalar> scalarList)
    {
        return scalarList.Select(s => s.ScalarValue).CreateValidLinVectorDictionary();
    }


    /// <summary>
    /// Creates the linear vector from the non-zero terms of the given dictionary. Zero
    /// scalars are dropped, NaN scalars and negative indices are rejected; use
    /// <see cref="LinFloat64Vector.CreateBasis"/>, <see
    /// cref="LinFloat64Vector.CreateScaledBasis"/> and <see
    /// cref="LinFloat64Vector.Create(IEnumerable{double})"/> for the term-wise and
    /// dense-list factories implemented by <see cref="LinFloat64Vector"/> itself.
    /// </summary>
    /// <param name="basisScalarDictionary">The basis scalar dictionary.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector ToLinVector(this IReadOnlyDictionary<int, double> basisScalarDictionary)
    {
        return LinFloat64Vector.Create(
            basisScalarDictionary.CreateLinVectorDictionary()
        );
    }

    /// <summary>
    /// Creates the linear vector.
    /// </summary>
    /// <param name="indexScalarList">The index scalar list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector ToLinVector(this IEnumerable<LinFloat64VectorTerm> indexScalarList)
    {
        return LinFloat64VectorComposer.Create()
            .AddTerms(indexScalarList)
            .GetLinVector();
    }

    /// <summary>
    /// Creates the linear vector.
    /// </summary>
    /// <param name="indexScalarList">The index scalar list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector ToLinVector(this IEnumerable<double> indexScalarList)
    {
        return LinFloat64Vector.Create(indexScalarList);
    }

    /// <summary>
    /// Creates the linear vector.
    /// </summary>
    /// <param name="indexScalarList">The index scalar list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector ToLinVector(this IReadOnlyList<double> indexScalarList)
    {
        return LinFloat64Vector.Create(indexScalarList);
    }

    /// <summary>
    /// Converts the diagonal to linear vector.
    /// </summary>
    /// <param name="matrix">The matrix.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector DiagonalToLinVector(this RealMatrix matrix)
    {
        var count = Math.Min(matrix.RowCount, matrix.ColumnCount);
        var composer = LinFloat64VectorComposer.Create();

        for (var i = 0; i < count; i++)
        {
            var scalar = matrix[i, i];

            composer.SetTerm(i, scalar);
        }

        return composer.GetLinVector();
    }

    /// <summary>
    /// Converts the row to linear vector.
    /// </summary>
    /// <param name="matrix">The matrix.</param>
    /// <param name="row">The row.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector RowToLinVector(this RealMatrix matrix, int row)
    {
        var columnCount = matrix.ColumnCount;
        var composer = LinFloat64VectorComposer.Create();

        for (var j = 0; j < columnCount; j++)
        {
            var scalar = matrix[row, j];

            composer.SetTerm(j, scalar);
        }

        return composer.GetLinVector();
    }

    /// <summary>
    /// Converts the column to linear vector.
    /// </summary>
    /// <param name="matrix">The matrix.</param>
    /// <param name="column">The column.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector ColumnToLinVector(this RealMatrix matrix, int column)
    {
        var rowCount = matrix.RowCount;
        var composer = LinFloat64VectorComposer.Create();

        for (var i = 0; i < rowCount; i++)
        {
            var scalar = matrix[i, column];

            composer.SetTerm(i, scalar);
        }

        return composer.GetLinVector();
    }

    /// <summary>
    /// Converts the rows to linear vectors.
    /// </summary>
    /// <param name="matrix">The matrix.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<LinFloat64Vector> RowsToLinVectors(this RealMatrix matrix)
    {
        return matrix.RowCount.GetRange().Select(
            matrix.RowToLinVector
        );
    }

    /// <summary>
    /// Converts the columns to linear vectors.
    /// </summary>
    /// <param name="matrix">The matrix.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<LinFloat64Vector> ColumnsToLinVectors(this RealMatrix matrix)
    {
        return matrix.ColumnCount.GetRange().Select(
            matrix.ColumnToLinVector
        );
    }


    /// <summary>
    /// Creates a vector composer utilities linear vector composer.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorComposer CreateLinVectorComposer()
    {
        return LinFloat64VectorComposer.Create();
    }



}
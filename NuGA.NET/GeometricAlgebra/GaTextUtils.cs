using System.Runtime.CompilerServices;
using System.Text;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Combinations;
using NuGA.NET.Structures.Text;

namespace NuGA.NET.GeometricAlgebra;

/// <summary>
/// Extension methods and helper functions for GA text operations.
/// </summary>
public static class GaTextUtils
{
    /// <summary>
    /// Gets the basis vector text.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The basis vector text.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string GetBasisVectorText(this ulong index)
    {
        return GetBasisBladeText(
            [index + 1]
        );
    }

    /// <summary>
    /// Gets the basis blade text.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The basis blade text.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string GetBasisBladeText(this ulong id)
    {
        return GetBasisBladeText(
            id.GetSetBitPositions().Select(i => (ulong) (i + 1))
        );
    }

    /// <summary>
    /// Gets the basis blade text.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The basis blade text.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string GetBasisBladeText(uint grade, ulong index)
    {
        //return $"<Grade:{grade}, Index:{index}>";
        return GetBasisBladeText(
            index.IndexToCombinadic((int) grade).Select(i => (ulong) (i + 1))
        );
    }

    //public static string GetBasisBladeText(this BasisBlade basisBlade)
    //{
    //    return GetBasisBladeText(basisBlade.Id);
    //}

    /// <summary>
    /// Gets the basis blade text.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <returns>The basis blade text.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string GetBasisBladeText(this IEnumerable<ulong> indexList)
    {
        return indexList.Concatenate(", ", "<", ">");
    }

    /// <summary>
    /// Gets the scalar text.
    /// </summary>
    /// <param name="scalar">The scalar value.</param>
    /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
    /// <returns>The scalar text.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string GetScalarText(this double scalar, double tolerance = Float64Utils.DefaultTolerance)
    {
        return Math.Abs(scalar) < tolerance ? "0" : scalar.ToString("G");
    }

    /// <summary>
    /// Gets the term text.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>The term text.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string GetTermText(ulong id, double scalar)
    {
        return new StringBuilder()
            .Append($"'{scalar}'")
            .Append(GetBasisBladeText(id))
            .ToString();
    }

    /// <summary>
    /// Gets the term text.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>The term text.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string GetTermText(uint grade, int index, double scalar)
    {
        return GetTermText(grade, (ulong) index, scalar);
    }

    /// <summary>
    /// Gets the term text.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
    /// <returns>The term text.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string GetTermText(uint grade, ulong index, double scalar, double tolerance = Float64Utils.DefaultTolerance)
    {
        return new StringBuilder()
            .Append($"'{GetScalarText(scalar, tolerance)}'")
            .Append(GetBasisBladeText(grade, index))
            .ToString();
    }

    /// <summary>
    /// Gets the term text.
    /// </summary>
    /// <param name="idScalarPair">The id scalar pair.</param>
    /// <returns>The term text.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string GetTermText(this KeyValuePair<ulong, double> idScalarPair)
    {
        return GetTermText(
            idScalarPair.Key, 
            idScalarPair.Value
        );
    }

    //public static string GetTermText(this GradeIndexScalarRecord gradeIndexScalarTuple)
    //{
    //    return GetTermText(
    //        gradeIndexScalarTuple.Grade, 
    //        gradeIndexScalarTuple.Index,
    //        gradeIndexScalarTuple.Scalar
    //    );
    //}

    //public static string GetTermText(BasisBlade basisBlade, double scalar)
    //{
    //    return GetTermText(
    //        basisBlade.Id,
    //        scalar
    //    );
    //}
        
    /// <summary>
    /// Gets the terms text.
    /// </summary>
    /// <param name="idScalarPairs">The (basis blade id, scalar) terms.</param>
    /// <returns>The terms text.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string GetTermsText(this IEnumerable<KeyValuePair<ulong, double>> idScalarPairs)
    {
        return idScalarPairs
            .Select(GetTermText)
            .ConcatenateText(", ");
    }

    //public static string GetTermsText(this IEnumerable<IndexScalarRecord> idScalarTuples)
    //{
    //    return idScalarTuples
    //        .Select(GetTermText)
    //        .ConcatenateText(", ");
    //}

    //public static string GetTermsText(this IEnumerable<GradeIndexScalarRecord> gradeIndexScalarTuples)
    //{
    //    return gradeIndexScalarTuples
    //        .Select(GetTermText)
    //        .ConcatenateText(", ");
    //}

    /// <summary>
    /// Gets the terms text.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="indexScalarPairs">The index scalar pairs.</param>
    /// <returns>The terms text.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string GetTermsText(uint grade, IEnumerable<KeyValuePair<ulong, double>> indexScalarPairs)
    {
        return indexScalarPairs
            .Select(indexScalarPair => GetTermText(grade, indexScalarPair.Key, indexScalarPair.Value))
            .ConcatenateText(", ");
    }

    //public static string GetTermsText(uint grade, IEnumerable<IndexScalarRecord> indexScalarTuples)
    //{
    //    return indexScalarTuples
    //        .Select(indexScalarPair => GetTermText(grade, indexScalarPair.Index, indexScalarPair.Scalar))
    //        .ConcatenateText(", ");
    //}
        
    /// <summary>
    /// Gets the array text.
    /// </summary>
    /// <param name="array">The array.</param>
    /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
    /// <returns>The array text.</returns>
    public static string GetArrayText(this IReadOnlyList<double> array, double tolerance = Float64Utils.DefaultTolerance)
    {
        var composer = new StringBuilder();

        var scalarsCount = array.Count;

        for (var i = 0; i < scalarsCount; i++)
        {
            if (i > 0)
                composer.Append(", ");

            composer.Append(GetScalarText(array[i], tolerance));
        }

        return composer.ToString();
    }

    //public static string GetArrayText(this ILinVectorStorage array)
    //{
    //    return GetArrayText(array.ToArray());
    //}

    /// <summary>
    /// Gets the array text.
    /// </summary>
    /// <param name="array">The array.</param>
    /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
    /// <returns>The array text.</returns>
    public static string GetArrayText(this double[,] array, double tolerance = Float64Utils.DefaultTolerance)
    {
        var composer = new StringBuilder();

        var rowsCount = array.GetLength(0);
        var colsCount = array.GetLength(1);

        for (var i = 0; i < rowsCount; i++)
        {
            if (i > 0)
                composer.AppendLine();

            for (var j = 0; j < colsCount; j++)
            {
                if (j > 0)
                    composer.Append(", ");

                composer.Append(GetScalarText(array[i, j], tolerance));
            }
        }

        return composer.ToString();
    }

    //public static string GetArrayText(this ILinMatrixStorage matrixStorage)
    //{
    //    return GetArrayText(matrixStorage.ToArray());
    //}
        

    //public static string GetArrayText(this ITextComposer composer, ILinVectorStorage vectorStorage)
    //{
    //    return composer.GetArrayText(vectorStorage.ToArray());
    //}
        
    //public static string GetArrayText(this ITextComposer composer, ILinMatrixStorage matrixStorage)
    //{
    //    return composer.GetArrayText(matrixStorage.ToArray());
    //}
}
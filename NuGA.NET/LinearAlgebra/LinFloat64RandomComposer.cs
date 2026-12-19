using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Random;

namespace NuGA.NET.LinearAlgebra.Float64;

/// <summary>
/// A mutable builder that accumulates terms and produces a random.
/// </summary>
public class LinFloat64RandomComposer :
    Float64RandomComposer
{
    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions { get; }


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64RandomComposer"/> type.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal LinFloat64RandomComposer(int vSpaceDimensions)
    {
        if (vSpaceDimensions is < 2 or > 31)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        VSpaceDimensions = vSpaceDimensions;
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64RandomComposer"/> type.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <param name="seed">The seed.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal LinFloat64RandomComposer(int vSpaceDimensions, int seed)
        : base(seed)
    {
        if (vSpaceDimensions < 1)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        VSpaceDimensions = vSpaceDimensions;
    }

    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64RandomComposer"/> type.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <param name="randomGenerator">The random generator.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal LinFloat64RandomComposer(int vSpaceDimensions, Random randomGenerator)
        : base(randomGenerator)
    {
        if (vSpaceDimensions < 1)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        VSpaceDimensions = vSpaceDimensions;
    }


    /// <summary>
    /// Gets the basis vector index.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int GetBasisVectorIndex()
    {
        return RandomGenerator.Next(VSpaceDimensions);
    }


    /// <summary>
    /// Gets the vector index scalar dictionary.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Dictionary<int, double> GetVectorIndexScalarDictionary()
    {
        return Enumerable
            .Range(0, VSpaceDimensions)
            .ToDictionary(
                index => index,
                _ => GetScalarValue()
            );
    }

    /// <summary>
    /// Gets the vector index scalar dictionary.
    /// </summary>
    /// <param name="minValue">The min value.</param>
    /// <param name="maxValue">The max value.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Dictionary<int, double> GetVectorIndexScalarDictionary(double minValue, double maxValue)
    {
        return Enumerable
            .Range(0, VSpaceDimensions)
            .ToDictionary(
                index => index,
                _ => GetScalarValue(minValue, maxValue)
            );
    }


    /// <summary>
    /// Gets the basis vector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector GetBasisVector()
    {
        var id = GetBasisVectorIndex();

        return LinBasisVector.Positive(id);
    }

    /// <summary>
    /// Gets the signed basis vector.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinBasisVector GetSignedBasisVector()
    {
        var idx = GetBasisVectorIndex();
        var sign = RandomGenerator.GetSign();

        return LinBasisVector.Create(idx, sign);
    }

    /// <summary>
    /// Gets the vector term.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm GetVectorTerm()
    {
        var scalar = GetScalarValue();
        var basis = GetBasisVector();

        return basis.ToVectorTerm(scalar);
    }

    /// <summary>
    /// Gets the vector term.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64VectorTerm GetVectorTerm(int index)
    {
        var scalar = GetScalarValue();

        return index.ToLinBasisVector().ToVectorTerm(scalar);
    }

    /// <summary>
    /// Gets the vector.
    /// </summary>
    /// <param name="sparseVector">The sparse vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetVector(bool sparseVector = true)
    {
        if (sparseVector)
        {
            var termsCount = RandomGenerator.Next(VSpaceDimensions);

            var indexScalarDictionary =
                VSpaceDimensions
                    .GetRange()
                    .Shuffled(RandomGenerator)
                    .Take(termsCount)
                    .ToDictionary(
                        p => p,
                        _ => GetScalarValue()
                    );

            return indexScalarDictionary.ToLinVector();
        }

        var scalarArray =
            VSpaceDimensions
                .GetRange()
                .Select(_ => GetScalarValue());

        return scalarArray.ToArray().ToLinVector();
    }

    /// <summary>
    /// Gets the sparse vector.
    /// </summary>
    /// <param name="termsCount">The terms count.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetSparseVector(int termsCount)
    {
        if (termsCount > VSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(termsCount));

        var indexScalarDictionary =
            VSpaceDimensions
                .GetRange()
                .Shuffled(RandomGenerator)
                .Take(termsCount)
                .ToDictionary(
                    p => p,
                    _ => GetScalarValue()
                );

        return indexScalarDictionary.ToLinVector();
    }

}
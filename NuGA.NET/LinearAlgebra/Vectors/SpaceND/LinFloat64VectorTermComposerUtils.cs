using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;

namespace NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;

/// <summary>
/// Extension and helper methods for vector term composer values.
/// </summary>
public static class LinFloat64VectorTermComposerUtils
{
    /// <summary>
    /// Creates a vector term composer utilities zero linear term.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorTerm CreateZeroLinTerm()
    {
        return new LinFloat64VectorTerm(
            0.ToLinBasisVector(),
            0d
        );
    }

    /// <summary>
    /// Creates the zero linear term.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorTerm CreateZeroLinTerm(this int index)
    {
        return new LinFloat64VectorTerm(
            index.ToLinBasisVector(),
            0d
        );
    }

    /// <summary>
    /// Creates the positive linear term.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorTerm CreatePositiveLinTerm(this int index)
    {
        return new LinFloat64VectorTerm(
            index.ToLinBasisVector(),
            1d
        );
    }

    /// <summary>
    /// Creates the negative linear term.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorTerm CreateNegativeLinTerm(this int index)
    {
        return new LinFloat64VectorTerm(
            index.ToLinBasisVector(),
            -1d
        );
    }

    /// <summary>
    /// Creates the linear term.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <param name="scalar">The scalar.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorTerm CreateLinTerm(this int index, double scalar)
    {
        return new LinFloat64VectorTerm(
            index.ToLinBasisVector(),
            scalar
        );
    }


}
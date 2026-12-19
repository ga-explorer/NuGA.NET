using System.Runtime.CompilerServices;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Basis;

/// <summary>
/// Extension and helper methods for basis vector composer values.
/// </summary>
public static class LinBasisVectorComposerUtils
{
    
    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static LinBasisVector CreateZeroBasisVector()
    //{
    //    var basisBlade = 0.ToLinBasisVector();

    //    return new LinBasisVector(basisBlade, IntegerSign.Zero);
    //}

    /// <summary>
    /// Converts the given value to a linear basis vector.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinBasisVector ToLinBasisVector(this int index)
    {
        return LinBasisVector.Positive(index);
    }
    
    /// <summary>
    /// Converts the given value to a linear basis vector.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <param name="sign">The sign.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinBasisVector ToLinBasisVector(this int index, IntegerSign sign)
    {
        return LinBasisVector.Create(index, sign);
    }
    
    /// <summary>
    /// Gets the linear basis vector indices.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<int> GetLinBasisVectorIndices(this int vSpaceDimensions)
    {
        return vSpaceDimensions.GetRange();
    }

    /// <summary>
    /// Gets the linear basis vectors.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<LinBasisVector> GetLinBasisVectors(this int vSpaceDimensions)
    {
        return vSpaceDimensions
            .GetRange()
            .Select(LinBasisVector.Positive);
    }

}
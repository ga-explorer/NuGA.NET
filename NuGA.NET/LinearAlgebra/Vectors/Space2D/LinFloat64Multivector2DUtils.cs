using System.Runtime.CompilerServices;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space2D;

/// <summary>
/// Extension and helper methods for multivector 2-D values.
/// </summary>
public static class LinFloat64Multivector2DUtils
{
    /// <summary>
    /// Computes the vector op.
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector2D VectorOp(this IPair<double> mv1, IPair<double> mv2)
    {
        return LinFloat64Bivector2D.Create(
            mv1.Item1 * mv2.Item2 - mv1.Item2 * mv2.Item1
        );
    }
    
}
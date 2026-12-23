using System.Runtime.CompilerServices;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <summary>
/// Extension and helper methods for multivector 3-D values.
/// </summary>
public static class LinFloat64Multivector3DUtils
{
    





    /// <summary>
    /// Computes the vector op.
    /// </summary>
    /// <param name="mv1">The first multivector.</param>
    /// <param name="mv2">The second multivector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector3D VectorOp(this ITriplet<double> mv1, ITriplet<double> mv2)
    {
        return LinFloat64Bivector3D.Create(
            mv1.Item1 * mv2.Item2 - mv1.Item2 * mv2.Item1,
            mv1.Item1 * mv2.Item3 - mv1.Item3 * mv2.Item1,
            mv1.Item2 * mv2.Item3 - mv1.Item3 * mv2.Item2
        );
    }
    
    
}
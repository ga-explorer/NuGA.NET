using NuGA.NET.Scalars;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Processors;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

/// <summary>
/// Extension methods and helper functions for k-vector operations.
/// </summary>
public static class XGaFloat64KVectorUtils
{
    /// <summary>
    /// Computes the outer (wedge) product of <paramref name="mvList"/> and <paramref name="processor"/>.
    /// </summary>
    /// <param name="mvList">The multivector list.</param>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <returns>The outer (wedge) product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64KVector Op(this IEnumerable<XGaFloat64Vector> mvList, XGaFloat64Processor processor)
    {
        XGaFloat64KVector blade = processor.ScalarOne;

        foreach (var vector in mvList)
        {
            var newBlade = blade.Op(vector);

            if (newBlade.IsZero)
                return processor.ScalarZero;

            blade = newBlade;
        }

        return blade;
    }
    
    /// <summary>
    /// Computes the scalar product (an to blade).
    /// </summary>
    /// <param name="mvList">The multivector list.</param>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <returns>The resulting k-vector.</returns>
    public static XGaFloat64KVector SpanToBlade(this IEnumerable<XGaFloat64Vector> mvList, XGaFloat64Processor processor)
    {
        XGaFloat64KVector blade = processor.ScalarOne;

        foreach (var vector in mvList)
        {
            var vectorNorm = vector.EMagnitude();

            if (vectorNorm.IsNearZero()) continue;

            var newBlade = blade.Op(vector);

            // Dependent vectors are found relative to the magnitudes of the operands
            if (newBlade.EMagnitude() <= Float64Utils.DefaultTolerance * vectorNorm * blade.EMagnitude())
                continue;

            blade = newBlade;
        }

        return blade;
    }

}
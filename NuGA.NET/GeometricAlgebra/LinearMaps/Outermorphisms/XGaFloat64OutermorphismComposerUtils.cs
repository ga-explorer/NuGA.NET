using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;

/// <summary>
/// Extension methods and helper functions for outermorphism composer operations.
/// </summary>
public static class XGaFloat64OutermorphismComposerUtils
{
    /// <summary>
    /// Computes the columns to outermorphism.
    /// </summary>
    /// <param name="vectorMapMatrix">The vector map matrix.</param>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <returns>The resulting linear map outermorphism.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64LinearMapOutermorphism ColumnsToOutermorphism(this Matrix<double> vectorMapMatrix, XGaFloat64Processor processor)
    {
        var linearMap = LinFloat64VectorComposerUtils.ColumnsToLinVectors(vectorMapMatrix).ToLinUnilinearMap();

        return new XGaFloat64LinearMapOutermorphism(processor, linearMap);
    }
}
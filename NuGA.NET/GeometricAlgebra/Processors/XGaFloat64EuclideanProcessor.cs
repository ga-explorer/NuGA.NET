using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Spaces;

namespace NuGA.NET.GeometricAlgebra.Processors;

/// <summary>
/// A processor creating and operating on Euclidean elements.
/// </summary>
public class XGaFloat64EuclideanProcessor :
    XGaFloat64Processor
{
    /// <summary>
    /// Gets the shared singleton instance.
    /// </summary>
    public static XGaFloat64EuclideanProcessor Instance { get; }
        = new XGaFloat64EuclideanProcessor();


    private XGaFloat64EuclideanProcessor()
        : base(0, 0)
    {
    }


    /// <summary>
    /// Creates the space.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The space.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64EuclideanSpace CreateSpace(int vSpaceDimensions)
    {
        return new XGaFloat64EuclideanSpace(vSpaceDimensions);
    }


}
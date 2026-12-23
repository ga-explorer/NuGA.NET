using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Processors;

namespace NuGA.NET.GeometricAlgebra.Spaces;

/// <summary>
/// Represents an Euclidean space.
/// </summary>
public class XGaFloat64EuclideanSpace :
    XGaFloat64Space
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting Euclidean space.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64EuclideanSpace Create(int vSpaceDimensions)
    {
        return new XGaFloat64EuclideanSpace(vSpaceDimensions);
    }


    /// <inheritdoc />
    public override int VSpaceDimensions { get; }

    /// <summary>
    /// Gets the Euclidean processor.
    /// </summary>
    public XGaFloat64EuclideanProcessor EuclideanProcessor 
        => XGaFloat64Processor.Euclidean;

    /// <inheritdoc />
    public override XGaFloat64Processor Processor 
        => XGaFloat64Processor.Euclidean;


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64EuclideanSpace</c> type.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    internal XGaFloat64EuclideanSpace(int vSpaceDimensions)
    {
        if (vSpaceDimensions < 0)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        VSpaceDimensions = vSpaceDimensions;
    }
    
}
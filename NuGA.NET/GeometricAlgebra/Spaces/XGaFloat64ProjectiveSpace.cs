using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Processors;

namespace NuGA.NET.GeometricAlgebra.Spaces;

/// <summary>
/// Represents a projective space.
/// </summary>
public class XGaFloat64ProjectiveSpace :
    XGaFloat64Space
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting projective space.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64ProjectiveSpace Create(int vSpaceDimensions)
    {
        return new XGaFloat64ProjectiveSpace(vSpaceDimensions);
    }


    /// <inheritdoc />
    public override int VSpaceDimensions { get; }

    /// <summary>
    /// Gets the projective processor.
    /// </summary>
    public XGaFloat64ProjectiveProcessor ProjectiveProcessor 
        => XGaFloat64Processor.Projective;

    /// <inheritdoc />
    public override XGaFloat64Processor Processor 
        => XGaFloat64Processor.Projective;


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64ProjectiveSpace</c> type.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    internal XGaFloat64ProjectiveSpace(int vSpaceDimensions)
    {
        if (vSpaceDimensions < 0)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        VSpaceDimensions = vSpaceDimensions;
    }


    /// <summary>
    /// Creates the space.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The space.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64ProjectiveSpace CreateSpace(int vSpaceDimensions)
    {
        return new XGaFloat64ProjectiveSpace(vSpaceDimensions);
    }
}
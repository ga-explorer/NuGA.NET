using NuGA.NET.GeometricAlgebra.Multivectors;

namespace NuGA.NET.GeometricAlgebra.Frames;

/// <summary>
/// Defines the members of a k-vector frame.
/// </summary>
public interface IXGaFloat64KVectorFrame :
    IReadOnlyList<XGaFloat64KVector>,
    IXGaFloat64Element
{
    /// <summary>
    /// Gets the dimension of the smallest base vector space containing all basis vectors used by this object.
    /// </summary>
    int VSpaceDimensions { get; }
}
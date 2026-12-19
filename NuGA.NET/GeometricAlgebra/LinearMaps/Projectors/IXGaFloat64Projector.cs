using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.Multivectors;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Projectors;

/// <summary>
/// Defines the members of a projector.
/// </summary>
public interface IXGaFloat64Projector : 
    IXGaFloat64Outermorphism
{
    /// <summary>
    /// Gets the blade.
    /// </summary>
    XGaFloat64KVector Blade { get; }
}
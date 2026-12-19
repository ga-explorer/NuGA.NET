using NuGA.NET.GeometricAlgebra.LinearMaps.Versors;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Reflectors;

/// <summary>
/// Defines the members of a reflector.
/// </summary>
public interface IXGaFloat64Reflector : 
    IXGaFloat64Versor
{
    /// <summary>
    /// Gets the reflector inverse.
    /// </summary>
    /// <returns>The reflector inverse.</returns>
    IXGaFloat64Reflector GetReflectorInverse();
}
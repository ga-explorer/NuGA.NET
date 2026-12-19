using NuGA.NET.GeometricAlgebra.LinearMaps.Versors;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;

/// <summary>
/// Defines the members of a scaling rotor.
/// </summary>
public interface IXGaFloat64ScalingRotor : 
    IXGaFloat64Versor
{
    /// <summary>
    /// Gets the scaling factor.
    /// </summary>
    /// <returns>The scaling factor.</returns>
    double GetScalingFactor();

    /// <summary>
    /// Gets the scaling rotor inverse.
    /// </summary>
    /// <returns>The scaling rotor inverse.</returns>
    IXGaFloat64ScalingRotor GetScalingRotorInverse();
}
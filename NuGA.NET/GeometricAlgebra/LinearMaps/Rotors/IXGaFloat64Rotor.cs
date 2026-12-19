namespace NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;

/// <summary>
/// Defines the members of a rotor.
/// </summary>
public interface IXGaFloat64Rotor : 
    IXGaFloat64ScalingRotor
{
    /// <summary>
    /// Gets the rotor inverse.
    /// </summary>
    /// <returns>The rotor inverse.</returns>
    IXGaFloat64Rotor GetRotorInverse();
}
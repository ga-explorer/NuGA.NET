namespace NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;

/// <summary>
/// Defines the members of an outermorphism sequence.
/// </summary>
public interface IXGaFloat64OutermorphismSequence
{
    /// <summary>
    /// Gets the leaf outermorphisms.
    /// </summary>
    /// <returns>The leaf outermorphisms.</returns>
    IEnumerable<IXGaFloat64Outermorphism> GetLeafOutermorphisms();
}
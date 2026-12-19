using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.Multivectors;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Versors;

/// <summary>
/// Defines the members of a versor.
/// </summary>
public interface IXGaFloat64Versor : 
    IXGaFloat64Automorphism
{
    /// <summary>
    /// Gets the versor inverse.
    /// </summary>
    /// <returns>The versor inverse.</returns>
    IXGaFloat64Versor GetVersorInverse();

    /// <summary>
    /// Gets the multivector.
    /// </summary>
    /// <returns>The multivector.</returns>
    XGaFloat64Multivector GetMultivector();

    /// <summary>
    /// Gets the multivector reverse.
    /// </summary>
    /// <returns>The multivector reverse.</returns>
    XGaFloat64Multivector GetMultivectorReverse();

    /// <summary>
    /// Gets the multivector inverse.
    /// </summary>
    /// <returns>The multivector inverse.</returns>
    XGaFloat64Multivector GetMultivectorInverse();
}
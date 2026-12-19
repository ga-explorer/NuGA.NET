using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps;

/// <summary>
/// Defines the members of an unilinear map.
/// </summary>
public interface IXGaFloat64UnilinearMap : 
    IXGaFloat64Element
{
    /// <summary>
    /// Gets the adjoint.
    /// </summary>
    /// <returns>The adjoint.</returns>
    IXGaFloat64UnilinearMap GetAdjoint();
    
    /// <summary>
    /// Maps the basis blade.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting multivector.</returns>
    XGaFloat64Multivector MapBasisBlade(IndexSet id);
    
    /// <summary>
    /// Applies this linear map to the given element.
    /// </summary>
    /// <param name="multivector">The multivector.</param>
    /// <returns>The resulting multivector.</returns>
    XGaFloat64Multivector Map(XGaFloat64Multivector multivector);
    
    /// <summary>
    /// Gets the mapped basis blades.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The mapped basis blades.</returns>
    IEnumerable<KeyValuePair<IndexSet, XGaFloat64Multivector>> GetMappedBasisBlades(int vSpaceDimensions);
}
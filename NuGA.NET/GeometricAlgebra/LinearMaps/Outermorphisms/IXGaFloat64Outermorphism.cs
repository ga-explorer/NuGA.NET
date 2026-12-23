using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;

/// <summary>
/// Defines the members of an outermorphism.
/// </summary>
public interface IXGaFloat64Outermorphism : 
    IXGaFloat64UnilinearMap
{
    /// <summary>
    /// Gets the outermorphism adjoint.
    /// </summary>
    /// <returns>The outermorphism adjoint.</returns>
    IXGaFloat64Outermorphism GetOmAdjoint();


    /// <summary>
    /// Computes the image of a basis vector under the outermorphism.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting vector.</returns>
    XGaFloat64Vector OmMapBasisVector(int index);
        
    /// <summary>
    /// Computes the image of a basis bivector under the outermorphism.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The resulting bivector.</returns>
    XGaFloat64Bivector OmMapBasisBivector(int index1, int index2);

    /// <summary>
    /// Computes the image of a basis blade under the outermorphism.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting k-vector.</returns>
    XGaFloat64KVector OmMapBasisBlade(IndexSet id);
        

    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The resulting vector.</returns>
    XGaFloat64Vector OmMap(XGaFloat64Vector vector);

    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="bivector">The bivector.</param>
    /// <returns>The resulting bivector.</returns>
    XGaFloat64Bivector OmMap(XGaFloat64Bivector bivector);
        
    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="kVector">The k-vector.</param>
    /// <returns>The resulting higher k-vector.</returns>
    XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector kVector);

    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="kVector">The k-vector.</param>
    /// <returns>The resulting k-vector.</returns>
    XGaFloat64KVector OmMap(XGaFloat64KVector kVector);

    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="multivector">The multivector.</param>
    /// <returns>The resulting multivector.</returns>
    XGaFloat64Multivector OmMap(XGaFloat64Multivector multivector);

        
    /// <summary>
    /// Gets the outermorphism mapped basis vectors.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The outermorphism mapped basis vectors.</returns>
    IEnumerable<KeyValuePair<IndexSet, XGaFloat64Vector>> GetOmMappedBasisVectors(int vSpaceDimensions);

    //IEnumerable<IndexBivectorStorageRecord> GetOmMappedBasisBivectors();

    //IEnumerable<IndexKVectorStorageRecord> GetOmMappedBasisKVectors(uint grade);


    /// <summary>
    /// Gets the vector map part of this element.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The vector map part.</returns>
    LinFloat64UnilinearMap GetVectorMapPart(int vSpaceDimensions);
}
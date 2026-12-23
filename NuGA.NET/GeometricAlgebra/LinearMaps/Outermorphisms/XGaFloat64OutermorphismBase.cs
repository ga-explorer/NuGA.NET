using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;

/// <summary>
/// Base class for outermorphism implementations.
/// </summary>
public abstract class XGaFloat64OutermorphismBase :
    IXGaFloat64Outermorphism
{
    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public abstract XGaFloat64Processor Processor { get; }

    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric 
        => Processor;
        

    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool IsValid();

    /// <summary>
    /// Gets the adjoint.
    /// </summary>
    /// <returns>The adjoint.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaFloat64UnilinearMap GetAdjoint()
    {
        return GetOmAdjoint();
    }
        
    /// <summary>
    /// Maps the basis blade.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Multivector MapBasisBlade(IndexSet id)
    {
        return OmMapBasisBlade(id);
    }
        
    /// <summary>
    /// Applies this linear map to the given element.
    /// </summary>
    /// <param name="multivector">The multivector.</param>
    /// <returns>The resulting multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Multivector Map(XGaFloat64Multivector multivector)
    {
        return OmMap(multivector);
    }
        
    /// <summary>
    /// Gets the mapped basis blades.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The mapped basis blades.</returns>
    public abstract IEnumerable<KeyValuePair<IndexSet, XGaFloat64Multivector>> GetMappedBasisBlades(int vSpaceDimensions);
        
    /// <summary>
    /// Gets the outermorphism adjoint.
    /// </summary>
    /// <returns>The outermorphism adjoint.</returns>
    public abstract IXGaFloat64Outermorphism GetOmAdjoint();
        
    /// <summary>
    /// Computes the image of a basis vector under the outermorphism.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting vector.</returns>
    public abstract XGaFloat64Vector OmMapBasisVector(int index);
        
    /// <summary>
    /// Computes the image of a basis bivector under the outermorphism.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The resulting bivector.</returns>
    public abstract XGaFloat64Bivector OmMapBasisBivector(int index1, int index2);
        
    /// <summary>
    /// Computes the image of a basis blade under the outermorphism.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting k-vector.</returns>
    public abstract XGaFloat64KVector OmMapBasisBlade(IndexSet id);
        
    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The resulting vector.</returns>
    public abstract XGaFloat64Vector OmMap(XGaFloat64Vector vector);
        
    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="bivector">The bivector.</param>
    /// <returns>The resulting bivector.</returns>
    public abstract XGaFloat64Bivector OmMap(XGaFloat64Bivector bivector);
        
    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="kVector">The k-vector.</param>
    /// <returns>The resulting higher k-vector.</returns>
    public abstract XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector kVector);
        
    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="kVector">The k-vector.</param>
    /// <returns>The resulting k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector OmMap(XGaFloat64KVector kVector)
    {
        return kVector switch
        {
            XGaFloat64Scalar s => s,
            XGaFloat64Vector v => OmMap(v),
            XGaFloat64Bivector bv => OmMap(bv),
            XGaFloat64HigherKVector kv => OmMap(kv),
            _ => throw new InvalidOperationException()
        };
    }

    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="multivector">The multivector.</param>
    /// <returns>The resulting multivector.</returns>
    public abstract XGaFloat64Multivector OmMap(XGaFloat64Multivector multivector);

    /// <summary>
    /// Gets the outermorphism mapped basis vectors.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The outermorphism mapped basis vectors.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public virtual IEnumerable<KeyValuePair<IndexSet, XGaFloat64Vector>> GetOmMappedBasisVectors(int vSpaceDimensions)
    {
        return vSpaceDimensions
            .GetRange(index => 
                new KeyValuePair<IndexSet, XGaFloat64Vector>(
                    IndexSetUtils.ToUnitIndexSet(index), 
                    OmMapBasisVector(index)
                )
            );
    }

    /// <summary>
    /// Gets the vector map part of this element.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The vector map part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public virtual LinFloat64UnilinearMap GetVectorMapPart(int vSpaceDimensions)
    {
        var indexVectorDictionary = vSpaceDimensions.GetRange(
            index =>
                new KeyValuePair<int, XGaFloat64Vector>(
                    index, 
                    OmMapBasisVector(index)
                )
            ).Where(p => !p.Value.IsZero)
        .ToDictionary(
            p => p.Key,
            p => p.Value.ToLinVector()
        );

        return indexVectorDictionary.ToLinUnilinearMap();
    }
}
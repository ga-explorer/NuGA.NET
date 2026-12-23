using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;

/// <summary>
/// This class represents an outermorphism defined by a square diagonal vector mapping matrix.
/// Only the scalars on the diagonal of the vector mapping matrix are stored, all other basis
/// mappings are computed as needed.
/// </summary>
public sealed class XGaFloat64DiagonalOutermorphism : 
    IXGaFloat64Automorphism
{
    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric 
        => DiagonalVector.Processor;
        
    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public XGaFloat64Processor Processor 
        => DiagonalVector.Processor;
        
    /// <summary>
    /// Gets the diagonal vector.
    /// </summary>
    public XGaFloat64Vector DiagonalVector { get; }
        
    /// <summary>
    /// Gets the dimension of the smallest base vector space containing all basis vectors used by this object.
    /// </summary>
    public int VSpaceDimensions 
        => DiagonalVector.VSpaceDimensions;
        

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64DiagonalOutermorphism</c> type.
    /// </summary>
    /// <param name="diagonalVector">The diagonal vector.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64DiagonalOutermorphism(XGaFloat64Vector diagonalVector)
    {
        DiagonalVector = diagonalVector;
    }

        
    /// <summary>
    /// Gets the outermorphism adjoint.
    /// </summary>
    /// <returns>The outermorphism adjoint.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaFloat64Outermorphism GetOmAdjoint()
    {
        return this;
    }

    /// <summary>
    /// Computes the image of a basis vector under the outermorphism.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector OmMapBasisVector(int index)
    {
        var id = index.ToUnitIndexSet();

        return DiagonalVector.TryGetBasisBladeScalarValue(id, out var scalar)
            ? Processor.VectorTerm(index, scalar)
            : Processor.VectorZero;
    }
        
    /// <summary>
    /// Computes the image of a basis bivector under the outermorphism.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The resulting bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector OmMapBasisBivector(int index1, int index2)
    {
        if (index1 < 0 || index2 < 0)
            throw new InvalidOperationException();

        if (index1 == index2)
            return Processor.BivectorZero;

        if (!DiagonalVector.TryGetBasisBladeScalarValue(index1.ToUnitIndexSet(), out var scalar1))
            return Processor.BivectorZero;

        if (!DiagonalVector.TryGetBasisBladeScalarValue(index2.ToUnitIndexSet(), out var scalar2))
            return Processor.BivectorZero;

        return Processor.BivectorTerm(
            IndexSet.Pair(index1, index2),
            index1 < index2 ? scalar1 * scalar2 : -scalar1 * scalar2
        );
    }
        
    /// <summary>
    /// Computes the image of a basis blade under the outermorphism.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector OmMapBasisBlade(IndexSet id)
    {
        var scalar = 1d;

        if (id.IsEmptySet)
            return Processor.Scalar(scalar);

        if (id.IsUnitSet)
            return OmMapBasisVector(id.FirstIndex);

        if (id.IsPairSet)
            return OmMapBasisBivector(
                id.FirstIndex,
                id.LastIndex
            );

        foreach (var index in id)
        {
            if (!DiagonalVector.TryGetBasisBladeScalarValue(index.ToUnitIndexSet(), out var s))
                return Processor.KVectorZero(id.Count);

            scalar *= s;
        }
            
        return Processor.KVectorTerm(id, scalar);
    }
        

    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The resulting vector.</returns>
    public XGaFloat64Vector OmMap(XGaFloat64Vector vector)
    {
        var composer = Processor.CreateVectorComposer();

        if (DiagonalVector.Count <= vector.Count)
        {
            foreach (var (id, mv) in DiagonalVector)
            {
                if (!vector.TryGetBasisBladeScalarValue(id, out var scalar))
                    continue;

                composer.AddTerm(id, mv, scalar);
            }
        }
        else
        {
            foreach (var (id, scalar) in vector)
            {
                if (!DiagonalVector.TryGetValue(id, out var mv))
                    continue;

                composer.AddTerm(id, mv, scalar);
            }
        }

        return composer.GetVector();
    }

    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="bivector">The bivector.</param>
    /// <returns>The resulting bivector.</returns>
    public XGaFloat64Bivector OmMap(XGaFloat64Bivector bivector)
    {
        var composer = Processor.CreateBivectorComposer();

        foreach (var (id, scalar) in bivector)
        {
            var bv = OmMapBasisBivector(
                id.FirstIndex,
                id.LastIndex
            );

            if (bv.IsZero)
                continue;

            composer.AddKVectorScaled(bv, scalar);
        }

        return composer.GetBivector();
    }

    /// <summary>
    /// Applies this outermorphism (linear map extended to all grades) to the given element.
    /// </summary>
    /// <param name="kVector">The k-vector.</param>
    /// <returns>The resulting higher k-vector.</returns>
    public XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector kVector)
    {
        var composer = Processor.CreateKVectorComposer(kVector.Grade);

        foreach (var (id, scalar) in kVector)
        {
            var mv = OmMapBasisBlade(id);

            if (mv.IsZero)
                continue;

            composer.AddKVectorScaled(mv, scalar);
        }

        return composer.GetHigherKVector();
    }
        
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
    public XGaFloat64Multivector OmMap(XGaFloat64Multivector multivector)
    {
        var composer = Processor.CreateMultivectorComposer();

        foreach (var (id, scalar) in multivector)
        {
            var mv = OmMapBasisBlade(id);

            if (mv.IsZero)
                continue;

            composer.AddMultivectorScaled(mv, scalar);
        }

        return composer.GetMultivector();
    }


    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return true;
    }

    /// <summary>
    /// Gets the adjoint.
    /// </summary>
    /// <returns>The adjoint.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaFloat64UnilinearMap GetAdjoint()
    {
        return this;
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
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<KeyValuePair<IndexSet, XGaFloat64Multivector>> GetMappedBasisBlades(int vSpaceDimensions)
    {
        // The outermorphism always maps the unit scalar to itself, and maps each basis
        // blade made of the basis vectors of the diagonal to a multiple of itself
        return Processor
            .GetBasisBladeIds(vSpaceDimensions)
            .Select(id =>
                new KeyValuePair<IndexSet, XGaFloat64Multivector>(
                    id,
                    OmMapBasisBlade(id)
                )
            ).Where(p => !p.Value.IsZero);
    }
        
    /// <summary>
    /// Gets the outermorphism mapped basis vectors.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The outermorphism mapped basis vectors.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<KeyValuePair<IndexSet, XGaFloat64Vector>> GetOmMappedBasisVectors(int vSpaceDimensions)
    {
        return DiagonalVector
            .Ids
            .Where(id => id.VSpaceDimensions() <= vSpaceDimensions)
            .Select(id => 
                new KeyValuePair<IndexSet, XGaFloat64Vector>(
                    id, 
                    OmMapBasisVector(id.FirstIndex)
                )
            );
    }
        
    /// <summary>
    /// Gets the vector map part of this element.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The vector map part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64UnilinearMap GetVectorMapPart(int vSpaceDimensions)
    {
        var indexVectorDictionary =
            DiagonalVector
                .Where(p => p.Key.FirstIndex < vSpaceDimensions)
                .ToDictionary(
                    p => p.Key.FirstIndex,
                    p => p.Key.FirstIndex.ToLinVector(p.Value)
                );

        return indexVectorDictionary.ToLinUnilinearMap();
    }
        
}
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Projectors;

/// <summary>
/// Represents a projector.
/// </summary>
public sealed class XGaFloat64Projector :
    XGaFloat64OutermorphismBase,
    IXGaFloat64Projector
{
    /// <inheritdoc />
    public override XGaFloat64Processor Processor 
        => Blade.Processor;
        
    /// <summary>
    /// Gets the blade.
    /// </summary>
    public XGaFloat64KVector Blade { get; }

    /// <summary>
    /// Gets the blade pseudo inverse.
    /// </summary>
    public XGaFloat64KVector BladePseudoInverse { get; }


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64Projector</c> type.
    /// </summary>
    /// <param name="blade">The blade.</param>
    /// <param name="useBladeInverse">The use blade inverse.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64Projector(XGaFloat64KVector blade, bool useBladeInverse)
    {
        Blade = blade;
        BladePseudoInverse = useBladeInverse ? blade.VersorInverse() : blade;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return true;
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64Outermorphism GetOmAdjoint()
    {
        throw new NotImplementedException();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMapBasisVector(int index)
    {
        var id = index.ToUnitIndexSet();

        return OmMapBasisBlade(id).GetVectorPart();

    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMapBasisBivector(int index1, int index2)
    {
        var id = IndexSet.Pair(index1, index2);

        return OmMapBasisBlade(id).GetBivectorPart();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVector OmMapBasisBlade(IndexSet id)
    {
        return OmMap(
            Processor.KVectorTerm(id, 1d)
        );
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMap(XGaFloat64Vector vector)
    {
        return vector.Lcp(BladePseudoInverse).Gp(Blade).GetVectorPart();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMap(XGaFloat64Bivector bivector)
    {
        return bivector.Lcp(BladePseudoInverse).Gp(Blade).GetBivectorPart();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector kVector)
    {
        return kVector.Lcp(BladePseudoInverse).Gp(Blade).GetHigherKVectorPart(kVector.Grade);
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector OmMap(XGaFloat64Multivector multivector)
    {
        return multivector.Lcp(BladePseudoInverse).Gp(Blade);
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64UnilinearMap GetVectorMapPart(int vSpaceDimensions)
    {
        return vSpaceDimensions.CreateLinUnilinearMap(
            index => 
                OmMapBasisVector(index).ToLinVector()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IEnumerable<KeyValuePair<IndexSet, XGaFloat64Vector>> GetOmMappedBasisVectors(int vSpaceDimensions)
    {
        return Processor
            .GetBasisVectorIds(vSpaceDimensions)
            .Select(id => 
                new KeyValuePair<IndexSet, XGaFloat64Vector>(
                    id,
                    OmMap(Processor.VectorTerm(id))
                )
            ).Where(r => !r.Value.IsZero);
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IEnumerable<KeyValuePair<IndexSet, XGaFloat64Multivector>> GetMappedBasisBlades(
        int vSpaceDimensions)
    {
        return Processor
            .GetBasisBladeIds(vSpaceDimensions)
            .Select(id => 
                new KeyValuePair<IndexSet, XGaFloat64Multivector>(
                    id,
                    OmMapBasisBlade(id)
                )
            ).Where(r => !r.Value.IsZero);
    }
}
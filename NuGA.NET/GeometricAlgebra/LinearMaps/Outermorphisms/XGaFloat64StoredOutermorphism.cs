using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;

/// <summary>
/// Represents a stored outermorphism.
/// </summary>
public sealed class XGaFloat64StoredOutermorphism :
    XGaFloat64OutermorphismBase
{
    private readonly IReadOnlyDictionary<IndexSet, XGaFloat64KVector> _basisMapDictionary;

    /// <inheritdoc />
    public override XGaFloat64Processor Processor { get; }


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64StoredOutermorphism</c> type.
    /// </summary>
    /// <param name="basisMapDictionary">The basis map dictionary.</param>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64StoredOutermorphism(IReadOnlyDictionary<IndexSet, XGaFloat64KVector> basisMapDictionary, XGaFloat64Processor processor)
    {
        _basisMapDictionary = basisMapDictionary;
        Processor = processor;
    }

    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return _basisMapDictionary.Values.All(
            d => d.IsValid()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IEnumerable<KeyValuePair<IndexSet, XGaFloat64Multivector>> GetMappedBasisBlades(int vSpaceDimensions)
    {
        return _basisMapDictionary
            .Where(p => 
                p.Key.VSpaceDimensions() <= vSpaceDimensions
            ).Select(p => 
                new KeyValuePair<IndexSet, XGaFloat64Multivector>(p.Key, p.Value)
            );
    }

    /// <inheritdoc />
    public override IXGaFloat64Outermorphism GetOmAdjoint()
    {
        throw new NotImplementedException();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMapBasisVector(int index)
    {
        var id = index.ToUnitIndexSet();

        return _basisMapDictionary.TryGetValue(id, out var kVector)
            ? kVector.GetVectorPart()
            : Processor.VectorZero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMapBasisBivector(int index1, int index2)
    {
        if (index1 == index2) return Processor.BivectorZero;

        if (!_basisMapDictionary.TryGetValue(IndexSet.Pair(index1, index2), out var kVector))
            return Processor.BivectorZero;

        // The stored map is that of the basis 2-blade with increasing indices
        return index1 < index2
            ? kVector.GetBivectorPart()
            : kVector.GetBivectorPart().Negative();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVector OmMapBasisBlade(IndexSet id)
    {
        return _basisMapDictionary.TryGetValue(id, out var kVector)
            ? kVector
            : Processor.KVectorZero(id.Grade());
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMap(XGaFloat64Vector vector)
    {
        var composer = Processor.CreateVectorComposer();

        foreach (var (id, scalar) in vector)
            composer.AddKVectorScaled(OmMapBasisBlade(id), scalar);

        return composer.GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMap(XGaFloat64Bivector bivector)
    {
        var composer = Processor.CreateBivectorComposer();

        foreach (var (id, scalar) in bivector)
            composer.AddKVectorScaled(OmMapBasisBlade(id), scalar);

        return composer.GetBivector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector kVector)
    {
        var composer = Processor.CreateKVectorComposer(kVector.Grade);

        foreach (var (id, scalar) in kVector)
            composer.AddKVectorScaled(OmMapBasisBlade(id), scalar);

        return composer.GetHigherKVector();
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector OmMap(XGaFloat64Multivector multivector)
    {
        var composer = Processor.CreateMultivectorComposer();

        foreach (var (id, scalar) in multivector)
            composer.AddMultivectorScaled(OmMapBasisBlade(id), scalar);

        return composer.GetMultivector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IEnumerable<KeyValuePair<IndexSet, XGaFloat64Vector>> GetOmMappedBasisVectors(int vSpaceDimensions)
    {
        return vSpaceDimensions.GetRange(index =>
            new KeyValuePair<int, XGaFloat64Vector>(
                index, 
                OmMapBasisVector(index)
            )
        ).Where(p => !p.Value.IsZero)
        .Select(p => 
            new KeyValuePair<IndexSet, XGaFloat64Vector>(
                p.Key.ToUnitIndexSet(),
                p.Value
            )
        );
    }
    
}
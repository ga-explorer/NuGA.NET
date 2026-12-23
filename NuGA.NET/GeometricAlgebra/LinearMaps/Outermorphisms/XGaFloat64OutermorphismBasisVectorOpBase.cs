using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;

/// <summary>
/// Base class for outermorphism basis vector op implementations.
/// </summary>
public abstract class XGaFloat64OutermorphismBasisVectorOpBase
    : XGaFloat64OutermorphismBase
{
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IEnumerable<KeyValuePair<IndexSet, XGaFloat64Multivector>> GetMappedBasisBlades(int vSpaceDimensions)
    {
        return Processor
            .GetBasisBladeIds(vSpaceDimensions)
            .Select(id => 
                new KeyValuePair<IndexSet, XGaFloat64Multivector>(
                    id, 
                    OmMapBasisBlade(id)
                )
            );
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMapBasisBivector(int index1, int index2)
    {
        if (index1 == index2) return Processor.BivectorZero;

        var v1 = OmMapBasisVector(index1);
        if (v1.IsZero) return Processor.BivectorZero;

        var v2 = OmMapBasisVector(index2);

        return v1.Op(v2);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVector OmMapBasisBlade(IndexSet id)
    {
        if (id.IsEmptySet)
            return Processor.ScalarOne;

        return id.IsBasisVector() 
            ? OmMapBasisVector(id.FirstIndex)
            : id.Select(OmMapBasisVector).Op(Processor);
    }

    /// <summary>
    /// Maps a basis vector, computing the result only once for each index.
    /// </summary>
    private XGaFloat64Vector GetMappedVector(Dictionary<int, XGaFloat64Vector> mappedVectors, int index)
    {
        if (mappedVectors.TryGetValue(index, out var vector))
            return vector;

        vector = OmMapBasisVector(index);
        mappedVectors.Add(index, vector);

        return vector;
    }

    /// <summary>
    /// Maps a basis blade, reusing the mapped blades of its leading indices, which are
    /// shared by many of the terms of a multivector.
    /// </summary>
    private XGaFloat64KVector GetMappedBlade(Dictionary<IndexSet, XGaFloat64KVector> mappedBlades, IndexSet id)
    {
        if (id.IsEmptySet)
            return Processor.ScalarOne;

        if (mappedBlades.TryGetValue(id, out var blade))
            return blade;

        if (id.IsUnitSet)
            blade = OmMapBasisVector(id.FirstIndex);
        else
        {
            var lastIndex = id.LastIndex;
            var leadingBlade = GetMappedBlade(mappedBlades, id.Remove(lastIndex));

            blade = leadingBlade.IsZero
                ? Processor.KVectorZero(id.Count)
                : leadingBlade.Op(GetMappedBlade(mappedBlades, lastIndex.ToUnitIndexSet()));
        }

        mappedBlades.Add(id, blade);

        return blade;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMap(XGaFloat64Vector vector)
    {
        var composer = Processor.CreateVectorComposer();

        foreach (var (id, scalar) in vector.IdScalarPairs)
            composer.AddKVectorScaled(
                OmMapBasisVector(id.FirstIndex),
                scalar
            );
            
        return composer.GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMap(XGaFloat64Bivector bivector)
    {
        var composer = Processor.CreateBivectorComposer();

        // Group the terms by their first basis vector, using
        //    B = sum_i e_i ^ (sum_j b_ij e_j)
        // so that only one outer product is needed for each group, and each basis
        // vector is mapped once
        var mappedVectors = new Dictionary<int, XGaFloat64Vector>();

        foreach (var group in bivector.IdScalarPairs.GroupBy(p => p.Key.FirstIndex))
        {
            var vector1 = GetMappedVector(mappedVectors, group.Key);
            if (vector1.IsZero) continue;

            var vectorComposer = Processor.CreateVectorComposer();

            foreach (var (id, scalar) in group)
                vectorComposer.AddKVectorScaled(
                    GetMappedVector(mappedVectors, id.LastIndex),
                    scalar
                );

            composer.AddKVector(
                vector1.Op(vectorComposer.GetVector())
            );
        }

        return composer.GetBivector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector kVector)
    {
        var composer = Processor.CreateKVectorComposer(kVector.Grade);
        var mappedBlades = IndexSetUtils.CreateIndexSetDictionary<XGaFloat64KVector>();

        foreach (var (id, scalar) in kVector.IdScalarPairs)
            composer.AddKVectorScaled(
                GetMappedBlade(mappedBlades, id),
                scalar
            );

        return composer.GetHigherKVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector OmMap(XGaFloat64Multivector multivector)
    {
        var composer = Processor.CreateMultivectorComposer();
        var mappedBlades = IndexSetUtils.CreateIndexSetDictionary<XGaFloat64KVector>();

        foreach (var (id, scalar) in multivector.IdScalarPairs)
            composer.AddMultivectorScaled(
                GetMappedBlade(mappedBlades, id),
                scalar
            );

        return composer.GetMultivector();
    }
    
}
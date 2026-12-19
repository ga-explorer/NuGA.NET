using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;

/// <summary>
/// Represents a linear map outermorphism.
/// </summary>
public sealed class XGaFloat64LinearMapOutermorphism 
    : XGaFloat64OutermorphismBasisVectorOpBase
{
    /// <inheritdoc />
    public override XGaFloat64Processor Processor { get; }
        
    /// <summary>
    /// Gets the linear map.
    /// </summary>
    public LinFloat64UnilinearMap LinearMap { get; }


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64LinearMapOutermorphism</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="linearMap">The linear map.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64LinearMapOutermorphism(XGaFloat64Processor metric, LinFloat64UnilinearMap linearMap)
    {
        Processor = metric;
        LinearMap = linearMap;
    }

        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return LinearMap.IsValid();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64Outermorphism GetOmAdjoint()
    {
        return new XGaFloat64LinearMapOutermorphism(
            Processor, 
            LinearMap.GetAdjoint()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMapBasisVector(int index)
    {
        return LinearMap.MapBasisVector(index).ToXGaVector(Processor);
    }
        
    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public override XGaFloat64Bivector OmMapBasisBivector(int index1, int index2)
    //{
    //    if (index1 < 0 || index1 > index2)
    //        throw new InvalidOperationException();

    //    return OmMapBasisVector(index1).Op(OmMapBasisVector(index2));
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public override XGaFloat64KVector OmMapBasisBlade(IndexSet id)
    //{
    //    if (id.IsEmptySet)
    //        return Processor.ScalarOne;

    //    return id.IsUnitSet 
    //        ? OmMapBasisVector(id.FirstIndex)
    //        : id.Select(OmMapBasisVector).Op(Processor);
    //}
        

    //public override XGaFloat64Vector OmMap(XGaFloat64Vector vector)
    //{
    //    var composer = Processor.CreateVectorComposer();

    //    foreach (var (id, scalar) in vector.IdScalarPairs)
    //        composer.AddKVectorScaled(
    //            OmMapBasisVector(id.FirstIndex),
    //            scalar
    //        );
            
    //    return composer.GetVector();
    //}

    //public override XGaFloat64Bivector OmMap(XGaFloat64Bivector bivector)
    //{
    //    var composer = Processor.CreateBivectorComposer();

    //    foreach (var (id, scalar) in bivector.IdScalarPairs)
    //        composer.AddKVectorScaled(
    //            OmMapBasisBivector(id.FirstIndex, id.LastIndex),
    //            scalar
    //        );
            
    //    return composer.GetBivector();
    //}
        
    //public override XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector kVector)
    //{
    //    var composer = Processor.CreateKVectorComposer(kVector.Grade);

    //    foreach (var (id, scalar) in kVector.IdScalarPairs)
    //        composer.AddKVectorScaled(
    //            OmMapBasisBlade(id),
    //            scalar
    //        );
            
    //    return composer.GetHigherKVector();
    //}
        
    //public override XGaFloat64Multivector OmMap(XGaFloat64Multivector multivector)
    //{
    //    var composer = Processor.CreateMultivectorComposer();

    //    foreach (var (id, scalar) in multivector.IdScalarPairs)
    //        composer.AddMultivectorScaled(
    //            OmMapBasisBlade(id),
    //            scalar
    //        );
            
    //    return composer.GetMultivector();
    //}

        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64UnilinearMap GetVectorMapPart(int vSpaceDimensions)
    {
        return LinearMap.GetSubMap(vSpaceDimensions);
    }

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public override IEnumerable<KeyValuePair<IndexSet, XGaFloat64Vector>> GetOmMappedBasisVectors(int vSpaceDimensions)
    //{
    //    return LinearMap
    //        .GetMappedBasisVectors(vSpaceDimensions)
    //        .Select(r => 
    //            new KeyValuePair<IndexSet, XGaFloat64Vector>(
    //                r.Key.ToUnitIndexSet(), 
    //                r.Value.ToXGaVector(Processor)
    //            )
    //        );
    //}

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public override IEnumerable<KeyValuePair<IndexSet, XGaFloat64Multivector>> GetMappedBasisBlades(int vSpaceDimensions)
    //{
    //    return Processor
    //        .GetBasisBladeIds(vSpaceDimensions)
    //        .Select(id => 
    //            new KeyValuePair<IndexSet, XGaFloat64Multivector>(
    //                id, 
    //                OmMapBasisBlade(id)
    //            )
    //        );
    //}
}
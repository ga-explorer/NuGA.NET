using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;

/// <summary>
/// See Projective Geometric Algebra as a Sub-algebra of Conformal Geometric algebra
/// https://link.springer.com/article/10.1007/s00006-021-01118-7
/// </summary>
public sealed class XGaFloat64MusicalAutomorphism :
    XGaFloat64OutermorphismBasisVectorOpBase
{
    /// <summary>
    /// Gets the shared singleton instance.
    /// </summary>
    public static XGaFloat64MusicalAutomorphism Instance { get; }
        = new XGaFloat64MusicalAutomorphism();


    /// <summary>
    /// Gets the conformal processor.
    /// </summary>
    public XGaFloat64ConformalProcessor ConformalProcessor 
        => XGaFloat64ConformalProcessor.Instance;

    /// <inheritdoc />
    public override XGaFloat64Processor Processor 
        => ConformalProcessor;


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private XGaFloat64MusicalAutomorphism()
    {
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return true;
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
        return index switch
        {
            < 0 => throw new ArgumentOutOfRangeException(nameof(index)),
            0 => ConformalProcessor.Vector(-1.25, 0.75),
            1 => ConformalProcessor.Vector(-0.75, 1.25),
            _ => ConformalProcessor.VectorTerm(index)
        };
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64UnilinearMap GetVectorMapPart(int vSpaceDimensions)
    {
        return vSpaceDimensions.RangeToDictionary(
            index => OmMapBasisVector(index).ToLinVector()
        ).ToLinUnilinearMap();
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IEnumerable<KeyValuePair<IndexSet, XGaFloat64Vector>> GetOmMappedBasisVectors(int vSpaceDimensions)
    {
        return vSpaceDimensions
            .GetRange(index => 
                new KeyValuePair<IndexSet, XGaFloat64Vector>(
                    index.ToUnitIndexSet(), 
                    OmMapBasisVector(index)
                )
            );
    }

}
using System.Collections;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;

/// <summary>
/// Represents an outermorphism sequence.
/// </summary>
public class XGaFloat64OutermorphismSequence :
    XGaFloat64OutermorphismBase,
    IXGaFloat64OutermorphismSequence,
    IReadOnlyList<IXGaFloat64Outermorphism>
{
    /// <summary>
    /// Creates the identity.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <returns>The identity.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64OutermorphismSequence CreateIdentity(XGaFloat64Processor metric)
    {
        return new XGaFloat64OutermorphismSequence(metric);
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="outermorphismsList">The outermorphisms list.</param>
    /// <returns>The resulting outermorphism sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64OutermorphismSequence Create(XGaFloat64Processor metric, params IXGaFloat64Outermorphism[] outermorphismsList)
    {
        return new XGaFloat64OutermorphismSequence(metric, outermorphismsList);
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="outermorphismsList">The outermorphisms list.</param>
    /// <returns>The resulting outermorphism sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64OutermorphismSequence Create(XGaFloat64Processor metric, IEnumerable<IXGaFloat64Outermorphism> outermorphismsList)
    {
        return new XGaFloat64OutermorphismSequence(metric, outermorphismsList);
    }
        
        
    private readonly List<IXGaFloat64Outermorphism> _outermorphismList;

    /// <inheritdoc />
    public override XGaFloat64Processor Processor { get; }
        
    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count 
        => _outermorphismList.Count;

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    public IXGaFloat64Outermorphism this[int index] 
        => _outermorphismList[index];
        

    private XGaFloat64OutermorphismSequence(XGaFloat64Processor metric)
    {
        _outermorphismList = [];

        Processor = metric;
    }

    private XGaFloat64OutermorphismSequence(XGaFloat64Processor metric, IEnumerable<IXGaFloat64Outermorphism> versorsList)
    {
        _outermorphismList = new List<IXGaFloat64Outermorphism>(versorsList);
            
        Processor = metric;
    }


    /// <summary>
    /// Gets the outermorphism.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The outermorphism.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaFloat64Outermorphism GetOutermorphism(int index)
    {
        return _outermorphismList[index];
    }

    /// <summary>
    /// Appends the outermorphism.
    /// </summary>
    /// <param name="om">The outermorphism.</param>
    /// <returns>The resulting outermorphism sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64OutermorphismSequence AppendOutermorphism(IXGaFloat64Outermorphism om)
    {
        _outermorphismList.Add(om);

        return this;
    }

    /// <summary>
    /// Prepends the outermorphism.
    /// </summary>
    /// <param name="om">The outermorphism.</param>
    /// <returns>The resulting outermorphism sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64OutermorphismSequence PrependOutermorphism(IXGaFloat64Outermorphism om)
    {
        _outermorphismList.Insert(0, om);

        return this;
    }

    /// <summary>
    /// Inserts the outermorphism.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <param name="om">The outermorphism.</param>
    /// <returns>The resulting outermorphism sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64OutermorphismSequence InsertOutermorphism(int index, IXGaFloat64Outermorphism om)
    {
        _outermorphismList.Insert(index, om);

        return this;
    }

    /// <summary>
    /// Gets the sub sequence.
    /// </summary>
    /// <param name="startIndex">The start index.</param>
    /// <param name="count">The number of items.</param>
    /// <returns>The sub sequence.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64OutermorphismSequence GetSubSequence(int startIndex, int count)
    {
        return new XGaFloat64OutermorphismSequence(
            Processor,
            _outermorphismList.Skip(startIndex).Take(count)
        );
    }

    /// <summary>
    /// Gets the outermorphisms.
    /// </summary>
    /// <returns>The outermorphisms.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<IXGaFloat64Outermorphism> GetOutermorphisms()
    {
        return _outermorphismList;
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return _outermorphismList.All(om => om.IsValid());
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64Outermorphism GetOmAdjoint()
    {
        return new XGaFloat64OutermorphismSequence(
            Processor,
            _outermorphismList.Select(om => om.GetOmAdjoint()).Reverse()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMapBasisVector(int index)
    {
        if (_outermorphismList.Count == 0)
            return Processor.VectorTerm(index);

        var kVector = _outermorphismList[0].OmMapBasisVector(index);

        return _outermorphismList
            .Skip(1)
            .Aggregate(
                kVector,
                (v, om) => om.OmMap(v)
            );

        //return _outermorphismsList.OmMapBasisVector(index);
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMapBasisBivector(int index1, int index2)
    {
        var v1 = OmMapBasisVector(index1);
        var v2 = OmMapBasisVector(index2);

        return v1.Op(v2);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVector OmMapBasisBlade(IndexSet id)
    {
        if (_outermorphismList.Count == 0)
            return Processor.KVectorTerm(id);

        var kVector = _outermorphismList[0].OmMapBasisBlade(id);

        return _outermorphismList
            .Skip(1)
            .Aggregate(
                kVector,
                (v, om) => om.OmMap(v)
            );

        //return _outermorphismsList.OmMapBasisBlade(id);
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMap(XGaFloat64Vector vector)
    {
        return _outermorphismList.OmMap(vector);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMap(XGaFloat64Bivector bivector)
    {
        return _outermorphismList.OmMap(bivector);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector kVector)
    {
        return _outermorphismList.OmMap(kVector).GetHigherKVectorPart(kVector.Grade);
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector OmMap(XGaFloat64Multivector multivector)
    {
        return _outermorphismList.OmMap(multivector);
    }
        
    /// <inheritdoc />
    public override IEnumerable<KeyValuePair<IndexSet, XGaFloat64Vector>> GetOmMappedBasisVectors(
        int vSpaceDimensions)
    {
        if (_outermorphismList.Count == 0)
            return Enumerable
                .Range(0, vSpaceDimensions)
                .Select(index =>
                    new KeyValuePair<IndexSet, XGaFloat64Vector>(
                        index.ToUnitIndexSet(),
                        Processor.VectorTerm(index)
                    )
                );

        var om1 = _outermorphismList[0];
        var omList = _outermorphismList.Skip(1);

        return om1
            .GetOmMappedBasisVectors(vSpaceDimensions)
            .Select(r => 
                new KeyValuePair<IndexSet, XGaFloat64Vector>(
                    r.Key,
                    omList.OmMap(r.Value)
                )
            ).Where(r => !r.Value.IsZero);
    }
        
    /// <inheritdoc />
    public override IEnumerable<KeyValuePair<IndexSet, XGaFloat64Multivector>> GetMappedBasisBlades(
        int vSpaceDimensions)
    {
        if (_outermorphismList.Count == 0)
            return Processor
                .GetBasisBladeIds(vSpaceDimensions)
                .Select(id =>
                    new KeyValuePair<IndexSet, XGaFloat64Multivector>(
                        id,
                        Processor.KVectorTerm(id)
                    )
                );

        var om1 = _outermorphismList[0];
        var omList = _outermorphismList.Skip(1);

        return om1
            .GetMappedBasisBlades(vSpaceDimensions)
            .Select(r => 
                new KeyValuePair<IndexSet, XGaFloat64Multivector>(
                    r.Key, 
                    omList.OmMap(r.Value)
                )
            ).Where(r => !r.Value.IsZero);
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

    /// <summary>
    /// Gets the leaf outermorphisms.
    /// </summary>
    /// <returns>The leaf outermorphisms.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<IXGaFloat64Outermorphism> GetLeafOutermorphisms()
    {
        foreach (var om in _outermorphismList)
        {
            if (om is IXGaFloat64OutermorphismSequence omSeq)
                foreach (var childOm in omSeq.GetLeafOutermorphisms())
                    yield return childOm;
            else
                yield return om;
        }
    }

    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<IXGaFloat64Outermorphism> GetEnumerator()
    {
        return _outermorphismList.GetEnumerator();
    }

    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
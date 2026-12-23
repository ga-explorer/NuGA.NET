using System.Collections;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Combinations;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Frames;

/// <summary>
/// Represents a basis k-vector frame.
/// </summary>
public class XGaFloat64BasisKVectorFrame :
    IXGaFloat64KVectorFrame
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting basis k-vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64BasisKVectorFrame Create(XGaFloat64Processor metric, int vSpaceDimensions)
    {
        var gaSpaceDimensions = 1UL << vSpaceDimensions;

        var kVectorArray =
            gaSpaceDimensions
                .GetRange()
                .Select(id => metric.KVectorTerm(id.ToUInt64IndexSet())
                ).ToArray();

        return new XGaFloat64BasisKVectorFrame(kVectorArray);
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="kVectorList">The k-vector list.</param>
    /// <returns>The resulting basis k-vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64BasisKVectorFrame Create(IEnumerable<XGaFloat64KVector> kVectorList)
    {
        var kVectorArray =
            kVectorList.ToArray();

        return new XGaFloat64BasisKVectorFrame(kVectorArray);
    }

    /// <summary>
    /// Creates from.
    /// </summary>
    /// <param name="vectorFrame">The vector frame.</param>
    /// <returns>The from.</returns>
    internal static XGaFloat64BasisKVectorFrame CreateFrom(XGaFloat64BasisVectorFrame vectorFrame)
    {
        var metric = vectorFrame.Processor;
        var vSpaceDimensions = vectorFrame.VSpaceDimensions;
        var gaSpaceDimensions = 1UL << vSpaceDimensions;

        var kVectorArray = new XGaFloat64KVector[gaSpaceDimensions];

        kVectorArray[0] = metric.ScalarOne;

        for (var index = 0; index < vectorFrame.Count; index++)
            kVectorArray[1ul << index] = vectorFrame[index];

        for (var grade = 2; grade <= vSpaceDimensions; grade++)
        {
            var kvSpaceDimensions =
                vSpaceDimensions.GetBinomialCoefficient(grade);

            for (var index = 0UL; index < kvSpaceDimensions; index++)
            {
                var id = BasisBladeUtils.BasisBladeGradeIndexToId((uint) grade, index);

                var (basisVectorId, basisBladeId) =
                    id.SplitByLargestBasisVectorId();

                kVectorArray[id.ToUInt64()] = kVectorArray[basisBladeId.ToUInt64()].Op(
                    kVectorArray[basisVectorId.ToUInt64()]
                );
            }
        }

        return new XGaFloat64BasisKVectorFrame(kVectorArray);
    }


    private readonly IReadOnlyList<XGaFloat64KVector> _kVectorArray;


    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public XGaFloat64Processor Processor 
        => _kVectorArray[0].Processor;
        
    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric 
        => _kVectorArray[0].Metric;

    /// <summary>
    /// Gets the dimension of the smallest base vector space containing all basis vectors used by this object.
    /// </summary>
    public int VSpaceDimensions 
        => _kVectorArray.Max(kv => kv.VSpaceDimensions);

    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count
        => _kVectorArray.Count;

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    public XGaFloat64KVector this[int index] 
        => _kVectorArray[index];


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private XGaFloat64BasisKVectorFrame(IReadOnlyList<XGaFloat64KVector> kVectorArray)
    {
        _kVectorArray = kVectorArray;
    }


    /// <summary>
    /// Maps as basis using.
    /// </summary>
    /// <param name="vectorMapping">The vector mapping.</param>
    /// <returns>The resulting basis k-vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64BasisKVectorFrame MapAsBasisUsing(Func<XGaFloat64KVector, XGaFloat64KVector> vectorMapping)
    {
        var vectorArray =
            Count
                .GetRange()
                .Select(index => vectorMapping(this[index]))
                .ToArray();

        return new XGaFloat64BasisKVectorFrame(vectorArray);
    }


    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return _kVectorArray.All(kv => kv.IsValid());
    }

    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<XGaFloat64KVector> GetEnumerator()
    {
        return _kVectorArray.GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }

}
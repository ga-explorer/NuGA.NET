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
/// Represents a basis multivector frame.
/// </summary>
public class XGaFloat64BasisMultivectorFrame :
    IXGaFloat64MultivectorFrame
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting basis multivector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64BasisMultivectorFrame Create(XGaFloat64Processor metric, int vSpaceDimensions)
    {
        var gaSpaceDimensions = 1UL << vSpaceDimensions;

        var multivectorArray =
            gaSpaceDimensions
                .GetRange()
                .Select(id => metric.KVectorTerm(
                    id.ToUInt64IndexSet()
                )).ToArray();

        return new XGaFloat64BasisMultivectorFrame(multivectorArray);
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="multivectorList">The multivector list.</param>
    /// <returns>The resulting basis multivector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64BasisMultivectorFrame Create(IEnumerable<XGaFloat64Multivector> multivectorList)
    {
        var multivectorArray =
            multivectorList.ToArray();

        return new XGaFloat64BasisMultivectorFrame(multivectorArray);
    }

    /// <summary>
    /// Creates from.
    /// </summary>
    /// <param name="vectorFrame">The vector frame.</param>
    /// <returns>The from.</returns>
    internal static XGaFloat64BasisMultivectorFrame CreateFrom(XGaFloat64BasisVectorFrame vectorFrame)
    {
        var metric = vectorFrame.Processor;
        var vSpaceDimensions = vectorFrame.VSpaceDimensions;

        var multivectorArray = new XGaFloat64Multivector[1UL << vSpaceDimensions];

        multivectorArray[0] = metric.ScalarOne;

        for (var index = 0; index < vectorFrame.Count; index++)
            multivectorArray[1ul << index] = vectorFrame[index];

        for (var grade = 2; grade <= vSpaceDimensions; grade++)
        {
            var kvSpaceDimensions =
                vSpaceDimensions.GetBinomialCoefficient(grade);

            for (var index = 0UL; index < kvSpaceDimensions; index++)
            {
                var id = BasisBladeUtils.BasisBladeGradeIndexToId((uint) grade, index);

                var (basisVectorId, basisBladeId) =
                    id.SplitByLargestBasisVectorId();

                multivectorArray[id.ToUInt64()] = 
                    multivectorArray[basisBladeId.ToUInt64()].Op(
                        multivectorArray[basisVectorId.ToUInt64()]
                    );
            }
        }

        return new XGaFloat64BasisMultivectorFrame(multivectorArray);
    }


    private readonly IReadOnlyList<XGaFloat64Multivector> _multivectorArray;

        
    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public XGaFloat64Processor Processor 
        => _multivectorArray[0].Processor;

    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric 
        => _multivectorArray[0].Metric;

    /// <summary>
    /// Gets the dimension of the smallest base vector space containing all basis vectors used by this object.
    /// </summary>
    public int VSpaceDimensions
        => _multivectorArray.Max(mv => mv.VSpaceDimensions);

    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count
        => _multivectorArray.Count;

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    public XGaFloat64Multivector this[int index] 
        => _multivectorArray[index];


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private XGaFloat64BasisMultivectorFrame(IReadOnlyList<XGaFloat64Multivector> multivectorArray)
    {
        _multivectorArray = multivectorArray;
    }


    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return _multivectorArray.All(mv => mv.IsValid());
    }

    /// <summary>
    /// Maps as basis using.
    /// </summary>
    /// <param name="vectorMapping">The vector mapping.</param>
    /// <returns>The resulting basis multivector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64BasisMultivectorFrame MapAsBasisUsing(Func<XGaFloat64Multivector, XGaFloat64Multivector> vectorMapping)
    {
        var vectorArray =
            Count
                .GetRange()
                .Select(index => vectorMapping(this[index]))
                .ToArray();

        return new XGaFloat64BasisMultivectorFrame(vectorArray);
    }


    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<XGaFloat64Multivector> GetEnumerator()
    {
        return _multivectorArray.GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }

}
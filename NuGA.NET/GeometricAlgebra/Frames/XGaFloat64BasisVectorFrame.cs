using System.Collections;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;

namespace NuGA.NET.GeometricAlgebra.Frames;

/// <summary>
/// Represents a basis vector frame.
/// </summary>
public class XGaFloat64BasisVectorFrame :
    IXGaFloat64VectorFrame
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting basis vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64BasisVectorFrame Create(XGaFloat64Processor metric, int vSpaceDimensions)
    {
        var vectorArray =
            vSpaceDimensions
                .GetRange()
                .Select(index => 
                    metric.VectorTerm(index)
                ).ToArray();

        return new XGaFloat64BasisVectorFrame(vectorArray);
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="vectorList">The vector list.</param>
    /// <returns>The resulting basis vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64BasisVectorFrame Create(IEnumerable<XGaFloat64Vector> vectorList)
    {
        var vectorArray =
            vectorList.ToArray();

        return new XGaFloat64BasisVectorFrame(vectorArray);
    }


    private readonly IReadOnlyList<XGaFloat64Vector> _vectorList;

        
    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public XGaFloat64Processor Processor 
        => _vectorList[0].Processor;

    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric 
        => _vectorList[0].Metric;

    /// <summary>
    /// Gets the dimension of the smallest base vector space containing all basis vectors used by this object.
    /// </summary>
    public int VSpaceDimensions 
        => _vectorList.Max(v => v.VSpaceDimensions);

    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count 
        => _vectorList.Count;

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    public XGaFloat64Vector this[int index] 
        => _vectorList[index];


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private XGaFloat64BasisVectorFrame(IReadOnlyList<XGaFloat64Vector> vectorList)
    {
        _vectorList = vectorList;
    }


    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return _vectorList.All(v => v.IsValid());
    }

    /// <summary>
    /// See "Geometric Algebra for Computer Science" section 3.8
    /// </summary>
    /// <returns>The reciprocal vector frame.</returns>
    public XGaFloat64BasisVectorFrame GetReciprocalVectorFrame()
    {
        var pseudoScalarInv =
            _vectorList.Op(Processor).VersorInverse();

        var vectorArray = new XGaFloat64Vector[Count];

        for (var i = 0; i < Count; i++)
        {
            //TODO: This can be made more efficient
            var vectorList = _vectorList.ToList();
            vectorList.RemoveAt(i);

            var b =
                vectorList.Op(Processor).Lcp(pseudoScalarInv).GetVectorPart();

            vectorArray[i] = i.IsEven() ? b : b.Negative();
        }

        return new XGaFloat64BasisVectorFrame(vectorArray);
    }

    /// <summary>
    /// Maps as basis using.
    /// </summary>
    /// <param name="vectorMapping">The vector mapping.</param>
    /// <returns>The resulting basis vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64BasisVectorFrame MapAsBasisUsing(Func<XGaFloat64Vector, XGaFloat64Vector> vectorMapping)
    {
        var vectorArray =
            Count
                .GetRange()
                .Select(index => vectorMapping(this[index]))
                .ToArray();

        return new XGaFloat64BasisVectorFrame(vectorArray);
    }

    /// <summary>
    /// Maps as basis using.
    /// </summary>
    /// <param name="vectorMapping">The vector mapping.</param>
    /// <returns>The resulting basis vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64BasisVectorFrame MapAsBasisUsing(Func<int, XGaFloat64Vector, XGaFloat64Vector> vectorMapping)
    {
        var vectorArray =
            Count
                .GetRange()
                .Select(index => vectorMapping(index, this[index]))
                .ToArray();

        return new XGaFloat64BasisVectorFrame(vectorArray);
    }

    /// <summary>
    /// Maps the using.
    /// </summary>
    /// <param name="om">The outermorphism.</param>
    /// <returns>The resulting basis vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64BasisVectorFrame MapUsing(IXGaFloat64Outermorphism om)
    {
        var vectorArray =
            Count
                .GetRange()
                .Select(index => om.OmMap(this[index]))
                .ToArray();

        return new XGaFloat64BasisVectorFrame(vectorArray);
    }

    
    /// <summary>
    /// Creates the basis k-vector frame.
    /// </summary>
    /// <returns>The basis k-vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64BasisKVectorFrame CreateBasisKVectorFrame()
    {
        return XGaFloat64BasisKVectorFrame.CreateFrom(this);
    }

    /// <summary>
    /// Creates the basis multivector frame.
    /// </summary>
    /// <returns>The basis multivector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64BasisMultivectorFrame CreateBasisMultivectorFrame()
    {
        return XGaFloat64BasisMultivectorFrame.CreateFrom(this);
    }


    /// <summary>
    /// See paper "Calculation of Elements of Spin Groups Using Method
    /// of Averaging in Clifford’s Geometric Algebra"
    /// </summary>
    /// <param name="targetFrame">The target frame.</param>
    /// <returns>The rotor to frame.</returns>
    public XGaFloat64Rotor CreateRotorToFrame(XGaFloat64BasisVectorFrame targetFrame)
    {
        var sourceBlades = CreateBasisKVectorFrame().ToArray();
        var sourceBladeInverses = sourceBlades.Select(mv => mv.VersorInverse()).ToArray();
        var targetBlades = targetFrame.CreateBasisKVectorFrame().ToArray();

        // For orthonormal frames related by a rotor R, and any even multivector M, the sum over
        // all basis blades of the frames is
        //    sum_A target_A M inverse(source_A) = 2^n scalar(reverse(R) M) R
        // The usual choice M = 1 fails when R has no scalar part (for a half turn, for example),
        // so try the even basis blades until the factor is large enough. There are 2^(n-1) of
        // them, so at least one has a factor of size 2^(-(n-1)/2) or more
        var bladeCount = sourceBlades.Length;
        var minFactor = 0.5d * bladeCount / Math.Sqrt(0.5d * bladeCount);

        XGaFloat64Multivector bestMultivector = null;
        var bestNorm = 0d;

        foreach (var probe in sourceBlades.Where(blade => blade.Grade % 2 == 0))
        {
            var composer = Processor.CreateMultivectorComposer();

            for (var i = 0; i < bladeCount; i++)
                composer.AddMultivector(
                    targetBlades[i].Gp(probe).Gp(sourceBladeInverses[i])
                );

            var multivector = composer.GetMultivector();
            var norm = multivector.Sp(multivector.Reverse()).SqrtOfAbs();

            if (norm <= bestNorm) continue;

            bestNorm = norm;
            bestMultivector = multivector;

            if (bestNorm >= minFactor) break;
        }

        if (bestMultivector is null)
            throw new InvalidOperationException("The two frames are not related by a rotor");

        return XGaFloat64Rotor.Create(
            bestMultivector.Divide(bestNorm)
        );
    }


    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<XGaFloat64Vector> GetEnumerator()
    {
        return _vectorList.GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }

}
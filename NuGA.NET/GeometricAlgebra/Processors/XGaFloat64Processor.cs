using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Processors;

/// <summary>
/// Entry point of the <c>double</c> geometric algebra: holds the metric and creates multivectors, composers and linear maps.
/// </summary>
public partial class XGaFloat64Processor :
    XGaMetric
{
    /// <summary>
    /// Gets the processor of the Euclidean geometric algebra (all basis vectors square to +1).
    /// </summary>
    public static XGaFloat64EuclideanProcessor Euclidean
        => XGaFloat64EuclideanProcessor.Instance;

    /// <summary>
    /// Gets the processor of the projective geometric algebra (basis vector 0 squares to 0).
    /// </summary>
    public static XGaFloat64ProjectiveProcessor Projective
        => XGaFloat64ProjectiveProcessor.Instance;

    /// <summary>
    /// Gets the processor of the conformal geometric algebra (basis vector 0 squares to -1).
    /// </summary>
    public static XGaFloat64ConformalProcessor Conformal
        => XGaFloat64ConformalProcessor.Instance;


    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="negativeCount">The number of basis vectors with signature -1.</param>
    /// <param name="zeroCount">The number of basis vectors with signature 0.</param>
    /// <returns>The resulting processor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Processor Create(int negativeCount, int zeroCount)
    {
        return negativeCount switch
        {
            0 when zeroCount == 0 => Euclidean,
            0 when zeroCount == 1 => Projective,
            1 when zeroCount == 0 => Conformal,
            _ => new XGaFloat64Processor(negativeCount, zeroCount)
        };
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <returns>The resulting processor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Processor Create(XGaMetric metric)
    {
        if (metric.IsEuclidean)
            return Euclidean;

        if (metric.IsProjective)
            return Projective;

        if (metric.IsConformal)
            return Conformal;

        return Create(
            metric.NegativeSignatureBasisCount,
            metric.ZeroSignatureBasisCount
        );
    }

    
    /// <summary>
    /// Gets the scalar zero.
    /// </summary>
    public XGaFloat64Scalar ScalarZero { get; }

    /// <summary>
    /// Gets the scalar one.
    /// </summary>
    public XGaFloat64Scalar ScalarOne { get; }

    /// <summary>
    /// Gets the scalar minus one.
    /// </summary>
    public XGaFloat64Scalar ScalarMinusOne { get; }

    /// <summary>
    /// Gets the vector zero.
    /// </summary>
    public XGaFloat64Vector VectorZero { get; }

    /// <summary>
    /// Gets the bivector zero.
    /// </summary>
    public XGaFloat64Bivector BivectorZero { get; }

    /// <summary>
    /// Gets the graded multivector zero.
    /// </summary>
    public XGaFloat64GradedMultivector GradedMultivectorZero { get; }
    
    /// <summary>
    /// Gets the uniform multivector zero.
    /// </summary>
    public XGaFloat64UniformMultivector UniformMultivectorZero { get; }

    
    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64Processor</c> type.
    /// </summary>
    /// <param name="negativeCount">The number of basis vectors with signature -1.</param>
    /// <param name="zeroCount">The number of basis vectors with signature 0.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    protected XGaFloat64Processor(int negativeCount, int zeroCount)
        : base(negativeCount, zeroCount)
    {
        ScalarZero = new XGaFloat64Scalar(this);
        ScalarOne = new XGaFloat64Scalar(this, 1d);
        ScalarMinusOne = new XGaFloat64Scalar(this, -1d);
        VectorZero = new XGaFloat64Vector(this);
        BivectorZero = new XGaFloat64Bivector(this);
        GradedMultivectorZero = new XGaFloat64GradedMultivector(this);
        UniformMultivectorZero = new XGaFloat64UniformMultivector(this);
    }
    

    /// <summary>
    /// Computes the Euclidean left contraction of <paramref name="basisVectorIndex"/> and <paramref name="kv2"/>.
    /// </summary>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <param name="kv2">The second (right) k-vector operand.</param>
    /// <returns>The Euclidean left contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector ELcp(int basisVectorIndex, XGaFloat64Bivector kv2)
    {
        return kv2.IsZero
            ? VectorZero
            : CreateVectorComposer()
                .AddELcpTerms(basisVectorIndex.ToUnitIndexSet(), kv2)
                .GetVector();
    }
    
    /// <summary>
    /// Computes the Euclidean right contraction of <paramref name="kv2"/> and <paramref name="basisVectorIndex"/>.
    /// </summary>
    /// <param name="kv2">The second (right) k-vector operand.</param>
    /// <param name="basisVectorIndex">The basis vector index.</param>
    /// <returns>The Euclidean right contraction.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector ERcp(XGaFloat64Bivector kv2, int basisVectorIndex)
    {
        return kv2.IsZero
            ? VectorZero
            : CreateVectorComposer()
                .AddERcpTerms(kv2, basisVectorIndex.ToUnitIndexSet())
                .GetVector();
    }

    
}
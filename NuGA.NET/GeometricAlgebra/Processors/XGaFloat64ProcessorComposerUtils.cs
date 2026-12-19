using System.Runtime.CompilerServices;

namespace NuGA.NET.GeometricAlgebra.Processors;

/// <summary>
/// Extension methods and helper functions for processor composer operations.
/// </summary>
public static class XGaFloat64ProcessorComposerUtils
{
    /// <summary>
    /// Creates the Euclidean processor.
    /// </summary>
    /// <param name="scalarProcessor">The scalar processor used for scalar arithmetic.</param>
    /// <returns>The Euclidean processor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Processor CreateEuclideanXGaFloat64Processor(this IXGaFloat64ProcessorContainer scalarProcessor)
    {
        var processor = XGaFloat64Processor.Euclidean;

        scalarProcessor.AttachXGaProcessor(processor);

        return processor;
    }

    /// <summary>
    /// Creates the projective processor.
    /// </summary>
    /// <param name="scalarProcessor">The scalar processor used for scalar arithmetic.</param>
    /// <returns>The projective processor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Processor CreateProjectiveXGaFloat64Processor(this IXGaFloat64ProcessorContainer scalarProcessor)
    {
        var processor = XGaFloat64Processor.Projective;

        scalarProcessor.AttachXGaProcessor(processor);

        return processor;
    }

    /// <summary>
    /// Creates the conformal processor.
    /// </summary>
    /// <param name="scalarProcessor">The scalar processor used for scalar arithmetic.</param>
    /// <returns>The conformal processor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Processor CreateConformalXGaFloat64Processor(this IXGaFloat64ProcessorContainer scalarProcessor)
    {
        var processor = XGaFloat64Processor.Conformal;

        scalarProcessor.AttachXGaProcessor(processor);

        return processor;
    }

    /// <summary>
    /// Creates the processor.
    /// </summary>
    /// <param name="scalarProcessor">The scalar processor used for scalar arithmetic.</param>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <returns>The processor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Processor CreateXGaFloat64Processor(this IXGaFloat64ProcessorContainer scalarProcessor, XGaMetric metric)
    {
        var processor = XGaFloat64Processor.Create(metric.NegativeSignatureBasisCount, metric.ZeroSignatureBasisCount);

        scalarProcessor.AttachXGaProcessor(processor);

        return processor;
    }

    /// <summary>
    /// Creates the processor.
    /// </summary>
    /// <param name="scalarProcessor">The scalar processor used for scalar arithmetic.</param>
    /// <param name="negativeCount">The number of basis vectors with signature -1.</param>
    /// <param name="zeroCount">The number of basis vectors with signature 0.</param>
    /// <returns>The processor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Processor CreateXGaFloat64Processor(this IXGaFloat64ProcessorContainer scalarProcessor, int negativeCount, int zeroCount)
    {
        var processor = XGaFloat64Processor.Create(negativeCount, zeroCount);

        scalarProcessor.AttachXGaProcessor(processor);

        return processor;
    }

}
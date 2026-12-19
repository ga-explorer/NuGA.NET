namespace NuGA.NET.GeometricAlgebra.Processors;

/// <summary>
/// Defines the members of a processor container.
/// </summary>
public interface IXGaFloat64ProcessorContainer
{
    /// <summary>
    /// Gets the processor.
    /// </summary>
    XGaFloat64Processor XGaProcessor { get; }

    /// <summary>
    /// Attaches the processor.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    void AttachXGaProcessor(XGaFloat64Processor processor);
}
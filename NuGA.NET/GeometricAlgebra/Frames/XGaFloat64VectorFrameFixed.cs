using System.Collections;
using System.Runtime.CompilerServices;
using System.Text;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;

namespace NuGA.NET.GeometricAlgebra.Frames;

/// <summary>
/// Represents a vector frame fixed.
/// </summary>
public sealed class XGaFloat64VectorFrameFixed :
    IXGaFloat64VectorFrame
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="point">The point.</param>
    /// <param name="vectorFrame">The vector frame.</param>
    /// <returns>The resulting vector frame fixed.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64VectorFrameFixed Create(XGaFloat64Vector point, IXGaFloat64VectorFrame vectorFrame)
    {
        return new XGaFloat64VectorFrameFixed(point, vectorFrame);
    }
        
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="point">The point.</param>
    /// <param name="frameSpecs">The frame specs.</param>
    /// <param name="vectorStoragesList">The vector storages list.</param>
    /// <returns>The resulting vector frame fixed.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64VectorFrameFixed Create(XGaFloat64Vector point, XGaFloat64VectorFrameSpecs frameSpecs, IEnumerable<XGaFloat64Vector> vectorStoragesList)
    {
        var vectorFrame = XGaFloat64VectorFrame.Create(frameSpecs, vectorStoragesList);

        return new XGaFloat64VectorFrameFixed(point, vectorFrame);
    }

        
    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric 
        => VectorFrame.Processor;

    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public XGaFloat64Processor Processor 
        => VectorFrame.Processor;
        
    /// <summary>
    /// Gets the point.
    /// </summary>
    public XGaFloat64Vector Point { get; }

    /// <summary>
    /// Gets the vector frame.
    /// </summary>
    public IXGaFloat64VectorFrame VectorFrame { get; }
        
    /// <summary>
    /// Gets the dimension of the smallest base vector space containing all basis vectors used by this object.
    /// </summary>
    public int VSpaceDimensions 
        => VectorFrame.VSpaceDimensions;

    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count
        => VectorFrame.Count;

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    public XGaFloat64Vector this[int index]
        => Point + VectorFrame[index];


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private XGaFloat64VectorFrameFixed(XGaFloat64Vector point, IXGaFloat64VectorFrame vectorFrame)
    {
        Point = point;
        VectorFrame = vectorFrame;
    }


    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return VectorFrame.IsValid();
    }

    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<XGaFloat64Vector> GetEnumerator()
    {
        return VectorFrame
            .Select(v => Point + v)
            .GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }


    /// <inheritdoc />
    public override string ToString()
    {
        var composer = new StringBuilder();

        composer
            .AppendLine($"Fixed Frame at {Point} {{");

        foreach (var vector in VectorFrame)
            composer.AppendLine(vector.ToString());

        composer
            .Append("}");

        return composer.ToString();
    }
}
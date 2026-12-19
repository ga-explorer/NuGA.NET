using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;

namespace NuGA.NET.GeometricAlgebra.Frames;

/// <summary>
/// Extension methods and helper functions for frame composer operations.
/// </summary>
public static class XGaFloat64FrameComposerUtils
{
     
    /// <summary>
    /// Creates the basis vector frame.
    /// </summary>
    /// <param name="vectorArray">The vector array.</param>
    /// <returns>The basis vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64BasisVectorFrame CreateBasisVectorFrame(params XGaFloat64Vector[] vectorArray)
    {
        return XGaFloat64BasisVectorFrame.Create(vectorArray);
    }

        
    /// <summary>
    /// Creates the basis k-vector frame.
    /// </summary>
    /// <param name="kVectorList">The k-vector list.</param>
    /// <returns>The basis k-vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64BasisKVectorFrame CreateBasisKVectorFrame(this IEnumerable<XGaFloat64KVector> kVectorList)
    {
        return XGaFloat64BasisKVectorFrame.Create(kVectorList);
    }

        

    /// <summary>
    /// Creates the fixed frame.
    /// </summary>
    /// <param name="frame">The vector frame.</param>
    /// <returns>The fixed frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64VectorFrameFixed CreateFixedFrame(this IXGaFloat64VectorFrame frame)
    {
        return XGaFloat64VectorFrameFixed.Create(
            frame.Processor.VectorZero,
            frame
        );
    }

    /// <summary>
    /// Creates the fixed frame.
    /// </summary>
    /// <param name="frame">The vector frame.</param>
    /// <param name="point">The point.</param>
    /// <returns>The fixed frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64VectorFrameFixed CreateFixedFrame(this IXGaFloat64VectorFrame frame, XGaFloat64Vector point)
    {
        return XGaFloat64VectorFrameFixed.Create(point, frame);
    }
        
}
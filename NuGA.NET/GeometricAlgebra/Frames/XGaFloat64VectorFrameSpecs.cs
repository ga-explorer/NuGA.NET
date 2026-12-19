using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;

namespace NuGA.NET.GeometricAlgebra.Frames;

/// <summary>
/// Represents a vector frame specs.
/// </summary>
public sealed class XGaFloat64VectorFrameSpecs
{
    /// <summary>
    /// Creates the undefined specs.
    /// </summary>
    /// <returns>The undefined specs.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64VectorFrameSpecs CreateUndefinedSpecs()
    {
        return new XGaFloat64VectorFrameSpecs()
        {
            LinearlyIndependent = null,
            EqualNormSquared = null,
            EqualScalarProduct = null,
            UnitNormSquared = null,
            Orthogonal = null
        };
    }

    /// <summary>
    /// Creates the linearly independent specs.
    /// </summary>
    /// <returns>The linearly independent specs.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64VectorFrameSpecs CreateLinearlyIndependentSpecs()
    {
        return new XGaFloat64VectorFrameSpecs()
        {
            LinearlyIndependent = true,
            EqualNormSquared = null,
            EqualScalarProduct = null,
            UnitNormSquared = null,
            Orthogonal = null
        };
    }

    /// <summary>
    /// Creates the unit basis specs.
    /// </summary>
    /// <returns>The unit basis specs.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64VectorFrameSpecs CreateUnitBasisSpecs()
    {
        return new XGaFloat64VectorFrameSpecs()
        {
            LinearlyIndependent = true,
            EqualNormSquared = true,
            EqualScalarProduct = true,
            UnitNormSquared = true,
            Orthogonal = true
        };
    }

    /// <summary>
    /// Creates the scaled basis specs.
    /// </summary>
    /// <returns>The scaled basis specs.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64VectorFrameSpecs CreateScaledBasisSpecs()
    {
        return new XGaFloat64VectorFrameSpecs()
        {
            LinearlyIndependent = true,
            EqualNormSquared = true,
            EqualScalarProduct = true,
            UnitNormSquared = null,
            Orthogonal = true
        };
    }

    /// <summary>
    /// Creates the simplex specs.
    /// </summary>
    /// <returns>The simplex specs.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64VectorFrameSpecs CreateSimplexSpecs()
    {
        return new XGaFloat64VectorFrameSpecs()
        {
            LinearlyIndependent = true,
            EqualNormSquared = true,
            EqualScalarProduct = true,
            UnitNormSquared = null,
            Orthogonal = false
        };
    }


    /// <summary>
    /// The frame vectors are linearly independent
    /// </summary>
    public bool? LinearlyIndependent { get; init; }

    /// <summary>
    /// The frame vectors are orthogonal
    /// </summary>
    public bool? Orthogonal { get; init; }

    /// <summary>
    /// The frame vectors are orthogonal and have squared norm of +1 or -1
    /// </summary>
    public bool? Orthonormal
        => Orthogonal.HasValue && UnitNormSquared.HasValue
            ? Orthogonal.Value && UnitNormSquared.Value
            : null;

    /// <summary>
    /// The frame vectors have equal squared norm
    /// </summary>
    public bool? EqualNormSquared { get; init; }

    /// <summary>
    /// All frame vectors have squared norm of +1 or -1
    /// </summary>
    public bool? UnitNormSquared { get; init; }

    /// <summary>
    /// All pairs of frame vectors have the same scalar product
    /// </summary>
    public bool? EqualScalarProduct { get; init; }

    
    /// <summary>
    /// Creates the vector frame.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64VectorFrame CreateVectorFrame(XGaFloat64Vector vector1, XGaFloat64Vector vector2)
    {
        return XGaFloat64VectorFrame.Create(
            this,
            [vector1, vector2]
        );
    }

    /// <summary>
    /// Creates the vector frame.
    /// </summary>
    /// <param name="vectorsList">The input vectors.</param>
    /// <returns>The vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64VectorFrame CreateVectorFrame(params XGaFloat64Vector[] vectorsList)
    {
        return XGaFloat64VectorFrame.Create(this, vectorsList);
    }

    /// <summary>
    /// Creates the vector frame.
    /// </summary>
    /// <param name="vectorsList">The input vectors.</param>
    /// <returns>The vector frame.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64VectorFrame CreateVectorFrame(IEnumerable<XGaFloat64Vector> vectorsList)
    {
        return XGaFloat64VectorFrame.Create(this, vectorsList);
    }

}
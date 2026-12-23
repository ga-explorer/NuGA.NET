using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.LinearMaps.Space4D.Scaling;

/// <summary>
/// This class represents the most basic kind of linear operations:
/// Scaling by a factor in a given direction.
/// </summary>
public abstract class LinFloat64DirectionalScalingLinearMap4D :
    ILinFloat64DirectionalScalingLinearMap4D
{
    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions
        => 4;

    /// <summary>
    /// Gets a value indicating whether this map swaps the handedness (its determinant is negative).
    /// </summary>
    public bool SwapsHandedness
        => ScalingFactor < 0;

    /// <summary>
    /// Gets the scaling factor.
    /// </summary>
    public abstract double ScalingFactor { get; }

    /// <summary>
    /// Gets the scaling vector.
    /// </summary>
    public abstract LinFloat64Vector4D ScalingVector { get; }


    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    public abstract bool IsValid();

    /// <summary>
    /// Determines whether this object is the identity.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsIdentity()
    {
        return ScalingFactor.IsOne();
    }

    /// <summary>
    /// Determines whether this object is nearly identity, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearIdentity(double tolerance = Float64Utils.DefaultTolerance)
    {
        return ScalingFactor.IsNearOne(tolerance);
    }

    /// <summary>
    /// Maps the basis vector.
    /// </summary>
    /// <param name="basisIndex">The basis index.</param>
    /// <returns>The result.</returns>
    public abstract LinFloat64Vector4D MapBasisVector(int basisIndex);

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public abstract LinFloat64Vector4D MapVector(ILinFloat64Vector4D vector);

    /// <summary>
    /// Gets the directional scaling inverse.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract ILinFloat64DirectionalScalingLinearMap4D GetDirectionalScalingInverse();

    /// <summary>
    /// Converts this object to a vector directional scaling.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract LinFloat64VectorDirectionalScaling4D ToVectorDirectionalScaling();

    /// <summary>
    /// Gets the inverse map.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ILinFloat64UnilinearMap4D GetInverseMap()
    {
        return GetDirectionalScalingInverse();
    }
}
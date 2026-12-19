using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Scaling;

/// <summary>
/// Defines the contract of a directional scaling linear map.
/// </summary>
public interface ILinFloat64DirectionalScalingLinearMap :
    ILinFloat64UnilinearMap
{
    /// <summary>
    /// Gets the scaling factor.
    /// </summary>
    double ScalingFactor { get; }

    /// <summary>
    /// Gets the scaling vector.
    /// </summary>
    LinFloat64Vector ScalingVector { get; }

    /// <summary>
    /// Gets the directional scaling inverse.
    /// </summary>
    /// <returns>The result.</returns>
    ILinFloat64DirectionalScalingLinearMap GetDirectionalScalingInverse();

    /// <summary>
    /// Converts this object to a vector directional scaling.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64VectorDirectionalScaling ToVectorDirectionalScaling();
}
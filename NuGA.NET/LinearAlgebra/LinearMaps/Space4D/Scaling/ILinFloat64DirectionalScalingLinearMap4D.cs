using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Scaling;

/// <summary>
/// Defines the contract of a directional scaling linear map 4-D.
/// </summary>
public interface ILinFloat64DirectionalScalingLinearMap4D :
    ILinFloat64UnilinearMap4D
{
    /// <summary>
    /// Gets the scaling factor.
    /// </summary>
    double ScalingFactor { get; }

    /// <summary>
    /// Gets the scaling vector.
    /// </summary>
    LinFloat64Vector4D ScalingVector { get; }

    /// <summary>
    /// Gets the directional scaling inverse.
    /// </summary>
    /// <returns>The result.</returns>
    ILinFloat64DirectionalScalingLinearMap4D GetDirectionalScalingInverse();

    /// <summary>
    /// Converts this object to a vector directional scaling.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64VectorDirectionalScaling4D ToVectorDirectionalScaling();
}
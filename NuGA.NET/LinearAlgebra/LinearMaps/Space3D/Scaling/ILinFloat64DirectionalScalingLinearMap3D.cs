using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Scaling;

/// <summary>
/// Defines the contract of a directional scaling linear map 3-D.
/// </summary>
public interface ILinFloat64DirectionalScalingLinearMap3D :
    ILinFloat64UnilinearMap3D
{
    /// <summary>
    /// Gets the scaling factor.
    /// </summary>
    double ScalingFactor { get; }

    /// <summary>
    /// Gets the scaling vector.
    /// </summary>
    LinFloat64Vector3D ScalingVector { get; }

    /// <summary>
    /// Gets the directional scaling inverse.
    /// </summary>
    /// <returns>The result.</returns>
    ILinFloat64DirectionalScalingLinearMap3D GetDirectionalScalingInverse();

    /// <summary>
    /// Converts this object to a vector directional scaling.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64VectorDirectionalScaling3D ToVectorDirectionalScaling();
}
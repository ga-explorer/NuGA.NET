using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Scaling;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Reflection;

/// <summary>
/// Defines the contract of a hyper plane normal reflection linear map.
/// </summary>
public interface ILinFloat64HyperPlaneNormalReflectionLinearMap :
    ILinFloat64DirectionalScalingLinearMap
{
    /// <summary>
    /// Gets the reflection normal.
    /// </summary>
    LinFloat64Vector ReflectionNormal { get; }

    /// <summary>
    /// Gets the hyper plane normal reflection linear map inverse.
    /// </summary>
    /// <returns>The result.</returns>
    ILinFloat64HyperPlaneNormalReflectionLinearMap GetHyperPlaneNormalReflectionLinearMapInverse();

    /// <summary>
    /// Converts this object to a hyper plane normal reflection.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64HyperPlaneNormalReflection ToHyperPlaneNormalReflection();
}
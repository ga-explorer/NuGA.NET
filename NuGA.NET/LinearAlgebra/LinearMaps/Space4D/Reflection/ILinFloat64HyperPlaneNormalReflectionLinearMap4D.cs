using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Scaling;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D.Reflection;

/// <summary>
/// Defines the contract of a hyper plane normal reflection linear map 4-D.
/// </summary>
public interface ILinFloat64HyperPlaneNormalReflectionLinearMap4D :
    ILinFloat64DirectionalScalingLinearMap4D
{
    /// <summary>
    /// Gets the reflection normal.
    /// </summary>
    LinFloat64Vector4D ReflectionNormal { get; }

    /// <summary>
    /// Gets the hyper plane normal reflection linear map inverse.
    /// </summary>
    /// <returns>The result.</returns>
    ILinFloat64HyperPlaneNormalReflectionLinearMap4D GetHyperPlaneNormalReflectionLinearMapInverse();

    /// <summary>
    /// Converts this object to a hyper plane normal reflection.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64HyperPlaneNormalReflection4D ToHyperPlaneNormalReflection();
}
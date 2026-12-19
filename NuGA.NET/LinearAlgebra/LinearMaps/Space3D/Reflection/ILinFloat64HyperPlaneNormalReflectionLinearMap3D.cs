using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Scaling;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Reflection;

/// <summary>
/// Defines the contract of a hyper plane normal reflection linear map 3-D.
/// </summary>
public interface ILinFloat64HyperPlaneNormalReflectionLinearMap3D :
    ILinFloat64DirectionalScalingLinearMap3D
{
    /// <summary>
    /// Gets the reflection normal.
    /// </summary>
    LinFloat64Vector3D ReflectionNormal { get; }

    /// <summary>
    /// Gets the hyper plane normal reflection linear map inverse.
    /// </summary>
    /// <returns>The result.</returns>
    ILinFloat64HyperPlaneNormalReflectionLinearMap3D GetHyperPlaneNormalReflectionLinearMapInverse();

    /// <summary>
    /// Converts this object to a hyper plane normal reflection.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64HyperPlaneNormalReflection3D ToHyperPlaneNormalReflection();
}
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D;

/// <summary>
/// Defines the contract of an affine map 3-D.
/// </summary>
public interface ILinFloat64AffineMap3D :
    ILinFloat64UnilinearMap3D
{
    /// <summary>
    /// Maps the point.
    /// </summary>
    /// <param name="point">The point.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector3D MapPoint(LinFloat64Vector3D point);

    /// <summary>
    /// Maps the origin.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64Vector3D MapOrigin();

    /// <summary>
    /// Maps the normal.
    /// </summary>
    /// <param name="normal">The normal.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector3D MapNormal(LinFloat64Vector3D normal);

    /// <summary>
    /// Gets the inverse affine map.
    /// </summary>
    /// <returns>The result.</returns>
    ILinFloat64AffineMap3D GetInverseAffineMap();
}
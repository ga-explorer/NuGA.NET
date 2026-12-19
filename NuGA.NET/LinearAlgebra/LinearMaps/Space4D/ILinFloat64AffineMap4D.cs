using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space4D;

/// <summary>
/// Defines the contract of an affine map 4-D.
/// </summary>
public interface ILinFloat64AffineMap4D :
    ILinFloat64UnilinearMap4D
{
    /// <summary>
    /// Maps the point.
    /// </summary>
    /// <param name="point">The point.</param>
    /// <returns>The result.</returns>
    LinFloat64Quaternion MapPoint(LinFloat64Quaternion point);

    /// <summary>
    /// Maps the origin.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64Quaternion MapOrigin();

    /// <summary>
    /// Maps the normal.
    /// </summary>
    /// <param name="normal">The normal.</param>
    /// <returns>The result.</returns>
    LinFloat64Quaternion MapNormal(LinFloat64Quaternion normal);

    /// <summary>
    /// Gets the inverse affine map.
    /// </summary>
    /// <returns>The result.</returns>
    ILinFloat64AffineMap4D GetInverseAffineMap();
}
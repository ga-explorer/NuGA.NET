using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND;

/// <summary>
/// Defines the contract of an affine map.
/// </summary>
public interface ILinFloat64AffineMap :
    ILinFloat64UnilinearMap
{
    /// <summary>
    /// Maps the point.
    /// </summary>
    /// <param name="point">The point.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector MapPoint(LinFloat64Vector point);

    /// <summary>
    /// Maps the origin.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64Vector MapOrigin();

    /// <summary>
    /// Maps the normal.
    /// </summary>
    /// <param name="normal">The normal.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector MapNormal(LinFloat64Vector normal);

    /// <summary>
    /// Gets the inverse affine map.
    /// </summary>
    /// <returns>The result.</returns>
    ILinFloat64AffineMap GetInverseAffineMap();
}
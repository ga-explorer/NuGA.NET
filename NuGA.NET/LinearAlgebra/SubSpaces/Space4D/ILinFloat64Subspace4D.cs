using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Float64.SubSpaces.Space4D;

/// <summary>
/// Defines the contract of a subspace 4-D.
/// </summary>
public interface ILinFloat64Subspace4D :
    IFloat64LinearAlgebraElement
{
    /// <summary>
    /// Gets the subspace dimensions.
    /// </summary>
    int SubspaceDimensions { get; }

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    IEnumerable<LinFloat64Vector4D> BasisVectors { get; }

    /// <summary>
    /// Determines whether near contains.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool NearContains(ILinFloat64Vector4D vector, double tolerance = Float64Utils.DefaultTolerance);

    /// <summary>
    /// Determines whether near contains.
    /// </summary>
    /// <param name="subspace">The subspace.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool NearContains(ILinFloat64Subspace4D subspace, double tolerance = Float64Utils.DefaultTolerance);
}
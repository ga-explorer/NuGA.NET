using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.SubSpaces.SpaceND;

/// <summary>
/// Defines the contract of a subspace.
/// </summary>
public interface ILinFloat64Subspace :
    IFloat64LinearAlgebraElement
{
    /// <summary>
    /// Gets the subspace dimensions.
    /// </summary>
    int SubspaceDimensions { get; }

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    IEnumerable<LinFloat64Vector> BasisVectors { get; }

    /// <summary>
    /// Gets the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector GetVectorProjection(LinFloat64Vector vector);

    /// <summary>
    /// Gets the vector projection polar angle.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    LinFloat64PolarAngle GetVectorProjectionPolarAngle(LinFloat64Vector vector);

    /// <summary>
    /// Gets the vector rejection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector GetVectorRejection(LinFloat64Vector vector);

    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool NearContains(LinFloat64Vector vector, double tolerance = Float64Utils.DefaultTolerance);

    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="subspace">The subspace.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool NearContains(ILinFloat64Subspace subspace, double tolerance = Float64Utils.DefaultTolerance);
}
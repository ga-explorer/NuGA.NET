using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.SubSpaces.Space3D;

/// <summary>
/// Defines the contract of a subspace 3-D.
/// </summary>
public interface ILinFloat64Subspace3D :
    IFloat64LinearAlgebraElement
{
    /// <summary>
    /// Gets the subspace dimensions.
    /// </summary>
    int SubspaceDimensions { get; }

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    IEnumerable<LinFloat64Vector3D> BasisVectors { get; }

    /// <summary>
    /// Gets the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector3D GetVectorProjection(LinFloat64Vector3D vector);

    /// <summary>
    /// Gets the vector rejection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector3D GetVectorRejection(LinFloat64Vector3D vector);

    /// <summary>
    /// Gets the vector projection polar angle.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    LinFloat64PolarAngle GetVectorProjectionPolarAngle(LinFloat64Vector3D vector);

    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool NearContains(LinFloat64Vector3D vector, double tolerance = Float64Utils.DefaultTolerance);

    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="subspace">The subspace.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool NearContains(ILinFloat64Subspace3D subspace, double tolerance = Float64Utils.DefaultTolerance);
}
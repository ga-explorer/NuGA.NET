using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Vectors.Space2D;

/// <summary>
/// Defines the contract of a multivector 2-D.
/// </summary>
public interface ILinFloat64Multivector2D :
    IFloat64LinearAlgebraElement,
    IReadOnlyList<Float64Scalar>
{
    /// <summary>
    /// Gets the scalar.
    /// </summary>
    Float64Scalar Scalar { get; }

    /// <summary>
    /// Gets the coefficient of the basis vector e1.
    /// </summary>
    Float64Scalar Scalar1 { get; }

    /// <summary>
    /// Gets the coefficient of the basis vector e2.
    /// </summary>
    Float64Scalar Scalar2 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e12.
    /// </summary>
    Float64Scalar Scalar12 { get; }

    /// <summary>
    /// Determines whether this object is zero.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsZero();

    /// <summary>
    /// Determines whether this object is nearly zero, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsNearZero(double tolerance = 1e-12d);

    /// <summary>
    /// Computes the Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    double L2Norm();

    /// <summary>
    /// Computes the squared Euclidean (L2) norm.
    /// </summary>
    /// <returns>The result.</returns>
    double L2NormSquared();

    /// <summary>
    /// Converts this object to a multivector 2-D.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64Multivector2D ToMultivector2D();
}
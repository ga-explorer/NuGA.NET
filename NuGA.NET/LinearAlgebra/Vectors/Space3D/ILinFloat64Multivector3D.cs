using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Vectors.Space3D;

/// <summary>
/// Defines the contract of a multivector 3-D.
/// </summary>
public interface ILinFloat64Multivector3D :
    IFloat64LinearAlgebraElement,
    IReadOnlyList<Float64Scalar>
{
    /// <summary>
    /// Gets the scalar.
    /// </summary>
    double Scalar { get; }

    /// <summary>
    /// Gets the coefficient of the basis vector e1.
    /// </summary>
    double Scalar1 { get; }

    /// <summary>
    /// Gets the coefficient of the basis vector e2.
    /// </summary>
    double Scalar2 { get; }

    /// <summary>
    /// Gets the coefficient of the basis vector e3.
    /// </summary>
    double Scalar3 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e12.
    /// </summary>
    double Scalar12 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e13.
    /// </summary>
    double Scalar13 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e23.
    /// </summary>
    double Scalar23 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e123.
    /// </summary>
    double Scalar123 { get; }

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
    /// Converts this object to a multivector 3-D.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64Multivector3D ToMultivector3D();
}
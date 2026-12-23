using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Vectors.Space4D;

/// <summary>
/// Defines the contract of a multivector 4-D.
/// </summary>
public interface ILinFloat64Multivector4D :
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
    /// Gets the coefficient of the basis vector e3.
    /// </summary>
    Float64Scalar Scalar3 { get; }

    /// <summary>
    /// Gets the coefficient of the basis vector e4.
    /// </summary>
    Float64Scalar Scalar4 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e12.
    /// </summary>
    Float64Scalar Scalar12 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e13.
    /// </summary>
    Float64Scalar Scalar13 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e23.
    /// </summary>
    Float64Scalar Scalar23 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e14.
    /// </summary>
    Float64Scalar Scalar14 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e24.
    /// </summary>
    Float64Scalar Scalar24 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e34.
    /// </summary>
    Float64Scalar Scalar34 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e123.
    /// </summary>
    Float64Scalar Scalar123 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e124.
    /// </summary>
    Float64Scalar Scalar124 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e134.
    /// </summary>
    Float64Scalar Scalar134 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e234.
    /// </summary>
    Float64Scalar Scalar234 { get; }

    /// <summary>
    /// Gets the coefficient of the basis blade e1234.
    /// </summary>
    Float64Scalar Scalar1234 { get; }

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

    //Float64Multivector4D ToMultivector4D();
}
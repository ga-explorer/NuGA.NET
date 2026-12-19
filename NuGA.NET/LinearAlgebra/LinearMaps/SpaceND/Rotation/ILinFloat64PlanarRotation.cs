using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Reflection;
using NuGA.NET.LinearAlgebra.Float64.SubSpaces.SpaceND;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND.Rotation;

/// <summary>
/// Defines the contract of a planar rotation.
/// </summary>
public interface ILinFloat64PlanarRotation :
    ILinFloat64UnilinearMap,
    ILinFloat64Subspace
{
    /// <summary>
    /// Gets the basis vector 1.
    /// </summary>
    LinFloat64Vector BasisVector1 { get; }

    /// <summary>
    /// Gets the basis vector 2.
    /// </summary>
    LinFloat64Vector BasisVector2 { get; }

    /// <summary>
    /// Gets the rotation angle.
    /// </summary>
    LinFloat64PolarAngle RotationAngle { get; }

    /// <summary>
    /// Gets the rotation angle cos.
    /// </summary>
    double RotationAngleCos { get; }

    /// <summary>
    /// Gets the rotation angle sin.
    /// </summary>
    double RotationAngleSin { get; }

    /// <summary>
    /// Computes the basis Euclidean scalar product.
    /// </summary>
    /// <param name="axisIndex">The axis index.</param>
    /// <returns>The result.</returns>
    Pair<double> BasisESp(int axisIndex);

    /// <summary>
    /// Computes the basis Euclidean scalar product.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    Pair<double> BasisESp(LinBasisVector axis);

    /// <summary>
    /// Computes the basis Euclidean scalar product.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    Pair<double> BasisESp(LinFloat64Vector vector);

    /// <summary>
    /// Maps the basis vector 1.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64Vector MapBasisVector1();

    /// <summary>
    /// Maps the basis vector 2.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64Vector MapBasisVector2();

    /// <summary>
    /// Maps the basis vector 1.
    /// </summary>
    /// <param name="angle1">The angle 1.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector MapBasisVector1(ILinFloat64Angle angle1);

    /// <summary>
    /// Maps the basis vector 2.
    /// </summary>
    /// <param name="angle1">The angle 1.</param>
    /// <returns>The result.</returns>
    LinFloat64Vector MapBasisVector2(ILinFloat64Angle angle1);

    /// <summary>
    /// Maps the basis vector 1.
    /// </summary>
    /// <param name="angle1">The angle 1.</param>
    /// <param name="angle2">The angle 2.</param>
    /// <returns>The result.</returns>
    Pair<LinFloat64Vector> MapBasisVector1(ILinFloat64Angle angle1, ILinFloat64Angle angle2);

    /// <summary>
    /// Maps the basis vector 2.
    /// </summary>
    /// <param name="angle1">The angle 1.</param>
    /// <param name="angle2">The angle 2.</param>
    /// <returns>The result.</returns>
    Pair<LinFloat64Vector> MapBasisVector2(ILinFloat64Angle angle1, ILinFloat64Angle angle2);

    /// <summary>
    /// Gets the middle unit vector 1.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64Vector GetMiddleUnitVector1();

    /// <summary>
    /// Gets the middle unit vector 2.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64Vector GetMiddleUnitVector2();


    /// <summary>
    /// Interpolates this object to.
    /// </summary>
    /// <param name="targetRotation">The target rotation.</param>
    /// <param name="tValue">The t value.</param>
    /// <returns>The result.</returns>
    LinFloat64PlanarRotation InterpolateTo(LinFloat64PlanarRotation targetRotation, double tValue);

    /// <summary>
    /// Interpolates this object to.
    /// </summary>
    /// <param name="targetRotation">The target rotation.</param>
    /// <param name="count">The count.</param>
    /// <param name="isPeriodicRange">The is periodic range.</param>
    /// <returns>The result.</returns>
    IEnumerable<LinFloat64PlanarRotation> InterpolateTo(LinFloat64PlanarRotation targetRotation, int count, bool isPeriodicRange = false);

    /// <summary>
    /// Interpolates the rotation angle.
    /// </summary>
    /// <param name="tValue">The t value.</param>
    /// <param name="invertRotation">The invert rotation.</param>
    /// <returns>The result.</returns>
    LinFloat64PlanarRotation InterpolateRotationAngle(double tValue, bool invertRotation = false);

    /// <summary>
    /// Get all planar rotations with the same plane of rotation and different angles
    /// evenly spaced in the range [0, this.RotationAngle]
    /// </summary>
    /// <param name="count">The count.</param>
    /// <param name="isPeriodicRange">The is periodic range.</param>
    /// <param name="invertRotation">The invert rotation.</param>
    /// <returns>The result.</returns>
    IEnumerable<LinFloat64PlanarRotation> InterpolateRotationAngle(int count, bool isPeriodicRange = false, bool invertRotation = false);

    /// <summary>
    /// Create a new planar rotation with the same plane and different angle.
    /// If the flag invertRotation is true, this also swaps the two basis vectors
    /// of rotation
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <param name="invertRotation">The invert rotation.</param>
    /// <returns>The result.</returns>
    LinFloat64PlanarRotation SetRotationAngle(LinFloat64PolarAngle rotationAngle, bool invertRotation = false);

    /// <summary>
    /// Get all planar rotations with the same plane of rotation and different angles
    /// </summary>
    /// <param name="rotationAngleList">The rotation angle list.</param>
    /// <param name="invertRotation">The invert rotation.</param>
    /// <returns>The result.</returns>
    IEnumerable<LinFloat64PlanarRotation> SetRotationAngle(IEnumerable<LinFloat64PolarAngle> rotationAngleList, bool invertRotation = false);

    /// <summary>
    /// Create the same planar rotation by rotating both basis vectors with
    /// the given angle in the plane of rotation
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    LinFloat64PlanarRotation RotateBasisVectors(ILinFloat64Angle rotationAngle);

    /// <summary>
    /// Create the same planar rotation by rotating both basis vectors so
    /// that the first basis vector is aligned with the projection of the
    /// given vector on the plane of rotation
    /// remains the same.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="assumeProjected">The assume projected.</param>
    /// <returns>The result.</returns>
    LinFloat64PlanarRotation AlignBasisVector1(LinFloat64Vector vector, bool assumeProjected = false);

    /// <summary>
    /// Create the same planar rotation by rotating both basis vectors so
    /// that the second basis vector is aligned with the projection of the
    /// given vector on the plane of rotation
    /// remains the same.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="assumeProjected">The assume projected.</param>
    /// <returns>The result.</returns>
    LinFloat64PlanarRotation AlignBasisVector2(LinFloat64Vector vector, bool assumeProjected = false);


    /// <summary>
    /// Gets the hyper plane reflection pair.
    /// </summary>
    /// <returns>The result.</returns>
    Pair<LinFloat64HyperPlaneNormalReflection> GetHyperPlaneReflectionPair();
}
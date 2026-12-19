using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Reflection;
using NuGA.NET.LinearAlgebra.Float64.SubSpaces.Space3D;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.LinearMaps.Space3D.Rotation;

/// <summary>
/// This type of rotation is specified very similar to 2D rotations:
/// We use a pair of orthonormal vectors (u1, u2) to specify the plane of rotation
/// and an angle of rotation to fully specify the end-vector starting from u1.
/// </summary>
public sealed class LinFloat64PlanarRotation3D :
    LinFloat64Rotation3D,
    ILinFloat64Subspace3D
{
    /// <summary>
    /// Gets the identity.
    /// </summary>
    public static LinFloat64PlanarRotation3D Identity { get; }
        = new LinFloat64PlanarRotation3D(
            LinFloat64Vector3D.E1,
            LinFloat64Vector3D.E2,
            LinFloat64PolarAngle.Angle0
        );

    /// <summary>
    /// Creates a planar rotation 3-D from spanning vectors.
    /// </summary>
    /// <param name="spanningVector1">The spanning vector 1.</param>
    /// <param name="spanningVector2">The spanning vector 2.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlanarRotation3D CreateFromSpanningVectors(LinFloat64Vector3D spanningVector1, LinFloat64Vector3D spanningVector2, LinFloat64PolarAngle rotationAngle)
    {
        Debug.Assert(
            !spanningVector1.IsNearParallelTo(spanningVector2)
        );

        var basisVector1 =
            spanningVector1.ToUnitLinVector3D();

        var basisVector2 =
            spanningVector2.IsNearOppositeToUnit(basisVector1)
                ? basisVector1.GetUnitNormal()
                : spanningVector2.RejectOnUnitVector(basisVector1).ToUnitLinVector3D();

        return new LinFloat64PlanarRotation3D(
            basisVector1,
            basisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Creates a planar rotation 3-D from orthogonal vectors.
    /// </summary>
    /// <param name="spanningVector1">The spanning vector 1.</param>
    /// <param name="spanningVector2">The spanning vector 2.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlanarRotation3D CreateFromOrthogonalVectors(LinFloat64Vector3D spanningVector1, LinFloat64Vector3D spanningVector2, LinFloat64PolarAngle rotationAngle)
    {
        var basisVector1 = spanningVector1.ToUnitLinVector3D();
        var basisVector2 = spanningVector2.ToUnitLinVector3D();

        return new LinFloat64PlanarRotation3D(
            basisVector1,
            basisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Creates a planar rotation 3-D from orthonormal vectors.
    /// </summary>
    /// <param name="spanningVector1">The spanning vector 1.</param>
    /// <param name="spanningVector2">The spanning vector 2.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlanarRotation3D CreateFromOrthonormalVectors(LinFloat64Vector3D spanningVector1, LinFloat64Vector3D spanningVector2, LinFloat64PolarAngle rotationAngle)
    {
        var basisVector1 = spanningVector1.ToLinVector3D();
        var basisVector2 = spanningVector2.ToLinVector3D();

        return new LinFloat64PlanarRotation3D(
            basisVector1,
            basisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Creates a planar rotation 3-D from rotated vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="rotatedVector">The rotated vector.</param>
    /// <param name="useShortArc">The use short arc.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlanarRotation3D CreateFromRotatedVector(LinFloat64Vector3D vector, LinFloat64Vector3D rotatedVector, bool useShortArc = true)
    {
        var basisVector1 =
            vector.ToUnitLinVector3D();

        var rotationAngle =
            useShortArc
                ? rotatedVector.GetAngleWithUnit(basisVector1)
                : LinFloat64PolarAngle.Angle360 - rotatedVector.GetAngleWithUnit(basisVector1);

        if (rotationAngle.IsStraight() || rotationAngle.IsZeroOrFull())
            return new LinFloat64PlanarRotation3D(
                basisVector1,
                basisVector1.GetUnitNormal(),
                rotationAngle.ToPolarAngle()
            );

        var basisVector2 =
            useShortArc
                ? rotatedVector.RejectOnUnitVector(basisVector1).ToUnitLinVector3D()
                : rotatedVector.RejectOnUnitVector(basisVector1).NegativeUnitVector();

        return new LinFloat64PlanarRotation3D(
            basisVector1,
            basisVector2,
            rotationAngle.ToPolarAngle()
        );
    }

    /// <summary>
    /// Creates a planar rotation 3-D from rotated unit vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="rotatedVector">The rotated vector.</param>
    /// <param name="useShortArc">The use short arc.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlanarRotation3D CreateFromRotatedUnitVector(LinFloat64Vector3D vector, LinFloat64Vector3D rotatedVector, bool useShortArc = true)
    {
        var basisVector1 =
            vector.ToLinVector3D();

        var rotationAngle =
            useShortArc
                ? rotatedVector.GetAngleWithUnit(basisVector1)
                : LinFloat64PolarAngle.Angle360 - rotatedVector.GetAngleWithUnit(basisVector1);

        if (rotationAngle.IsStraight())
            return new LinFloat64PlanarRotation3D(
                basisVector1,
                basisVector1.GetUnitNormal(),
                rotationAngle.ToPolarAngle()
            );

        var basisVector2 =
            rotatedVector.RejectOnUnitVector(vector).ToUnitLinVector3D();

        return new LinFloat64PlanarRotation3D(
            basisVector1,
            basisVector2,
            rotationAngle.ToPolarAngle()
        );
    }

    /// <summary>
    /// Creates a planar rotation 3-D from planar rotation.
    /// </summary>
    /// <param name="rotation">The rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlanarRotation3D CreateFromPlanarRotation(LinFloat64PlanarRotation3D rotation)
    {
        return new LinFloat64PlanarRotation3D(
            rotation.BasisVector1,
            rotation.BasisVector2,
            rotation.RotationAngle
        );
    }

    /// <summary>
    /// Creates a planar rotation 3-D from rotation.
    /// </summary>
    /// <param name="rotation">The rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlanarRotation3D CreateFromRotation(LinFloat64Rotation3D rotation)
    {
        if (rotation is LinFloat64IdentityLinearMap3D)
            return new LinFloat64PlanarRotation3D(
                LinFloat64Vector3D.E1,
                LinFloat64Vector3D.E2,
                LinFloat64PolarAngle.Angle0
            );

        if (rotation is LinFloat64PlanarRotation3D planarRotation)
            return new LinFloat64PlanarRotation3D(
                planarRotation.BasisVector1,
                planarRotation.BasisVector2,
                planarRotation.RotationAngle
            );

        throw new InvalidOperationException();
    }

    /// <summary>
    /// Creates a planar rotation 3-D from complex eigen pair.
    /// </summary>
    /// <param name="eigenValue">The eigen value.</param>
    /// <param name="eigenVector">The eigen vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlanarRotation3D CreateFromComplexEigenPair(Complex eigenValue, MathNet.Numerics.LinearAlgebra.Vector<Complex> eigenVector)
    {
        var rotationAngle = eigenValue.GetPhaseAsPolarAngle();

        //TODO: Why is this the correct one, but not the reverse??!!
        var basisVector1 = eigenVector.Imaginary().ToLinVector3D(true);
        var basisVector2 = eigenVector.Real().ToLinVector3D(true);

        return new LinFloat64PlanarRotation3D(
            basisVector1,
            basisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Creates a planar rotation 3-D from complex eigen pair.
    /// </summary>
    /// <param name="realValue">The real value.</param>
    /// <param name="imagValue">The imag value.</param>
    /// <param name="realVector">The real vector.</param>
    /// <param name="imagVector">The imag vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PlanarRotation3D CreateFromComplexEigenPair(double realValue, double imagValue, double[] realVector, double[] imagVector)
    {
        var rotationAngle = LinFloat64PolarAngle.FromVector(realValue, imagValue);

        //TODO: Why is this the correct one, but not the reverse??!!
        var basisVector1 = imagVector.ToLinVector3D(true);
        var basisVector2 = realVector.ToLinVector3D(true);

        return new LinFloat64PlanarRotation3D(
            basisVector1,
            basisVector2,
            rotationAngle
        );
    }


    /// <summary>
    /// Gets the subspace dimensions.
    /// </summary>
    public int SubspaceDimensions
        => 2;

    /// <summary>
    /// Gets the basis vector 1.
    /// </summary>
    public LinFloat64Vector3D BasisVector1 { get; }

    /// <summary>
    /// Gets the basis vector 2.
    /// </summary>
    public LinFloat64Vector3D BasisVector2 { get; }

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public IEnumerable<LinFloat64Vector3D> BasisVectors
    {
        get
        {
            yield return BasisVector1;
            yield return BasisVector2;
        }
    }

    /// <summary>
    /// The rotation an angle, automatically normalized in the range [0, 360] degrees
    /// </summary>
    public LinFloat64PolarAngle RotationAngle { get; }


    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64PlanarRotation3D(LinFloat64Vector3D basisVector1, LinFloat64Vector3D basisVector2, LinFloat64PolarAngle rotationAngle)
    {
        BasisVector1 = basisVector1;
        BasisVector2 = basisVector2;
        RotationAngle = rotationAngle;

        //Debug.Assert(IsValid());
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return BasisVector1.IsValid() &&
               BasisVector2.IsValid() &&
               RotationAngle.IsValid() &&
               BasisVector1.IsNearOrthonormalWith(BasisVector2);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsIdentity()
    {
        return (RotationAngle.Cos() - 1d).IsZero();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsNearIdentity(double tolerance = 1e-12d)
    {
        return RotationAngle.IsZeroOrFull(tolerance);
    }

    /// <summary>
    /// Determines whether this object is nearly reflection, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearReflection(double tolerance = 1e-12d)
    {
        return RotationAngle.IsStraight(tolerance);
    }


    /// <summary>
    /// Gets the unit normal.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GetUnitNormal()
    {
        return BasisVector1.VectorCross(BasisVector2);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Quaternion GetQuaternion()
    {
        return GetUnitNormal().RotationAxisAngleToQuaternion(RotationAngle);
    }

    /// <summary>
    /// Gets the quaternion.
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Quaternion GetQuaternion(ILinFloat64Angle rotationAngle)
    {
        return GetUnitNormal().RotationAxisAngleToQuaternion(rotationAngle);
    }


    /// <summary>
    /// Computes the basis Euclidean scalar product.
    /// </summary>
    /// <param name="axisIndex">The axis index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<double> BasisESp(int axisIndex)
    {
        return new Pair<double>(
            BasisVector1[axisIndex],
            BasisVector2[axisIndex]
        );
    }

    /// <summary>
    /// Computes the basis Euclidean scalar product.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<double> BasisESp(LinBasisVector axis)
    {
        return new Pair<double>(
            BasisVector1[axis],
            BasisVector2[axis]
        );
    }

    /// <summary>
    /// Computes the basis Euclidean scalar product.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<double> BasisESp(LinFloat64Vector3D vector)
    {
        return new Pair<double>(
            vector.X * BasisVector1.X +
            vector.Y * BasisVector1.Y +
            vector.Z * BasisVector1.Z,

            vector.X * BasisVector2.X +
            vector.Y * BasisVector2.Y +
            vector.Z * BasisVector2.Z
        );
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector3D MapBasisVector(int basisIndex)
    {
        Debug.Assert(
            basisIndex is >= 0 and < 3
        );

        // Compute the projection components of the given vector on
        // the orthonormal basis vectors defining the plane of rotation
        var (vpx, vpy) = BasisESp(basisIndex);

        var rotationAngleCosMinusOne = RotationAngle.CosValue - 1d;

        // Compute the scalar factors of u1, u2
        var u1Scalar = rotationAngleCosMinusOne * vpx - RotationAngle.SinValue * vpy;
        var u2Scalar = rotationAngleCosMinusOne * vpy + RotationAngle.SinValue * vpx;

        // The final rotated vector
        return LinFloat64Vector3DComposer
            .Create()
            .SetTerm(basisIndex, 1d)
            .AddVector(BasisVector1, u1Scalar)
            .AddVector(BasisVector2, u2Scalar)
            .GetVector();
    }

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapVector(LinBasisVector vector)
    {
        // Compute the projection components of the given vector on
        // the orthonormal basis vectors defining the plane of rotation
        var (vpx, vpy) = BasisESp(vector);

        var rotationAngleCosMinusOne = RotationAngle.CosValue - 1d;

        // Compute the scalar factors of u1, u2
        var u1Scalar = rotationAngleCosMinusOne * vpx - RotationAngle.SinValue * vpy;
        var u2Scalar = rotationAngleCosMinusOne * vpy + RotationAngle.SinValue * vpx;

        // The final rotated vector
        return LinFloat64Vector3DComposer
            .Create()
            .SetTerm(vector)
            .AddVector(BasisVector1, u1Scalar)
            .AddVector(BasisVector2, u2Scalar)
            .GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Vector3D MapVector(LinFloat64Vector3D vector)
    {
        // Compute the projection components of the given vector on
        // the orthonormal basis vectors defining the plane of rotation
        var (vpx, vpy) = BasisESp(vector);

        var rotationAngleCosMinusOne = RotationAngle.CosValue - 1d;

        // Compute the scalar factors of u1, u2
        var u1Scalar = rotationAngleCosMinusOne * vpx - RotationAngle.SinValue * vpy;
        var u2Scalar = rotationAngleCosMinusOne * vpy + RotationAngle.SinValue * vpx;

        // The final rotated vector
        return LinFloat64Vector3DComposer
            .Create()
            .SetVector(vector)
            .AddVector(BasisVector1, u1Scalar)
            .AddVector(BasisVector2, u2Scalar)
            .GetVector();
    }


    /// <summary>
    /// Maps the basis vector.
    /// </summary>
    /// <param name="basisIndex">The basis index.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapBasisVector(int basisIndex, ILinFloat64Angle rotationAngle)
    {
        // Compute the projection components of the given vector on
        // the orthonormal basis vectors defining the plane of rotation
        var (vpx, vpy) = BasisESp(basisIndex);

        var rotationAngleSin = rotationAngle.Sin();
        var rotationAngleCosMinusOne = rotationAngle.Cos() - 1d;

        // Compute the scalar factors of u1, u2
        var u1Scalar = rotationAngleCosMinusOne * vpx - rotationAngleSin * vpy;
        var u2Scalar = rotationAngleCosMinusOne * vpy + rotationAngleSin * vpx;

        // The final rotated vector
        return LinFloat64Vector3DComposer
            .Create()
            .SetTerm(basisIndex, 1d)
            .AddVector(BasisVector1, u1Scalar)
            .AddVector(BasisVector2, u2Scalar)
            .GetVector();
    }

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapVector(LinBasisVector vector, ILinFloat64Angle rotationAngle)
    {
        // Compute the projection components of the given vector on
        // the orthonormal basis vectors defining the plane of rotation
        var (vpx, vpy) = BasisESp(vector);

        var rotationAngleSin = rotationAngle.Sin();
        var rotationAngleCosMinusOne = rotationAngle.Cos() - 1d;

        // Compute the scalar factors of u1, u2
        var u1Scalar = rotationAngleCosMinusOne * vpx - rotationAngleSin * vpy;
        var u2Scalar = rotationAngleCosMinusOne * vpy + rotationAngleSin * vpx;

        // The final rotated vector
        return LinFloat64Vector3DComposer
            .Create()
            .SetTerm(vector)
            .AddVector(BasisVector1, u1Scalar)
            .AddVector(BasisVector2, u2Scalar)
            .GetVector();
    }

    /// <summary>
    /// Maps the vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapVector(LinFloat64Vector3D vector, ILinFloat64Angle rotationAngle)
    {
        // Compute the projection components of the given vector on
        // the orthonormal basis vectors defining the plane of rotation
        var (vpx, vpy) = BasisESp(vector);

        var rotationAngleSin = rotationAngle.Sin();
        var rotationAngleCosMinusOne = rotationAngle.Cos() - 1d;

        // Compute the scalar factors of u1, u2
        var u1Scalar = rotationAngleCosMinusOne * vpx - rotationAngleSin * vpy;
        var u2Scalar = rotationAngleCosMinusOne * vpy + rotationAngleSin * vpx;

        // The final rotated vector
        return LinFloat64Vector3DComposer
            .Create()
            .SetVector(vector)
            .AddVector(BasisVector1, u1Scalar)
            .AddVector(BasisVector2, u2Scalar)
            .GetVector();
    }


    /// <summary>
    /// Maps the basis vector 1.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapBasisVector1()
    {
        return LinFloat64Vector3DComposer
            .Create()
            .SetVector(BasisVector1, RotationAngle.CosValue)
            .AddVector(BasisVector2, RotationAngle.SinValue)
            .GetVector();
    }

    /// <summary>
    /// Maps the basis vector 2.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapBasisVector2()
    {
        return LinFloat64Vector3DComposer
            .Create()
            .SetVector(BasisVector1, -RotationAngle.SinValue)
            .AddVector(BasisVector2, RotationAngle.CosValue)
            .GetVector();
    }


    /// <summary>
    /// Maps the basis vector 1.
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapBasisVector1(ILinFloat64Angle rotationAngle)
    {
        return LinFloat64Vector3DComposer
            .Create()
            .SetVector(BasisVector1, rotationAngle.CosValue)
            .AddVector(BasisVector2, rotationAngle.SinValue)
            .GetVector();
    }

    /// <summary>
    /// Maps the basis vector 2.
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapBasisVector2(ILinFloat64Angle rotationAngle)
    {
        return LinFloat64Vector3DComposer
            .Create()
            .SetVector(BasisVector1, -rotationAngle.SinValue)
            .AddVector(BasisVector2, rotationAngle.CosValue)
            .GetVector();
    }


    /// <summary>
    /// Maps the basis vector 1.
    /// </summary>
    /// <param name="angle1">The angle 1.</param>
    /// <param name="angle2">The angle 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<LinFloat64Vector3D> MapBasisVector1(ILinFloat64Angle angle1, ILinFloat64Angle angle2)
    {
        return new Pair<LinFloat64Vector3D>(
            MapBasisVector1(angle1),
            MapBasisVector1(angle2)
        );
    }

    /// <summary>
    /// Maps the basis vector 2.
    /// </summary>
    /// <param name="angle1">The angle 1.</param>
    /// <param name="angle2">The angle 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<LinFloat64Vector3D> MapBasisVector2(ILinFloat64Angle angle1, ILinFloat64Angle angle2)
    {
        return new Pair<LinFloat64Vector3D>(
            MapBasisVector2(angle1),
            MapBasisVector2(angle2)
        );
    }

    /// <summary>
    /// Maps the basis vectors.
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<LinFloat64Vector3D> MapBasisVectors(ILinFloat64Angle rotationAngle)
    {
        return new Pair<LinFloat64Vector3D>(
            MapBasisVector1(rotationAngle),
            MapBasisVector2(rotationAngle)
        );
    }


    /// <summary>
    /// Gets the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GetVectorProjection(LinFloat64Vector3D vector)
    {
        var (vpx, vpy) = BasisESp(vector);

        return LinFloat64Vector3DComposer
            .Create()
            .SetVector(BasisVector1, vpx)
            .AddVector(BasisVector2, vpy)
            .GetVector();
    }

    /// <summary>
    /// Gets the vector projection polar angle.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle GetVectorProjectionPolarAngle(LinFloat64Vector3D vector)
    {
        return LinFloat64PolarAngle.FromVector(
            BasisESp(vector)
        );
    }

    /// <summary>
    /// Gets the vector rejection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GetVectorRejection(LinFloat64Vector3D vector)
    {
        var (vpx, vpy) = BasisESp(vector);

        return LinFloat64Vector3DComposer
            .Create()
            .SetVector(vector)
            .AddVector(BasisVector1, -vpx)
            .AddVector(BasisVector2, -vpy)
            .GetVector();
    }


    /// <summary>
    /// Maps the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapVectorProjection(LinFloat64Vector3D vector)
    {
        var (vpx, vpy) = BasisESp(vector);

        // Compute the scalar factors of u1, u2
        var u1Scalar = RotationAngle.CosValue * vpx - RotationAngle.SinValue * vpy;
        var u2Scalar = RotationAngle.CosValue * vpy + RotationAngle.SinValue * vpx;

        return LinFloat64Vector3DComposer
            .Create()
            .SetVector(BasisVector1, u1Scalar)
            .AddVector(BasisVector2, u2Scalar)
            .GetVector();
    }

    /// <summary>
    /// Maps the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D MapVectorProjection(LinFloat64Vector3D vector, ILinFloat64Angle rotationAngle)
    {
        var (vpx, vpy) = BasisESp(vector);

        var rotationAngleCos = rotationAngle.Cos();
        var rotationAngleSin = rotationAngle.Sin();

        // Compute the scalar factors of u1, u2
        var u1Scalar = rotationAngleCos * vpx - rotationAngleSin * vpy;
        var u2Scalar = rotationAngleCos * vpy + rotationAngleSin * vpx;

        return LinFloat64Vector3DComposer
            .Create()
            .SetVector(BasisVector1, u1Scalar)
            .AddVector(BasisVector2, u2Scalar)
            .GetVector();
    }

    /// <summary>
    /// Maps the planar rotation.
    /// </summary>
    /// <param name="planarRotation">The planar rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation3D MapPlanarRotation(LinFloat64PlanarRotation3D planarRotation)
    {
        var basisVector1 = MapVector(planarRotation.BasisVector1);
        var basisVector2 = MapVector(planarRotation.BasisVector2);

        return new LinFloat64PlanarRotation3D(
            basisVector1,
            basisVector2,
            planarRotation.RotationAngle
        );
    }


    /// <summary>
    /// Gets the middle unit vector 1.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GetMiddleUnitVector1()
    {
        return MapBasisVector1(RotationAngle.HalfPolarAngle());
    }

    /// <summary>
    /// Gets the middle unit vector 2.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector3D GetMiddleUnitVector2()
    {
        return MapBasisVector2(RotationAngle.HalfPolarAngle());
    }


    /// <summary>
    /// Determines whether near contains.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool NearContains(LinFloat64Vector3D vector, double tolerance = 1E-12D)
    {
        return GetVectorRejection(vector).IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether near contains.
    /// </summary>
    /// <param name="subspace">The subspace.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool NearContains(ILinFloat64Subspace3D subspace, double tolerance = Float64Utils.DefaultTolerance)
    {
        return subspace.SubspaceDimensions <= SubspaceDimensions &&
               subspace.BasisVectors.All(v => NearContains(v, tolerance));
    }

    /// <summary>
    /// Create the simplest planar rotation that aligns the plane of this rotation
    /// with the plane of the target rotation, the basis vectors might not be aligned.
    /// </summary>
    /// <param name="planarRotation2">The planar rotation 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation3D GetPlaneAlignmentRotationTo(LinFloat64PlanarRotation3D planarRotation2)
    {
        //TODO: Generalize this to n-dimensions
        return CreateFromRotatedVector(
            GetUnitNormal(),
            planarRotation2.GetUnitNormal()
        );
    }

    /// <summary>
    /// Create a planar rotation that rotates the basis vectors of this
    /// planar rotation into the basis vectors of the given planar rotation
    /// </summary>
    /// <param name="planarRotation2">The planar rotation 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation3D GetBasisAlignmentRotationTo(LinFloat64PlanarRotation3D planarRotation2)
    {
        //var r = this.ToSquareMatrix3().GetPlanarRotation3D();

        //Debug.Assert(
        //    r.NearContains(this) &&
        //    r.RotationAngle.IsNearEqual(RotationAngle)
        //);

        //TODO: Generalize this to n-dimensions
        var r1 = CreateFromRotatedVector(
            BasisVector1,
            planarRotation2.BasisVector1
        );

        var r2 = CreateFromRotatedVector(
            r1.MapVector(BasisVector2),
            planarRotation2.BasisVector2
        );

        var m =
            r2.ToSquareMatrix3() * r1.ToSquareMatrix3();

        return m.GetPlanarRotation3D();
    }

    /// <summary>
    /// Find an intermediate planar rotation that interpolates this into the
    /// given planar rotation
    /// </summary>
    /// <param name="targetRotation">The target rotation.</param>
    /// <param name="tValue">The t value.</param>
    /// <returns>The result.</returns>
    public LinFloat64PlanarRotation3D InterpolateTo(LinFloat64PlanarRotation3D targetRotation, double tValue)
    {
        //var planeRotation = GetPlaneAlignmentRotationTo(targetRotation);
        var planeRotation = GetBasisAlignmentRotationTo(targetRotation);

        // This is only needed if we use plane alignment, not basis alignment
        var angleDelta =
            targetRotation.GetVectorProjectionPolarAngle(
                planeRotation.MapVector(BasisVector1)
            );

        planeRotation = planeRotation.SetRotationAngle(
            tValue.Lerp(planeRotation.RotationAngle).ToPolarAngle()
        );

        var basisVector1 = planeRotation.MapVector(BasisVector1);
        var basisVector2 = planeRotation.MapVector(BasisVector2);

        var rotationAngle = tValue.Lerp(
            RotationAngle,
            targetRotation.RotationAngle.RadiansSubtract(angleDelta.RadiansValue)
        ).ToPolarAngle();

        return new LinFloat64PlanarRotation3D(
            basisVector1,
            basisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Find intermediate planar rotations that interpolate this into the
    /// given planar rotation
    /// </summary>
    /// <param name="targetRotation">The target rotation.</param>
    /// <param name="count">The count.</param>
    /// <param name="isPeriodicRange">The is periodic range.</param>
    /// <returns>The result.</returns>
    public IEnumerable<LinFloat64PlanarRotation3D> InterpolateTo(LinFloat64PlanarRotation3D targetRotation, int count, bool isPeriodicRange = false)
    {
        var planeRotation = GetPlaneAlignmentRotationTo(targetRotation);
        //var planeRotation = GetBasisAlignmentRotationTo(targetRotation);
        var planeRotationAngle = planeRotation.RotationAngle;

        // This is only needed if we use plane alignment, not basis alignment
        var angleDelta =
            targetRotation.BasisVector1.GetUnitVectorsAngle(
                planeRotation.MapVector(BasisVector1)
            );

        var tValueList =
            0d.GetLinearRange(1d, count, isPeriodicRange);

        foreach (var tValue in tValueList)
        {
            var basisRotation =
                planeRotation.SetRotationAngle(
                    tValue.Lerp(planeRotationAngle).ToPolarAngle()
                );

            var basisVector1 = basisRotation.MapVector(BasisVector1);
            var basisVector2 = basisRotation.MapVector(BasisVector2);

            var rotationAngle = tValue.Lerp(
                RotationAngle,
                targetRotation.RotationAngle.RadiansSubtract(angleDelta.RadiansValue)
            ).ToPolarAngle();

            yield return new LinFloat64PlanarRotation3D(
                basisVector1,
                basisVector2,
                rotationAngle
            );
        }
    }

    /// <summary>
    /// Get all planar rotations with the same plane of rotation and different angles
    /// evenly spaced in the range [0, this.RotationAngle]
    /// </summary>
    /// <param name="tValue">The t value.</param>
    /// <param name="invertRotation">The invert rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation3D InterpolateRotationAngle(double tValue, bool invertRotation = false)
    {
        var rotationAngle =
            tValue.Lerp(RotationAngle).ToPolarAngle();

        return SetRotationAngle(rotationAngle, invertRotation);
    }

    /// <summary>
    /// Get all planar rotations with the same plane of rotation and different angles
    /// evenly spaced in the range [0, this.RotationAngle]
    /// </summary>
    /// <param name="count">The count.</param>
    /// <param name="isPeriodicRange">The is periodic range.</param>
    /// <param name="invertRotation">The invert rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<LinFloat64PlanarRotation3D> InterpolateRotationAngle(int count, bool isPeriodicRange = false, bool invertRotation = false)
    {
        var rotationAngleList =
            0d.GetLinearRange(RotationAngle.DegreesValue, count, isPeriodicRange)
                .Select(angle => angle.DegreesToPolarAngle());

        return SetRotationAngle(rotationAngleList, invertRotation);
    }

    /// <summary>
    /// Create a new planar rotation with the same plane and different angle.
    /// If the flag invertRotation is true, this also swaps the two basis vectors
    /// of rotation
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <param name="invertRotation">The invert rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation3D SetRotationAngle(LinFloat64PolarAngle rotationAngle, bool invertRotation = false)
    {
        if (invertRotation)
            return new LinFloat64PlanarRotation3D(
                BasisVector2,
                BasisVector1,
                rotationAngle
            );

        return new LinFloat64PlanarRotation3D(
            BasisVector1,
            BasisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Get all planar rotations with the same plane of rotation and different angles
    /// </summary>
    /// <param name="rotationAngleList">The rotation angle list.</param>
    /// <param name="invertRotation">The invert rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<LinFloat64PlanarRotation3D> SetRotationAngle(IEnumerable<LinFloat64PolarAngle> rotationAngleList, bool invertRotation = false)
    {
        return rotationAngleList.Select(angle =>
            SetRotationAngle(angle, invertRotation)
        );
    }

    /// <summary>
    /// Create the same planar rotation by rotating both basis vectors with
    /// the given angle in the plane of rotation
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation3D RotateBasisVectors(ILinFloat64Angle rotationAngle)
    {
        var (basisVector1, basisVector2) =
            MapBasisVectors(rotationAngle);

        return new LinFloat64PlanarRotation3D(
            basisVector1,
            basisVector2,
            RotationAngle
        );
    }

    /// <summary>
    /// Create the same planar rotation by rotating both basis vectors so
    /// that the first basis vector is aligned with the projection of the
    /// given vector on the plane of rotation
    /// remains the same.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="assumeProjected">The assume projected.</param>
    /// <returns>The result.</returns>
    public LinFloat64PlanarRotation3D AlignBasisVector1(LinFloat64Vector3D vector, bool assumeProjected = false)
    {
        var basisVector1 =
            assumeProjected
                ? vector.ToLinVector3D()
                : GetVectorProjection(vector);

        if (vector.IsNearZero())
            return this;

        basisVector1 = basisVector1.ToUnitLinVector3D();

        var rotationAngle = BasisVector1.GetUnitVectorsAngle(basisVector1);

        return RotateBasisVectors(rotationAngle);
    }

    /// <summary>
    /// Create the same planar rotation by rotating both basis vectors so
    /// that the second basis vector is aligned with the projection of the
    /// given vector on the plane of rotation
    /// remains the same.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="assumeProjected">The assume projected.</param>
    /// <returns>The result.</returns>
    public LinFloat64PlanarRotation3D AlignBasisVector2(LinFloat64Vector3D vector, bool assumeProjected = false)
    {
        var basisVector2 =
            assumeProjected
                ? vector.ToLinVector3D()
                : GetVectorProjection(vector);

        if (vector.IsNearZero())
            return this;

        basisVector2 = basisVector2.ToUnitLinVector3D();

        var rotationAngle = BasisVector2.GetUnitVectorsAngle(basisVector2);

        return RotateBasisVectors(rotationAngle);
    }

    /// <summary>
    /// Gets the inverse planar rotation.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation3D GetInversePlanarRotation()
    {
        return new LinFloat64PlanarRotation3D(
            BasisVector2,
            BasisVector1,
            RotationAngle
        );
    }

    /// <summary>
    /// Gets the inverse planar rotation.
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation3D GetInversePlanarRotation(LinFloat64PolarAngle rotationAngle)
    {
        return new LinFloat64PlanarRotation3D(
            BasisVector2,
            BasisVector1,
            rotationAngle
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64Rotation3D GetInverseRotation()
    {
        return GetInversePlanarRotation();
    }

    /// <summary>
    /// Gets the hyper plane reflection pair.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<LinFloat64HyperPlaneNormalReflection3D> GetHyperPlaneReflectionPair()
    {
        return new Pair<LinFloat64HyperPlaneNormalReflection3D>(
            LinFloat64HyperPlaneNormalReflection3D.Create(BasisVector1),
            LinFloat64HyperPlaneNormalReflection3D.Create(GetMiddleUnitVector1())
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64HyperPlaneNormalReflectionSequence3D ToHyperPlaneReflectionSequence()
    {
        var reflection =
            LinFloat64HyperPlaneNormalReflectionSequence3D.Create();

        var (r1, r2) =
            GetHyperPlaneReflectionPair();

        reflection
            .AppendMap(r1)
            .AppendMap(r2);

        return reflection;
    }
}
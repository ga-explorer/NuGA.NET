using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Reflection;
using NuGA.NET.LinearAlgebra.SubSpaces.SpaceND;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Rotation;

/// <summary>
/// Represents a planar rotation.
/// </summary>
public abstract class LinFloat64PlanarRotation :
    LinFloat64SimpleRotation,
    ILinFloat64PlanarRotation
{
    /// <summary>
    /// The smallest n such that the rotation plane lies in the span of e_0 .. e_{n-1}
    /// (at least 2).
    /// </summary>
    public override int VSpaceDimensions
        => Math.Max(2, Math.Max(BasisVector1.VSpaceDimensions, BasisVector2.VSpaceDimensions));

    /// <summary>
    /// Gets the subspace dimensions.
    /// </summary>
    public int SubspaceDimensions
        => 2;

    /// <summary>
    /// The unit vector where the rotation starts
    /// </summary>
    public abstract LinFloat64Vector BasisVector1 { get; }

    /// <summary>
    /// A scaled version of the orthogonal component (rejection) of
    /// RotatedBasisVector1 relative to BasisVector1
    /// </summary>
    public abstract LinFloat64Vector BasisVector2 { get; }

    /// <summary>
    /// Gets the rotation angle.
    /// </summary>
    public LinFloat64PolarAngle RotationAngle { get; }

    /// <summary>
    /// Gets the rotation angle cos.
    /// </summary>
    public double RotationAngleCos 
        => RotationAngle.CosValue;

    /// <summary>
    /// Gets the rotation angle sin.
    /// </summary>
    public double RotationAngleSin 
        => RotationAngle.SinValue;

    /// <summary>
    /// Gets the basis vectors.
    /// </summary>
    public IEnumerable<LinFloat64Vector> BasisVectors
    {
        get
        {
            yield return BasisVector1;
            yield return BasisVector2;
        }
    }


    /// <summary>
    /// Initializes a new instance of the <see cref="LinFloat64PlanarRotation"/> type.
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    protected LinFloat64PlanarRotation(LinFloat64PolarAngle rotationAngle)
    {
        RotationAngle = rotationAngle;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public sealed override bool IsValid()
    {
        return RotationAngle.IsValid() &&
               BasisVector1.IsValid() &&
               BasisVector2.IsValid() &&
               BasisVector1.IsNearOrthonormalWith(BasisVector2);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public sealed override bool IsIdentity()
    {
        return RotationAngleCos > 0d && RotationAngleSin.IsZero();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public sealed override bool IsNearIdentity(double tolerance = 1e-12d)
    {
        return RotationAngle.IsZeroOrFull(tolerance);
    }


    /// <summary>
    /// Computes the basis Euclidean scalar product.
    /// </summary>
    /// <param name="axisIndex">The axis index.</param>
    /// <returns>The result.</returns>
    public abstract Pair<double> BasisESp(int axisIndex);

    /// <summary>
    /// Computes the basis Euclidean scalar product.
    /// </summary>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    public abstract Pair<double> BasisESp(LinBasisVector axis);

    /// <summary>
    /// Computes the basis Euclidean scalar product.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public abstract Pair<double> BasisESp(LinFloat64Vector vector);

    /// <summary>
    /// Maps the basis vector 1.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract LinFloat64Vector MapBasisVector1();

    /// <summary>
    /// Maps the basis vector 2.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract LinFloat64Vector MapBasisVector2();

    /// <summary>
    /// Maps the basis vector 1.
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    public abstract LinFloat64Vector MapBasisVector1(ILinFloat64Angle rotationAngle);

    /// <summary>
    /// Maps the basis vector 2.
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    public abstract LinFloat64Vector MapBasisVector2(ILinFloat64Angle rotationAngle);

    /// <summary>
    /// Maps the basis vector 1.
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<LinFloat64Vector> MapBasisVector1(ILinFloat64Angle angle1, ILinFloat64Angle angle2)
    {
        return new Pair<LinFloat64Vector>(
            MapBasisVector1(angle1),
            MapBasisVector1(angle2)
        );
    }

    /// <summary>
    /// Maps the basis vector 2.
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<LinFloat64Vector> MapBasisVector2(ILinFloat64Angle angle1, ILinFloat64Angle angle2)
    {
        return new Pair<LinFloat64Vector>(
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
    public Pair<LinFloat64Vector> MapBasisVectors(ILinFloat64Angle rotationAngle)
    {
        return new Pair<LinFloat64Vector>(
            MapBasisVector1(rotationAngle),
            MapBasisVector2(rotationAngle)
        );
    }


    /// <summary>
    /// Gets the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public abstract LinFloat64Vector GetVectorProjection(LinFloat64Vector vector);

    /// <summary>
    /// Gets the vector projection polar angle.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle GetVectorProjectionPolarAngle(LinFloat64Vector vector)
    {
        return LinFloat64PolarAngle.FromVector(BasisESp(vector));
    }

    /// <summary>
    /// Gets the vector rejection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public abstract LinFloat64Vector GetVectorRejection(LinFloat64Vector vector);


    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool NearContains(LinFloat64Vector vector, double tolerance = 1E-12D)
    {
        return GetVectorRejection(vector).IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether this object contains the given element, up to the tolerance.
    /// </summary>
    /// <param name="subspace">The subspace.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool NearContains(ILinFloat64Subspace subspace, double tolerance = Float64Utils.DefaultTolerance)
    {
        return subspace.SubspaceDimensions <= SubspaceDimensions &&
               subspace.BasisVectors.All(v => NearContains(v, tolerance));
    }


    /// <summary>
    /// Maps the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector MapVectorProjection(LinFloat64Vector vector)
    {
        var (vpx, vpy) = BasisESp(vector);

        // Compute the scalar factors of u1, u2
        var u1Scalar = RotationAngleCos * vpx - RotationAngleSin * vpy;
        var u2Scalar = RotationAngleCos * vpy + RotationAngleSin * vpx;

        return LinFloat64VectorComposer
            .Create()
            .SetVector(BasisVector1, u1Scalar)
            .AddVector(BasisVector2, u2Scalar)
            .GetLinVector();
    }

    /// <summary>
    /// Maps the vector projection.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector MapVectorProjection(LinFloat64Vector vector, ILinFloat64Angle rotationAngle)
    {
        var (vpx, vpy) = BasisESp(vector);

        var rotationAngleCos = rotationAngle.CosValue;
        var rotationAngleSin = rotationAngle.SinValue;

        // Compute the scalar factors of u1, u2
        var u1Scalar = rotationAngleCos * vpx - rotationAngleSin * vpy;
        var u2Scalar = rotationAngleCos * vpy + rotationAngleSin * vpx;

        return LinFloat64VectorComposer
            .Create()
            .SetVector(BasisVector1, u1Scalar)
            .AddVector(BasisVector2, u2Scalar)
            .GetLinVector();
    }

    /// <summary>
    /// Maps the planar rotation.
    /// </summary>
    /// <param name="planarRotation">The planar rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation MapPlanarRotation(LinFloat64PlanarRotation planarRotation)
    {
        var basisVector1 = MapVector(planarRotation.BasisVector1);
        var basisVector2 = MapVector(planarRotation.BasisVector2);

        return LinFloat64VectorToVectorRotation.CreateFromOrthonormalVectors(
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
    public LinFloat64Vector GetMiddleUnitVector1()
    {
        return MapBasisVector1(RotationAngle.HalfPolarAngle());
    }

    /// <summary>
    /// Gets the middle unit vector 2.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64Vector GetMiddleUnitVector2()
    {
        return MapBasisVector2(RotationAngle.HalfPolarAngle());
    }


    /// <summary>
    /// Finds two planar rotations that together align the basis of this rotation plane with the
    /// basis of another one: the first takes <see cref="BasisVector1"/> to its target, and the
    /// second takes the rotated <see cref="BasisVector2"/> to its target while keeping the first
    /// target vector fixed. In more than 3 dimensions one planar rotation is not enough.
    /// </summary>
    /// <param name="planarRotation2">The rotation with the target plane basis.</param>
    /// <returns>The pair of planar rotations, in the order they must be applied.</returns>
    public Pair<LinFloat64PlanarRotation> GetBasisAlignmentRotationTo(LinFloat64PlanarRotation planarRotation2)
    {
        var target1 = planarRotation2.BasisVector1;
        var target2 = planarRotation2.BasisVector2;

        var rotation1 = LinFloat64VectorToVectorRotation.CreateFromRotatedVector(BasisVector1, target1);
        var vector2 = rotation1.MapVector(BasisVector2);

        var cos = target2.ESp(vector2);
        var rejection = target2 - vector2 * cos;
        var sin = rejection.L2Norm();

        LinFloat64Vector normal;

        if (sin < 1e-15d)
        {
            // Same or opposite vectors: use any plane that is orthogonal to the first target
            normal = GetUnitNormalTo(target1, vector2);
            sin = 0d;
        }
        else
        {
            normal = rejection / sin;
            normal = normal - vector2 * normal.ESp(vector2);
            normal = (normal - target1 * normal.ESp(target1)).ToUnitLinVector();
        }

        var rotation2 = LinFloat64VectorToVectorRotation.CreateFromOrthonormalVectors(
            vector2,
            normal,
            LinFloat64PolarAngle.FromVector(cos, sin)
        );

        return new Pair<LinFloat64PlanarRotation>(rotation1, rotation2);
    }

    /// <summary>
    /// Finds a unit vector orthogonal to two orthonormal vectors, starting from the basis
    /// vector that is farthest from their plane
    /// </summary>
    private static LinFloat64Vector GetUnitNormalTo(LinFloat64Vector u, LinFloat64Vector v)
    {
        var dimensions = Math.Max(3, Math.Max(u.VSpaceDimensions, v.VSpaceDimensions));

        var index = Enumerable
            .Range(0, dimensions)
            .MinBy(i => u[i] * u[i] + v[i] * v[i]);

        var normal = index.ToLinVector();

        for (var i = 0; i < 2; i++)
            normal = (normal - u * normal.ESp(u) - v * normal.ESp(v)).ToUnitLinVector();

        return normal;
    }

    private LinFloat64PlanarRotation InterpolateTo(Pair<LinFloat64PlanarRotation> alignmentRotations, LinFloat64PlanarRotation targetRotation, double tValue)
    {
        var (r1, r2) = alignmentRotations;

        var rotation1 = r1.SetRotationAngle(tValue.Lerp(r1.RotationAngle).ToPolarAngle());
        var rotation2 = r2.SetRotationAngle(tValue.Lerp(r2.RotationAngle).ToPolarAngle());

        return LinFloat64VectorToVectorRotation.CreateFromOrthonormalVectors(
            rotation2.MapVector(rotation1.MapVector(BasisVector1)),
            rotation2.MapVector(rotation1.MapVector(BasisVector2)),
            tValue.Lerp(RotationAngle, targetRotation.RotationAngle).ToPolarAngle()
        );
    }

    /// <summary>
    /// Interpolates this object to.
    /// </summary>
    /// <param name="targetRotation">The target rotation.</param>
    /// <param name="tValue">The t value.</param>
    /// <returns>The result.</returns>
    public LinFloat64PlanarRotation InterpolateTo(LinFloat64PlanarRotation targetRotation, double tValue)
    {
        return InterpolateTo(
            GetBasisAlignmentRotationTo(targetRotation),
            targetRotation,
            tValue
        );
    }

    /// <summary>
    /// Interpolates this object to.
    /// </summary>
    /// <param name="targetRotation">The target rotation.</param>
    /// <param name="count">The count.</param>
    /// <param name="isPeriodicRange">The is periodic range.</param>
    /// <returns>The result.</returns>
    public IEnumerable<LinFloat64PlanarRotation> InterpolateTo(LinFloat64PlanarRotation targetRotation, int count, bool isPeriodicRange = false)
    {
        var alignmentRotations = GetBasisAlignmentRotationTo(targetRotation);

        var tValueList =
            0d.GetLinearRange(1d, count, isPeriodicRange);

        foreach (var tValue in tValueList)
            yield return InterpolateTo(alignmentRotations, targetRotation, tValue);
    }

    /// <summary>
    /// Get all planar rotations with the same plane of rotation and different angles
    /// evenly spaced in the range [0, this.RotationAngle]
    /// </summary>
    /// <param name="tValue">The t value.</param>
    /// <param name="invertRotation">The invert rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation InterpolateRotationAngle(double tValue, bool invertRotation = false)
    {
        return SetRotationAngle(
            tValue.Lerp(RotationAngle).ToPolarAngle(),
            invertRotation
        );
    }

    /// <summary>
    /// Interpolates the rotation angle.
    /// </summary>
    /// <param name="count">The count.</param>
    /// <param name="isPeriodicRange">The is periodic range.</param>
    /// <param name="invertRotation">The invert rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<LinFloat64PlanarRotation> InterpolateRotationAngle(int count, bool isPeriodicRange = false, bool invertRotation = false)
    {
        var rotationAngleList =
            0d.GetLinearRange(RotationAngle.DegreesValue, count, isPeriodicRange)
                .Select(angle => angle.DegreesToPolarAngle());

        return SetRotationAngle(rotationAngleList, invertRotation);
    }

    /// <summary>
    /// Sets the rotation angle.
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <param name="invertRotation">The invert rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation SetRotationAngle(LinFloat64PolarAngle rotationAngle, bool invertRotation = false)
    {
        if (invertRotation)
            return LinFloat64VectorToVectorRotation.CreateFromOrthonormalVectors(
                BasisVector2,
                BasisVector1,
                rotationAngle
            );

        return LinFloat64VectorToVectorRotation.CreateFromOrthonormalVectors(
            BasisVector1,
            BasisVector2,
            rotationAngle
        );
    }

    /// <summary>
    /// Sets the rotation angle.
    /// </summary>
    /// <param name="rotationAngleList">The rotation angle list.</param>
    /// <param name="invertRotation">The invert rotation.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<LinFloat64PlanarRotation> SetRotationAngle(IEnumerable<LinFloat64PolarAngle> rotationAngleList, bool invertRotation = false)
    {
        return rotationAngleList.Select(angle =>
            SetRotationAngle(angle, invertRotation)
        );
    }

    /// <summary>
    /// Rotates the basis vectors.
    /// </summary>
    /// <param name="rotationAngle">The rotation angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation RotateBasisVectors(ILinFloat64Angle rotationAngle)
    {
        var (basisVector1, basisVector2) =
            MapBasisVectors(rotationAngle);

        return LinFloat64VectorToVectorRotation.CreateFromOrthonormalVectors(
            basisVector1,
            basisVector2,
            RotationAngle
        );
    }

    /// <summary>
    /// Computes the align basis vector 1.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="assumeProjected">The assume projected.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation AlignBasisVector1(LinFloat64Vector vector, bool assumeProjected = false)
    {
        var (x, y) = BasisESp(vector);

        // A vector orthogonal to the plane has no projection to align with
        if (Math.Sqrt(x * x + y * y) <= 1e-12d * vector.L2Norm())
            return this;

        return RotateBasisVectors(
            LinFloat64PolarAngle.FromVector(x, y)
        );
    }

    /// <summary>
    /// Computes the align basis vector 2.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="assumeProjected">The assume projected.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PlanarRotation AlignBasisVector2(LinFloat64Vector vector, bool assumeProjected = false)
    {
        var (x, y) = BasisESp(vector);

        // A vector orthogonal to the plane has no projection to align with
        if (Math.Sqrt(x * x + y * y) <= 1e-12d * vector.L2Norm())
            return this;

        return RotateBasisVectors(
            LinFloat64PolarAngle.FromVector(y, -x)
        );
    }


    /// <summary>
    /// Gets the inverse planar rotation.
    /// </summary>
    /// <returns>The result.</returns>
    public abstract LinFloat64PlanarRotation GetInversePlanarRotation();

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public sealed override LinFloat64SimpleRotation GetInverseSimpleRotation()
    {
        return GetInversePlanarRotation();
    }

    /// <summary>
    /// Gets the hyperplane reflection pair.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<LinFloat64HyperPlaneNormalReflection> GetHyperPlaneReflectionPair()
    {
        return new Pair<LinFloat64HyperPlaneNormalReflection>(
            LinFloat64HyperPlaneNormalReflection.Create(BasisVector1),
            LinFloat64HyperPlaneNormalReflection.Create(GetMiddleUnitVector1())
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override LinFloat64HyperPlaneNormalReflectionSequence ToHyperPlaneReflectionSequence()
    {
        var reflection =
            LinFloat64HyperPlaneNormalReflectionSequence.Create(VSpaceDimensions);

        var (r1, r2) =
            GetHyperPlaneReflectionPair();

        reflection
            .AppendMap(r1)
            .AppendMap(r2);

        return reflection;
    }
}
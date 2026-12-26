using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.Scalars;

namespace NuGA.NET.QuadraticSpaces.Geometry;

using SubTangent = SubspaceTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>;
using SimTangent = SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>;
using BladeArgument = SubspaceArgument<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>;
using EuclideanVectorTangent = VectorTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;
using EuclideanSubspaceTangent = SubspaceTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;
using EuclideanSimilitudeTangent = SimilitudeTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;
using EuclideanSubspaceArgument = SubspaceArgument<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;

// The methods of this file accept points, numbers and blades with rates and return results with rates. Every method takes its
// value from the method with the same name for plain arguments. Arguments without rates count as constants.
public partial class CanonicalCGaGeometricSpace
{
    private ConformalCalculus<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>? _calculus;

    private ConformalCalculus<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude> Calculus => _calculus ??= new(
        new QuadraticSpaceFamily<CanonicalQuadraticSpace, CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>(MinkowskiSpaceBase)
        {
            Metric = DenseMatrix.OfMatrix(MinkowskiSpaceBase.GetMetricMatrix())
        }, EuclideanSpaceBase, false);

    #region Encoders with rates

    /// <summary>The conformal point with rates.</summary>
    public SubTangent Point(VectorArgument point, ScalarArgument? weight = null)
        => Calculus.Point(Point(point.Value, (weight ?? 1).Value), point, weight ?? 1);

    /// <summary>The dual hyperplane n·x = δ with rates.</summary>
    public SubTangent IpnsHyperPlane(VectorArgument normal, ScalarArgument distance, ScalarArgument? weight = null)
        => Calculus.HyperPlane(IpnsHyperPlane(normal.Value, distance.Value, (weight ?? 1).Value), normal, distance, weight ?? 1);

    /// <summary>The dual hypersphere with rates.</summary>
    public SubTangent IpnsHyperSphere(VectorArgument center, ScalarArgument squaredRadius, ScalarArgument? weight = null)
        => Calculus.SphereSeed(IpnsHyperSphere(center.Value, squaredRadius.Value, (weight ?? 1).Value), center, squaredRadius, weight ?? 1, -1);

    /// <summary>The vector e_o + p + ½(|p|² + ρ²)·e_∞ with rates.</summary>
    public SubTangent OpnsRoundSeed(VectorArgument point, ScalarArgument squaredRadius, ScalarArgument? weight = null)
        => Calculus.SphereSeed(OpnsRoundSeed(point.Value, squaredRadius.Value, (weight ?? 1).Value), point, squaredRadius, weight ?? 1, 1);

    /// <summary>A direct direction with rates.</summary>
    public SubTangent OpnsDirection(EuclideanSubspaceArgument attitude, ScalarArgument? weight = null)
        => Calculus.Direction(OpnsDirection(attitude.Value, (weight ?? 1).Value), attitude, weight ?? 1);

    /// <summary>A direct flat with rates.</summary>
    public SubTangent OpnsFlat(VectorArgument center, EuclideanSubspaceArgument attitude, ScalarArgument? weight = null)
        => Calculus.Flat(OpnsFlat(center.Value, attitude.Value, (weight ?? 1).Value), center, attitude, weight ?? 1, true);

    /// <summary>A direct tangent with rates.</summary>
    public SubTangent OpnsTangent(VectorArgument center, EuclideanSubspaceArgument attitude, ScalarArgument? weight = null)
        => Calculus.Round(OpnsTangent(center.Value, attitude.Value, (weight ?? 1).Value), center, attitude, 0, weight ?? 1, 1);

    /// <summary>A direct round with rates.</summary>
    public SubTangent OpnsRound(VectorArgument center, EuclideanSubspaceArgument attitude, ScalarArgument squaredRadius, ScalarArgument? weight = null)
        => Calculus.Round(OpnsRound(center.Value, attitude.Value, squaredRadius.Value, (weight ?? 1).Value), center, attitude, squaredRadius, weight ?? 1, 1);

    /// <summary>The direct flat through points with rates.</summary>
    public SubTangent OpnsFlat(EuclideanQuadraticSpace euclideanSpaceBase, params VectorArgument[] points)
    {
        var (attitude, center) = PointObjects.Flat(Calculus.Call(points.Cast<IGeometryArgument>().ToArray()), euclideanSpaceBase, points);

        return OpnsFlat(center, attitude);
    }

    /// <summary>The direct round through k + 1 points with rates.</summary>
    public SubTangent OpnsRealRound(EuclideanQuadraticSpace euclideanSpaceBase, params VectorArgument[] points)
    {
        var (attitude, center, squaredRadius) = PointObjects.Sphere(Calculus.Call(points.Cast<IGeometryArgument>().ToArray()), euclideanSpaceBase, points);

        return OpnsRound(center, attitude, squaredRadius);
    }

    /// <summary>The direct round through k + 1 points with rates, with the negative of the squared radius.</summary>
    public SubTangent OpnsImaginaryRound(EuclideanQuadraticSpace euclideanSpaceBase, params VectorArgument[] points)
    {
        var (attitude, center, squaredRadius) = PointObjects.Sphere(Calculus.Call(points.Cast<IGeometryArgument>().ToArray()), euclideanSpaceBase, points);

        return OpnsRound(center, attitude, -squaredRadius);
    }

    /// <summary>A dual direction with rates.</summary>
    public SubTangent IpnsDirection(EuclideanSubspaceArgument attitude, ScalarArgument? weight = null)
        => Calculus.Direction(IpnsDirection(attitude.Value, (weight ?? 1).Value), attitude, weight ?? 1);

    /// <summary>A dual flat with rates.</summary>
    public SubTangent IpnsFlat(VectorArgument center, EuclideanSubspaceArgument attitude, ScalarArgument? weight = null)
        => Calculus.Flat(IpnsFlat(center.Value, attitude.Value, (weight ?? 1).Value), center, attitude, weight ?? 1, false);

    /// <summary>A dual tangent with rates.</summary>
    public SubTangent IpnsTangent(VectorArgument center, EuclideanSubspaceArgument attitude, ScalarArgument? weight = null)
        => Calculus.Round(IpnsTangent(center.Value, attitude.Value, (weight ?? 1).Value), center, attitude, 0, weight ?? 1, 1);

    /// <summary>A dual round with rates.</summary>
    public SubTangent IpnsRound(VectorArgument center, EuclideanSubspaceArgument attitude, ScalarArgument squaredRadius, ScalarArgument? weight = null)
        => Calculus.Round(IpnsRound(center.Value, attitude.Value, squaredRadius.Value, (weight ?? 1).Value), center, attitude, squaredRadius, weight ?? 1, -1);

    /// <summary>The dual flat through points with rates.</summary>
    public SubTangent IpnsFlat(EuclideanQuadraticSpace euclideanSpaceBase, params VectorArgument[] points)
    {
        var (attitude, center) = PointObjects.Flat(Calculus.Call(points.Cast<IGeometryArgument>().ToArray()), euclideanSpaceBase, points);

        return IpnsFlat(center, attitude);
    }

    /// <summary>The dual round through k + 1 points with rates.</summary>
    public SubTangent IpnsRealRound(EuclideanQuadraticSpace euclideanSpaceBase, params VectorArgument[] points)
    {
        var (attitude, center, squaredRadius) = PointObjects.Sphere(Calculus.Call(points.Cast<IGeometryArgument>().ToArray()), euclideanSpaceBase, points);

        return IpnsRound(center, attitude, squaredRadius);
    }

    /// <summary>The dual round through k + 1 points with rates, with the negative of the squared radius.</summary>
    public SubTangent IpnsImaginaryRound(EuclideanQuadraticSpace euclideanSpaceBase, params VectorArgument[] points)
    {
        var (attitude, center, squaredRadius) = PointObjects.Sphere(Calculus.Call(points.Cast<IGeometryArgument>().ToArray()), euclideanSpaceBase, points);

        return IpnsRound(center, attitude, -squaredRadius);
    }

    /// <summary>The dual flat with a normal blade and a distance along its first basis vector, with rates.</summary>
    public SubTangent IpnsFlat(ScalarArgument signedDistance, EuclideanSubspaceArgument normal, ScalarArgument? weight = null)
        => Calculus.FlatFromNormal(IpnsFlat(signedDistance.Value, normal.Value, (weight ?? 1).Value), signedDistance, normal, weight ?? 1);

    /// <summary>A Euclidean blade with rates in the conformal space.</summary>
    public SubTangent EuclideanSubspace(EuclideanSubspaceTangent euclideanDirection, bool setUnitWeight = false)
        => Calculus.Embed(EuclideanSubspace(euclideanDirection.Value, setUnitWeight), euclideanDirection, setUnitWeight);

    #endregion

    #region Versors with rates

    /// <summary>A translation with rates.</summary>
    public SimTangent Translation(VectorArgument translationVector)
        => Calculus.Translation(Translation(translationVector.Value), translationVector);

    /// <summary>A translation with rates.</summary>
    public SimTangent PGaTranslation(VectorArgument translationVector)
        => Calculus.Translation(PGaTranslation(translationVector.Value), translationVector);

    /// <summary>The translation between two points with rates.</summary>
    public SimTangent TranslationFromPoints(VectorArgument fromPoint, VectorArgument toPoint)
        => Calculus.TranslationFromPoints(TranslationFromPoints(fromPoint.Value, toPoint.Value), fromPoint, toPoint);

    /// <summary>The translation between two points with rates.</summary>
    public SimTangent PGaTranslationFromPoints(VectorArgument fromPoint, VectorArgument toPoint)
        => Calculus.TranslationFromPoints(PGaTranslationFromPoints(fromPoint.Value, toPoint.Value), fromPoint, toPoint);

    /// <summary>The reflection in the plane n·x = δ with rates.</summary>
    public SimTangent HyperPlaneReflection(VectorArgument normal, ScalarArgument originDistance)
        => Calculus.HyperPlaneReflection(HyperPlaneReflection(normal.Value, originDistance.Value), normal, originDistance);

    /// <summary>The reflection in the plane n·x = δ with rates.</summary>
    public SimTangent PGaHyperPlaneReflection(VectorArgument normal, ScalarArgument originDistance)
        => Calculus.HyperPlaneReflection(PGaHyperPlaneReflection(normal.Value, originDistance.Value), normal, originDistance);

    /// <summary>The reflection in a plane through the origin with rates.</summary>
    public SimTangent OriginHyperPlaneReflection(VectorArgument normal)
        => Calculus.HyperPlaneReflection(OriginHyperPlaneReflection(normal.Value), normal, 0);

    /// <summary>The reflection in a plane through the origin with rates.</summary>
    public SimTangent PGaOriginHyperPlaneReflection(VectorArgument normal)
        => Calculus.HyperPlaneReflection(PGaOriginHyperPlaneReflection(normal.Value), normal, 0);

    /// <summary>The reflection in a point with rates.</summary>
    public SimTangent PointReflection(VectorArgument point)
        => Calculus.Translation(PointReflection(point.Value), point, 2);

    /// <summary>The reflection in a point with rates.</summary>
    public SimTangent PGaPointReflection(VectorArgument point)
        => Calculus.Translation(PGaPointReflection(point.Value), point, 2);

    /// <summary>A transversion with rates.</summary>
    public SimTangent Transversion(VectorArgument transversionVector)
        => Calculus.Transversion(Transversion(transversionVector.Value), transversionVector);

    /// <summary>A scaling about a point with rates.</summary>
    public SimTangent Scaling(VectorArgument center, ScalarArgument scalingFactor)
        => Calculus.Scaling(Scaling(center.Value, scalingFactor.Value), center, scalingFactor);

    /// <summary>A scaling about the origin with rates.</summary>
    public SimTangent Scaling(ScalarArgument scalingFactor)
        => Calculus.Scaling(Scaling(scalingFactor.Value), new DenseVector(EuclideanSpaceBase.Dimensions), scalingFactor);

    /// <summary>A scaling about a point with rates.</summary>
    public SimTangent Dilation(ScalarArgument scalingFactor, VectorArgument center)
        => Calculus.Scaling(Dilation(scalingFactor.Value, center.Value), center, scalingFactor);

    /// <summary>The inversion in a sphere with rates.</summary>
    public SimTangent SphericalInversion(VectorArgument center, ScalarArgument squaredRadius)
        => Calculus.Inversion(SphericalInversion(center.Value, squaredRadius.Value), center, squaredRadius);

    /// <summary>The inversion in a sphere after the reflection in a plane, with rates.</summary>
    public SimTangent CircleReflection(VectorArgument center, ScalarArgument squaredRadius, EuclideanSubspaceArgument plane, ScalarArgument planeOriginDistance)
        => Calculus.CircleReflection(CircleReflection(center.Value, squaredRadius.Value, plane.Value, planeOriginDistance.Value), center, squaredRadius, plane, planeOriginDistance);

    /// <summary>A rotation, a scaling and a translation, with rates.</summary>
    public SimTangent ScaledRigidBodyMotion(ScalarArgument scalingFactor, VectorArgument translationVector, EuclideanSubspaceArgument rotationPlane, ScalarArgument planeOriginDistance, ScalarArgument angle)
        => Calculus.ScaledRigidBodyMotion(ScaledRigidBodyMotion(scalingFactor.Value, translationVector.Value, rotationPlane.Value, planeOriginDistance.Value, angle.Angle), scalingFactor, translationVector, rotationPlane, planeOriginDistance, angle);

    /// <summary>A rotation and a translation, with rates.</summary>
    public SimTangent PGaRigidBodyMotion(VectorArgument translationVector, EuclideanSubspaceArgument rotationPlane, ScalarArgument planeOriginDistance, ScalarArgument angle)
        => Calculus.ScaledRigidBodyMotion(PGaRigidBodyMotion(translationVector.Value, rotationPlane.Value, planeOriginDistance.Value, angle.Angle), 1, translationVector, rotationPlane, planeOriginDistance, angle);

    /// <summary>The flow from a source to a sink, with rates.</summary>
    public SimTangent LoxodromicTransformation(VectorArgument sourcePoint, VectorArgument sinkPoint, ScalarArgument dilationRotationFactor)
        => Calculus.Loxodromic(LoxodromicTransformation(sourcePoint.Value, sinkPoint.Value, dilationRotationFactor.Value), sourcePoint, sinkPoint, dilationRotationFactor);

    /// <summary>A scaling and a translation, with rates.</summary>
    public SimTangent LoxodromicTransformation(VectorArgument translationDirection, ScalarArgument translationDistance, ScalarArgument scalingFactor)
        => Calculus.Loxodromic(LoxodromicTransformation(translationDirection.Value, translationDistance.Value, scalingFactor.Value), translationDirection, translationDistance, scalingFactor);

    /// <summary>The rotation along the circles around a circle, with rates.</summary>
    public SimTangent CircularRotation(VectorArgument center, ScalarArgument squaredRadius, EuclideanSubspaceArgument plane, ScalarArgument planeOriginDistance, ScalarArgument angle)
        => Calculus.CircularRotation(CircularRotation(center.Value, squaredRadius.Value, plane.Value, planeOriginDistance.Value, angle.Angle), center, squaredRadius, plane, planeOriginDistance, angle);

    /// <summary>The rotation along the circles around a circle, with rates.</summary>
    public SimTangent CircularRotation(VectorArgument center, ScalarArgument radius, VectorArgument planeNormal, ScalarArgument angle)
        => Calculus.CircularRotation(CircularRotation(center.Value, radius.Value, planeNormal.Value, angle.Angle), center, radius, planeNormal, angle);

    /// <summary>The rotation by an angle in a plane through the origin, with rates.</summary>
    public SimTangent EuclideanRotationFromPlaneAngle(EuclideanSubspaceArgument plane, ScalarArgument angle)
        => Calculus.RotationFromPlane(EuclideanRotationFromPlaneAngle(plane.Value, angle.Angle), plane, angle);

    /// <summary>The rotation by an angle in a plane through the origin, with rates.</summary>
    public SimTangent PGaEuclideanRotationFromPlaneAngle(EuclideanSubspaceArgument plane, ScalarArgument angle)
        => Calculus.RotationFromPlane(PGaEuclideanRotationFromPlaneAngle(plane.Value, angle.Angle), plane, angle);

    /// <summary>The rotation by an angle in the plane of two vectors, with rates.</summary>
    public SimTangent EuclideanRotationFromPlaneAngle(VectorArgument u, VectorArgument v, ScalarArgument angle)
        => Calculus.RotationFromPlane(EuclideanRotationFromPlaneAngle(u.Value, v.Value, angle.Angle), u, v, angle);

    /// <summary>The rotation by an angle in the plane of two vectors, with rates.</summary>
    public SimTangent PGaEuclideanRotationFromPlaneAngle(VectorArgument u, VectorArgument v, ScalarArgument angle)
        => Calculus.RotationFromPlane(PGaEuclideanRotationFromPlaneAngle(u.Value, v.Value, angle.Angle), u, v, angle);

    /// <summary>A rotation about the origin of the plane, with rates.</summary>
    public SimTangent EuclideanRotation2D(ScalarArgument angle)
        => Calculus.Rotation2D(EuclideanRotation2D(angle.Angle), angle);

    /// <summary>A rotation about the origin of the plane, with rates.</summary>
    public SimTangent PGaEuclideanRotation2D(ScalarArgument angle)
        => Calculus.Rotation2D(PGaEuclideanRotation2D(angle.Angle), angle);

    /// <summary>A rotation about a point of the plane, with rates.</summary>
    public SimTangent EuclideanRotationAroundPoint2D(VectorArgument point, ScalarArgument angle)
        => Calculus.RotationAroundPoint2D(EuclideanRotationAroundPoint2D(point.Value2D, angle.Angle), point, angle);

    /// <summary>A rotation about a point of the plane, with rates.</summary>
    public SimTangent PGaEuclideanRotationAroundPoint2D(VectorArgument point, ScalarArgument angle)
        => Calculus.RotationAroundPoint2D(PGaEuclideanRotationAroundPoint2D(point.Value2D, angle.Angle), point, angle);

    /// <summary>A rotation about an axis through the origin, with rates.</summary>
    public SimTangent EuclideanRotation3D(VectorArgument axisDirection, ScalarArgument angle)
        => Calculus.Rotation3D(EuclideanRotation3D(axisDirection.Value3D, angle.Angle), axisDirection, angle);

    /// <summary>A rotation about an axis through the origin, with rates.</summary>
    public SimTangent PGaEuclideanRotation3D(VectorArgument axisDirection, ScalarArgument angle)
        => Calculus.Rotation3D(PGaEuclideanRotation3D(axisDirection.Value3D, angle.Angle), axisDirection, angle);

    /// <summary>A rotation about an axis through the origin, with rates.</summary>
    public SimTangent EuclideanRotationFromAxisAngle3D(VectorArgument axis, ScalarArgument angle)
        => Calculus.Rotation3D(EuclideanRotationFromAxisAngle3D(axis.Value3D, angle.Angle), axis, angle);

    /// <summary>A rotation about an axis through the origin, with rates.</summary>
    public SimTangent PGaEuclideanRotationFromAxisAngle3D(VectorArgument axis, ScalarArgument angle)
        => Calculus.Rotation3D(PGaEuclideanRotationFromAxisAngle3D(axis.Value3D, angle.Angle), axis, angle);

    /// <summary>A rotation about an axis, with rates.</summary>
    public SimTangent EuclideanRotationAroundAxis3D(VectorArgument axisPoint, VectorArgument axisDirection, ScalarArgument angle)
        => Calculus.RotationAroundAxis3D(EuclideanRotationAroundAxis3D(axisPoint.Value3D, axisDirection.Value3D, angle.Angle), axisPoint, axisDirection, angle);

    /// <summary>A rotation about an axis, with rates.</summary>
    public SimTangent PGaEuclideanRotationAroundAxis3D(VectorArgument axisPoint, VectorArgument axisDirection, ScalarArgument angle)
        => Calculus.RotationAroundAxis3D(PGaEuclideanRotationAroundAxis3D(axisPoint.Value3D, axisDirection.Value3D, angle.Angle), axisPoint, axisDirection, angle);

    /// <summary>A rotation about an axis and a translation along it, with rates.</summary>
    public SimTangent ScrewMotion3D(VectorArgument axisPoint, VectorArgument axisDirection, ScalarArgument angle, ScalarArgument translationDistance)
        => Calculus.ScrewMotion3D(ScrewMotion3D(axisPoint.Value3D, axisDirection.Value3D, angle.Angle, translationDistance.Value), axisPoint, axisDirection, angle, translationDistance);

    /// <summary>A rotation about an axis and a translation along it, with rates.</summary>
    public SimTangent PGaScrewMotion3D(VectorArgument axisPoint, VectorArgument axisDirection, ScalarArgument angle, ScalarArgument translationDistance)
        => Calculus.ScrewMotion3D(PGaScrewMotion3D(axisPoint.Value3D, axisDirection.Value3D, angle.Angle, translationDistance.Value), axisPoint, axisDirection, angle, translationDistance);

    /// <summary>The half turn about a line, with rates.</summary>
    public SimTangent PGaLineReflection3D(VectorArgument pointOnLine, VectorArgument lineDirection)
        => Calculus.RotationAroundAxis3D(PGaLineReflection3D(pointOnLine.Value3D, lineDirection.Value3D), pointOnLine, lineDirection, Math.PI);

    /// <summary>A reflection in a plane and a translation along it, with rates.</summary>
    public SimTangent PGaGlideReflection(VectorArgument normal, ScalarArgument originDistance, VectorArgument translationVector)
        => Calculus.GlideReflection(PGaGlideReflection(normal.Value, originDistance.Value, translationVector.Value), normal, originDistance, translationVector);

    /// <summary>The motor that moves one plane to another, with rates.</summary>
    public SimTangent PGaMotorToAlignPlanes(VectorArgument normalA, ScalarArgument distanceA, VectorArgument normalB, ScalarArgument distanceB)
        => Calculus.AlignPlanes(PGaMotorToAlignPlanes(normalA.Value, distanceA.Value, normalB.Value, distanceB.Value), normalA, distanceA, normalB, distanceB, true);

    /// <summary>The conformal versor of a Euclidean rotation with rates.</summary>
    /// <param name="rotation">A similitude of the Euclidean space with the scaling factor 1.</param>
    public SimTangent EuclideanRotation(EuclideanSimilitudeTangent rotation)
        => Calculus.Rotation(EuclideanRotation(rotation.Value.GetIsometryMatrix()), rotation);

    /// <summary>The conformal versor of a Euclidean rotation with rates.</summary>
    /// <param name="rotation">A similitude of the Euclidean space with the scaling factor 1.</param>
    public SimTangent PGaEuclideanRotation(EuclideanSimilitudeTangent rotation)
        => Calculus.Rotation(PGaEuclideanRotation(rotation.Value.GetIsometryMatrix()), rotation);

    /// <summary>The conformal versor of a Euclidean similitude with rates.</summary>
    public SimTangent EuclideanSimilitude(EuclideanSimilitudeTangent similitude)
        => Calculus.Similitude(EuclideanSimilitude(similitude.Value), similitude);

    #endregion

    #region Motions

    /// <summary>The map x ↦ s·R·x + t of a versor that maps planes to planes.</summary>
    /// <exception cref="ArgumentException">The versor is not a Euclidean similarity.</exception>
    public EuclideanMotion DecodeMotion(CanonicalSimilitude cgaVersor) => Calculus.DecodeMotion(cgaVersor);

    /// <summary>The velocity of a moving body along a direction, from a versor with rates that is a Euclidean similarity.</summary>
    /// <param name="cgaVersor">The position of the body.</param>
    /// <param name="direction">The number of the direction, counted from 1.</param>
    /// <param name="inBody">True for the velocity in the frame of the body, false for the fixed frame.</param>
    public RigidVelocity GetVelocity(SimTangent cgaVersor, int direction = 1, bool inBody = false)
        => Calculus.GetVelocity(cgaVersor, direction, inBody);

    internal VersorAdapter<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude> GetVersorAdapter() => new(
        m => Translation(m.Translation).Compose(EuclideanRotation(m.Rotation)).Compose(Scaling(m.ScalingFactor)),
        DecodeMotion,
        m => MinkowskiSpaceBase.SimilitudeFromIsometryMatrix(Calculus.FromNullMatrix(m), 1),
        v => Calculus.ToNullMatrix(v.GetIsometryMatrix()),
        Calculus.OfField
    );

    #endregion

    #region Decoders with rates

    /// <summary>The parts of a direct direction with their rates.</summary>
    public CGaBladeComponentsTangent DecodeOpnsDirection(BladeArgument cgaBlade)
        => Decode(CGaBladeKind.Direction, false, cgaBlade, DecodeOpnsDirection(cgaBlade.Value));

    /// <summary>The parts of a direct hyperplane with their rates.</summary>
    public CGaBladeComponentsTangent DecodeOpnsHyperPlane(BladeArgument cgaBlade, VectorArgument? probePoint = null)
        => Decode(CGaBladeKind.Flat, false, cgaBlade, DecodeOpnsHyperPlane(cgaBlade.Value, probePoint?.Value), probePoint);

    /// <summary>The parts of a direct flat with their rates.</summary>
    public CGaBladeComponentsTangent DecodeOpnsFlat(BladeArgument cgaBlade, VectorArgument? probePoint = null)
        => Decode(CGaBladeKind.Flat, false, cgaBlade, DecodeOpnsFlat(cgaBlade.Value, probePoint?.Value), probePoint);

    /// <summary>The parts of a direct tangent with their rates.</summary>
    public CGaBladeComponentsTangent DecodeOpnsTangent(BladeArgument cgaBlade)
        => Decode(CGaBladeKind.Tangent, false, cgaBlade, DecodeOpnsTangent(cgaBlade.Value));

    /// <summary>The parts of a direct hypersphere with their rates.</summary>
    public CGaBladeComponentsTangent DecodeOpnsHyperSphere(BladeArgument cgaBlade)
        => Decode(CGaBladeKind.Round, false, cgaBlade, DecodeOpnsHyperSphere(cgaBlade.Value));

    /// <summary>The parts of a direct round with their rates.</summary>
    public CGaBladeComponentsTangent DecodeOpnsRound(BladeArgument cgaBlade)
        => Decode(CGaBladeKind.Round, false, cgaBlade, DecodeOpnsRound(cgaBlade.Value));

    /// <summary>The parts of a direct blade with their rates. The value decides the kind of the blade.</summary>
    public CGaBladeComponentsTangent DecodeOpnsBlade(BladeArgument cgaBlade, VectorArgument? probePoint = null)
        => Decode(GetOpnsBladeKind(cgaBlade.Value), false, cgaBlade, DecodeOpnsBlade(cgaBlade.Value, probePoint?.Value), probePoint);

    /// <summary>The parts of a dual direction with their rates.</summary>
    public CGaBladeComponentsTangent DecodeIpnsDirection(BladeArgument cgaBlade)
        => Decode(CGaBladeKind.Direction, true, cgaBlade, DecodeIpnsDirection(cgaBlade.Value));

    /// <summary>The parts of a dual hyperplane with their rates.</summary>
    public CGaBladeComponentsTangent DecodeIpnsHyperPlane(BladeArgument cgaBlade, VectorArgument? probePoint = null)
        => Decode(CGaBladeKind.Flat, true, cgaBlade, DecodeIpnsHyperPlane(cgaBlade.Value, probePoint?.Value), probePoint);

    /// <summary>The parts of a dual flat with their rates.</summary>
    public CGaBladeComponentsTangent DecodeIpnsFlat(BladeArgument cgaBlade, VectorArgument? probePoint = null)
        => Decode(CGaBladeKind.Flat, true, cgaBlade, DecodeIpnsFlat(cgaBlade.Value, probePoint?.Value), probePoint);

    /// <summary>The parts of a dual tangent with their rates.</summary>
    public CGaBladeComponentsTangent DecodeIpnsTangent(BladeArgument cgaBlade)
        => Decode(CGaBladeKind.Tangent, true, cgaBlade, DecodeIpnsTangent(cgaBlade.Value));

    /// <summary>The parts of a dual hypersphere with their rates.</summary>
    public CGaBladeComponentsTangent DecodeIpnsHyperSphere(BladeArgument cgaBlade)
        => Decode(CGaBladeKind.Round, true, cgaBlade, DecodeIpnsHyperSphere(cgaBlade.Value));

    /// <summary>The parts of a dual round with their rates.</summary>
    public CGaBladeComponentsTangent DecodeIpnsRound(BladeArgument cgaBlade)
        => Decode(CGaBladeKind.Round, true, cgaBlade, DecodeIpnsRound(cgaBlade.Value));

    /// <summary>The parts of a dual blade with their rates. The value decides the kind of the blade.</summary>
    public CGaBladeComponentsTangent DecodeIpnsBlade(BladeArgument cgaBlade, VectorArgument? probePoint = null)
        => Decode(GetIpnsBladeKind(cgaBlade.Value), true, cgaBlade, DecodeIpnsBlade(cgaBlade.Value, probePoint?.Value), probePoint);

    /// <summary>The Euclidean attitude of a direct direction with its rates.</summary>
    public EuclideanSubspaceTangent DecodeOpnsDirectionVGaAttitude(SubTangent cgaBlade) => DecodeOpnsDirection(cgaBlade).Attitude;

    /// <summary>The Euclidean normal of a direct direction with its rates.</summary>
    public EuclideanSubspaceTangent DecodeOpnsDirectionVGaNormal(SubTangent cgaBlade) => DecodeOpnsDirection(cgaBlade).Normal;

    /// <summary>The weight of a direct direction with its rates.</summary>
    public Float64ScalarJet DecodeOpnsDirectionWeight(SubTangent cgaBlade) => DecodeOpnsDirection(cgaBlade).Weight;

    /// <summary>The Euclidean attitude of a direct hyperplane with its rates.</summary>
    public EuclideanSubspaceTangent DecodeOpnsHyperPlaneVGaAttitude(SubTangent cgaBlade) => DecodeOpnsHyperPlane(cgaBlade).Attitude;

    /// <summary>The Euclidean normal of a direct hyperplane with its rates.</summary>
    public EuclideanSubspaceTangent DecodeOpnsHyperPlaneVGaNormal(SubTangent cgaBlade) => DecodeOpnsHyperPlane(cgaBlade).Normal;

    /// <summary>The weight of a direct hyperplane with its rates.</summary>
    public Float64ScalarJet DecodeOpnsHyperPlaneWeight(SubTangent cgaBlade) => DecodeOpnsHyperPlane(cgaBlade).Weight;

    /// <summary>The centre of a direct hyperplane with its rates.</summary>
    public EuclideanVectorTangent DecodeOpnsHyperPlaneCenter(SubTangent cgaBlade, VectorArgument? probePoint = null)
        => DecodeOpnsHyperPlane(cgaBlade, probePoint).Center;

    /// <summary>The Euclidean attitude of a direct flat with its rates.</summary>
    public EuclideanSubspaceTangent DecodeOpnsFlatVGaAttitude(SubTangent cgaBlade) => DecodeOpnsFlat(cgaBlade).Attitude;

    /// <summary>The Euclidean normal of a direct flat with its rates.</summary>
    public EuclideanSubspaceTangent DecodeOpnsFlatVGaNormal(SubTangent cgaBlade) => DecodeOpnsFlat(cgaBlade).Normal;

    /// <summary>The weight of a direct flat with its rates.</summary>
    public Float64ScalarJet DecodeOpnsFlatWeight(SubTangent cgaBlade) => DecodeOpnsFlat(cgaBlade).Weight;

    /// <summary>The centre of a direct flat with its rates.</summary>
    public EuclideanVectorTangent DecodeOpnsFlatCenter(SubTangent cgaBlade, VectorArgument? probePoint = null)
        => DecodeOpnsFlat(cgaBlade, probePoint).Center;

    /// <summary>The Euclidean attitude of a direct tangent with its rates.</summary>
    public EuclideanSubspaceTangent DecodeOpnsTangentVGaAttitude(SubTangent cgaBlade) => DecodeOpnsTangent(cgaBlade).Attitude;

    /// <summary>The Euclidean normal of a direct tangent with its rates.</summary>
    public EuclideanSubspaceTangent DecodeOpnsTangentVGaNormal(SubTangent cgaBlade) => DecodeOpnsTangent(cgaBlade).Normal;

    /// <summary>The weight of a direct tangent with its rates.</summary>
    public Float64ScalarJet DecodeOpnsTangentWeight(SubTangent cgaBlade) => DecodeOpnsTangent(cgaBlade).Weight;

    /// <summary>The centre of a direct tangent with its rates.</summary>
    public EuclideanVectorTangent DecodeOpnsTangentCenter(SubTangent cgaBlade)
        => DecodeOpnsTangent(cgaBlade).Center;

    /// <summary>The Euclidean attitude of a direct hypersphere with its rates.</summary>
    public EuclideanSubspaceTangent DecodeOpnsHyperSphereVGaAttitude(SubTangent cgaBlade) => DecodeOpnsHyperSphere(cgaBlade).Attitude;

    /// <summary>The Euclidean normal of a direct hypersphere with its rates.</summary>
    public EuclideanSubspaceTangent DecodeOpnsHyperSphereVGaNormal(SubTangent cgaBlade) => DecodeOpnsHyperSphere(cgaBlade).Normal;

    /// <summary>The weight of a direct hypersphere with its rates.</summary>
    public Float64ScalarJet DecodeOpnsHyperSphereWeight(SubTangent cgaBlade) => DecodeOpnsHyperSphere(cgaBlade).Weight;

    /// <summary>The centre of a direct hypersphere with its rates.</summary>
    public EuclideanVectorTangent DecodeOpnsHyperSphereCenter(SubTangent cgaBlade)
        => DecodeOpnsHyperSphere(cgaBlade).Center;

    /// <summary>The squared radius of a direct hypersphere with its rates.</summary>
    public Float64ScalarJet DecodeOpnsHyperSphereSquaredRadius(SubTangent cgaBlade) => DecodeOpnsHyperSphere(cgaBlade).SquaredRadius;

    /// <summary>The Euclidean attitude of a direct round with its rates.</summary>
    public EuclideanSubspaceTangent DecodeOpnsRoundVGaAttitude(SubTangent cgaBlade) => DecodeOpnsRound(cgaBlade).Attitude;

    /// <summary>The Euclidean normal of a direct round with its rates.</summary>
    public EuclideanSubspaceTangent DecodeOpnsRoundVGaNormal(SubTangent cgaBlade) => DecodeOpnsRound(cgaBlade).Normal;

    /// <summary>The weight of a direct round with its rates.</summary>
    public Float64ScalarJet DecodeOpnsRoundWeight(SubTangent cgaBlade) => DecodeOpnsRound(cgaBlade).Weight;

    /// <summary>The centre of a direct round with its rates.</summary>
    public EuclideanVectorTangent DecodeOpnsRoundCenter(SubTangent cgaBlade)
        => DecodeOpnsRound(cgaBlade).Center;

    /// <summary>The squared radius of a direct round with its rates.</summary>
    public Float64ScalarJet DecodeOpnsRoundSquaredRadius(SubTangent cgaBlade) => DecodeOpnsRound(cgaBlade).SquaredRadius;

    /// <summary>The Euclidean attitude of a direct blade with its rates.</summary>
    public EuclideanSubspaceTangent DecodeOpnsBladeVGaAttitude(SubTangent cgaBlade) => DecodeOpnsBlade(cgaBlade).Attitude;

    /// <summary>The Euclidean normal of a direct blade with its rates.</summary>
    public EuclideanSubspaceTangent DecodeOpnsBladeVGaNormal(SubTangent cgaBlade) => DecodeOpnsBlade(cgaBlade).Normal;

    /// <summary>The weight of a direct blade with its rates.</summary>
    public Float64ScalarJet DecodeOpnsBladeWeight(SubTangent cgaBlade) => DecodeOpnsBlade(cgaBlade).Weight;

    /// <summary>The centre of a direct blade with its rates.</summary>
    public EuclideanVectorTangent DecodeOpnsBladeCenter(SubTangent cgaBlade, VectorArgument? probePoint = null)
        => DecodeOpnsBlade(cgaBlade, probePoint).Center;

    /// <summary>The squared radius of a direct blade with its rates.</summary>
    public Float64ScalarJet DecodeOpnsBladeSquaredRadius(SubTangent cgaBlade) => DecodeOpnsBlade(cgaBlade).SquaredRadius;

    /// <summary>The Euclidean attitude of a dual direction with its rates.</summary>
    public EuclideanSubspaceTangent DecodeIpnsDirectionVGaAttitude(SubTangent cgaBlade) => DecodeIpnsDirection(cgaBlade).Attitude;

    /// <summary>The Euclidean normal of a dual direction with its rates.</summary>
    public EuclideanSubspaceTangent DecodeIpnsDirectionVGaNormal(SubTangent cgaBlade) => DecodeIpnsDirection(cgaBlade).Normal;

    /// <summary>The weight of a dual direction with its rates.</summary>
    public Float64ScalarJet DecodeIpnsDirectionWeight(SubTangent cgaBlade) => DecodeIpnsDirection(cgaBlade).Weight;

    /// <summary>The Euclidean attitude of a dual hyperplane with its rates.</summary>
    public EuclideanSubspaceTangent DecodeIpnsHyperPlaneVGaAttitude(SubTangent cgaBlade) => DecodeIpnsHyperPlane(cgaBlade).Attitude;

    /// <summary>The Euclidean normal of a dual hyperplane with its rates.</summary>
    public EuclideanSubspaceTangent DecodeIpnsHyperPlaneVGaNormal(SubTangent cgaBlade) => DecodeIpnsHyperPlane(cgaBlade).Normal;

    /// <summary>The weight of a dual hyperplane with its rates.</summary>
    public Float64ScalarJet DecodeIpnsHyperPlaneWeight(SubTangent cgaBlade) => DecodeIpnsHyperPlane(cgaBlade).Weight;

    /// <summary>The centre of a dual hyperplane with its rates.</summary>
    public EuclideanVectorTangent DecodeIpnsHyperPlaneCenter(SubTangent cgaBlade, VectorArgument? probePoint = null)
        => DecodeIpnsHyperPlane(cgaBlade, probePoint).Center;

    /// <summary>The Euclidean attitude of a dual flat with its rates.</summary>
    public EuclideanSubspaceTangent DecodeIpnsFlatVGaAttitude(SubTangent cgaBlade) => DecodeIpnsFlat(cgaBlade).Attitude;

    /// <summary>The Euclidean normal of a dual flat with its rates.</summary>
    public EuclideanSubspaceTangent DecodeIpnsFlatVGaNormal(SubTangent cgaBlade) => DecodeIpnsFlat(cgaBlade).Normal;

    /// <summary>The weight of a dual flat with its rates.</summary>
    public Float64ScalarJet DecodeIpnsFlatWeight(SubTangent cgaBlade) => DecodeIpnsFlat(cgaBlade).Weight;

    /// <summary>The centre of a dual flat with its rates.</summary>
    public EuclideanVectorTangent DecodeIpnsFlatCenter(SubTangent cgaBlade, VectorArgument? probePoint = null)
        => DecodeIpnsFlat(cgaBlade, probePoint).Center;

    /// <summary>The Euclidean attitude of a dual tangent with its rates.</summary>
    public EuclideanSubspaceTangent DecodeIpnsTangentVGaAttitude(SubTangent cgaBlade) => DecodeIpnsTangent(cgaBlade).Attitude;

    /// <summary>The Euclidean normal of a dual tangent with its rates.</summary>
    public EuclideanSubspaceTangent DecodeIpnsTangentVGaNormal(SubTangent cgaBlade) => DecodeIpnsTangent(cgaBlade).Normal;

    /// <summary>The weight of a dual tangent with its rates.</summary>
    public Float64ScalarJet DecodeIpnsTangentWeight(SubTangent cgaBlade) => DecodeIpnsTangent(cgaBlade).Weight;

    /// <summary>The centre of a dual tangent with its rates.</summary>
    public EuclideanVectorTangent DecodeIpnsTangentCenter(SubTangent cgaBlade)
        => DecodeIpnsTangent(cgaBlade).Center;

    /// <summary>The Euclidean attitude of a dual hypersphere with its rates.</summary>
    public EuclideanSubspaceTangent DecodeIpnsHyperSphereVGaAttitude(SubTangent cgaBlade) => DecodeIpnsHyperSphere(cgaBlade).Attitude;

    /// <summary>The Euclidean normal of a dual hypersphere with its rates.</summary>
    public EuclideanSubspaceTangent DecodeIpnsHyperSphereVGaNormal(SubTangent cgaBlade) => DecodeIpnsHyperSphere(cgaBlade).Normal;

    /// <summary>The weight of a dual hypersphere with its rates.</summary>
    public Float64ScalarJet DecodeIpnsHyperSphereWeight(SubTangent cgaBlade) => DecodeIpnsHyperSphere(cgaBlade).Weight;

    /// <summary>The centre of a dual hypersphere with its rates.</summary>
    public EuclideanVectorTangent DecodeIpnsHyperSphereCenter(SubTangent cgaBlade)
        => DecodeIpnsHyperSphere(cgaBlade).Center;

    /// <summary>The squared radius of a dual hypersphere with its rates.</summary>
    public Float64ScalarJet DecodeIpnsHyperSphereSquaredRadius(SubTangent cgaBlade) => DecodeIpnsHyperSphere(cgaBlade).SquaredRadius;

    /// <summary>The Euclidean attitude of a dual round with its rates.</summary>
    public EuclideanSubspaceTangent DecodeIpnsRoundVGaAttitude(SubTangent cgaBlade) => DecodeIpnsRound(cgaBlade).Attitude;

    /// <summary>The Euclidean normal of a dual round with its rates.</summary>
    public EuclideanSubspaceTangent DecodeIpnsRoundVGaNormal(SubTangent cgaBlade) => DecodeIpnsRound(cgaBlade).Normal;

    /// <summary>The weight of a dual round with its rates.</summary>
    public Float64ScalarJet DecodeIpnsRoundWeight(SubTangent cgaBlade) => DecodeIpnsRound(cgaBlade).Weight;

    /// <summary>The centre of a dual round with its rates.</summary>
    public EuclideanVectorTangent DecodeIpnsRoundCenter(SubTangent cgaBlade)
        => DecodeIpnsRound(cgaBlade).Center;

    /// <summary>The squared radius of a dual round with its rates.</summary>
    public Float64ScalarJet DecodeIpnsRoundSquaredRadius(SubTangent cgaBlade) => DecodeIpnsRound(cgaBlade).SquaredRadius;

    /// <summary>The Euclidean attitude of a dual blade with its rates.</summary>
    public EuclideanSubspaceTangent DecodeIpnsBladeVGaAttitude(SubTangent cgaBlade) => DecodeIpnsBlade(cgaBlade).Attitude;

    /// <summary>The Euclidean normal of a dual blade with its rates.</summary>
    public EuclideanSubspaceTangent DecodeIpnsBladeVGaNormal(SubTangent cgaBlade) => DecodeIpnsBlade(cgaBlade).Normal;

    /// <summary>The weight of a dual blade with its rates.</summary>
    public Float64ScalarJet DecodeIpnsBladeWeight(SubTangent cgaBlade) => DecodeIpnsBlade(cgaBlade).Weight;

    /// <summary>The centre of a dual blade with its rates.</summary>
    public EuclideanVectorTangent DecodeIpnsBladeCenter(SubTangent cgaBlade, VectorArgument? probePoint = null)
        => DecodeIpnsBlade(cgaBlade, probePoint).Center;

    /// <summary>The squared radius of a dual blade with its rates.</summary>
    public Float64ScalarJet DecodeIpnsBladeSquaredRadius(SubTangent cgaBlade) => DecodeIpnsBlade(cgaBlade).SquaredRadius;

    private CGaBladeComponentsTangent Decode(
        CGaBladeKind kind, bool isIpns, BladeArgument blade, CanonicalCGaBladeComponents value, VectorArgument? probePoint = null)
        => Calculus.Decode(kind, isIpns, blade, value.GetVGaAttitude(), value.GetVGaNormal(), value.Center, value.SquaredRadius, probePoint);

    /// <summary>The distance from a point to a direct flat with its rates.</summary>
    /// <exception cref="ArgumentException">The distance is zero, where it has no derivative.</exception>
    public Float64ScalarJet OpnsFlatDistanceToPoint(BladeArgument cgaBlade, VectorArgument point) => Calculus.Distance(
        OpnsFlatDistanceToPoint(cgaBlade.Value, point.Value), false, cgaBlade, point, (x, p) => DecodeOpnsFlat(x, p));

    /// <summary>The distance from a point to a direct tangent with its rates.</summary>
    /// <exception cref="ArgumentException">The distance is zero, where it has no derivative.</exception>
    public Float64ScalarJet OpnsTangentDistanceToPoint(BladeArgument cgaBlade, VectorArgument point) => Calculus.Distance(
        OpnsTangentDistanceToPoint(cgaBlade.Value, point.Value), false, cgaBlade, point, (x, p) => DecodeOpnsTangent(x));

    /// <summary>The distance from a point to a direct round with its rates.</summary>
    /// <exception cref="ArgumentException">The distance is zero, where it has no derivative.</exception>
    public Float64ScalarJet OpnsRoundDistanceToPoint(BladeArgument cgaBlade, VectorArgument point) => Calculus.Distance(
        OpnsRoundDistanceToPoint(cgaBlade.Value, point.Value), false, cgaBlade, point, (x, p) => DecodeOpnsRound(x));

    /// <summary>The distance from a point to a dual flat with its rates.</summary>
    /// <exception cref="ArgumentException">The distance is zero, where it has no derivative.</exception>
    public Float64ScalarJet IpnsFlatDistanceToPoint(BladeArgument cgaBlade, VectorArgument point) => Calculus.Distance(
        IpnsFlatDistanceToPoint(cgaBlade.Value, point.Value), true, cgaBlade, point, (x, p) => DecodeIpnsFlat(x, p));

    /// <summary>The distance from a point to a dual tangent with its rates.</summary>
    /// <exception cref="ArgumentException">The distance is zero, where it has no derivative.</exception>
    public Float64ScalarJet IpnsTangentDistanceToPoint(BladeArgument cgaBlade, VectorArgument point) => Calculus.Distance(
        IpnsTangentDistanceToPoint(cgaBlade.Value, point.Value), true, cgaBlade, point, (x, p) => DecodeIpnsTangent(x));

    /// <summary>The distance from a point to a dual round with its rates.</summary>
    /// <exception cref="ArgumentException">The distance is zero, where it has no derivative.</exception>
    public Float64ScalarJet IpnsRoundDistanceToPoint(BladeArgument cgaBlade, VectorArgument point) => Calculus.Distance(
        IpnsRoundDistanceToPoint(cgaBlade.Value, point.Value), true, cgaBlade, point, (x, p) => DecodeIpnsRound(x));

    #endregion
}

using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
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
using BivectorTangent = BivectorTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>;
using EuclideanVectorTangent = VectorTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;
using EuclideanSubspaceTangent = SubspaceTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;
using EuclideanSimilitudeTangent = SimilitudeTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;
using EuclideanSubspaceArgument = SubspaceArgument<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;

/// <summary>The parts of a hyperplane n·x + δ = 0 with their rates.</summary>
/// <param name="Normal">The unit normal n.</param>
/// <param name="OriginDistance">The number δ.</param>
/// <param name="Weight">The weight of the blade.</param>
public sealed record PGaPlaneTangent(EuclideanVectorTangent Normal, Float64ScalarJet OriginDistance, Float64ScalarJet Weight);

/// <summary>The parts of a line of the three-dimensional space with their rates.</summary>
/// <param name="Direction">The unit direction d.</param>
/// <param name="Moment">The moment c × d for any point c of the line.</param>
/// <param name="Weight">The weight of the blade.</param>
public sealed record PGaLineTangent(EuclideanVectorTangent Direction, EuclideanVectorTangent Moment, Float64ScalarJet Weight);

/// <summary>The parts of a finite flat with their rates.</summary>
/// <param name="Attitude">The Euclidean attitude, which has the weight of the flat.</param>
/// <param name="Center">The point of the flat nearest to the probe point.</param>
public sealed record PGaFlatTangent(EuclideanSubspaceTangent Attitude, EuclideanVectorTangent Center);

// The methods of this file accept points, numbers and blades with rates and return results with rates. Every method takes its
// value from the method with the same name for plain arguments. Arguments without rates count as constants.
public partial class PGaGeometricSpace
{
    private ProjectiveCalculus? _calculus;

    private ProjectiveCalculus Calculus => _calculus ??= new ProjectiveCalculus(
        new QuadraticSpaceFamily<CanonicalQuadraticSpace, CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>(GalileanSpaceBase)
        {
            Metric = DenseMatrix.OfMatrix(GalileanSpaceBase.GetMetricMatrix())
        }, EuclideanSpaceBase);

    #region Encoders with rates

    /// <summary>A point with rates.</summary>
    public SubTangent Point(VectorArgument position, ScalarArgument? weight = null)
        => Calculus.Point(Point(position.Value, (weight ?? 1).Value), position, weight ?? 1);

    /// <summary>The hyperplane n·x + δ = 0 with rates.</summary>
    public SubTangent HyperPlane(VectorArgument normal, ScalarArgument originDistance, ScalarArgument? weight = null)
        => Calculus.HyperPlane(HyperPlane(normal.Value, originDistance.Value, (weight ?? 1).Value), normal, originDistance, weight ?? 1);

    /// <summary>An ideal point with rates.</summary>
    public SubTangent Direction(VectorArgument direction, ScalarArgument? weight = null)
        => Calculus.Direction(Direction(direction.Value, (weight ?? 1).Value), direction, weight ?? 1);

    /// <summary>The Hodge dual of an ideal point with rates.</summary>
    public SubTangent DualDirection(VectorArgument direction, ScalarArgument? weight = null)
        => Calculus.HyperPlane(DualDirection(direction.Value, (weight ?? 1).Value), direction, 0, weight ?? 1);

    /// <summary>A flat with rates.</summary>
    public SubTangent Flat(VectorArgument center, EuclideanSubspaceArgument attitude, ScalarArgument? weight = null)
        => Calculus.Flat(Flat(center.Value, attitude.Value, (weight ?? 1).Value), center, attitude, weight ?? 1);

    /// <summary>The line through a point with a direction, with rates.</summary>
    public SubTangent Line(VectorArgument position, VectorArgument direction, ScalarArgument? weight = null)
        => Calculus.Line(Line(position.Value, direction.Value, (weight ?? 1).Value), position, direction, weight ?? 1);

    /// <summary>The line with a direction and a moment, with rates. The moment is c × d for any point c of the line.</summary>
    public SubTangent LineFromPlucker(VectorArgument direction, VectorArgument moment, ScalarArgument? weight = null)
        => Calculus.LineFromPlucker(Line((ILinFloat64Vector3D)direction.Value3D, moment.Value3D, (weight ?? 1).Value), direction, moment, weight ?? 1);

    /// <summary>The ideal line of the planes with a normal, with rates.</summary>
    public SubTangent IdealLine(VectorArgument normalDirection, ScalarArgument? weight = null)
        => Calculus.IdealLine(IdealLine(normalDirection.Value, (weight ?? 1).Value), normalDirection, weight ?? 1);

    /// <summary>The Hodge dual of a point with rates.</summary>
    public SubTangent DualPoint(VectorArgument position, ScalarArgument? weight = null) => Point(position, weight).HodgeDual();

    /// <summary>The Hodge dual of a hyperplane with rates.</summary>
    public SubTangent DualHyperPlane(VectorArgument normal, ScalarArgument originDistance, ScalarArgument? weight = null) => HyperPlane(normal, originDistance, weight).HodgeDual();

    /// <summary>The Hodge dual of a line with rates.</summary>
    public SubTangent DualLine(VectorArgument position, VectorArgument direction, ScalarArgument? weight = null) => Line(position, direction, weight).HodgeDual();

    /// <summary>The Hodge dual of a flat with rates.</summary>
    public SubTangent DualFlat(VectorArgument center, EuclideanSubspaceArgument attitude, ScalarArgument? weight = null) => Flat(center, attitude, weight).HodgeDual();

    /// <summary>The flat through points with rates.</summary>
    public SubTangent Flat(EuclideanQuadraticSpace euclideanSpaceBase, params VectorArgument[] points)
    {
        var (attitude, center) = PointObjects.Flat(Calculus.Call(points.Cast<IGeometryArgument>().ToArray()), euclideanSpaceBase, points);

        return Flat(center, attitude);
    }

    /// <summary>A Euclidean blade with rates in the projective space.</summary>
    public SubTangent EuclideanSubspace(EuclideanSubspaceTangent euclideanDirection, bool setUnitWeight = false)
        => Calculus.Embed(EuclideanSubspace(euclideanDirection.Value, setUnitWeight), euclideanDirection, setUnitWeight);

    #endregion

    #region Versors with rates

    /// <summary>A translation with rates.</summary>
    public SimTangent Translation(VectorArgument translationVector)
        => Calculus.Translation(Translation(translationVector.Value), translationVector);

    /// <summary>The translation between two points with rates.</summary>
    public SimTangent TranslationFromPoints(VectorArgument fromPoint, VectorArgument toPoint)
        => Calculus.TranslationFromPoints(TranslationFromPoints(fromPoint.Value, toPoint.Value), fromPoint, toPoint);

    /// <summary>The reflection in the plane n·x + δ = 0 with rates.</summary>
    public SimTangent HyperPlaneReflection(VectorArgument normal, ScalarArgument originDistance)
        => Calculus.HyperPlaneReflection(HyperPlaneReflection(normal.Value, originDistance.Value), normal, originDistance);

    /// <summary>The reflection in a point with rates.</summary>
    public SimTangent PointReflection(VectorArgument point)
        => Calculus.Translation(PointReflection(point.Value), point, 2);

    /// <summary>A rotation about a point of the plane, with rates.</summary>
    public SimTangent EuclideanRotationAroundPoint2D(VectorArgument point, ScalarArgument angle)
        => Calculus.RotationAroundPoint2D(EuclideanRotationAroundPoint2D(point.Value2D, angle.Angle), point, angle);

    /// <summary>A rotation about an axis, with rates.</summary>
    public SimTangent EuclideanRotationAroundAxis3D(VectorArgument axisPoint, VectorArgument axisDirection, ScalarArgument angle)
        => Calculus.RotationAroundAxis3D(EuclideanRotationAroundAxis3D(axisPoint.Value3D, axisDirection.Value3D, angle.Angle), axisPoint, axisDirection, angle);

    /// <summary>A rotation about an axis and a translation along it, with rates.</summary>
    public SimTangent ScrewMotion3D(VectorArgument axisPoint, VectorArgument axisDirection, ScalarArgument angle, ScalarArgument translationDistance)
        => Calculus.ScrewMotion3D(ScrewMotion3D(axisPoint.Value3D, axisDirection.Value3D, angle.Angle, translationDistance.Value), axisPoint, axisDirection, angle, translationDistance);

    /// <summary>The half turn about a line, with rates.</summary>
    public SimTangent LineReflection3D(VectorArgument pointOnLine, VectorArgument lineDirection)
        => Calculus.RotationAroundAxis3D(LineReflection3D(pointOnLine.Value3D, lineDirection.Value3D), pointOnLine, lineDirection, Math.PI);

    /// <summary>A reflection in a plane and a translation along it, with rates.</summary>
    public SimTangent GlideReflection(VectorArgument normal, ScalarArgument originDistance, VectorArgument translationVector)
        => Calculus.GlideReflection(GlideReflection(normal.Value, originDistance.Value, translationVector.Value), normal, originDistance, translationVector);

    /// <summary>The motor that moves one plane to another, with rates.</summary>
    public SimTangent MotorToAlignPlanes(VectorArgument normalA, ScalarArgument distanceA, VectorArgument normalB, ScalarArgument distanceB)
        => Calculus.AlignPlanes(MotorToAlignPlanes(normalA.Value, distanceA.Value, normalB.Value, distanceB.Value), normalA, distanceA, normalB, distanceB, false);

    /// <summary>The motor of an object at a position that points its −z axis to a target, with rates.</summary>
    public SimTangent MotorLookAt3D(VectorArgument position, VectorArgument target, VectorArgument up)
        => Calculus.LookAt(MotorLookAt3D(position.Value3D, target.Value3D, up.Value3D), position, target, up);

    /// <summary>The versor of a Euclidean rotation with rates.</summary>
    /// <param name="rotation">A similitude of the Euclidean space with the scaling factor 1.</param>
    public SimTangent EuclideanRotation(EuclideanSimilitudeTangent rotation)
        => Calculus.Rotation(EuclideanRotation(rotation.Value.GetIsometryMatrix()), rotation);

    /// <summary>The reflection in a finite flat with rates.</summary>
    public SimTangent Reflection(SubTangent pgaFlat) => Calculus.Reflection(Reflection(pgaFlat.Value), pgaFlat, DecodeCenter(pgaFlat));

    /// <summary>The motor exp(B) of a simple bivector with rates.</summary>
    public SimTangent MotorFromBivector(SubTangent pgaBivector) => pgaBivector.ToBivector().Exp();

    /// <summary>The motor exp(B) of a bivector with rates.</summary>
    public SimTangent MotorFromBivector(BivectorTangent pgaBivector) => pgaBivector.Exp();

    /// <summary>The motor between two motors, with rates.</summary>
    /// <param name="motorA">The motor at t = 0.</param>
    /// <param name="motorB">The motor at t = 1.</param>
    /// <param name="t">The parameter from 0 to 1.</param>
    public SimTangent MotorInterpolate(SimTangent motorA, SimTangent motorB, ScalarArgument t)
    {
        var parameter = t.Rates is null ? motorA.Constant(t.Value) : Float64ScalarJet.FromRates(t.Value, t.Rates);
        var motion = (motorB.Compose(motorA.GetInverse()).GetLogarithmBivector() * parameter).Exp().Compose(motorA);

        return new SimTangent(motion.Space, MotorInterpolate(motorA.Value, motorB.Value, t.Value), motion.Sigma, motion.W);
    }

    /// <summary>The motor between two constant motors for a parameter with rates.</summary>
    /// <param name="motorA">The motor at t = 0.</param>
    /// <param name="motorB">The motor at t = 1.</param>
    /// <param name="t">The parameter from 0 to 1.</param>
    public SimTangent MotorInterpolate(CanonicalSimilitude motorA, CanonicalSimilitude motorB, Float64ScalarJet t)
        => MotorInterpolate(Calculus.Constant(motorA, t), Calculus.Constant(motorB, t), t);

    /// <summary>The velocity of a moving body along a direction, from its motor with rates.</summary>
    /// <param name="motor">The position of the body.</param>
    /// <param name="direction">The number of the direction, counted from 1.</param>
    /// <param name="inBody">True for the velocity in the frame of the body, false for the fixed frame.</param>
    public RigidVelocity GetVelocity(SimTangent motor, int direction = 1, bool inBody = false)
    {
        var velocity = Calculus.GetVelocity(motor, direction);

        return inBody ? velocity.InBody(DecodeMotion(motor.Value)) : velocity;
    }

    internal VersorAdapter<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude> GetVersorAdapter() => new(
        m => Translation(m.Translation).Compose(EuclideanRotation(m.Rotation)),
        DecodeMotion,
        _ => throw new NotSupportedException(),
        _ => throw new NotSupportedException(),
        Calculus.OfField
    );

    #endregion

    #region Decoders with rates

    /// <summary>The point of a finite flat nearest to a probe point, or to the origin, with its rates.</summary>
    public EuclideanVectorTangent DecodeCenter(SubTangent pgaFlat, VectorArgument? probePoint = null)
        => Calculus.DecodeCenter(DecodeCenter(pgaFlat.Value, probePoint?.Value), pgaFlat, probePoint);

    /// <summary>The Euclidean attitude of a finite flat with its rates.</summary>
    public EuclideanSubspaceTangent DecodeAttitude(SubTangent pgaFlat) => Calculus.DecodeAttitude(DecodeAttitude(pgaFlat.Value), pgaFlat);

    /// <summary>The attitude and the centre of a finite flat with their rates.</summary>
    public PGaFlatTangent DecodeFlat(SubTangent pgaFlat, VectorArgument? probePoint = null)
        => new(DecodeAttitude(pgaFlat), DecodeCenter(pgaFlat, probePoint));

    /// <summary>The position of a finite point with its rates.</summary>
    public EuclideanVectorTangent DecodePoint(SubTangent pgaPoint)
    {
        CheckGrade(pgaPoint.Value, EuclideanDimensions, "A point");

        return DecodeCenter(pgaPoint);
    }

    /// <summary>The direction of an ideal point, multiplied by its weight, with its rates.</summary>
    public EuclideanVectorTangent DecodeDirection(SubTangent pgaDirection)
        => Calculus.EuclideanPart(pgaDirection.HodgeUndual().ToVector(), DecodeDirection(pgaDirection.Value));

    /// <summary>The unit normal, the distance and the weight of a finite hyperplane with their rates.</summary>
    public PGaPlaneTangent DecodeHyperPlane(SubTangent pgaHyperPlane)
    {
        CheckGrade(pgaHyperPlane.Value, 1, "A hyperplane");
        CheckFinite(pgaHyperPlane.Value);

        var v = pgaHyperPlane.ToVector();
        var normal = Calculus.EuclideanPart(v);
        var size = normal.Norm();

        return new PGaPlaneTangent(normal / size, v[EuclideanDimensions] / size, size);
    }

    /// <summary>The unit direction, the moment and the weight of a finite line with their rates.</summary>
    public PGaLineTangent DecodeLine3D(SubTangent pgaLine)
    {
        CheckLine(pgaLine.Value);

        var direction = DecodeAttitude(pgaLine).ToVector();
        var size = direction.Norm();
        direction /= size;

        return new PGaLineTangent(direction, ProjectiveCalculus.Cross(DecodeCenter(pgaLine), direction), size);
    }

    #endregion
}

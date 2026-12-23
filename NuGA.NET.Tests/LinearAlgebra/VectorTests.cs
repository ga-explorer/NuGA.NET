using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Frames.Space3D;
using NuGA.NET.LinearAlgebra.LinearMaps.Space3D.Rotation;
using NuGA.NET.LinearAlgebra.Tuples;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;
using Xunit;

namespace NuGA.NET.Tests.LinearAlgebra;

/// <summary>Checks angles, vectors, quaternions, dual quaternions, frames and tuple collections.</summary>
public class VectorTests
{
    private const double Tolerance = 1e-14;

    private static readonly double[] SmallAngles = [0, 1e-150, 1e-16, 1e-12, 1e-9, 1e-8, 1e-6, 1e-3, 0.5, 1.5];

    private static LinFloat64Vector3D Vector(Random rng, double scale = 1)
        => LinFloat64Vector3D.Create(scale * (2 * rng.NextDouble() - 1), scale * (2 * rng.NextDouble() - 1), scale * (2 * rng.NextDouble() - 1));

    private static double Norm(LinFloat64Vector3D v)
        => Math.Sqrt(v.X * v.X + v.Y * v.Y + v.Z * v.Z);

    private static void AssertNear(double expected, double actual, double tolerance = Tolerance)
        => Assert.True(Math.Abs(expected - actual) <= tolerance * Math.Max(1, Math.Abs(expected)), $"{expected:R} / {actual:R}");

    private static void AssertNear(LinFloat64Vector3D expected, LinFloat64Vector3D actual, double tolerance = Tolerance)
        => Assert.True(Norm(expected - actual) <= tolerance * Math.Max(1, Norm(expected)), $"{expected} / {actual}");

    private static (LinFloat64Vector3D U, LinFloat64Vector3D W) OrthonormalPair(Random rng)
    {
        var u = Vector(rng).ToUnitLinVector3D();
        var w = Vector(rng);
        for (var i = 0; i < 2; i++) w = (w - w.VectorDot(u) * u).ToUnitLinVector3D();
        return (u, w);
    }

    [Fact]
    public void AnglesBetweenVectors()
    {
        var rng = new Random(1);

        foreach (var small in SmallAngles)
        foreach (var opposite in new[] { false, true })
        foreach (var scale in new[] { 1e-100, 1, 1e100 })
        {
            // The exact inputs (cos, sin) make the angle known to rounding error
            var (sin, cos) = Math.SinCos(small);
            var sign = opposite ? -1d : 1d;
            var angle = opposite ? Math.PI - small : small;
            var relative = opposite ? 4e-16 : 4e-16 * Math.Max(small, 1e-300);

            var v2 = LinFloat64Vector2D.Create(sign * cos * scale, sin * scale);
            Assert.InRange(v2.GetAngle(LinFloat64Vector2D.Create(scale, 0)).RadiansValue, angle - relative, angle + relative);

            var v3 = LinFloat64Vector3D.Create(sign * cos * scale, 0, sin * scale);
            Assert.InRange(v3.GetAngle(LinFloat64Vector3D.Create(scale, 0, 0)).RadiansValue, angle - relative, angle + relative);

            var v4 = LinFloat64Vector4D.Create(0, sin * scale, 0, sign * cos * scale);
            Assert.InRange(v4.GetAngle(LinFloat64Vector4D.Create(0, 0, 0, scale)).RadiansValue, angle - relative, angle + relative);

            var vn = new[] { sign * cos * scale, 0, 0, 0, sin * scale }.ToLinVector();
            Assert.InRange(vn.GetAngle(0.ToLinVector(scale)).RadiansValue, angle - relative, angle + relative);

            if (small > 1e-15) 
            {
                var (u, w) = OrthonormalPair(rng);
                AssertNear(angle, (sign * cos * u + sin * w).GetAngle(u).RadiansValue, 1e-15);
            }
        }
    }

    [Fact]
    public void AngleConversions()
    {
        for (var degrees = -720; degrees <= 720; degrees += 7)
        {
            var radians = degrees * Math.PI / 180;
            var polar = radians.RadiansToPolarAngle();
            var directed = ((double)degrees).DegreesToDirectedAngle();

            Assert.InRange(polar.RadiansValue, 0, 2 * Math.PI);
            AssertNear(Math.Cos(radians), polar.CosValue, 3e-15);
            AssertNear(Math.Sin(radians), polar.SinValue, 3e-15);
            AssertNear(Math.Cos(radians), directed.CosValue, 3e-15);
            AssertNear(Math.Sin(radians), directed.SinValue, 3e-15);

            var half = polar.HalfPolarAngle();
            AssertNear(Math.Cos(polar.RadiansValue / 2), half.CosValue, 1e-15);
            AssertNear(Math.Sin(polar.RadiansValue / 2), half.SinValue, 1e-15);
        }

        foreach (var x in SmallAngles)
        {
            var angle = LinFloat64PolarAngle.FromVector(Math.Cos(x), Math.Sin(x));
            Assert.InRange(angle.RadiansValue, x * (1 - 4e-16), x * (1 + 4e-16));
        }
    }

    [Fact]
    public void NormsDoNotOverflow()
    {
        AssertNear(5e200, LinFloat64Vector2DUtils.L2Norm(LinFloat64Vector2D.Create(3e200, 4e200)));
        AssertNear(1, LinFloat64Vector3DUtils.L2Norm(LinFloat64Vector3D.Create(3e200, 4e200, 0)) / 5e200);
        AssertNear(1, LinFloat64Vector3DUtils.L2Norm(LinFloat64Vector3D.Create(3e-200, 4e-200, 0)) / 5e-200);
        AssertNear(1, LinFloat64Vector4DUtils.L2Norm(LinFloat64Vector4D.Create(3e-200, 0, 4e-200, 0)) / 5e-200);
    }

    [Fact]
    public void SphericalCoordinates()
    {
        var rng = new Random(2);

        for (var trial = 0; trial < 200; trial++)
        {
            var v = Vector(rng, 3);
            AssertNear(v, v.ToLinSphericalVector().ToLinVector3D());
        }

        AssertNear(LinFloat64Vector3D.Create(0, 0, -2), LinFloat64Vector3D.Create(0, 0, -2).ToLinSphericalVector().ToLinVector3D());

        // Theta outside [0, π] keeps its direction
        for (var theta = 0.1; theta < 6.2; theta += 0.3)
        {
            const double phi = 0.7;
            var expected = LinFloat64Vector3D.Create(Math.Sin(theta) * Math.Cos(phi), Math.Sin(theta) * Math.Sin(phi), Math.Cos(theta));
            AssertNear(expected, new LinFloat64SphericalVector3D(theta.RadiansToPolarAngle(), phi.RadiansToPolarAngle()).ToLinVector3D());
            AssertNear(expected, new LinFloat64SphericalUnitVector3D(theta.RadiansToPolarAngle(), phi.RadiansToPolarAngle()).ToLinVector3D());
        }
    }

    [Fact]
    public void QuaternionRotations()
    {
        var rng = new Random(3);

        foreach (var small in SmallAngles)
        foreach (var opposite in new[] { false, true })
        for (var trial = 0; trial < 20; trial++)
        {
            var (u, w) = OrthonormalPair(rng);
            var x = Vector(rng);
            var v = Math.Cos(small) * u + Math.Sin(small) * w;
            if (opposite) v = -v;

            var q = u.VectorToVectorRotationQuaternion(v);
            AssertNear(v, q.RotateVector(u));
            AssertNear(1, q.L2Norm());
            AssertNear(q.RotateVector(x), q.ToSquareMatrix3() * x);
            AssertNear(q.RotateVector(x), LinFloat64Quaternion.CreateFromRotationMatrix(q.ToSquareMatrix3()).RotateVector(x), 3e-14);

            var (axis, angle) = u.VectorToVectorRotationAxisAngle(v);
            AssertNear(v, u.RotateVectorUsingAxisAngle(axis, angle));
            AssertNear(v, u.RotateVectorUsingVector(u.VectorToVectorRotationVector(v)));

            // Rotation by a known angle about a known axis
            var normal = u.VectorCross(w);
            var a = opposite ? Math.PI - small : small;
            var rotated = LinFloat64Quaternion.CreateFromAxisAngle(normal, a.RadiansToPolarAngle()).RotateVector(u);
            AssertNear(Math.Cos(a) * u + Math.Sin(a) * w, rotated);

            // Composition, slerp, inverse
            var q2 = rng.GetLinQuaternion().Normalize();
            AssertNear(q2.RotateVector(q.RotateVector(x)), q2.Concatenate(q).RotateVector(x), 3e-14);
            AssertNear(x, q2.Inverse().RotateVector(q2.RotateVector(x)), 3e-14);

            var identity = LinFloat64Quaternion.Identity;
            var full = LinFloat64Quaternion.CreateFromAxisAngle(normal, a.RadiansToPolarAngle());
            AssertNear(Math.Cos(0.3 * a) * u + Math.Sin(0.3 * a) * w, identity.Slerp(full, 0.3).RotateVector(u));

            var (basis, qb) = x.NearestBasisToVectorRotationQuaternion();
            AssertNear(x.ToUnitLinVector3D(), qb.RotateVector(basis));
        }
    }

    [Fact]
    public void DualQuaternionMotions()
    {
        var rng = new Random(4);

        for (var trial = 0; trial < 200; trial++)
        {
            var t = Vector(rng, 5);
            var q = rng.GetLinQuaternion().Normalize();
            var p = Vector(rng, 3);
            var motion = LinFloat64DualQuaternion.TranslationRotation(t, q);
            var image = q.RotateVector(p) + t;

            AssertNear(image, motion.TransformPoint(p));
            AssertNear(t, motion.GetTranslation());
            AssertNear(q.RotateVector(p), motion.TransformVector(p));
            AssertNear(p, motion.Inverse().TransformPoint(image), 1e-13);

            // Product order: the right factor is applied first
            var t2 = Vector(rng, 5);
            var q2 = rng.GetLinQuaternion().Normalize();
            var motion2 = LinFloat64DualQuaternion.TranslationRotation(t2, q2);
            AssertNear(motion2.TransformPoint(image), (motion2 * motion).TransformPoint(p), 1e-13);

            // Logarithm, power and screw parameters
            AssertNear(image, motion.Log().Exp().TransformPoint(p), 1e-13);
            var half = motion.Pow(0.5);
            AssertNear(image, half.TransformPoint(half.TransformPoint(p)), 1e-12);
            var (axis, angle, pitch, axisPoint) = motion.GetAxisPointScrewParameters();
            var rebuilt = LinFloat64DualQuaternion.ScrewPoint(axis, angle.RadiansToPolarAngle(), pitch, axisPoint);
            AssertNear(image, rebuilt.TransformPoint(p), 1e-11);

            // Lines and planes keep their incidence relations
            var d = Vector(rng).ToUnitLinVector3D();
            var line = LinFloat64DualQuaternion.Line(d, p.VectorCross(d));
            var plane = LinFloat64DualQuaternion.Plane(d, -d.VectorDot(p));
            AssertNear(0, LinFloat64DualQuaternion.Point(p).PointToLineDistance(line), 1e-13);
            AssertNear(0, LinFloat64DualQuaternion.Point(p).PointToPlaneDistance(plane), 1e-13);
            AssertNear(0, LinFloat64DualQuaternion.Point(image).PointToLineDistance(motion.TransformLine(line)), 1e-13);
            AssertNear(0, LinFloat64DualQuaternion.Point(image).PointToPlaneDistance(motion.TransformPlane(plane)), 1e-13);

            // Distances against direct formulas
            var x = Vector(rng, 4);
            AssertNear(Norm((x - p).VectorCross(d)), LinFloat64DualQuaternion.Point(x).PointToLineDistance(line), 1e-13);
            AssertNear(Math.Abs(d.VectorDot(x - p)), Math.Abs(LinFloat64DualQuaternion.Point(x).PointToPlaneDistance(plane)), 1e-13);

            var d2 = Vector(rng).ToUnitLinVector3D();
            var line2 = LinFloat64DualQuaternion.Line(d2, x.VectorCross(d2));
            var cross = d.VectorCross(d2);
            AssertNear(Math.Abs((x - p).VectorDot(cross)) / Norm(cross), line.LineToLineDistance(line2), 1e-12);
            var parallel = LinFloat64DualQuaternion.Line(d, x.VectorCross(d));
            AssertNear(Norm((x - p).VectorCross(d)), line.LineToLineDistance(parallel), 1e-12);

            // Intersections
            var hit = line2.IntersectLinePlaneWith(plane);
            AssertNear(0, d.VectorDot(hit - p), 1e-11);
            AssertNear(0, Norm((hit - x).VectorCross(d2)), 1e-11);
        }
    }

    [Fact]
    public void FrameInterpolation()
    {
        var rng = new Random(5);

        foreach (var small in SmallAngles)
        foreach (var opposite in new[] { false, true })
        {
            var (u, w) = OrthonormalPair(rng);
            var a = opposite ? Math.PI - small : small;
            var v = opposite ? -(Math.Cos(small) * u - Math.Sin(small) * w) : Math.Cos(small) * u + Math.Sin(small) * w;

            var middle = 0.25.InterpolateByRotation(2 * u, 3 * v);
            AssertNear(0.25 * a, middle.GetAngle(u).RadiansValue);
            AssertNear(0.75 * a, middle.GetAngle(v).RadiansValue);

            var m = 1d.GetRotationMatrixInterpolation(u, v);
            AssertNear(v, LinFloat64Vector3D.Create(
                m[0, 0] * u.X + m[0, 1] * u.Y + m[0, 2] * u.Z,
                m[1, 0] * u.X + m[1, 1] * u.Y + m[1, 2] * u.Z,
                m[2, 0] * u.X + m[2, 1] * u.Y + m[2, 2] * u.Z));

            var r = LinFloat64PlanarRotation3D.CreateFromOrthonormalVectors(u, w, a.RadiansToPolarAngle());
            var frame1 = new Triplet<LinFloat64Vector3D>(u, w, u.VectorCross(w));
            var frame2 = new Triplet<LinFloat64Vector3D>(r.MapVector(frame1.Item1), r.MapVector(frame1.Item2), r.MapVector(frame1.Item3));
            var matrix = frame1.GetFrameToFrameRotationMatrix(frame2);
            var mapped = frame1.MapFrameUsing(matrix);
            AssertNear(frame2.Item1, mapped.Item1);
            AssertNear(frame2.Item2, mapped.Item2);
            AssertNear(frame2.Item3, mapped.Item3);

            var third = (1d / 3).InterpolateOrthonormalFrames(frame1, frame2);
            var expected = r.MapVector(u, (a / 3).RadiansToPolarAngle());
            if (a < 3.14) AssertNear(expected, third.Item1);
        }
    }

    [Fact]
    public void TupleCollections()
    {
        var list = new DistinctTuplesList3D((IEnumerable<LinFloat64Vector3D>)[LinFloat64Vector3D.E1, LinFloat64Vector3D.E2, LinFloat64Vector3D.E1]);
        Assert.Equal(2, list.Count);

        var copy = new DistinctTuplesList3D(list);
        copy[0] = LinFloat64Vector3D.E3;
        Assert.Equal(0, copy.GetTupleIndex(0, 0, 1));
        Assert.Equal(1, copy.AddTuple(LinFloat64Vector3D.E2).Key);
        Assert.Equal(2, copy.AddTuple(LinFloat64Vector3D.E1).Key);

        var a = Float64Interval.Create(0, 2, true, false);
        var b = Float64Interval.Create(1, 2, false, true);
        Assert.False(a.Contains(0));
        Assert.True(a.Contains(2));
        Assert.False(b.Contains(2));

        var c = a.Intersect(b);
        Assert.True(c.Contains(1));
        Assert.False(c.Contains(2));
        Assert.Equal(c.MaxValue, b.Intersect(a).MaxValue);
        Assert.True(a.Intersect(Float64Interval.Create(2, 3, true, false)).IsEmptyInterval);

        // One interval inside the other
        var outer = Float64Interval.Create(-5, 5);
        Assert.Equal(1, outer.Intersect(b).MinValue);
        Assert.Equal(1, b.Intersect(outer).MinValue);
    }

    [Fact]
    public void PlaneGeometry2D()
    {
        var rng = new Random(6);

        for (var trial = 0; trial < 100; trial++)
        {
            var a = LinFloat64Vector2D.Create(rng.NextDouble(), rng.NextDouble());
            var b = LinFloat64Vector2D.Create(rng.NextDouble(), rng.NextDouble());
            var signed = Math.Atan2(a.X * b.Y - a.Y * b.X, a.X * b.X + a.Y * b.Y);
            AssertNear(signed, a.GetDirectedAngle(b).RadiansValue, 1e-14);
        }
    }

}

internal static class DualQuaternionTestExtensions
{
    public static LinFloat64Vector3D IntersectLinePlaneWith(this LinFloat64DualQuaternion line, LinFloat64DualQuaternion plane)
    {
        var point = LinFloat64DualQuaternionGeometryUtils.IntersectLinePlane(line, plane);
        var weight = point.RealPart.Scalar;
        return point.DualPart.VectorPart() / weight;
    }
}

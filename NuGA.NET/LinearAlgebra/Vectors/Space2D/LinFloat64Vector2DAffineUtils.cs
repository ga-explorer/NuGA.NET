using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Vectors.Space2D;

/// <summary>
/// Extension and helper methods for vector 2-D affine values.
/// </summary>
public static class LinFloat64Vector2DAffineUtils
{

    /// <summary>
    /// Returns a new vector orthogonal to this one.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D GetNormal(this LinFloat64Vector2D vector)
    {
        return LinFloat64Vector2D.Create(-vector.Item2, vector.Item1);
    }

    /// <summary>
    /// Gets the unit normal.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D GetUnitNormal(this LinFloat64Vector2D vector)
    {
        var normInv = 1d / vector.L2Norm();

        return LinFloat64Vector2D.Create(
            -vector.Item2 * normInv,
            vector.Item1 * normInv
        );
    }

    /// <summary>
    /// Computes the determinant.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float64Scalar Determinant(this LinFloat64Vector2D v1, LinFloat64Vector2D v2)
    {
        return v1.Item1 * v2.Item2 - v1.Item2 * v2.Item1;
    }

    /// <summary>
    /// The Euclidean distance between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetDistanceToPoint(this LinFloat64Vector2D v1, LinFloat64Vector2D v2)
    {
        var vX = v2.Item1 - v1.Item1;
        var vY = v2.Item2 - v1.Item2;

        return Float64Utils.Hypot(vX, vY);
    }

    /// <summary>
    /// The Euclidean distance between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetDistanceSquaredToPoint(this LinFloat64Vector2D v1, LinFloat64Vector2D v2)
    {
        var vX = v2.Item1 - v1.Item1;
        var vY = v2.Item2 - v1.Item2;

        return vX * vX + vY * vY;
    }

    /// <summary>
    /// The Euclidean distance between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2X">The v 2 x.</param>
    /// <param name="v2Y">The v 2 y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetDistanceSquaredToPoint(this LinFloat64Vector2D v1, double v2X, double v2Y)
    {
        var vX = v2X - v1.Item1;
        var vY = v2Y - v1.Item2;

        return vX * vX + vY * vY;
    }

    /// <summary>
    /// The Euclidean distance between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2X">The v 2 x.</param>
    /// <param name="v2Y">The v 2 y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetDistanceToPoint(this LinFloat64Vector2D v1, double v2X, double v2Y)
    {
        var vX = v2X - v1.Item1;
        var vY = v2Y - v1.Item2;

        return Float64Utils.Hypot(vX, vY);
    }

    /// <summary>
    /// Gets the center of mass point.
    /// </summary>
    /// <param name="pointsList">The points list.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector2D GetCenterOfMassPoint(this IEnumerable<LinFloat64Vector2D> pointsList)
    {
        var centerX = 0.0d;
        var centerY = 0.0d;

        var pointsCount = 0;
        foreach (var point in pointsList)
        {
            centerX += point.Item1;
            centerY += point.Item2;

            pointsCount++;
        }

        var pointsCountInv = 1.0d / pointsCount;

        return LinFloat64Vector2D.Create(
            centerX * pointsCountInv,
            centerY * pointsCountInv
        );
    }

    /// <summary>
    /// Gets the center point.
    /// </summary>
    /// <param name="pointsList">The points list.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector2D GetCenterPoint(this IEnumerable<LinFloat64Vector2D> pointsList)
    {
        var minX = double.PositiveInfinity;
        var minY = double.PositiveInfinity;

        var maxX = double.NegativeInfinity;
        var maxY = double.NegativeInfinity;

        foreach (var point in pointsList)
        {
            if (point.Item1 < minX) minX = point.Item1;
            if (point.Item1 > maxX) maxX = point.Item1;

            if (point.Item2 < minY) minY = point.Item2;
            if (point.Item2 > maxY) maxY = point.Item2;
        }

        return LinFloat64Vector2D.Create(
            0.5 * (minX + maxX),
            0.5 * (minY + maxY)
        );
    }

    /// <summary>
    /// Gets the distances to points.
    /// </summary>
    /// <param name="point">The point.</param>
    /// <param name="pointsList">The points list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<double> GetDistancesToPoints(this LinFloat64Vector2D point, IEnumerable<LinFloat64Vector2D> pointsList)
    {
        return pointsList.Select(p => point.GetDistanceToPoint(p));
    }

    /// <summary>
    /// Gets the distances squared to points.
    /// </summary>
    /// <param name="point">The point.</param>
    /// <param name="pointsList">The points list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<double> GetDistancesSquaredToPoints(this LinFloat64Vector2D point, IEnumerable<LinFloat64Vector2D> pointsList)
    {
        return pointsList.Select(p => point.GetDistanceSquaredToPoint(p));
    }

    /// <summary>
    /// Gets the direction to.
    /// </summary>
    /// <param name="p1">The first point.</param>
    /// <param name="p2">The second point.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D GetDirectionTo(this LinFloat64Vector2D p1, LinFloat64Vector2D p2)
    {
        return LinFloat64Vector2D.Create(
            p2.Item1 - p1.Item1,
            p2.Item2 - p1.Item2
        );
    }

    /// <summary>
    /// Gets the direction to.
    /// </summary>
    /// <param name="p1">The first point.</param>
    /// <param name="p2X">The p 2 x.</param>
    /// <param name="p2Y">The p 2 y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D GetDirectionTo(this LinFloat64Vector2D p1, double p2X, double p2Y)
    {
        return LinFloat64Vector2D.Create(
            p2X - p1.Item1,
            p2Y - p1.Item2
        );
    }

    /// <summary>
    /// Gets the direction from.
    /// </summary>
    /// <param name="p2">The second point.</param>
    /// <param name="p1X">The p 1 x.</param>
    /// <param name="p1Y">The p 1 y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D GetDirectionFrom(this LinFloat64Vector2D p2, double p1X, double p1Y)
    {
        return LinFloat64Vector2D.Create(
            p2.Item1 - p1X,
            p2.Item2 - p1Y
        );
    }

    /// <summary>
    /// Gets the unit direction to.
    /// </summary>
    /// <param name="p1">The first point.</param>
    /// <param name="p2">The second point.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D GetUnitDirectionTo(this LinFloat64Vector2D p1, LinFloat64Vector2D p2)
    {
        var dx = p2.Item1 - p1.Item1;
        var dy = p2.Item2 - p1.Item2;
        var dInv = Float64Utils.Hypot(dx, dy).Inverse();

        return LinFloat64Vector2D.Create(dx * dInv, dy * dInv);
    }

    /// <summary>
    /// Gets the unit direction from.
    /// </summary>
    /// <param name="p2">The second point.</param>
    /// <param name="p1">The first point.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D GetUnitDirectionFrom(this LinFloat64Vector2D p2, LinFloat64Vector2D p1)
    {
        var dx = p2.Item1 - p1.Item1;
        var dy = p2.Item2 - p1.Item2;
        var dInv = 1 / Float64Utils.Hypot(dx, dy);

        return LinFloat64Vector2D.Create(dx * dInv, dy * dInv);
    }

    /// <summary>
    /// Gets the point in direction.
    /// </summary>
    /// <param name="p">The p.</param>
    /// <param name="v">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D GetPointInDirection(this LinFloat64Vector2D p, LinFloat64Vector2D v)
    {
        return LinFloat64Vector2D.Create(
            p.Item1 + v.Item1,
            p.Item2 + v.Item2
        );
    }
    
    /// <summary>
    /// Gets the point in direction.
    /// </summary>
    /// <param name="p">The p.</param>
    /// <param name="v">The vector.</param>
    /// <param name="t">The t.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D GetPointInDirection(this LinFloat64Vector2D p, LinFloat64Vector2D v, double t)
    {
        return LinFloat64Vector2D.Create(
            p.Item1 + t * v.Item1,
            p.Item2 + t * v.Item2
        );
    }
    
    /// <summary>
    /// Get a point on the line segment pq at given distance from p
    /// </summary>
    /// <param name="p">The p.</param>
    /// <param name="q">The q.</param>
    /// <param name="distance">The distance.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D GetPointAtDistance(this LinFloat64Vector2D p, LinFloat64Vector2D q, double distance)
    {
        if (distance.IsZero()) 
            return p;

        var pqVector = q - p;

        var length = pqVector.L2Norm();

        if (length.IsZero()) 
            return p + LinFloat64Vector2D.Create(distance, 0);

        return p + distance / length * pqVector;
    }

    /// <summary>
    /// Gets the direction from.
    /// </summary>
    /// <param name="p2">The second point.</param>
    /// <param name="p1">The first point.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D GetDirectionFrom(this LinFloat64Vector2D p2, LinFloat64Vector2D p1)
    {
        return LinFloat64Vector2D.Create(
            p2.Item1 - p1.Item1,
            p2.Item2 - p1.Item2
        );
    }

    /// <summary>
    /// Linearly interpolates the value.
    /// </summary>
    /// <param name="t">The t.</param>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D Lerp(this double t, LinFloat64Vector2D v1, LinFloat64Vector2D v2)
    {
        var s = 1.0d - t;

        return LinFloat64Vector2D.Create(
            s * v1.Item1 + t * v2.Item1,
            s * v1.Item2 + t * v2.Item2
        );
    }

    /// <summary>
    /// Linearly interpolates the value.
    /// </summary>
    /// <param name="tList">The t list.</param>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<LinFloat64Vector2D> Lerp(this IEnumerable<double> tList, LinFloat64Vector2D v1, LinFloat64Vector2D v2)
    {
        return tList.Select(t => t.Lerp(v1, v2));
    }

    /// <summary>
    /// Translates by the given vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="translationX">The translation x.</param>
    /// <param name="translationY">The translation y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D TranslateBy(this LinFloat64Vector2D vector, double translationX, double translationY)
    {
        return LinFloat64Vector2D.Create(
            translationX + vector.Item1,
            translationY + vector.Item2
        );
    }

    /// <summary>
    /// Translates by the given vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="translationVector">The translation vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D TranslateBy(this LinFloat64Vector2D vector, LinFloat64Vector2D translationVector)
    {
        return LinFloat64Vector2D.Create(
            translationVector.Item1 + vector.Item1,
            translationVector.Item2 + vector.Item2
        );
    }

    /// <summary>
    /// Scales the given value by.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scaleFactor">The scale factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ScaleBy(this LinFloat64Vector2D vector, double scaleFactor)
    {
        return LinFloat64Vector2D.Create(
            scaleFactor * vector.Item1,
            scaleFactor * vector.Item2
        );
    }

    /// <summary>
    /// Scales the given value by.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scaleFactorX">The scale factor x.</param>
    /// <param name="scaleFactorY">The scale factor y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ScaleBy(this LinFloat64Vector2D vector, double scaleFactorX, double scaleFactorY)
    {
        return LinFloat64Vector2D.Create(
            scaleFactorX * vector.Item1,
            scaleFactorY * vector.Item2
        );
    }

    /// <summary>
    /// Scales the given value by.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="scaleFactorVector">The scale factor vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ScaleBy(this LinFloat64Vector2D vector, LinFloat64Vector2D scaleFactorVector)
    {
        return LinFloat64Vector2D.Create(
            scaleFactorVector.Item1 * vector.Item1,
            scaleFactorVector.Item2 * vector.Item2
        );
    }

    /// <summary>
    /// Rotates the given value by.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D RotateBy(this LinFloat64Vector2D vector, ILinFloat64Angle angle)
    {
        return angle.Rotate(vector);
    }

    /// <summary>
    /// Rotates the given value to unit vector.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="unitVector">The unit vector.</param>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector2D RotateToUnitVector(this LinFloat64Vector2D vector1, LinFloat64Vector2D unitVector, ILinFloat64Angle angle)
    {
        Debug.Assert(
            vector1.IsNearUnit() &&
            unitVector.IsNearUnit()
        );

        // Create a unit normal to u in the u-v rotational plane
        var v1Dot2 = unitVector.VectorDot(vector1);

        // The difference (or sum) of the vectors keeps the digits that identify the plane of
        // nearly parallel (or opposite) vectors
        var v1 = v1Dot2 >= 0d
            ? unitVector.VectorSubtract(vector1)
            : unitVector.VectorAdd(vector1);

        v1 = v1.VectorSubtract(vector1.VectorTimes(v1.VectorDot(vector1)));

        // Any plane can be used for parallel or opposite vectors
        if (v1.L2Norm() == 0d)
            v1 = vector1.GetNormal();

        var v1Length = LinFloat64Vector2DUtils.L2Norm(v1);

        Debug.Assert(
            v1.VectorDot(vector1).IsNearZero() &&
            v1Length > 0d
        );

        // Compute a rotated version of v in the u-v rotational plane by the given angle
        return vector1
            .VectorTimes(angle.Cos())
            .VectorAdd(v1.VectorTimes(angle.Sin() / v1Length));
    }

    /// <summary>
    /// Reflects a vector in the line (2D), plane (3D) or hyperplane whose normal is the reflection vector: x - 2(x·n)n/(n·n).
    /// </summary>
    /// <param name="reflectionVector">The reflection vector.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ReflectVectorOnVector(this LinFloat64Vector2D reflectionVector, LinFloat64Vector2D vector)
    {
        var s =
            2 * reflectionVector.VectorDot(vector) /
            reflectionVector.L2NormSquared();

        return LinFloat64Vector2D.Create(
            vector.Item1 - s * reflectionVector.Item1,
            vector.Item2 - s * reflectionVector.Item2
        );
    }

    /// <summary>
    /// Computes the analyze on vectors.
    /// </summary>
    /// <param name="v">The vector.</param>
    /// <param name="u1">The first u.</param>
    /// <param name="u2">The second u.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D AnalyzeOnVectors(this LinFloat64Vector2D v, LinFloat64Vector2D u1, LinFloat64Vector2D u2)
    {
        var s1 =
            (v.Item1 * u1.Item1 + v.Item2 * u1.Item2) /
            Float64Utils.Hypot(u1.Item1, u1.Item2);

        var s2 =
            (v.Item1 * u2.Item1 + v.Item2 * u2.Item2) /
            Float64Utils.Hypot(u2.Item1, u2.Item2);

        return LinFloat64Vector2D.Create(s1, s2);
    }

    /// <summary>
    /// Projects the given value on vector.
    /// </summary>
    /// <param name="v">The vector.</param>
    /// <param name="u">The u.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ProjectOnVector(this LinFloat64Vector2D v, LinFloat64Vector2D u)
    {
        var s1 = v.Item1 * u.Item1 + v.Item2 * u.Item2;
        var s2 = u.Item1 * u.Item1 + u.Item2 * u.Item2;
        var s = s1 / s2;

        return LinFloat64Vector2D.Create(u.Item1 * s, u.Item2 * s);
    }

    /// <summary>
    /// Projects the given value on unit vector.
    /// </summary>
    /// <param name="v">The vector.</param>
    /// <param name="u">The u.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ProjectOnUnitVector(this LinFloat64Vector2D v, LinFloat64Vector2D u)
    {
        var s = v.Item1 * u.Item1 + v.Item2 * u.Item2;

        return LinFloat64Vector2D.Create(u.Item1 * s, u.Item2 * s);
    }

    /// <summary>
    /// Returns a copy of this vector if its dot product with the other vector is positive, else
    /// it returns the vector's negative
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="directionVector">The direction vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D FaceDirection(this LinFloat64Vector2D vector, LinFloat64Vector2D directionVector)
    {
        Debug.Assert(!directionVector.IsZero());

        return
            (vector.Item1 * directionVector.Item1 + vector.Item2 * directionVector.Item2).IsNegative()
                ? LinFloat64Vector2D.Create(-vector.Item1, -vector.Item2)
                : LinFloat64Vector2D.Create(vector.Item1, vector.Item2);
    }

    /// <summary>
    /// Reflects the vectors on vector.
    /// </summary>
    /// <param name="reflectionVector">The reflection vector.</param>
    /// <param name="vectorsList">The vectors list.</param>
    /// <returns>The result.</returns>
    public static IEnumerable<LinFloat64Vector2D> ReflectVectorsOnVector(this LinFloat64Vector2D reflectionVector, params LinFloat64Vector2D[] vectorsList)
    {
        var s = 2 / reflectionVector.L2NormSquared();

        foreach (var vector in vectorsList)
        {
            var s1 = s * reflectionVector.VectorDot(vector);

            yield return LinFloat64Vector2D.Create(
                vector.Item1 - s1 * reflectionVector.Item1,
                vector.Item2 - s1 * reflectionVector.Item2
            );
        }
    }
    
    /// <summary>
    /// Reflects the given value on x.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ReflectOnX(this LinFloat64Vector2D vector)
    {
        return LinFloat64Vector2D.Create(vector.X, -vector.Y);
    }
    
    /// <summary>
    /// Reflects the given value on y.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ReflectOnY(this LinFloat64Vector2D vector)
    {
        return LinFloat64Vector2D.Create(-vector.X, vector.Y);
    }
    
    /// <summary>
    /// Reflects the given value on xy.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ReflectOnXy(this LinFloat64Vector2D vector)
    {
        return LinFloat64Vector2D.Create(-vector.X, -vector.Y);
    }

    /// <summary>
    /// Reflects the vectors on vector.
    /// </summary>
    /// <param name="reflectionVector">The reflection vector.</param>
    /// <param name="vectorsList">The vectors list.</param>
    /// <returns>The result.</returns>
    public static IEnumerable<LinFloat64Vector2D> ReflectVectorsOnVector(this LinFloat64Vector2D reflectionVector, IEnumerable<LinFloat64Vector2D> vectorsList)
    {
        var s = 2 / reflectionVector.L2NormSquared();

        foreach (var vector in vectorsList)
        {
            var s1 = s * reflectionVector.VectorDot(vector);

            yield return LinFloat64Vector2D.Create(
                vector.Item1 - s1 * reflectionVector.Item1,
                vector.Item2 - s1 * reflectionVector.Item2
            );
        }
    }

    /// <summary>
    /// Reflects a vector in the line (2D), plane (3D) or hyperplane whose unit normal is the reflection vector: x - 2(x·n)n.
    /// </summary>
    /// <param name="reflectionVector">The reflection vector.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ReflectVectorOnUnitVector(this LinFloat64Vector2D reflectionVector, LinFloat64Vector2D vector)
    {
        var s = 2 * reflectionVector.VectorDot(vector);

        return LinFloat64Vector2D.Create(
            vector.Item1 - s * reflectionVector.Item1,
            vector.Item2 - s * reflectionVector.Item2
        );
    }

    /// <summary>
    /// Reflects the vectors on unit vector.
    /// </summary>
    /// <param name="reflectionVector">The reflection vector.</param>
    /// <param name="vectorsList">The vectors list.</param>
    /// <returns>The result.</returns>
    public static IEnumerable<LinFloat64Vector2D> ReflectVectorsOnUnitVector(this LinFloat64Vector2D reflectionVector, params LinFloat64Vector2D[] vectorsList)
    {
        foreach (var vector in vectorsList)
        {
            var s1 = 2 * reflectionVector.VectorDot(vector);

            yield return LinFloat64Vector2D.Create(
                vector.Item1 - s1 * reflectionVector.Item1,
                vector.Item2 - s1 * reflectionVector.Item2
            );
        }
    }

    /// <summary>
    /// Reflects the vectors on unit vector.
    /// </summary>
    /// <param name="reflectionVector">The reflection vector.</param>
    /// <param name="vectorsList">The vectors list.</param>
    /// <returns>The result.</returns>
    public static IEnumerable<LinFloat64Vector2D> ReflectVectorsOnUnitVector(this LinFloat64Vector2D reflectionVector, IEnumerable<LinFloat64Vector2D> vectorsList)
    {
        foreach (var vector in vectorsList)
        {
            var s1 = 2 * reflectionVector.VectorDot(vector);

            yield return LinFloat64Vector2D.Create(
                vector.Item1 - s1 * reflectionVector.Item1,
                vector.Item2 - s1 * reflectionVector.Item2
            );
        }
    }

    /// <summary>
    /// Sets the length.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="newLength">The new length.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D SetLength(this LinFloat64Vector2D vector, double newLength)
    {
        var oldLength = vector.L2Norm();

        if (oldLength.IsZero())
            return LinFloat64Vector2D.Zero;

        var scalingFactor = newLength / oldLength;

        return LinFloat64Vector2D.Create(
            vector.Item1 * scalingFactor,
            vector.Item2 * scalingFactor
        );
    }
    
    
    /// <summary>
    /// Circumcenter for a triangle
    /// </summary>
    /// <param name="a">The a.</param>
    /// <param name="b">The b.</param>
    /// <param name="c">The c.</param>
    /// <returns>The result.</returns>
    public static LinFloat64Vector2D GetCircumcenter(this LinFloat64Vector2D a, LinFloat64Vector2D b, LinFloat64Vector2D c)
    {
        // Use coordinates relative to the first point, because the squared distances of points
        // far from the origin would cancel
        var bx = b.Item1 - a.Item1;
        var by = b.Item2 - a.Item2;
        var cx = c.Item1 - a.Item1;
        var cy = c.Item2 - a.Item2;

        var d = 2 * (bx * cy - by * cx);

        var b2 = bx * bx + by * by;
        var c2 = cx * cx + cy * cy;

        // The three points are on a line if the area is within the round-off error
        if (Math.Abs(d) <= 4 * Float64Utils.MachineEpsilon * Math.Sqrt(b2 * c2))
            return LinFloat64Vector2D.Create(
                double.PositiveInfinity, 
                double.PositiveInfinity
            );

        return LinFloat64Vector2D.Create(
            a.Item1 + (cy * b2 - by * c2) / d,
            a.Item2 + (bx * c2 - cx * b2) / d
        );
    }

}
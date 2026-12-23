using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using MathNet.Numerics;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Vectors.Space2D;

/// <summary>
/// Extension and helper methods for vector 2-D values.
/// </summary>
public static class LinFloat64Vector2DUtils
{
    /// <summary>
    /// Determines whether the given value is finite.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsFinite(this IPair<double> vector)
    {
        return double.IsFinite(vector.Item1) && 
               double.IsFinite(vector.Item2);
    }

    /// <summary>
    /// Determines whether the given value is finite.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="maxLength">The max length.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsFinite(this IPair<double> vector, double maxLength)
    {
        return double.IsFinite(vector.Item1) && 
               double.IsFinite(vector.Item2) &&
               vector.L2Norm() <= maxLength;
    }


    /// <summary>
    /// Computes the round scalars.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D RoundScalars(this IPair<double> vector)
    {
        return LinFloat64Vector2D.Create(
            Math.Round(vector.Item1),
            Math.Round(vector.Item2)
        );
    }


    /// <summary>
    /// Limits the value to the given range.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="maxTuple">The max tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ClampTo(this IPair<double> vector, IPair<double> maxTuple)
    {
        return LinFloat64Vector2D.Create(
            vector.Item1.ClampTo(maxTuple.Item1),
            vector.Item2.ClampTo(maxTuple.Item2)
        );
    }

    /// <summary>
    /// Limits the value to the given range.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="minTuple">The min tuple.</param>
    /// <param name="maxTuple">The max tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ClampTo(this IPair<double> vector, IPair<double> minTuple, IPair<double> maxTuple)
    {
        return LinFloat64Vector2D.Create(
            vector.Item1.ClampTo(minTuple.Item1, maxTuple.Item1),
            vector.Item2.ClampTo(minTuple.Item2, maxTuple.Item2)
        );
    }

    /// <summary>
    /// Converts the clamp to symmetric.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="maxTuple">The max tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D ClampToSymmetric(this IPair<double> vector, IPair<double> maxTuple)
    {
        return LinFloat64Vector2D.Create(
            vector.Item1.ClampToSymmetric(maxTuple.Item1),
            vector.Item2.ClampToSymmetric(maxTuple.Item2)
        );
    }


    /// <summary>
    /// Determines whether the given value is zero.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsZero(this IPair<double> vector)
    {
        return vector.L2Norm().IsZero();
    }

    /// <summary>
    /// Determines whether the given value is nearly zero, within the given tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearZero(this IPair<double> vector, double tolerance = Float64Utils.DefaultTolerance)
    {
        return vector.L2Norm().IsNearZero(tolerance);
    }
    
    /// <summary>
    /// Determines whether the given value is nearly equal, within the given tolerance.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearEqual(this IPair<double> vector1, IPair<double> vector2, double tolerance = Float64Utils.DefaultTolerance)
    {
        return L2Norm(vector1.VectorSubtract(vector2)).IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether the given value is nearly unit, within the given tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearUnit(this IPair<double> vector, double tolerance = Float64Utils.DefaultTolerance)
    {
        return vector.L2NormSquared().IsNearOne(tolerance);
    }

    /// <summary>
    /// Determines whether the given value is nearly orthonormal with, within the given tolerance.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearOrthonormalWith(this IPair<double> vector1, IPair<double> vector2, double tolerance = Float64Utils.DefaultTolerance)
    {
        return vector1.IsNearUnit(tolerance) &&
               vector2.IsNearUnit(tolerance) &&
               vector1.VectorDot(vector2).IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether the given value is nearly orthonormal with unit, within the given tolerance.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearOrthonormalWithUnit(this IPair<double> vector1, IPair<double> vector2, double tolerance = Float64Utils.DefaultTolerance)
    {
        Debug.Assert(
            vector2.IsNearUnit(tolerance)
        );

        return vector1.IsNearUnit(tolerance) &&
               vector1.VectorDot(vector2).IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether the given value is nearly parallel to, within the given tolerance.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearParallelTo(this IPair<double> vector1, IPair<double> vector2, double tolerance = Float64Utils.DefaultTolerance)
    {
        return vector1.GetAngleCos(vector2).Abs().IsNearOne(tolerance);
    }

    /// <summary>
    /// Determines whether the given value is nearly opposite to, within the given tolerance.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearOppositeTo(this IPair<double> vector1, IPair<double> vector2, double tolerance = Float64Utils.DefaultTolerance)
    {
        return vector1.GetAngleCos(vector2).IsNearMinusOne(tolerance);
    }

    /// <summary>
    /// Determines whether the given value is nearly parallel to unit, within the given tolerance.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearParallelToUnit(this IPair<double> vector1, IPair<double> vector2, double tolerance = Float64Utils.DefaultTolerance)
    {
        return vector1.GetAngleCosWithUnit(vector2).Abs().IsNearOne(tolerance);
    }

    /// <summary>
    /// Determines whether the given value is nearly opposite to unit, within the given tolerance.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearOppositeToUnit(this IPair<double> vector1, IPair<double> vector2, double tolerance = Float64Utils.DefaultTolerance)
    {
        return vector1.GetAngleCosWithUnit(vector2).IsNearMinusOne(tolerance);
    }

    /// <summary>
    /// Determines whether the given value is nearly orthogonal to, within the given tolerance.
    /// </summary>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearOrthogonalTo(this IPair<double> vector1, IPair<double> vector2, double tolerance = Float64Utils.DefaultTolerance)
    {
        return vector1.VectorDot(vector2).IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether the given value is vector basis.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="basisIndex">The basis index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsVectorBasis(this IPair<double> vector, int basisIndex)
    {
        return basisIndex switch
        {
            0 => vector.Item1.IsOne() && vector.Item2.IsZero(),
            1 => vector.Item1.IsZero() && vector.Item2.IsOne(),
            _ => false
        };
    }

    /// <summary>
    /// Determines whether the given value is nearly vector basis, within the given tolerance.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="basisIndex">The basis index.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearVectorBasis(this IPair<double> vector, int basisIndex, double tolerance = 1e-12d)
    {
        var vector2 = basisIndex switch
        {
            0 => LinFloat64Vector2D.E1,
            1 => LinFloat64Vector2D.E2,
            _ => throw new InvalidOperationException()
        };

        return vector.VectorSubtract(vector2).IsNearZero(tolerance);
    }

    
    /// <summary>
    /// Gets the component vectors.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<LinFloat64Vector2D> GetComponentVectors(this IPair<double> vector)
    {
        return new Pair<LinFloat64Vector2D>(
            LinFloat64Vector2D.Create(vector.Item1, Float64Scalar.Zero),
            LinFloat64Vector2D.Create(Float64Scalar.Zero, vector.Item2)
        );
    }

    /// <summary>
    /// Returns a negative unit vector from the given one. If the length of the given vector is near 
    /// zero it's returned as-is
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D VectorNegative(this IPair<double> vector)
    {
        return LinFloat64Vector2D.Create(-vector.Item1, -vector.Item2);
    }

    /// <summary>
    /// Returns a negative unit vector from the given one. If the length of the given vector is near 
    /// zero it's returned as-is
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D VectorNegativeUnit(this IPair<double> vector)
    {
        var s = vector.L2Norm();
        if (s.IsNearZero())
            return vector.ToLinVector2D();

        s = -1.0d / s;
        return LinFloat64Vector2D.Create(vector.Item1 * s, vector.Item2 * s);
    }

    /// <summary>
    /// Adds the vectors.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D VectorAdd(this IPair<double> v1, IPair<double> v2)
    {
        return LinFloat64Vector2D.Create(v1.Item1 + v2.Item1,
            v1.Item2 + v2.Item2);
    }
    
    /// <summary>
    /// Adds the vectors.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2X">The v 2 x.</param>
    /// <param name="v2Y">The v 2 y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D VectorAdd(this IPair<double> v1, double v2X, double v2Y)
    {
        return LinFloat64Vector2D.Create(
            v1.Item1 + v2X,
            v1.Item2 + v2Y
        );
    }

    /// <summary>
    /// Subtracts the second vector from the first.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D VectorSubtract(this IPair<double> v1, IPair<double> v2)
    {
        return LinFloat64Vector2D.Create(v1.Item1 - v2.Item1,
            v1.Item2 - v2.Item2);
    }
    
    /// <summary>
    /// Subtracts the second vector from the first.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2X">The v 2 x.</param>
    /// <param name="v2Y">The v 2 y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D VectorSubtract(this IPair<double> v1, double v2X, double v2Y)
    {
        return LinFloat64Vector2D.Create(
            v1.Item1 - v2X,
            v1.Item2 - v2Y
        );
    }

    /// <summary>
    /// Multiplies the vector by a scalar.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D VectorTimes(this IPair<double> v1, double v2)
    {
        return LinFloat64Vector2D.Create(
            v1.Item1 * v2,
            v1.Item2 * v2
        );
    }

    /// <summary>
    /// Multiplies the vector by a scalar.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D VectorTimes(this double v1, IPair<double> v2)
    {
        return LinFloat64Vector2D.Create(
            v1 * v2.Item1,
            v1 * v2.Item2
        );
    }
    
    /// <summary>
    /// Computes the vector component times.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D VectorComponentTimes(this IPair<double> v1, IPair<double> v2)
    {
        return LinFloat64Vector2D.Create(
            v1.Item1 * v2.Item1,
            v1.Item2 * v2.Item2
        );
    }

    /// <summary>
    /// Computes the vector divide.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D VectorDivide(this IPair<double> v1, double v2)
    {
        v2 = 1d / v2;

        return LinFloat64Vector2D.Create(v1.Item1 * v2,
            v1.Item2 * v2);
    }

    /// <summary>
    /// Computes the vector divide by e norm.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D VectorDivideByENorm(this IPair<double> vector)
    {
        var norm = vector.L2Norm();

        return norm.IsZero()
            ? vector.ToLinVector2D()
            : vector.VectorDivide(norm);
    }

    /// <summary>
    /// True of the Euclidean squared length of this vector is near unity
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsUnitVector(this IPair<double> vector)
    {
        return vector
            .L2NormSquared()
            .IsOne();
    }

    /// <summary>
    /// True of the Euclidean squared length of this vector is near unity
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearUnitVector(this IPair<double> vector, double tolerance = Float64Utils.DefaultTolerance)
    {
        return vector
            .L2NormSquared()
            .IsNearEqual(1.0d, tolerance);
    }


    /// <summary>
    /// Converts the given value to a length and unit direction.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Tuple<double, LinFloat64Vector2D> ToLengthAndUnitDirection(this IPair<double> vector)
    {
        var length = Float64Utils.Hypot(vector.Item1, vector.Item2);

        var lengthInv = 1 / length;

        return Tuple.Create(
            length,
            LinFloat64Vector2D.Create(
                vector.Item1 * lengthInv,
                vector.Item2 * lengthInv
            )
        );
    }

    /// <summary>
    /// The Euclidean dot product between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double VectorDot(this IPair<double> v1, IPair<double> v2)
    {
        return v1.Item1 * v2.Item1 + v1.Item2 * v2.Item2;
    }
    
    /// <summary>
    /// Computes the dot product of the vectors.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Complex VectorDot(this IPair<Complex> v1, IPair<Complex> v2)
    {
        return v1.Item1 * v2.Item1.Conjugate() +
               v1.Item2 * v2.Item2.Conjugate();
    }

    /// <summary>
    /// The absolute value of the Euclidean dot product between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double VectorDotAbs(this IPair<double> v1, IPair<double> v2)
    {
        return Math.Abs(v1.Item1 * v2.Item1 + v1.Item2 * v2.Item2);
    }

    /// <summary>
    /// The Euclidean length of this vector when it represents a vector
    /// </summary>
    public static double L2Norm(this IPair<double> vector)
    {
        // Scale by the largest component so the squared terms cannot
        // overflow or underflow (same strategy as the n-D LinFloat64Vector)
        var s = Math.Max(Math.Abs(vector.Item1), Math.Abs(vector.Item2));

        if (s.IsZero() || !Float64Utils.IsFinite(s))
            return s;

        var x1 = vector.Item1 / s;
        var x2 = vector.Item2 / s;

        return s * Math.Sqrt(
            x1 * x1 + x2 * x2
        );
    }

    /// <summary>
    /// Computes the Euclidean (L2) norm.
    /// </summary>
    /// <param name="vectorX">The vector x.</param>
    /// <param name="vectorY">The vector y.</param>
    /// <returns>The result.</returns>
    public static double L2Norm(double vectorX, double vectorY)
    {
        return Float64Utils.Hypot(vectorX, vectorY);
    }

    /// <summary>
    /// Computes the Euclidean (L2) norm.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public static double L2Norm(this IPair<Complex> vector)
    {
        return Math.Sqrt(
            (vector.Item1 * vector.Item1.Conjugate()).Real +
            (vector.Item2 * vector.Item2.Conjugate()).Real
        );
    }

    /// <summary>
    /// The Euclidean squared length of this vector when it represents a vector
    /// </summary>
    public static double L2NormSquared(this IPair<double> vector)
    {
        return vector.Item1 * vector.Item1 +
               vector.Item2 * vector.Item2;
    }

    /// <summary>
    /// Computes the squared Euclidean (L2) norm.
    /// </summary>
    /// <param name="vectorX">The vector x.</param>
    /// <param name="vectorY">The vector y.</param>
    /// <returns>The result.</returns>
    public static double L2NormSquared(double vectorX, double vectorY)
    {
        return vectorX * vectorX +
               vectorY * vectorY;
    }

    /// <summary>
    /// Computes the squared Euclidean (L2) norm.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public static double L2NormSquared(this IPair<Complex> vector)
    {
        return (vector.Item1 * vector.Item1.Conjugate()).Real +
               (vector.Item2 * vector.Item2.Conjugate()).Real;
    }

    /// <summary>
    /// Converts the vector to complex number.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public static Complex VectorToComplexNumber(this IPair<double> vector)
    {
        return new Complex(
            vector.Item1,
            vector.Item2
        );
    }

    /// <summary>
    /// Converts the vector to unit complex number.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    public static Complex VectorToUnitComplexNumber(this IPair<double> vector)
    {
        var norm = vector.L2Norm();

        return norm.IsNearZero()
            ? Complex.Zero
            : new Complex(
                vector.Item1 / norm,
                vector.Item2 / norm
            );
    }
    
    /// <summary>
    /// The GA Euclidean cross product between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double VectorCross(this IPair<double> v1, IPair<double> v2)
    {
        return v1.Item1 * v2.Item2 - v1.Item2 * v2.Item1;
    }
    
    /// <summary>
    /// The GA Euclidean cross product between the given vectors
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign VectorCrossSign(this IPair<double> v1, IPair<double> v2)
    {
        return (v1.Item1 * v2.Item2 - v1.Item2 * v2.Item1).Sign();
    }

}
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Angles;

/// <summary>
/// Extension methods providing shared behavior for all ILinFloat64Angle implementations.
/// These methods replace the functionality previously provided by the abstract record
/// ILinFloat64Angle, enabling efficient value-type semantics via readonly record structs.
/// </summary>
public static class LinFloat64AngleExtensions
{
    // -------------------------------------------------------------------------
    // Constants (moved from abstract class)
    // -------------------------------------------------------------------------
    
    /// <summary>
    /// The pi.
    /// </summary>
    public const double Pi = Math.PI;
    /// <summary>
    /// The pi times 2.
    /// </summary>
    public const double PiTimes2 = Math.Tau;
    /// <summary>
    /// The pi times 4.
    /// </summary>
    public const double PiTimes4 = Math.PI * 4;
    /// <summary>
    /// The pi over 2.
    /// </summary>
    public const double PiOver2 = Math.PI / 2;
    /// <summary>
    /// The degree to radian factor.
    /// </summary>
    public const double DegreeToRadianFactor = Math.PI / 180d;
    /// <summary>
    /// The radian to degree factor.
    /// </summary>
    public const double RadianToDegreeFactor = 180d / Math.PI;

    /// <summary>
    /// The angle 0 radians.
    /// </summary>
    public const double Angle0Radians = 0d;
    /// <summary>
    /// The angle 30 radians.
    /// </summary>
    public const double Angle30Radians = 30 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 45 radians.
    /// </summary>
    public const double Angle45Radians = 45 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 60 radians.
    /// </summary>
    public const double Angle60Radians = 60 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 90 radians.
    /// </summary>
    public const double Angle90Radians = 90 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 120 radians.
    /// </summary>
    public const double Angle120Radians = 120 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 135 radians.
    /// </summary>
    public const double Angle135Radians = 135 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 150 radians.
    /// </summary>
    public const double Angle150Radians = 150 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 180 radians.
    /// </summary>
    public const double Angle180Radians = 180 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 210 radians.
    /// </summary>
    public const double Angle210Radians = 210 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 225 radians.
    /// </summary>
    public const double Angle225Radians = 225 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 240 radians.
    /// </summary>
    public const double Angle240Radians = 240 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 270 radians.
    /// </summary>
    public const double Angle270Radians = 270 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 300 radians.
    /// </summary>
    public const double Angle300Radians = 300 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 315 radians.
    /// </summary>
    public const double Angle315Radians = 315 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 330 radians.
    /// </summary>
    public const double Angle330Radians = 330 * DegreeToRadianFactor;
    /// <summary>
    /// The angle 360 radians.
    /// </summary>
    public const double Angle360Radians = 360 * DegreeToRadianFactor;

    // -------------------------------------------------------------------------
    // Equality & comparison
    // -------------------------------------------------------------------------

    /// <summary>
    /// Determines whether the given value is equal.
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsEqual(this ILinFloat64Angle angle1, ILinFloat64Angle angle2)
        => (angle1.RadiansValue - angle2.RadiansValue).IsZero();

    /// <summary>
    /// Determines whether the given value is nearly equal, within the given tolerance.
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearEqual(this ILinFloat64Angle angle1, ILinFloat64Angle angle2, double tolerance = Float64Utils.DefaultTolerance)
        => (angle1.RadiansValue - angle2.RadiansValue).IsNearZero(tolerance);

    /// <summary>
    /// Determines whether the given value is equal polar.
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsEqualPolar(this ILinFloat64Angle angle1, ILinFloat64Angle angle2)
    {
        // Cos/Sin checks inherently bypass the [0, 360] boundary float anomalies 
        return (angle1.CosValue - angle2.CosValue).IsZero() && 
               (angle1.SinValue - angle2.SinValue).IsZero();
    }

    /// <summary>
    /// Determines whether the given value is nearly equal polar, within the given tolerance.
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearEqualPolar(this ILinFloat64Angle angle1, ILinFloat64Angle angle2, double tolerance = Float64Utils.DefaultTolerance)
    {
        return (angle1.CosValue - angle2.CosValue).IsNearZero(tolerance) && 
               (angle1.SinValue - angle2.SinValue).IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether the given value is complementary.
    /// </summary>
    /// <typeparam name="T">The scalar type.</typeparam>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsComplementary<T>(this ILinFloat64Angle<T> angle1, ILinFloat64Angle<T> angle2)
        where T : ILinFloat64Angle<T>
    {
        return angle1.RadiansAdd(angle2.RadiansValue).IsRight();
    }

    /// <summary>
    /// Determines whether the given value is nearly complementary, within the given tolerance.
    /// </summary>
    /// <typeparam name="T">The scalar type.</typeparam>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearComplementary<T>(this ILinFloat64Angle<T> angle1, ILinFloat64Angle<T> angle2, double tolerance = Float64Utils.DefaultTolerance)
        where T : ILinFloat64Angle<T>
    {
        return angle1.RadiansAdd(angle2.RadiansValue).IsRight(tolerance);
    }

    /// <summary>
    /// Determines whether the given value is supplementary.
    /// </summary>
    /// <typeparam name="T">The scalar type.</typeparam>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsSupplementary<T>(this ILinFloat64Angle<T> angle1, ILinFloat64Angle<T> angle2)
        where T : ILinFloat64Angle<T>
    {
        return angle1.RadiansAdd(angle2.RadiansValue).IsStraight();
    }

    /// <summary>
    /// Determines whether the given value is nearly supplementary, within the given tolerance.
    /// </summary>
    /// <typeparam name="T">The scalar type.</typeparam>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsNearSupplementary<T>(this ILinFloat64Angle<T> angle1, ILinFloat64Angle<T> angle2, double tolerance = Float64Utils.DefaultTolerance)
        where T : ILinFloat64Angle<T>
    {
        return angle1.RadiansAdd(angle2.RadiansValue).IsStraight(tolerance);
    }

    // -------------------------------------------------------------------------
    // Range conversions
    // -------------------------------------------------------------------------

    /// <summary>
    /// Gets the radians.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetRadians(this ILinFloat64Angle angle, LinAngleRange range)
        => range.GetRadians(angle.RadiansValue);

    /// <summary>
    /// Gets the degrees.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double GetDegrees(this ILinFloat64Angle angle, LinAngleRange range)
        => range.GetDegrees(angle.DegreesValue);

    // -------------------------------------------------------------------------
    // Half / Double / Triple angle operations
    // -------------------------------------------------------------------------
    
    /// <summary>
    /// Computes the half polar angle.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle HalfPolarAngle(this ILinFloat64Angle angle)
        => LinFloat64PolarAngle.HalfAngleFromCosSin(angle.CosValue, angle.SinValue);

    /// <summary>
    /// Computes the half polar angle.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle HalfPolarAngle(this ILinFloat64Angle angle, LinAngleRange range)
    {
        var (cosValue, sinValue) = range.GetPolarAngleFromRadians(angle.RadiansValue);
        return LinFloat64PolarAngle.HalfAngleFromCosSin(cosValue, sinValue);
    }

    /// <summary>
    /// Computes the half directed angle.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle HalfDirectedAngle(this ILinFloat64Angle angle)
        => LinFloat64DirectedAngle.FromRadians(angle.RadiansValue / 2);

    /// <summary>
    /// Computes the half directed angle.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle HalfDirectedAngle(this ILinFloat64Angle angle, LinAngleRange range)
    {
        var radiansValue = range.GetRadians(angle.RadiansValue);
        return LinFloat64DirectedAngle.FromRadians(radiansValue / 2);
    }

    /// <summary>
    /// Computes the double polar angle.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle DoublePolarAngle(this ILinFloat64Angle angle)
        => LinFloat64PolarAngle.DoubleAngleFromCosSin(angle.CosValue, angle.SinValue);

    /// <summary>
    /// Computes the double polar angle.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle DoublePolarAngle(this ILinFloat64Angle angle, LinAngleRange range)
    {
        var (cosValue, sinValue) = range.GetPolarAngleFromRadians(angle.RadiansValue);
        return LinFloat64PolarAngle.DoubleAngleFromCosSin(cosValue, sinValue);
    }

    /// <summary>
    /// Computes the double directed angle.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleDirectedAngle(this ILinFloat64Angle angle)
        => LinFloat64DirectedAngle.FromRadians(angle.RadiansValue * 2);

    /// <summary>
    /// Computes the double directed angle.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleDirectedAngle(this ILinFloat64Angle angle, LinAngleRange range)
    {
        var radiansValue = range.GetRadians(angle.RadiansValue);
        return LinFloat64DirectedAngle.FromRadians(radiansValue * 2);
    }

    /// <summary>
    /// Computes the triple polar angle.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle TriplePolarAngle(this ILinFloat64Angle angle)
        => LinFloat64PolarAngle.TripleAngleFromCosSin(angle.CosValue, angle.SinValue);

    /// <summary>
    /// Computes the triple polar angle.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle TriplePolarAngle(this ILinFloat64Angle angle, LinAngleRange range)
    {
        var (cosValue, sinValue) = range.GetPolarAngleFromRadians(angle.RadiansValue);
        return LinFloat64PolarAngle.TripleAngleFromCosSin(cosValue, sinValue);
    }

    /// <summary>
    /// Computes the triple directed angle.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TripleDirectedAngle(this ILinFloat64Angle angle)
        => LinFloat64DirectedAngle.FromRadians(angle.RadiansValue * 3);

    /// <summary>
    /// Computes the triple directed angle.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TripleDirectedAngle(this ILinFloat64Angle angle, LinAngleRange range)
    {
        var radiansValue = range.GetRadians(angle.RadiansValue);
        return LinFloat64DirectedAngle.FromRadians(radiansValue * 3);
    }

    // -------------------------------------------------------------------------
    // Conversions
    // -------------------------------------------------------------------------

    /// <summary>
    /// Converts the given value to a directed angle.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle ToDirectedAngle(this ILinFloat64Angle angle)
        => angle is LinFloat64DirectedAngle directed
            ? directed
            : LinFloat64DirectedAngle.FromRadians(angle.RadiansValue);

    /// <summary>
    /// Converts the given value to a directed angle.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle ToDirectedAngle(this ILinFloat64Angle angle, LinAngleRange range)
        => LinFloat64DirectedAngle.FromRadians(angle.RadiansValue, range);

    /// <summary>
    /// Converts the given value to a polar angle in periodic range.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="maxRadians">The max radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle ToPolarAngleInPeriodicRange(this ILinFloat64Angle angle, double maxRadians)
    {
        Debug.Assert(maxRadians is > 0d and <= PiTimes2);
        
        // Replaced complex truncation branching with pure O(1) modulo arithmetic
        var radians = angle.RadiansValue % maxRadians;
        if (radians < 0) 
            radians += maxRadians;
            
        return LinFloat64PolarAngle.FromRadians(radians);
    }

    /// <summary>
    /// Converts the given value to a polar vector 2-D.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarVector2D ToPolarVector2D(this ILinFloat64Angle angle)
        => new LinFloat64PolarVector2D(angle.ToPolarAngle());

    /// <summary>
    /// Converts the given value to a polar vector 2-D.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="r">The r.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarVector2D ToPolarVector2D(this ILinFloat64Angle angle, double r)
        => new LinFloat64PolarVector2D(r, angle.ToPolarAngle());

    /// <summary>
    /// Converts the given value to a complex number.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Complex ToComplexNumber(this ILinFloat64Angle angle)
        => new Complex(angle.CosValue, angle.SinValue);

    /// <summary>
    /// Converts the given value to a complex number.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="modulusValue">The modulus value.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Complex ToComplexNumber(this ILinFloat64Angle angle, double modulusValue)
        => new Complex(modulusValue * angle.CosValue, modulusValue * angle.SinValue);

    /// <summary>
    /// Converts the given value to a complex conjugate number.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Complex ToComplexConjugateNumber(this ILinFloat64Angle angle)
        => new Complex(angle.CosValue, -angle.SinValue);

    /// <summary>
    /// Converts the given value to a complex conjugate number.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="modulusValue">The modulus value.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Complex ToComplexConjugateNumber(this ILinFloat64Angle angle, double modulusValue)
        => new Complex(modulusValue * angle.CosValue, -modulusValue * angle.SinValue);

    /// <summary>
    /// Converts the given value to a quaternion.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion ToQuaternion(this ILinFloat64Angle angle, ITriplet<double> axis)
        => LinFloat64Quaternion.CreateFromAxisAngle(axis, angle);

    /// <summary>
    /// Converts the given value to a quaternion.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion ToQuaternion(this ILinFloat64Angle angle, LinBasisVector axis)
        => LinFloat64Quaternion.CreateFromAxisAngle(axis, angle);

    /// <summary>
    /// Converts the given value to a square matrix 2.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static SquareMatrix2 ToSquareMatrix2(this ILinFloat64Angle angle)
        => SquareMatrix2.CreateRotationMatrix2D(angle);

    // -------------------------------------------------------------------------
    // Rotation operations
    // -------------------------------------------------------------------------

    /// <summary>
    /// Rotates the basis frame 2-D.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<LinFloat64Vector2D> RotateBasisFrame2D(this ILinFloat64Angle angle)
        => new Pair<LinFloat64Vector2D>(
            angle.Rotate(LinFloat64Vector2D.E1),
            angle.Rotate(LinFloat64Vector2D.E2)
        );

    /// <summary>
    /// Rotates the value.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D Rotate(this ILinFloat64Angle angle, double x, double y)
    {
        var cosValue = angle.CosValue;
        var sinValue = angle.SinValue;
        var x1 = x * cosValue - y * sinValue;
        var y1 = x * sinValue + y * cosValue;
        return LinFloat64Vector2D.Create(x1, y1);
    }

    /// <summary>
    /// Rotates the value.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="axis">The axis.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D Rotate(this ILinFloat64Angle angle, LinBasisVector axis)
    {
        var cosValue = angle.CosValue;
        var sinValue = angle.SinValue;
        var (x, y) = axis.ToLinVector2D();
        var x1 = x * cosValue - y * sinValue;
        var y1 = x * sinValue + y * cosValue;
        return LinFloat64Vector2D.Create(x1, y1);
    }

    /// <summary>
    /// Rotates the value.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector2D Rotate(this ILinFloat64Angle angle, IPair<double> vector)
    {
        var cosValue = angle.CosValue;
        var sinValue = angle.SinValue;
        var x = vector.Item1;
        var y = vector.Item2;
        var x1 = x * cosValue - y * sinValue;
        var y1 = x * sinValue + y * cosValue;
        return LinFloat64Vector2D.Create(x1, y1);
    }

    /// <summary>
    /// Rotates the value.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<LinFloat64Vector2D> Rotate(this ILinFloat64Angle angle, IPair<double> vector1, IPair<double> vector2)
        => new Pair<LinFloat64Vector2D>(angle.Rotate(vector1), angle.Rotate(vector2));

    /// <summary>
    /// Rotates the value.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="vector1">The first vector.</param>
    /// <param name="vector2">The second vector.</param>
    /// <param name="vector3">The third vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Triplet<LinFloat64Vector2D> Rotate(this ILinFloat64Angle angle, IPair<double> vector1, IPair<double> vector2, IPair<double> vector3)
        => new Triplet<LinFloat64Vector2D>(angle.Rotate(vector1), angle.Rotate(vector2), angle.Rotate(vector3));

    /// <summary>
    /// Rotates the value.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="vectorArray">The vector array.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IReadOnlyList<LinFloat64Vector2D> Rotate(this ILinFloat64Angle angle, params IPair<double>[] vectorArray)
    {
        var result = new LinFloat64Vector2D[vectorArray.Length];
        for (var i = 0; i < vectorArray.Length; i++)
            result[i] = angle.Rotate(vectorArray[i]);
        return result;
    }

    /// <summary>
    /// Rotates the value.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="vectorList">The vector list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<LinFloat64Vector2D> Rotate(this ILinFloat64Angle angle, IEnumerable<IPair<double>> vectorList)
        => vectorList.Select(angle.Rotate);

    // -------------------------------------------------------------------------
    // Deconstruction
    // -------------------------------------------------------------------------

    /// <summary>
    /// Splits this object into its components.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="angleCos">The angle cos.</param>
    /// <param name="angleSin">The angle sin.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static void Deconstruct(this ILinFloat64Angle angle, out double angleCos, out double angleSin)
    {
        angleCos = angle.CosValue;
        angleSin = angle.SinValue;
    }
}
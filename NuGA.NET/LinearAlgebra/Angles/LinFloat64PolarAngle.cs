using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Float64.Vectors.Space4D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

// ReSharper disable CompareOfFloatsByEqualityOperator

namespace NuGA.NET.LinearAlgebra.Float64.Angles;

/// <summary>
/// A polar angle stored as cos/sin pair with canonical range [0, 2π).
/// Implemented as a readonly record struct for zero-allocation performance.
/// The radians value is computed on demand from the stored cos/sin values.
/// </summary>
public readonly record struct LinFloat64PolarAngle :
    ILinFloat64Angle<LinFloat64PolarAngle>,
    IComparable<LinFloat64PolarAngle>
{
    // Precomputed constants for common angles
    private static readonly double Cos45 = Math.Sqrt(0.5);
    private static readonly double Sin45 = Math.Sqrt(0.5);
    private static readonly double Cos30 = Math.Sqrt(0.75);
    private static readonly double Sin30 = 0.5;
    private static readonly double Cos60 = 0.5;
    private static readonly double Sin60 = Math.Sqrt(0.75);

    // -------------------------------------------------------------------------
    // Predefined constants
    // -------------------------------------------------------------------------
    
    /// <summary>
    /// Gets the angle 0.
    /// </summary>
    public static LinFloat64PolarAngle Angle0 { get; } = FromCosSin(1, 0);
    
    /// <summary>
    /// Gets the angle 30.
    /// </summary>
    public static LinFloat64PolarAngle Angle30 { get; } = FromCosSin(Cos30, Sin30);
    
    /// <summary>
    /// Gets the angle 45.
    /// </summary>
    public static LinFloat64PolarAngle Angle45 { get; } = FromCosSin(Cos45, Sin45);
    
    /// <summary>
    /// Gets the angle 60.
    /// </summary>
    public static LinFloat64PolarAngle Angle60 { get; } = FromCosSin(Cos60, Sin60);
    
    /// <summary>
    /// Gets the angle 90.
    /// </summary>
    public static LinFloat64PolarAngle Angle90 { get; } = FromCosSin(0, 1);
    
    /// <summary>
    /// Gets the angle 120.
    /// </summary>
    public static LinFloat64PolarAngle Angle120 { get; } = FromCosSin(-Cos60, Sin60);
    
    /// <summary>
    /// Gets the angle 135.
    /// </summary>
    public static LinFloat64PolarAngle Angle135 { get; } = FromCosSin(-Cos45, Sin45);
    
    /// <summary>
    /// Gets the angle 150.
    /// </summary>
    public static LinFloat64PolarAngle Angle150 { get; } = FromCosSin(-Cos30, Sin30);
    
    /// <summary>
    /// Gets the angle 180.
    /// </summary>
    public static LinFloat64PolarAngle Angle180 { get; } = FromCosSin(-1, 0);
    
    /// <summary>
    /// Gets the angle 210.
    /// </summary>
    public static LinFloat64PolarAngle Angle210 { get; } = FromCosSin(-Cos30, -Sin30);
    
    /// <summary>
    /// Gets the angle 225.
    /// </summary>
    public static LinFloat64PolarAngle Angle225 { get; } = FromCosSin(-Cos45, -Sin45);
    
    /// <summary>
    /// Gets the angle 240.
    /// </summary>
    public static LinFloat64PolarAngle Angle240 { get; } = FromCosSin(-Cos60, -Sin60);
    
    /// <summary>
    /// Gets the angle 270.
    /// </summary>
    public static LinFloat64PolarAngle Angle270 { get; } = FromCosSin(0, -1);
    
    /// <summary>
    /// Gets the angle 300.
    /// </summary>
    public static LinFloat64PolarAngle Angle300 { get; } = FromCosSin(Cos60, -Sin60);
    
    /// <summary>
    /// Gets the angle 315.
    /// </summary>
    public static LinFloat64PolarAngle Angle315 { get; } = FromCosSin(Cos45, -Sin45);
    
    /// <summary>
    /// Gets the angle 330.
    /// </summary>
    public static LinFloat64PolarAngle Angle330 { get; } = FromCosSin(Cos30, -Sin30);
    
    /// <summary>
    /// Gets the angle 360.
    /// </summary>
    public static LinFloat64PolarAngle Angle360 => Angle0;

    // -------------------------------------------------------------------------
    // Factory methods
    // -------------------------------------------------------------------------
    
    /// <summary>
    /// Computes the from degrees.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromDegrees(int angleInDegrees)
    {
        return new LinFloat64PolarAngle(angleInDegrees.DegreesToRadians());
    }

    /// <summary>
    /// Computes the from degrees.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromDegrees(double angleInDegrees)
    {
        return new LinFloat64PolarAngle(angleInDegrees.DegreesToRadians());
    }

    /// <summary>
    /// Computes the from degrees.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromDegrees(IFloat64Scalar angleInDegrees)
    {
        return FromDegrees(angleInDegrees.ScalarValue);
    }

    /// <summary>
    /// Computes the from radians.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromRadians(double angleInRadians)
    {
        return new LinFloat64PolarAngle(angleInRadians);
    }

    /// <summary>
    /// Computes the from radians.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromRadians(IFloat64Scalar angleInRadians)
    {
        return new LinFloat64PolarAngle(angleInRadians.ScalarValue);
    }

    /// <summary>
    /// Computes the from cos sin.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromCosSin(double angleCos, double angleSin)
    {
        return new LinFloat64PolarAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the from cos.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromCos(double angleCos)
    {
        var angleSin = angleCos.CosToRadiansSin();
        return new LinFloat64PolarAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the from cos.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromCos(IFloat64Scalar angleCos)
    {
        return FromCos(angleCos.ScalarValue);
    }

    /// <summary>
    /// Computes the from sin.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromSin(double angleSin)
    {
        var angleCos = angleSin.SinToRadiansCos();
        return new LinFloat64PolarAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the from sin.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromSin(IFloat64Scalar angleSin)
    {
        return FromSin(angleSin.ScalarValue);
    }

    /// <summary>
    /// Computes the from tan.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromTan(double angleTan)
    {
        var (angleCos, angleSin) = angleTan.TanToRadiansCosSin();
        return new LinFloat64PolarAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the from tan.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromTan(IFloat64Scalar angleTan)
    {
        return FromTan(angleTan.ScalarValue);
    }

    /// <summary>
    /// Computes the from tan squared.
    /// </summary>
    /// <param name="angleTanSquared">The angle tan squared.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromTanSquared(double angleTanSquared)
    {
        var (angleCos, angleSin) = angleTanSquared.TanSquaredToRadiansCosSin();
        return new LinFloat64PolarAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the from tan squared.
    /// </summary>
    /// <param name="angleTanSquared">The angle tan squared.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromTanSquared(IFloat64Scalar angleTanSquared)
    {
        return FromTanSquared(angleTanSquared.ScalarValue);
    }

    /// <summary>
    /// Computes the half angle from cos sin.
    /// </summary>
    /// <param name="doubleAngleCos">The double angle cos.</param>
    /// <param name="doubleAngleSin">The double angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle HalfAngleFromCosSin(double doubleAngleCos, double doubleAngleSin)
    {
        // Half of the angle θ ∈ [0, 2π), i.e. a result in [0, π). Only the larger of cos(θ/2),
        // sin(θ/2) is taken from a square root; the other comes from sin θ = 2·cos(θ/2)·sin(θ/2).
        // (Both from square roots loses all precision: for |θ| < 1e-8, 1 − cos θ rounds to 0.)
        var absSin = Math.Abs(doubleAngleSin);
        double angleCos, angleSin;

        if (doubleAngleCos >= 0d)
        {
            angleCos = Math.Sqrt(0.5d * (1d + doubleAngleCos));
            angleSin = absSin / (2d * angleCos);
        }
        else
        {
            angleSin = Math.Sqrt(0.5d * (1d - doubleAngleCos));
            angleCos = absSin / (2d * angleSin);
        }

        // θ in (π, 2π): θ/2 in (π/2, π), so cos(θ/2) < 0.
        if (doubleAngleSin < 0) angleCos = -angleCos;

        return new LinFloat64PolarAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the half angle from cos.
    /// </summary>
    /// <param name="doubleAngleCos">The double angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle HalfAngleFromCos(double doubleAngleCos)
    {
        var (angleCos, angleSin) = doubleAngleCos.CosToHalfRadiansCosSin();
        return new LinFloat64PolarAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the half angle from cos.
    /// </summary>
    /// <param name="doubleAngleCos">The double angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle HalfAngleFromCos(IFloat64Scalar doubleAngleCos)
    {
        return HalfAngleFromCos(doubleAngleCos.ScalarValue);
    }

    /// <summary>
    /// Computes the half angle from sin.
    /// </summary>
    /// <param name="doubleAngleSin">The double angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle HalfAngleFromSin(double doubleAngleSin)
    {
        var (angleCos, angleSin) = doubleAngleSin.SinToHalfRadiansCosSin();
        return new LinFloat64PolarAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the half angle from sin.
    /// </summary>
    /// <param name="doubleAngleSin">The double angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle HalfAngleFromSin(IFloat64Scalar doubleAngleSin)
    {
        return HalfAngleFromSin(doubleAngleSin.ScalarValue);
    }

    /// <summary>
    /// Computes the double angle from cos sin.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle DoubleAngleFromCosSin(double halfAngleCos, double halfAngleSin)
    {
        var angleCos = 2 * halfAngleCos * halfAngleCos - 1;
        var angleSin = 2 * halfAngleCos * halfAngleSin;
        
        // MODIFIED: Prevent magnitude drift in polynomial expansions
        return FromVector(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the double angle from cos.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle DoubleAngleFromCos(double halfAngleCos)
    {
        var (angleCos, angleSin) = halfAngleCos.CosToDoubleRadiansCosSin();
        return new LinFloat64PolarAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the double angle from cos.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle DoubleAngleFromCos(IFloat64Scalar halfAngleCos)
    {
        return DoubleAngleFromCos(halfAngleCos.ScalarValue);
    }

    /// <summary>
    /// Computes the double angle from sin.
    /// </summary>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle DoubleAngleFromSin(double halfAngleSin)
    {
        var (angleCos, angleSin) = halfAngleSin.SinToDoubleRadiansCosSin();
        return new LinFloat64PolarAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the double angle from sin.
    /// </summary>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle DoubleAngleFromSin(IFloat64Scalar halfAngleSin)
    {
        return DoubleAngleFromSin(halfAngleSin.ScalarValue);
    }

    /// <summary>
    /// Computes the double angle from tan.
    /// </summary>
    /// <param name="halfAngleTan">The half angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle DoubleAngleFromTan(double halfAngleTan)
    {
        var (angleCos, angleSin) = halfAngleTan.TanToDoubleRadiansCosSin();
        return new LinFloat64PolarAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the double angle from tan.
    /// </summary>
    /// <param name="halfAngleTan">The half angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle DoubleAngleFromTan(IFloat64Scalar halfAngleTan)
    {
        return DoubleAngleFromTan(halfAngleTan.ScalarValue);
    }

    /// <summary>
    /// Computes the triple angle from cos sin.
    /// </summary>
    /// <param name="thirdAngleCos">The third angle cos.</param>
    /// <param name="thirdAngleSin">The third angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle TripleAngleFromCosSin(double thirdAngleCos, double thirdAngleSin)
    {
        var angleCos = thirdAngleCos.CosToTripleRadiansCos();
        var angleSin = thirdAngleSin.SinToTripleRadiansSin();
        
        // Prevent magnitude drift 
        return FromVector(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the triple angle from cos.
    /// </summary>
    /// <param name="thirdAngleCos">The third angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle TripleAngleFromCos(double thirdAngleCos)
    {
        var (angleCos, angleSin) = thirdAngleCos.CosToTripleRadiansCosSin();
        return new LinFloat64PolarAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the triple angle from cos.
    /// </summary>
    /// <param name="thirdAngleCos">The third angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle TripleAngleFromCos(IFloat64Scalar thirdAngleCos)
    {
        return TripleAngleFromCos(thirdAngleCos.ScalarValue);
    }

    /// <summary>
    /// Computes the triple angle from sin.
    /// </summary>
    /// <param name="thirdAngleSin">The third angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle TripleAngleFromSin(double thirdAngleSin)
    {
        var (angleCos, angleSin) = thirdAngleSin.SinToTripleRadiansCosSin();
        return new LinFloat64PolarAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the triple angle from sin.
    /// </summary>
    /// <param name="thirdAngleSin">The third angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle TripleAngleFromSin(IFloat64Scalar thirdAngleSin)
    {
        return TripleAngleFromSin(thirdAngleSin.ScalarValue);
    }

    /// <summary>
    /// Computes the from vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromVector(double x, double y)
    {
        var r = double.Hypot(x, y);
        Debug.Assert(r.IsValid() && r.IsFinite());
        return r.IsZero() ? Angle0 : new LinFloat64PolarAngle(x / r, y / r);
    }

    /// <summary>
    /// Computes the from vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromVector(Float64Scalar x, Float64Scalar y)
    {
        return FromVector(x.ScalarValue, y.ScalarValue);
    }

    /// <summary>
    /// Computes the from vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromVector(IFloat64Scalar x, IFloat64Scalar y)
    {
        return FromVector(x.ScalarValue, y.ScalarValue);
    }

    /// <summary>
    /// Computes the from vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromVector(IPair<double> vector)
    {
        return FromVector(vector.Item1, vector.Item2);
    }

    /// <summary>
    /// Computes the from unit vectors.
    /// </summary>
    /// <param name="v1">The v 1.</param>
    /// <param name="v2">The v 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromUnitVectors(IPair<double> v1, IPair<double> v2)
    {
        // Use both dot and cross product to preserve 2D orientation
        var cosAngle = v1.Item1 * v2.Item1 + v1.Item2 * v2.Item2;
        var sinAngle = v1.Item1 * v2.Item2 - v1.Item2 * v2.Item1;
	
        // MODIFIED: Normalizes the resultant trigonometric pair against precision drift
        return FromVector(cosAngle, sinAngle);
    }

    /// <summary>
    /// Computes the from unit vectors.
    /// </summary>
    /// <param name="v1">The v 1.</param>
    /// <param name="v2">The v 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromUnitVectors(ITriplet<double> v1, ITriplet<double> v2)
    {
        return FromCos(v1.VectorDot(v2).Clamp(-1d, 1d));
    }

    /// <summary>
    /// Computes the from unit vectors.
    /// </summary>
    /// <param name="v1">The v 1.</param>
    /// <param name="v2">The v 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle FromUnitVectors(IQuad<double> v1, IQuad<double> v2)
    {
        return FromCos(v1.VectorDot(v2).Clamp(-1d, 1d));
    }


    // -------------------------------------------------------------------------
    // Operators (concrete overloads to avoid boxing through ILinFloat64Angle)
    // -------------------------------------------------------------------------

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator -(LinFloat64PolarAngle a1)
    {
        return new LinFloat64PolarAngle(a1.CosValue, -a1.SinValue);
    }


    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator +(double a1, LinFloat64PolarAngle a2)
    {
        var a1Cos = Math.Cos(a1);
        var a1Sin = Math.Sin(a1);
        var a2Cos = a2.CosValue;
        var a2Sin = a2.SinValue;
        var angleCos = a1Cos * a2Cos - a1Sin * a2Sin;
        var angleSin = a1Sin * a2Cos + a1Cos * a2Sin;
	
        // Use FromVector to maintain unit length stability
        return FromVector(angleCos, angleSin);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator +(IFloat64Scalar a1, LinFloat64PolarAngle a2)
    {
        return a1.ScalarValue + a2;
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator +(LinFloat64PolarAngle a1, double a2)
    {
        var a1Cos = a1.CosValue;
        var a1Sin = a1.SinValue;
        var a2Cos = Math.Cos(a2);
        var a2Sin = Math.Sin(a2);
        var angleCos = a1Cos * a2Cos - a1Sin * a2Sin;
        var angleSin = a1Sin * a2Cos + a1Cos * a2Sin;
        
        return FromVector(angleCos, angleSin);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator +(LinFloat64PolarAngle a1, IFloat64Scalar a2)
    {
        return a1 + a2.ScalarValue;
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator +(LinFloat64PolarAngle a1, ILinFloat64Angle a2)
    {
        var a1Cos = a1.CosValue;
        var a1Sin = a1.SinValue;
        var a2Cos = a2.CosValue;
        var a2Sin = a2.SinValue;
        var angleCos = a1Cos * a2Cos - a1Sin * a2Sin;
        var angleSin = a1Sin * a2Cos + a1Cos * a2Sin;
        
        return FromVector(angleCos, angleSin);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator +(ILinFloat64Angle a1, LinFloat64PolarAngle a2)
    {
        return a2 + a1;
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator +(LinFloat64PolarAngle a1, LinFloat64PolarAngle a2)
    {
        var a1Cos = a1.CosValue;
        var a1Sin = a1.SinValue;
        var a2Cos = a2.CosValue;
        var a2Sin = a2.SinValue;
        var angleCos = a1Cos * a2Cos - a1Sin * a2Sin;
        var angleSin = a1Sin * a2Cos + a1Cos * a2Sin;
        
        return FromVector(angleCos, angleSin);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator +(LinFloat64PolarAngle a1, LinFloat64DirectedAngle a2)
    {
        return a1 + a2.RadiansValue;
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator +(LinFloat64DirectedAngle a1, LinFloat64PolarAngle a2)
    {
        return a2 + a1.RadiansValue;
    }


    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator -(double a1, LinFloat64PolarAngle a2)
    {
        var a1Cos = Math.Cos(a1);
        var a1Sin = Math.Sin(a1);
        var a2Cos = a2.CosValue;
        var a2Sin = a2.SinValue;
        var angleCos = a1Cos * a2Cos + a1Sin * a2Sin;
        var angleSin = a1Sin * a2Cos - a1Cos * a2Sin;
        
        return FromVector(angleCos, angleSin);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator -(IFloat64Scalar a1, LinFloat64PolarAngle a2)
    {
        return a1.ScalarValue - a2;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator -(LinFloat64PolarAngle a1, double a2)
    {
        var a1Cos = a1.CosValue;
        var a1Sin = a1.SinValue;
        var a2Cos = Math.Cos(a2);
        var a2Sin = Math.Sin(a2);
        var angleCos = a1Cos * a2Cos + a1Sin * a2Sin;
        var angleSin = a1Sin * a2Cos - a1Cos * a2Sin;
        
        return FromVector(angleCos, angleSin);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator -(LinFloat64PolarAngle a1, IFloat64Scalar a2)
    {
        return a1 - a2.ScalarValue;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator -(LinFloat64PolarAngle a1, ILinFloat64Angle a2)
    {
        var a1Cos = a1.CosValue;
        var a1Sin = a1.SinValue;
        var a2Cos = a2.CosValue;
        var a2Sin = a2.SinValue;
        var angleCos = a1Cos * a2Cos + a1Sin * a2Sin;
        var angleSin = a1Sin * a2Cos - a1Cos * a2Sin;
        
        return FromVector(angleCos, angleSin);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator -(ILinFloat64Angle a1, LinFloat64PolarAngle a2)
    {
        var a1Cos = a1.CosValue;
        var a1Sin = a1.SinValue;
        var a2Cos = a2.CosValue;
        var a2Sin = a2.SinValue;
        var angleCos = a1Cos * a2Cos + a1Sin * a2Sin;
        var angleSin = a1Sin * a2Cos - a1Cos * a2Sin;
        
        return FromVector(angleCos, angleSin);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator -(LinFloat64PolarAngle a1, LinFloat64PolarAngle a2)
    {
        var a1Cos = a1.CosValue;
        var a1Sin = a1.SinValue;
        var a2Cos = a2.CosValue;
        var a2Sin = a2.SinValue;
        var angleCos = a1Cos * a2Cos + a1Sin * a2Sin;
        var angleSin = a1Sin * a2Cos - a1Cos * a2Sin;
        
        return FromVector(angleCos, angleSin);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator -(LinFloat64PolarAngle a1, LinFloat64DirectedAngle a2)
    {
        return a1 - a2.RadiansValue;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="a1">The a 1.</param>
    /// <param name="a2">The a 2.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64PolarAngle operator -(LinFloat64DirectedAngle a1, LinFloat64PolarAngle a2)
    {
        return a1.RadiansValue - a2;
    }


    // -------------------------------------------------------------------------
    // Core properties (interface implementation)
    // -------------------------------------------------------------------------

    /// <summary>
    /// Gets the cos value.
    /// </summary>
    public double CosValue { get; }

    /// <summary>
    /// Gets the sin value.
    /// </summary>
    public double SinValue { get; }

    /// <summary>
    /// Gets the tan value.
    /// </summary>
    public double TanValue => SinValue / CosValue;

    /// <summary>
    /// Gets the radians value.
    /// </summary>
    public double RadiansValue
    {
        get
        {
            var angle = Math.Atan2(SinValue, CosValue);

            return angle >= 0 ? angle : angle + Math.Tau;
        }
    }

    /// <summary>
    /// Gets the degrees value.
    /// </summary>
    public double DegreesValue => RadiansValue * LinFloat64AngleExtensions.RadianToDegreeFactor;

    /// <summary>
    /// Gets a value indicating whether this object is clock wise.
    /// </summary>
    public bool IsClockWise => false;

    /// <summary>
    /// Gets a value indicating whether this object is counter clock wise.
    /// </summary>
    public bool IsCounterClockWise => true;

    /// <summary>
    /// Gets the vector space dimensions.
    /// </summary>
    public int VSpaceDimensions => 2;

    /// <summary>
    /// Gets the element at the given index.
    /// </summary>
    /// <param name="i">The i.</param>
    public double this[int i]
    {
        get
        {
            return i switch
            {
                0 => CosValue,
                1 => SinValue,
                _ => throw new IndexOutOfRangeException(nameof(i))
            };
        }
    }

    /// <summary>
    /// Gets the item 1.
    /// </summary>
    public double Item1 => CosValue;

    /// <summary>
    /// Gets the item 2.
    /// </summary>
    public double Item2 => SinValue;

    /// <summary>
    /// Gets the x.
    /// </summary>
    public double X => CosValue;

    /// <summary>
    /// Gets the y.
    /// </summary>
    public double Y => SinValue;

    /// <summary>
    /// Gets the r.
    /// </summary>
    public double R => 1d;

    /// <summary>
    /// Gets the scalar value.
    /// </summary>
    public double ScalarValue => RadiansValue;

    /// <summary>
    /// Gets the polar angle.
    /// </summary>
    public LinFloat64PolarAngle PolarAngle => this;
    
    // -------------------------------------------------------------------------
    // Constructors (private - use factory methods)
    // -------------------------------------------------------------------------

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64PolarAngle(double radians)
    {
        CosValue = Math.Cos(radians);
        SinValue = Math.Sin(radians);

        Debug.Assert(IsValid());
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64PolarAngle(double angleCos, double angleSin)
    {
        CosValue = angleCos;
        SinValue = angleSin;

        Debug.Assert(IsValid());
    }

    // -------------------------------------------------------------------------
    // Validation
    // -------------------------------------------------------------------------
    
    /// <summary>
    /// Determines whether this object is valid.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsValid()
    {
        return CosValue.IsValid() &&
               SinValue.IsValid() &&
               (CosValue * CosValue + SinValue * SinValue).IsNearOne();
    }

    // -------------------------------------------------------------------------
    // Classification predicates
    // -------------------------------------------------------------------------

    /// <summary>
    /// Determines whether this object is zero.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZero(double tolerance = Float64Utils.DefaultTolerance)
    {
        return CosValue.IsNearOne(tolerance);
    }

    /// <summary>
    /// Determines whether this object is full.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsFull(double tolerance = Float64Utils.DefaultTolerance)
    {
        return false;
    }

    /// <summary>
    /// Determines whether this object is zero or full.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZeroOrFull(double tolerance = Float64Utils.DefaultTolerance)
    {
        return CosValue.IsNearOne(tolerance);
    }

    /// <summary>
    /// Determines whether this object is right.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsRight(double tolerance = Float64Utils.DefaultTolerance)
    {
        return CosValue.IsNearZero(tolerance) && SinValue.IsNearOne(tolerance);
    }

    /// <summary>
    /// Determines whether this object is straight.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsStraight(double tolerance = Float64Utils.DefaultTolerance)
    {
        return CosValue.IsNearMinusOne(tolerance);
    }

    /// <summary>
    /// Determines whether this object is acute.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsAcute(double tolerance = Float64Utils.DefaultTolerance)
    {
        return CosValue > tolerance && SinValue > tolerance;
    }

    /// <summary>
    /// Determines whether this object is obtuse.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsObtuse(double tolerance = Float64Utils.DefaultTolerance)
    {
        return CosValue < -tolerance && SinValue > tolerance;
    }

    /// <summary>
    /// Determines whether this object is reflex.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsReflex(double tolerance = Float64Utils.DefaultTolerance)
    {
        return SinValue < -tolerance;
    }

    /// <summary>
    /// Determines whether this object is unit vector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsUnitVector()
    {
        return (CosValue * CosValue + SinValue * SinValue).IsNearOne();
    }

    /// <summary>
    /// Determines whether this object is nearly unit vector, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearUnitVector(double tolerance = Float64Utils.DefaultTolerance)
    {
        return (CosValue * CosValue + SinValue * SinValue).IsNearOne(tolerance);
    }

    // -------------------------------------------------------------------------
    // Geometric transformations (interface implementation)
    // -------------------------------------------------------------------------

    /// <summary>
    /// Converts this object to a turn angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64TurnAngle ToTurnAngle()
    {
        return LinFloat64TurnAngle.CCw(this);
    }

    /// <summary>
    /// Converts this object to a c cw turn angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64TurnAngle ToCCwTurnAngle()
    {
        return LinFloat64TurnAngle.CCw(this);
    }

    /// <summary>
    /// Converts this object to a cw turn angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64TurnAngle ToCwTurnAngle()
    {
        return LinFloat64TurnAngle.Cw(this);
    }
    
    /// <summary>
    /// Converts this object to a polar angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle ToPolarAngle()
    {
        return this;
    }

    /// <summary>
    /// Negates the angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle NegativeAngle()
    {
        return new LinFloat64PolarAngle(CosValue, -SinValue);
    }

    /// <summary>
    /// Computes the opposite angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle OppositeAngle()
    {
        return new LinFloat64PolarAngle(-CosValue, -SinValue);
    }

    /// <summary>
    /// Computes the radians add.
    /// </summary>
    /// <param name="angle2">The angle 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle RadiansAdd(double angle2)
    {
        var a2Cos = Math.Cos(angle2);
        var a2Sin = Math.Sin(angle2);
        var angleCos = CosValue * a2Cos - SinValue * a2Sin;
        var angleSin = SinValue * a2Cos + CosValue * a2Sin;
        
        return FromVector(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the radians subtract.
    /// </summary>
    /// <param name="angle2">The angle 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle RadiansSubtract(double angle2)
    {
        var a2Cos = Math.Cos(angle2);
        var a2Sin = Math.Sin(angle2);
        var angleCos = CosValue * a2Cos + SinValue * a2Sin;
        var angleSin = SinValue * a2Cos - CosValue * a2Sin;
        
        return FromVector(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the radians times.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle RadiansTimes(double scalingFactor)
    {
        if (scalingFactor == 0d) return Angle0;
        if (scalingFactor == 1d) return this;
        if (scalingFactor == -1d) return NegativeAngle();
        if (scalingFactor == 2d) return DoubleAngleFromCosSin(CosValue, SinValue);
        if (scalingFactor == 0.5d) return HalfAngleFromCosSin(CosValue, SinValue);

        return FromRadians(RadiansValue * scalingFactor);
    }

    /// <summary>
    /// Computes the radians divide.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle RadiansDivide(double scalingFactor)
    {
        // Removed DivideByZeroException. Let IEEE 754 natively return Infinity.
        if (scalingFactor == 1d) return this;
        if (scalingFactor == -1d) return NegativeAngle();
        if (scalingFactor == 2d) return HalfAngleFromCosSin(CosValue, SinValue);
        if (scalingFactor == 0.5d) return DoubleAngleFromCosSin(CosValue, SinValue);

        return FromRadians(RadiansValue / scalingFactor);
    }

    // -------------------------------------------------------------------------
    // Comparison
    // -------------------------------------------------------------------------
    
    /// <summary>
    /// Computes the compare to.
    /// </summary>
    /// <param name="other">The other.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int CompareTo(LinFloat64PolarAngle other)
    {
        // Quadrant-based comparison avoids Atan2
        var q1 = QuadrantIndex();
        var q2 = other.QuadrantIndex();
        if (q1 != q2) return q1.CompareTo(q2);

        // Same quadrant: compare using cross-product (sin of difference)
        var cross = SinValue * other.CosValue - CosValue * other.SinValue;
        return cross.CompareTo(0);
    }

    /// <summary>
    /// Computes the compare to.
    /// </summary>
    /// <param name="obj">The obj.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int CompareTo(object? obj)
    {
        return obj is LinFloat64PolarAngle other
            ? CompareTo(other)
            : throw new ArgumentException($"Object must be of type {nameof(LinFloat64PolarAngle)}");
    }

    /// <summary>
    /// Computes the compare to.
    /// </summary>
    /// <param name="other">The other.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int CompareTo(ILinFloat64Angle? other)
    {
        if (other is null) return 1;
        if (other is LinFloat64PolarAngle polar) return CompareTo(polar);
        return RadiansValue.CompareTo(other.RadiansValue);
    }

    // -------------------------------------------------------------------------
    // Trigonometric values
    // -------------------------------------------------------------------------

    /// <summary>
    /// Computes the cos.
    /// </summary>
    /// <returns>The result.</returns>
    public double Cos()
    {
        return CosValue;
    }

    /// <summary>
    /// Computes the sin.
    /// </summary>
    /// <returns>The result.</returns>
    public double Sin()
    {
        return SinValue;
    }

    /// <summary>
    /// Computes the tan.
    /// </summary>
    /// <returns>The result.</returns>
    public double Tan()
    {
        return TanValue;
    }

    /// <summary>
    /// Computes the sec.
    /// </summary>
    /// <returns>The result.</returns>
    public double Sec()
    {
        return 1 / CosValue;
    }

    /// <summary>
    /// Computes the csc.
    /// </summary>
    /// <returns>The result.</returns>
    public double Csc()
    {
        return 1 / SinValue;
    }

    /// <summary>
    /// Computes the cot.
    /// </summary>
    /// <returns>The result.</returns>
    public double Cot()
    {
        return 1 / TanValue;
    }

    /// <summary>
    /// Computes the cos squared.
    /// </summary>
    /// <returns>The result.</returns>
    public double CosSquared()
    {
        return CosValue.Square();
    }

    /// <summary>
    /// Computes the sin squared.
    /// </summary>
    /// <returns>The result.</returns>
    public double SinSquared()
    {
        return SinValue.Square();
    }

    /// <summary>
    /// Computes the tan squared.
    /// </summary>
    /// <returns>The result.</returns>
    public double TanSquared()
    {
        return TanValue.Square();
    }

    /// <summary>
    /// Computes the sec squared.
    /// </summary>
    /// <returns>The result.</returns>
    public double SecSquared()
    {
        return (1 / CosValue).Square();
    }

    /// <summary>
    /// Computes the csc squared.
    /// </summary>
    /// <returns>The result.</returns>
    public double CscSquared()
    {
        return (1 / SinValue).Square();
    }

    /// <summary>
    /// Computes the cot squared.
    /// </summary>
    /// <returns>The result.</returns>
    public double CotSquared()
    {
        return (1 / TanValue).Square();
    }

    // -------------------------------------------------------------------------
    // Rational Trigonometry
    // -------------------------------------------------------------------------

    /// <summary>
    /// Computes the rt spread.
    /// </summary>
    /// <returns>The result.</returns>
    public double RtSpread()
    {
        return SinValue.Square();
    }

    /// <summary>
    /// Computes the rt cross.
    /// </summary>
    /// <returns>The result.</returns>
    public double RtCross()
    {
        return CosValue.Square();
    }

    /// <summary>
    /// Computes the rt twist.
    /// </summary>
    /// <returns>The result.</returns>
    public double RtTwist()
    {
        return TanValue.Square();
    }


    // -------------------------------------------------------------------------
    // Unit conversions
    // -------------------------------------------------------------------------

    /// <summary>
    /// Computes the radians.
    /// </summary>
    /// <returns>The result.</returns>
    public double Radians()
    {
        return RadiansValue;
    }

    /// <summary>
    /// Computes the degrees.
    /// </summary>
    /// <returns>The result.</returns>
    public double Degrees()
    {
        return DegreesValue;
    }

    /// <summary>
    /// Computes the arc ratio.
    /// </summary>
    /// <returns>The result.</returns>
    public double ArcRatio()
    {
        return RadiansValue / LinFloat64AngleExtensions.PiTimes2;
    }

    // -------------------------------------------------------------------------
    // Quadrant
    // -------------------------------------------------------------------------

    /// <summary>
    /// Computes the quadrant index.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int QuadrantIndex()
    {
        return CosValue >= 0 
            ? SinValue >= 0 ? 0 : 3 
            : SinValue >= 0 ? 1 : 2;
    }

    /// <summary>
    /// Gets the component.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetComponent(int index)
    {
        return index switch
        {
            0 => X,
            1 => Y,
            _ => 0d
        };
    }

    // -------------------------------------------------------------------------
    // Formatting
    // -------------------------------------------------------------------------
    
    /// <inheritdoc />
    public override string ToString()
    {
        return $"{DegreesValue:G5} degrees";
    }
}
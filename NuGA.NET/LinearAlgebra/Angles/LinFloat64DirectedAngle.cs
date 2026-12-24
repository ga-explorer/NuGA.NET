using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Angles;

/// <summary>
/// A directed angle stored as a single double radians value in the range [-2π, 2π].
/// Implemented as a readonly record struct for zero-allocation performance.
/// </summary>
public readonly record struct LinFloat64DirectedAngle :
    ILinFloat64Angle<LinFloat64DirectedAngle>,
    IComparable<LinFloat64DirectedAngle>
{
    // -------------------------------------------------------------------------
    // Predefined constants
    // -------------------------------------------------------------------------
    /// <summary>
    /// Gets the angle of 0 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle0 { get; } = new(LinFloat64AngleExtensions.Angle0Radians);
    
    /// <summary>
    /// Gets the angle of 30 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle30 { get; } = new(LinFloat64AngleExtensions.Angle30Radians);
    
    /// <summary>
    /// Gets the angle of 45 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle45 { get; } = new(LinFloat64AngleExtensions.Angle45Radians);
    
    /// <summary>
    /// Gets the angle of 60 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle60 { get; } = new(LinFloat64AngleExtensions.Angle60Radians);
    
    /// <summary>
    /// Gets the angle of 90 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle90 { get; } = new(LinFloat64AngleExtensions.Angle90Radians);
    
    /// <summary>
    /// Gets the angle of 120 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle120 { get; } = new(LinFloat64AngleExtensions.Angle120Radians);
    
    /// <summary>
    /// Gets the angle of 135 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle135 { get; } = new(LinFloat64AngleExtensions.Angle135Radians);
    
    /// <summary>
    /// Gets the angle of 150 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle150 { get; } = new(LinFloat64AngleExtensions.Angle150Radians);
    
    /// <summary>
    /// Gets the angle of 180 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle180 { get; } = new(LinFloat64AngleExtensions.Angle180Radians);
    
    /// <summary>
    /// Gets the angle of 210 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle210 { get; } = new(LinFloat64AngleExtensions.Angle210Radians);
    
    /// <summary>
    /// Gets the angle of 225 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle225 { get; } = new(LinFloat64AngleExtensions.Angle225Radians);
    
    /// <summary>
    /// Gets the angle of 240 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle240 { get; } = new(LinFloat64AngleExtensions.Angle240Radians);
    
    /// <summary>
    /// Gets the angle of 270 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle270 { get; } = new(LinFloat64AngleExtensions.Angle270Radians);
    
    /// <summary>
    /// Gets the angle of 300 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle300 { get; } = new(LinFloat64AngleExtensions.Angle300Radians);
    
    /// <summary>
    /// Gets the angle of 315 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle315 { get; } = new(LinFloat64AngleExtensions.Angle315Radians);
    
    /// <summary>
    /// Gets the angle of 330 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle330 { get; } = new(LinFloat64AngleExtensions.Angle330Radians);
    
    /// <summary>
    /// Gets the angle of 360 degrees.
    /// </summary>
    public static LinFloat64DirectedAngle Angle360 { get; } = new(LinFloat64AngleExtensions.Angle360Radians);

    /// <summary>
    /// Gets the angle minus 30.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus30 { get; } = new(-LinFloat64AngleExtensions.Angle30Radians);
    
    /// <summary>
    /// Gets the angle minus 45.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus45 { get; } = new(-LinFloat64AngleExtensions.Angle45Radians);
    
    /// <summary>
    /// Gets the angle minus 60.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus60 { get; } = new(-LinFloat64AngleExtensions.Angle60Radians);
    
    /// <summary>
    /// Gets the angle minus 90.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus90 { get; } = new(-LinFloat64AngleExtensions.Angle90Radians);
    
    /// <summary>
    /// Gets the angle minus 120.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus120 { get; } = new(-LinFloat64AngleExtensions.Angle120Radians);
    
    /// <summary>
    /// Gets the angle minus 135.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus135 { get; } = new(-LinFloat64AngleExtensions.Angle135Radians);
    
    /// <summary>
    /// Gets the angle minus 150.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus150 { get; } = new(-LinFloat64AngleExtensions.Angle150Radians);
    
    /// <summary>
    /// Gets the angle minus 180.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus180 { get; } = new(-LinFloat64AngleExtensions.Angle180Radians);
    
    /// <summary>
    /// Gets the angle minus 210.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus210 { get; } = new(-LinFloat64AngleExtensions.Angle210Radians);
    
    /// <summary>
    /// Gets the angle minus 225.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus225 { get; } = new(-LinFloat64AngleExtensions.Angle225Radians);
    
    /// <summary>
    /// Gets the angle minus 240.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus240 { get; } = new(-LinFloat64AngleExtensions.Angle240Radians);
    
    /// <summary>
    /// Gets the angle minus 270.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus270 { get; } = new(-LinFloat64AngleExtensions.Angle270Radians);
    
    /// <summary>
    /// Gets the angle minus 300.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus300 { get; } = new(-LinFloat64AngleExtensions.Angle300Radians);
    
    /// <summary>
    /// Gets the angle minus 315.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus315 { get; } = new(-LinFloat64AngleExtensions.Angle315Radians);
    
    /// <summary>
    /// Gets the angle minus 330.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus330 { get; } = new(-LinFloat64AngleExtensions.Angle330Radians);
    
    /// <summary>
    /// Gets the angle minus 360.
    /// </summary>
    public static LinFloat64DirectedAngle AngleMinus360 { get; } = new(-LinFloat64AngleExtensions.Angle360Radians);

    // -------------------------------------------------------------------------
    // Operators (concrete overloads to avoid boxing through ILinFloat64Angle)
    // -------------------------------------------------------------------------

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator +(LinFloat64DirectedAngle angle1, LinFloat64PolarAngle angle2)
    {
        return angle1 + angle2.RadiansValue;
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator +(LinFloat64PolarAngle angle1, LinFloat64DirectedAngle angle2)
    {
        return angle2 + angle1.RadiansValue;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator -(LinFloat64DirectedAngle angle1, LinFloat64PolarAngle angle2)
    {
        return angle1 - angle2.RadiansValue;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator -(LinFloat64PolarAngle angle1, LinFloat64DirectedAngle angle2)
    {
        return angle1.RadiansValue - angle2;
    }
    
    // -------------------------------------------------------------------------
    // Factory methods
    // -------------------------------------------------------------------------
    
    /// <summary>
    /// Creates an angle from its value in degrees.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromDegrees(int angleInDegrees)
    {
        // % 360 strictly bounds the value to (-360, 360) preserving the sign.
        var degrees = angleInDegrees % 360;
        return new LinFloat64DirectedAngle(degrees * LinFloat64AngleExtensions.DegreeToRadianFactor);
    }

    /// <summary>
    /// Creates an angle from its value in degrees.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromDegrees(double angleInDegrees)
    {
        var degrees = angleInDegrees % 360d;
        if (degrees == 0d) degrees = 0d; // Normalize -0.0 to +0.0
        return new LinFloat64DirectedAngle(degrees * LinFloat64AngleExtensions.DegreeToRadianFactor);
    }

    /// <summary>
    /// Creates an angle from its value in degrees.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromDegrees(double angleInDegrees, LinAngleRange range)
    {
        var degrees = range.GetDegrees(angleInDegrees);
        return new LinFloat64DirectedAngle(degrees * LinFloat64AngleExtensions.DegreeToRadianFactor);
    }

    /// <summary>
    /// Creates an angle from its value in radians.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromRadians(double angleInRadians)
    {
        var radians = angleInRadians % LinFloat64AngleExtensions.PiTimes2;
        if (radians == 0d) radians = 0d; // Normalize -0.0 to +0.0
        return new LinFloat64DirectedAngle(radians);
    }

    /// <summary>
    /// Creates an angle from its value in radians.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromRadians(double angleInRadians, LinAngleRange range)
    {
        var radians = range.GetRadians(angleInRadians);
        return new LinFloat64DirectedAngle(radians);
    }
    
    /// <summary>
    /// Computes the from polar angle.
    /// </summary>
    /// <param name="polarAngle">The polar angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromPolarAngle(LinFloat64PolarAngle polarAngle)
        => FromRadians(polarAngle.RadiansValue);
    
    /// <summary>
    /// Computes the from turn angle.
    /// </summary>
    /// <param name="turnAngle">The turn angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromTurnAngle(LinFloat64TurnAngle turnAngle)
        => FromRadians(turnAngle.RadiansValue);
    
    /// <summary>
    /// Computes the positive from degrees.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle PositiveFromDegrees(double angleInDegrees)
    {
        var radians = LinAngleRange.Positive360.GetDegrees(angleInDegrees) * LinFloat64AngleExtensions.DegreeToRadianFactor;
        return new LinFloat64DirectedAngle(radians);
    }

    /// <summary>
    /// Negates this object from degrees.
    /// </summary>
    /// <param name="angleInDegrees">The angle in degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle NegativeFromDegrees(double angleInDegrees)
    {
        var radians = LinAngleRange.Negative360.GetDegrees(angleInDegrees) * LinFloat64AngleExtensions.DegreeToRadianFactor;
        return new LinFloat64DirectedAngle(radians);
    }

    /// <summary>
    /// Computes the positive from radians.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle PositiveFromRadians(double angleInRadians)
    {
        var radians = LinAngleRange.Positive360.GetRadians(angleInRadians);
        return new LinFloat64DirectedAngle(radians);
    }

    /// <summary>
    /// Negates this object from radians.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle NegativeFromRadians(double angleInRadians)
    {
        var radians = LinAngleRange.Negative360.GetRadians(angleInRadians);
        return new LinFloat64DirectedAngle(radians);
    }

    /// <summary>
    /// Creates an angle from its cosine and sine.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromCosSin(double angleCos, double angleSin)
    {
        return new LinFloat64DirectedAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Creates an angle from its cosine and sine.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <param name="angleSin">The angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromCosSin(double angleCos, double angleSin, LinAngleRange range)
    {
        return new LinFloat64DirectedAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Creates an angle from its cosine.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromCos(double angleCos)
    {
        var angleSin = angleCos.CosToRadiansSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Creates an angle from its cosine.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromCos(double angleCos, LinAngleRange range)
    {
        var angleSin = angleCos.CosToRadiansSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Creates an angle from its cosine.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromCos(IFloat64Scalar angleCos)
    {
        return FromCos(angleCos.ScalarValue);
    }

    /// <summary>
    /// Creates an angle from its cosine.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromCos(IFloat64Scalar angleCos, LinAngleRange range)
    {
        return FromCos(angleCos.ScalarValue, range);
    }

    /// <summary>
    /// Creates an angle from its sine.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromSin(double angleSin)
    {
        var angleCos = angleSin.SinToRadiansCos();
        return new LinFloat64DirectedAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Creates an angle from its sine.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromSin(double angleSin, LinAngleRange range)
    {
        var angleCos = angleSin.SinToRadiansCos();
        return new LinFloat64DirectedAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Creates an angle from its sine.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromSin(IFloat64Scalar angleSin)
    {
        return FromSin(angleSin.ScalarValue);
    }

    /// <summary>
    /// Creates an angle from its sine.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromSin(IFloat64Scalar angleSin, LinAngleRange range)
    {
        return FromSin(angleSin.ScalarValue, range);
    }

    /// <summary>
    /// Creates an angle from its tangent.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromTan(double angleTan)
    {
        var (angleCos, angleSin) = angleTan.TanToRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Creates an angle from its tangent.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromTan(double angleTan, LinAngleRange range)
    {
        var (angleCos, angleSin) = angleTan.TanToRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Creates an angle from its tangent.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromTan(IFloat64Scalar angleTan)
    {
        return FromTan(angleTan.ScalarValue);
    }

    /// <summary>
    /// Creates an angle from its tangent.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromTan(IFloat64Scalar angleTan, LinAngleRange range)
    {
        return FromTan(angleTan.ScalarValue, range);
    }

    /// <summary>
    /// Creates an angle from its squared tangent.
    /// </summary>
    /// <param name="angleTanSquared">The angle tan squared.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromTanSquared(double angleTanSquared)
    {
        var (angleCos, angleSin) = angleTanSquared.TanSquaredToRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Creates an angle from its squared tangent.
    /// </summary>
    /// <param name="angleTanSquared">The angle tan squared.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromTanSquared(double angleTanSquared, LinAngleRange range)
    {
        var (angleCos, angleSin) = angleTanSquared.TanSquaredToRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Creates an angle from its squared tangent.
    /// </summary>
    /// <param name="angleTanSquared">The angle tan squared.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromTanSquared(IFloat64Scalar angleTanSquared)
    {
        return FromTanSquared(angleTanSquared.ScalarValue);
    }

    /// <summary>
    /// Creates an angle from its squared tangent.
    /// </summary>
    /// <param name="angleTanSquared">The angle tan squared.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromTanSquared(IFloat64Scalar angleTanSquared, LinAngleRange range)
    {
        return FromTanSquared(angleTanSquared.ScalarValue, range);
    }

    /// <summary>
    /// Computes the half angle from the cosine and the sine of the angle.
    /// </summary>
    /// <param name="doubleAngleCos">The double angle cos.</param>
    /// <param name="doubleAngleSin">The double angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle HalfAngleFromCosSin(double doubleAngleCos, double doubleAngleSin)
    {
        var (angleCos, angleSin) = LinFloat64PolarAngle.HalfAngleFromCosSin(doubleAngleCos, doubleAngleSin);

        return FromCosSin(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the half angle from the cosine and the sine of the angle.
    /// </summary>
    /// <param name="doubleAngleCos">The double angle cos.</param>
    /// <param name="doubleAngleSin">The double angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle HalfAngleFromCosSin(double doubleAngleCos, double doubleAngleSin, LinAngleRange range)
    {
        var (angleCos, angleSin) = LinFloat64PolarAngle.HalfAngleFromCosSin(doubleAngleCos, doubleAngleSin);

        return FromCosSin(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the half angle from the cosine of the angle.
    /// </summary>
    /// <param name="doubleAngleCos">The double angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle HalfAngleFromCos(double doubleAngleCos)
    {
        var (angleCos, angleSin) = doubleAngleCos.CosToHalfRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the half angle from the cosine of the angle.
    /// </summary>
    /// <param name="doubleAngleCos">The double angle cos.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle HalfAngleFromCos(double doubleAngleCos, LinAngleRange range)
    {
        var (angleCos, angleSin) = doubleAngleCos.CosToHalfRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the half angle from the cosine of the angle.
    /// </summary>
    /// <param name="doubleAngleCos">The double angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle HalfAngleFromCos(IFloat64Scalar doubleAngleCos)
    {
        return HalfAngleFromCos(doubleAngleCos.ScalarValue);
    }

    /// <summary>
    /// Computes the half angle from the cosine of the angle.
    /// </summary>
    /// <param name="doubleAngleCos">The double angle cos.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle HalfAngleFromCos(IFloat64Scalar doubleAngleCos, LinAngleRange range)
    {
        return HalfAngleFromCos(doubleAngleCos.ScalarValue, range);
    }

    /// <summary>
    /// Computes the half angle from the sine of the angle.
    /// </summary>
    /// <param name="doubleAngleSin">The double angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle HalfAngleFromSin(double doubleAngleSin)
    {
        var (angleCos, angleSin) = doubleAngleSin.SinToHalfRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the half angle from the sine of the angle.
    /// </summary>
    /// <param name="doubleAngleSin">The double angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle HalfAngleFromSin(double doubleAngleSin, LinAngleRange range)
    {
        var (angleCos, angleSin) = doubleAngleSin.SinToHalfRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the half angle from the sine of the angle.
    /// </summary>
    /// <param name="doubleAngleSin">The double angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle HalfAngleFromSin(IFloat64Scalar doubleAngleSin)
    {
        return HalfAngleFromSin(doubleAngleSin.ScalarValue);
    }

    /// <summary>
    /// Computes the half angle from the sine of the angle.
    /// </summary>
    /// <param name="doubleAngleSin">The double angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle HalfAngleFromSin(IFloat64Scalar doubleAngleSin, LinAngleRange range)
    {
        return HalfAngleFromSin(doubleAngleSin.ScalarValue, range);
    }

    /// <summary>
    /// Computes the double angle from the cosine and the sine of the angle.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleAngleFromCosSin(double halfAngleCos, double halfAngleSin)
    {
        var angleCos = 2 * halfAngleCos * halfAngleCos - 1;
        var angleSin = 2 * halfAngleCos * halfAngleSin;
        return new LinFloat64DirectedAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the double angle from the cosine and the sine of the angle.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleAngleFromCosSin(double halfAngleCos, double halfAngleSin, LinAngleRange range)
    {
        var angleCos = 2 * halfAngleCos * halfAngleCos - 1;
        var angleSin = 2 * halfAngleCos * halfAngleSin;
        return new LinFloat64DirectedAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the double angle from the cosine of the angle.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleAngleFromCos(double halfAngleCos)
    {
        var (angleCos, angleSin) = halfAngleCos.CosToDoubleRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the double angle from the cosine of the angle.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleAngleFromCos(double halfAngleCos, LinAngleRange range)
    {
        var (angleCos, angleSin) = halfAngleCos.CosToDoubleRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the double angle from the cosine of the angle.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleAngleFromCos(IFloat64Scalar halfAngleCos)
    {
        return DoubleAngleFromCos(halfAngleCos.ScalarValue);
    }

    /// <summary>
    /// Computes the double angle from the cosine of the angle.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleAngleFromCos(IFloat64Scalar halfAngleCos, LinAngleRange range)
    {
        return DoubleAngleFromCos(halfAngleCos.ScalarValue, range);
    }

    /// <summary>
    /// Computes the double angle from the sine of the angle.
    /// </summary>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleAngleFromSin(double halfAngleSin)
    {
        var (angleCos, angleSin) = halfAngleSin.SinToDoubleRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the double angle from the sine of the angle.
    /// </summary>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleAngleFromSin(double halfAngleSin, LinAngleRange range)
    {
        var (angleCos, angleSin) = halfAngleSin.SinToDoubleRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the double angle from the sine of the angle.
    /// </summary>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleAngleFromSin(IFloat64Scalar halfAngleSin)
    {
        return DoubleAngleFromSin(halfAngleSin.ScalarValue);
    }

    /// <summary>
    /// Computes the double angle from the sine of the angle.
    /// </summary>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleAngleFromSin(IFloat64Scalar halfAngleSin, LinAngleRange range)
    {
        return DoubleAngleFromSin(halfAngleSin.ScalarValue, range);
    }

    /// <summary>
    /// Computes the double angle from the tangent of the angle.
    /// </summary>
    /// <param name="halfAngleTan">The half angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleAngleFromTan(double halfAngleTan)
    {
        var (angleCos, angleSin) = halfAngleTan.TanToDoubleRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the double angle from the tangent of the angle.
    /// </summary>
    /// <param name="halfAngleTan">The half angle tan.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleAngleFromTan(double halfAngleTan, LinAngleRange range)
    {
        var (angleCos, angleSin) = halfAngleTan.TanToDoubleRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the double angle from the tangent of the angle.
    /// </summary>
    /// <param name="halfAngleTan">The half angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleAngleFromTan(IFloat64Scalar halfAngleTan)
    {
        return DoubleAngleFromTan(halfAngleTan.ScalarValue);
    }

    /// <summary>
    /// Computes the double angle from the tangent of the angle.
    /// </summary>
    /// <param name="halfAngleTan">The half angle tan.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle DoubleAngleFromTan(IFloat64Scalar halfAngleTan, LinAngleRange range)
    {
        return DoubleAngleFromTan(halfAngleTan.ScalarValue, range);
    }

    /// <summary>
    /// Computes the triple angle from the cosine and the sine of the angle.
    /// </summary>
    /// <param name="thirdAngleCos">The third angle cos.</param>
    /// <param name="thirdAngleSin">The third angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TripleAngleFromCosSin(double thirdAngleCos, double thirdAngleSin)
    {
        var angleCos = thirdAngleCos.CosToTripleRadiansCos();
        var angleSin = thirdAngleSin.SinToTripleRadiansSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the triple angle from the cosine and the sine of the angle.
    /// </summary>
    /// <param name="thirdAngleCos">The third angle cos.</param>
    /// <param name="thirdAngleSin">The third angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TripleAngleFromCosSin(double thirdAngleCos, double thirdAngleSin, LinAngleRange range)
    {
        var angleCos = thirdAngleCos.CosToTripleRadiansCos();
        var angleSin = thirdAngleSin.SinToTripleRadiansSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the triple angle from the cosine of the angle.
    /// </summary>
    /// <param name="thirdAngleCos">The third angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TripleAngleFromCos(double thirdAngleCos)
    {
        var (angleCos, angleSin) = thirdAngleCos.CosToTripleRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the triple angle from the cosine of the angle.
    /// </summary>
    /// <param name="thirdAngleCos">The third angle cos.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TripleAngleFromCos(double thirdAngleCos, LinAngleRange range)
    {
        var (angleCos, angleSin) = thirdAngleCos.CosToTripleRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the triple angle from the cosine of the angle.
    /// </summary>
    /// <param name="thirdAngleCos">The third angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TripleAngleFromCos(IFloat64Scalar thirdAngleCos)
    {
        return TripleAngleFromCos(thirdAngleCos.ScalarValue);
    }

    /// <summary>
    /// Computes the triple angle from the cosine of the angle.
    /// </summary>
    /// <param name="thirdAngleCos">The third angle cos.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TripleAngleFromCos(IFloat64Scalar thirdAngleCos, LinAngleRange range)
    {
        return TripleAngleFromCos(thirdAngleCos.ScalarValue, range);
    }

    /// <summary>
    /// Computes the triple angle from the sine of the angle.
    /// </summary>
    /// <param name="thirdAngleSin">The third angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TripleAngleFromSin(double thirdAngleSin)
    {
        var (angleCos, angleSin) = thirdAngleSin.SinToTripleRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin);
    }

    /// <summary>
    /// Computes the triple angle from the sine of the angle.
    /// </summary>
    /// <param name="thirdAngleSin">The third angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TripleAngleFromSin(double thirdAngleSin, LinAngleRange range)
    {
        var (angleCos, angleSin) = thirdAngleSin.SinToTripleRadiansCosSin();
        return new LinFloat64DirectedAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the triple angle from the sine of the angle.
    /// </summary>
    /// <param name="thirdAngleSin">The third angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TripleAngleFromSin(IFloat64Scalar thirdAngleSin)
    {
        return TripleAngleFromSin(thirdAngleSin.ScalarValue);
    }

    /// <summary>
    /// Computes the triple angle from the sine of the angle.
    /// </summary>
    /// <param name="thirdAngleSin">The third angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle TripleAngleFromSin(IFloat64Scalar thirdAngleSin, LinAngleRange range)
    {
        return TripleAngleFromSin(thirdAngleSin.ScalarValue, range);
    }

    /// <summary>
    /// Creates the object from the given vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromVector(double x, double y)
    {
        var r = double.Hypot(x, y);
        Debug.Assert(r.IsValid() && r.IsFinite());
        return r.IsZero() ? Angle0 : new LinFloat64DirectedAngle(x / r, y / r);
    }

    /// <summary>
    /// Creates the object from the given vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromVector(double x, double y, LinAngleRange range)
    {
        var r = double.Hypot(x, y);
        Debug.Assert(r.IsValid() && r.IsFinite());
        return r.IsZero() ? Angle0 : new LinFloat64DirectedAngle(x / r, y / r, range);
    }

    /// <summary>
    /// Creates the object from the given vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromVector(Float64Scalar x, Float64Scalar y)
    {
        return FromVector(x.ScalarValue, y.ScalarValue);
    }

    /// <summary>
    /// Creates the object from the given vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromVector(Float64Scalar x, Float64Scalar y, LinAngleRange range)
    {
        return FromVector(x.ScalarValue, y.ScalarValue, range);
    }

    /// <summary>
    /// Creates the object from the given vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromVector(IFloat64Scalar x, IFloat64Scalar y)
    {
        return FromVector(x.ScalarValue, y.ScalarValue);
    }

    /// <summary>
    /// Creates the object from the given vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromVector(IFloat64Scalar x, IFloat64Scalar y, LinAngleRange range)
    {
        return FromVector(x.ScalarValue, y.ScalarValue, range);
    }

    /// <summary>
    /// Creates the object from the given vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromVector(IPair<double> vector)
    {
        return FromVector(vector.Item1, vector.Item2);
    }

    /// <summary>
    /// Creates the object from the given vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromVector(IPair<double> vector, LinAngleRange range)
    {
        return FromVector(vector.Item1, vector.Item2, range);
    }

    /// <summary>
    /// Returns the directed angle from unit vector v1 to unit vector v2 in the range [-2π, 2π].
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromUnitVectors(IPair<double> v1, IPair<double> v2)
    {
        var dot = v1.Item1 * v2.Item1 + v1.Item2 * v2.Item2;
        var cross = v1.Item1 * v2.Item2 - v1.Item2 * v2.Item1;
        
        return FromRadians(Math.Atan2(cross, dot));
    }

    /// <summary>
    /// Creates the object from the given unit vectors.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromUnitVectors(IPair<double> v1, IPair<double> v2, LinAngleRange range)
    {
        var dot = v1.Item1 * v2.Item1 + v1.Item2 * v2.Item2;
        var cross = v1.Item1 * v2.Item2 - v1.Item2 * v2.Item1;
        
        return FromRadians(Math.Atan2(cross, dot), range);
    }

    /// <summary>
    /// Creates the object from the given unit vectors.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromUnitVectors(ITriplet<double> v1, ITriplet<double> v2)
    {
        var (angleCos, angleSin) = v1.GetAngleCosSin(v2);

        return FromCosSin(angleCos, angleSin);
    }

    /// <summary>
    /// Creates the object from the given unit vectors.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromUnitVectors(ITriplet<double> v1, ITriplet<double> v2, LinAngleRange range)
    {
        var (angleCos, angleSin) = v1.GetAngleCosSin(v2);

        return FromCosSin(angleCos, angleSin, range);
    }

    /// <summary>
    /// Creates the object from the given unit vectors.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromUnitVectors(IQuad<double> v1, IQuad<double> v2)
    {
        var (angleCos, angleSin) = v1.GetAngleCosSin(v2);

        return FromCosSin(angleCos, angleSin);
    }

    /// <summary>
    /// Creates the object from the given unit vectors.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle FromUnitVectors(IQuad<double> v1, IQuad<double> v2, LinAngleRange range)
    {
        var (angleCos, angleSin) = v1.GetAngleCosSin(v2);

        return FromCosSin(angleCos, angleSin, range);
    }

    // -------------------------------------------------------------------------
    // Implicit conversions
    // -------------------------------------------------------------------------
    
    /// <summary>
    /// Implements the <c>double</c> operator.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator double(LinFloat64DirectedAngle angle) 
        => angle.RadiansValue;

    /// <summary>
    /// Implements the <c>LinFloat64DirectedAngle</c> operator.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator LinFloat64DirectedAngle(double angleInRadians) 
        => FromRadians(angleInRadians);

    /// <summary>
    /// Implements the <c>LinFloat64PolarAngle</c> operator.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static explicit operator LinFloat64PolarAngle(LinFloat64DirectedAngle angle)
        => angle.ToPolarAngle();

    /// <summary>
    /// Implements the <c>LinFloat64DirectedAngle</c> operator.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static explicit operator LinFloat64DirectedAngle(LinFloat64PolarAngle angle)
        => FromPolarAngle(angle);
    
    /// <summary>
    /// Implements the <c>LinFloat64TurnAngle</c> operator.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static explicit operator LinFloat64TurnAngle(LinFloat64DirectedAngle angle)
        => angle.ToTurnAngle();

    /// <summary>
    /// Implements the <c>LinFloat64DirectedAngle</c> operator.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static explicit operator LinFloat64DirectedAngle(LinFloat64TurnAngle angle)
        => FromTurnAngle(angle);
    
    
    // -------------------------------------------------------------------------
    // Operators
    // -------------------------------------------------------------------------

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator +(LinFloat64DirectedAngle angle)
    {
        return angle;
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator -(LinFloat64DirectedAngle angle)
    {
        return FromRadians(-angle.RadiansValue);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angleInRadians2">The second angle in radians.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator +(LinFloat64DirectedAngle angle1, Float64Scalar angleInRadians2)
    {
	    return FromRadians(angle1.RadiansValue + angleInRadians2.ScalarValue);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator +(LinFloat64DirectedAngle angle1, ILinFloat64Angle angle2)
    {
        return FromRadians(angle1.RadiansValue + angle2.RadiansValue);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator +(ILinFloat64Angle angle1, LinFloat64DirectedAngle angle2)
    {
        return FromRadians(angle1.RadiansValue + angle2.RadiansValue);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator +(LinFloat64DirectedAngle angle1, LinFloat64DirectedAngle angle2)
    {
        return FromRadians(angle1.RadiansValue + angle2.RadiansValue);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angleInRadians2">The second angle in radians.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator +(LinFloat64DirectedAngle angle1, double angleInRadians2)
    {
        return FromRadians(angle1.RadiansValue + angleInRadians2);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="angleInRadians1">The first angle in radians.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator +(double angleInRadians1, LinFloat64DirectedAngle angle2)
    {
        return FromRadians(angleInRadians1 + angle2.RadiansValue);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="angleInRadians1">The first angle in radians.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator +(Float64Scalar angleInRadians1, LinFloat64DirectedAngle angle2)
    {
	    return FromRadians(angleInRadians1.ScalarValue + angle2.RadiansValue);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator -(LinFloat64DirectedAngle angle1, ILinFloat64Angle angle2)
    {
        return FromRadians(angle1.RadiansValue - angle2.RadiansValue);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator -(ILinFloat64Angle angle1, LinFloat64DirectedAngle angle2)
    {
        return FromRadians(angle1.RadiansValue - angle2.RadiansValue);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator -(LinFloat64DirectedAngle angle1, LinFloat64DirectedAngle angle2)
    {
        return FromRadians(angle1.RadiansValue - angle2.RadiansValue);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angleInRadians2">The second angle in radians.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator -(LinFloat64DirectedAngle angle1, double angleInRadians2)
    {
        return FromRadians(angle1.RadiansValue - angleInRadians2);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="angleInRadians1">The first angle in radians.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator -(double angleInRadians1, LinFloat64DirectedAngle angle2)
    {
        return FromRadians(angleInRadians1 - angle2.RadiansValue);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angleInRadians2">The second angle in radians.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator -(LinFloat64DirectedAngle angle1, Float64Scalar angleInRadians2)
    {
	    return FromRadians(angle1.RadiansValue - angleInRadians2.ScalarValue);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="angleInRadians1">The first angle in radians.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator -(Float64Scalar angleInRadians1, LinFloat64DirectedAngle angle2)
    {
	    return FromRadians(angleInRadians1.ScalarValue - angle2.RadiansValue);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="number">The number.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator *(LinFloat64DirectedAngle angle, int number)
    {
        return FromRadians(angle.RadiansValue * number);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="number">The number.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator *(LinFloat64DirectedAngle angle, double number)
    {
        return FromRadians(angle.RadiansValue * number);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="number">The number.</param>
    /// <param name="angle">The angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator *(int number, LinFloat64DirectedAngle angle)
    {
        return FromRadians(number * angle.RadiansValue);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="number">The number.</param>
    /// <param name="angle">The angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator *(double number, LinFloat64DirectedAngle angle)
    {
        return FromRadians(number * angle.RadiansValue);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="number">The number.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator *(LinFloat64DirectedAngle angle, Float64Scalar number)
    {
	    return FromRadians(angle.RadiansValue * number.ScalarValue);
    }

    /// <summary>
    /// Multiplies the operands (scalar scaling or product, depending on the operand types).
    /// </summary>
    /// <param name="number">The number.</param>
    /// <param name="angle">The angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator *(Float64Scalar number, LinFloat64DirectedAngle angle)
    {
	    return FromRadians(number.ScalarValue * angle.RadiansValue);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="number">The number.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator /(LinFloat64DirectedAngle angle, int number)
    {
	    return FromRadians(angle.RadiansValue / number);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="number">The number.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator /(LinFloat64DirectedAngle angle, double number)
    {
	    return FromRadians(angle.RadiansValue / number);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="number">The number.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64DirectedAngle operator /(LinFloat64DirectedAngle angle, Float64Scalar number)
    {
        return FromRadians(angle.RadiansValue / number.ScalarValue);
    }

    // -------------------------------------------------------------------------
    // Core properties (interface implementation)
    // -------------------------------------------------------------------------
    
    /// <summary>
    /// Gets the radians value.
    /// </summary>
    public double RadiansValue { get; }

    /// <summary>
    /// Gets the scalar value.
    /// </summary>
    public double ScalarValue => RadiansValue;
    
    /// <summary>
    /// Gets the degrees value.
    /// </summary>
    public double DegreesValue => RadiansValue * LinFloat64AngleExtensions.RadianToDegreeFactor;

    /// <summary>
    /// Gets the cosine of the angle.
    /// </summary>
    public double CosValue => Math.Cos(RadiansValue);

    /// <summary>
    /// Gets the sine of the angle.
    /// </summary>
    public double SinValue => Math.Sin(RadiansValue);

    /// <summary>
    /// Gets the tangent of the angle.
    /// </summary>
    public double TanValue => Math.Tan(RadiansValue);

    /// <summary>
    /// Gets a value indicating whether this object is clock wise.
    /// </summary>
    public bool IsClockWise => RadiansValue < 0;

    /// <summary>
    /// Gets a value indicating whether this object is counter clock wise.
    /// </summary>
    public bool IsCounterClockWise => RadiansValue >= 0;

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
    /// Gets the first item.
    /// </summary>
    public double Item1 => CosValue;

    /// <summary>
    /// Gets the second item.
    /// </summary>
    public double Item2 => SinValue;

    /// <summary>
    /// Gets the x component.
    /// </summary>
    public double X => CosValue;

    /// <summary>
    /// Gets the y component.
    /// </summary>
    public double Y => SinValue;

    /// <summary>
    /// Gets the r.
    /// </summary>
    public double R => 1d;

    /// <summary>
    /// Gets the polar angle.
    /// </summary>
    public LinFloat64PolarAngle PolarAngle => LinFloat64PolarAngle.FromCosSin(CosValue, SinValue);

    // -------------------------------------------------------------------------
    // Constructors (private - use factory methods)
    // -------------------------------------------------------------------------

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64DirectedAngle(double radians)
    {
        RadiansValue = radians;
        Debug.Assert(IsValid());
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64DirectedAngle(double x, double y)
    {
    	RadiansValue = Math.Atan2(y, x);
    	Debug.Assert(IsValid());
    }
    
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64DirectedAngle(double x, double y, LinAngleRange range)
    {
    	RadiansValue = range.GetRadians(Math.Atan2(y, x));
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
        return !RadiansValue.IsNaNOrInfinite() &&
               RadiansValue is >= -LinFloat64AngleExtensions.PiTimes2 and <= LinFloat64AngleExtensions.PiTimes2;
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
        return RadiansValue.IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether this angle is full.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsFull(double tolerance = Float64Utils.DefaultTolerance)
    {
        return IsZeroOrFull(tolerance) && !RadiansValue.IsNearZero(tolerance);
    }

    /// <summary>
    /// Determines whether this angle is zero or full.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsZeroOrFull(double tolerance = Float64Utils.DefaultTolerance)
    {
        // Near this angle the sine changes with the angle, while the cosine is stationary
        return CosValue > 0d && Math.Abs(SinValue) <= tolerance;
    }

    /// <summary>
    /// Determines whether this angle is right.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsRight(double tolerance = Float64Utils.DefaultTolerance)
    {
        return Math.Abs(Math.Abs(RadiansValue) - Math.PI / 2) <= tolerance;
    }

    /// <summary>
    /// Determines whether this angle is straight.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsStraight(double tolerance = Float64Utils.DefaultTolerance)
    {
        return CosValue < 0d && Math.Abs(SinValue) <= tolerance;
    }

    /// <summary>
    /// Determines whether this angle is acute.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsAcute(double tolerance = Float64Utils.DefaultTolerance)
    {
        var absRadians = Math.Abs(RadiansValue);
        return absRadians > tolerance && absRadians < Math.PI / 2 - tolerance;
    }

    /// <summary>
    /// Determines whether this angle is obtuse.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsObtuse(double tolerance = Float64Utils.DefaultTolerance)
    {
        var absRadians = Math.Abs(RadiansValue);
        return absRadians > Math.PI / 2 + tolerance && absRadians < Math.PI - tolerance;
    }

    /// <summary>
    /// Determines whether this angle is reflex.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsReflex(double tolerance = Float64Utils.DefaultTolerance)
    {
        var absRadians = Math.Abs(RadiansValue);
        return absRadians > Math.PI + tolerance && absRadians < LinFloat64AngleExtensions.PiTimes2 - tolerance;
    }

    /// <summary>
    /// Determines whether this object is a unit vector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsUnitVector()
    {
        var c = CosValue;
        var s = SinValue;
        return (c * c + s * s).IsNearOne();
    }

    /// <summary>
    /// Determines whether this object is nearly unit vector, within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearUnitVector(double tolerance = Float64Utils.DefaultTolerance)
    {
        var c = CosValue;
        var s = SinValue;
        return (c * c + s * s).IsNearOne(tolerance);
    }

    // -------------------------------------------------------------------------
    // Geometric transformations (interface implementation)
    // -------------------------------------------------------------------------

    /// <summary>
    /// Converts this object to a polar angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64PolarAngle ToPolarAngle() => LinFloat64PolarAngle.FromRadians(RadiansValue);

    /// <summary>
    /// Converts this object to a turn angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64TurnAngle ToTurnAngle() => LinFloat64TurnAngle.FromRadians(RadiansValue);
    
    /// <summary>
    /// Negates the angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64DirectedAngle NegativeAngle()
    {
        return FromRadians(-RadiansValue);
    }

    /// <summary>
    /// Computes the opposite angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64DirectedAngle OppositeAngle()
    {
        return FromRadians(RadiansValue + LinFloat64AngleExtensions.Pi);
    }

    /// <summary>
    /// Adds to the angle in radians.
    /// </summary>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64DirectedAngle RadiansAdd(double angle2)
    {
        return FromRadians(RadiansValue + angle2);
    }

    /// <summary>
    /// Subtracts from the angle in radians.
    /// </summary>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64DirectedAngle RadiansSubtract(double angle2)
    {
        return FromRadians(RadiansValue - angle2);
    }

    /// <summary>
    /// Multiplies the angle in radians.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64DirectedAngle RadiansTimes(double scalingFactor)
    {
        return FromRadians(RadiansValue * scalingFactor);
    }

    /// <summary>
    /// Divides the angle in radians.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64DirectedAngle RadiansDivide(double scalingFactor)
    {
        return FromRadians(RadiansValue / scalingFactor);
    }

    // -------------------------------------------------------------------------
    // Trigonometric values
    // -------------------------------------------------------------------------

    /// <summary>
    /// Computes the cosine of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    public double Cos()
    {
        return CosValue;
    }

    /// <summary>
    /// Computes the sine of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    public double Sin()
    {
        return SinValue;
    }

    /// <summary>
    /// Computes the tangent of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    public double Tan()
    {
        return TanValue;
    }

    /// <summary>
    /// Computes the secant of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    public double Sec()
    {
        return 1 / CosValue;
    }

    /// <summary>
    /// Computes the cosecant of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    public double Csc()
    {
        return 1 / SinValue;
    }

    /// <summary>
    /// Computes the cotangent of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    public double Cot()
    {
        return 1 / TanValue;
    }

    /// <summary>
    /// Computes the squared cosine of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    public double CosSquared()
    {
        return CosValue.Square();
    }

    /// <summary>
    /// Computes the squared sine of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    public double SinSquared()
    {
        return SinValue.Square();
    }

    /// <summary>
    /// Computes the squared tangent of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    public double TanSquared()
    {
        return TanValue.Square();
    }

    /// <summary>
    /// Computes the squared secant of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    public double SecSquared()
    {
        return (1 / CosValue).Square();
    }

    /// <summary>
    /// Computes the squared cosecant of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    public double CscSquared()
    {
        return (1 / SinValue).Square();
    }

    /// <summary>
    /// Computes the squared cotangent of the angle.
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
        var x = CosValue;
        var y = SinValue;

        return x >= 0 
            ? y >= 0 ? 0 : 3 
            : y >= 0 ? 1 : 2;
    }

    /// <summary>
    /// Gets the component.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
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
    // Comparison
    // -------------------------------------------------------------------------

    /// <summary>
    /// Compares this object with the given one.
    /// </summary>
    /// <param name="other">The other.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int CompareTo(LinFloat64DirectedAngle other)
    {
        return RadiansValue.CompareTo(other.RadiansValue);
    }

    /// <summary>
    /// Compares this object with the given one.
    /// </summary>
    /// <param name="obj">The obj.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int CompareTo(object? obj)
    {
        return obj is LinFloat64DirectedAngle other
            ? CompareTo(other)
            : throw new ArgumentException($"Object must be of type {nameof(LinFloat64DirectedAngle)}");
    }

    /// <summary>
    /// Compares this object with the given one.
    /// </summary>
    /// <param name="other">The other.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int CompareTo(ILinFloat64Angle? other)
    {
        if (other is null) return 1;
        return RadiansValue.CompareTo(other.RadiansValue);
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
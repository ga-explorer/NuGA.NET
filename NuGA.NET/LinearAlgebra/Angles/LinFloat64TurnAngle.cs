using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Angles;

/// <summary>
/// A turn angle that tracks full rotation cycles and direction (CW/CCW).
/// Stores a PolarAngle for the remainder, a cycle count, and direction.
/// Implemented as a readonly record struct for zero-allocation performance.
/// </summary>
public readonly record struct LinFloat64TurnAngle :
    ILinFloat64Angle<LinFloat64TurnAngle>,
    IComparable<LinFloat64TurnAngle>
{
    // -------------------------------------------------------------------------
    // Predefined constants
    // -------------------------------------------------------------------------
    /// <summary>
    /// Gets the angle of 0 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle0 { get; } = LinFloat64PolarAngle.Angle0.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 30 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle30 { get; } = LinFloat64PolarAngle.Angle30.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 45 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle45 { get; } = LinFloat64PolarAngle.Angle45.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 60 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle60 { get; } = LinFloat64PolarAngle.Angle60.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 90 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle90 { get; } = LinFloat64PolarAngle.Angle90.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 120 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle120 { get; } = LinFloat64PolarAngle.Angle120.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 135 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle135 { get; } = LinFloat64PolarAngle.Angle135.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 150 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle150 { get; } = LinFloat64PolarAngle.Angle150.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 180 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle180 { get; } = LinFloat64PolarAngle.Angle180.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 210 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle210 { get; } = LinFloat64PolarAngle.Angle210.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 225 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle225 { get; } = LinFloat64PolarAngle.Angle225.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 240 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle240 { get; } = LinFloat64PolarAngle.Angle240.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 270 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle270 { get; } = LinFloat64PolarAngle.Angle270.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 300 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle300 { get; } = LinFloat64PolarAngle.Angle300.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 315 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle315 { get; } = LinFloat64PolarAngle.Angle315.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 330 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle330 { get; } = LinFloat64PolarAngle.Angle330.ToTurnAngle();
    
    /// <summary>
    /// Gets the angle of 360 degrees.
    /// </summary>
    public static LinFloat64TurnAngle Angle360 { get; } = Full(1);

    /// <summary>
    /// Gets the angle minus 30.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus30 { get; } = LinFloat64PolarAngle.Angle30.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 45.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus45 { get; } = LinFloat64PolarAngle.Angle45.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 60.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus60 { get; } = LinFloat64PolarAngle.Angle60.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 90.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus90 { get; } = LinFloat64PolarAngle.Angle90.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 120.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus120 { get; } = LinFloat64PolarAngle.Angle120.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 135.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus135 { get; } = LinFloat64PolarAngle.Angle135.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 150.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus150 { get; } = LinFloat64PolarAngle.Angle150.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 180.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus180 { get; } = LinFloat64PolarAngle.Angle180.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 210.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus210 { get; } = LinFloat64PolarAngle.Angle210.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 225.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus225 { get; } = LinFloat64PolarAngle.Angle225.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 240.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus240 { get; } = LinFloat64PolarAngle.Angle240.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 270.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus270 { get; } = LinFloat64PolarAngle.Angle270.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 300.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus300 { get; } = LinFloat64PolarAngle.Angle300.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 315.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus315 { get; } = LinFloat64PolarAngle.Angle315.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 330.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus330 { get; } = LinFloat64PolarAngle.Angle330.ToCwTurnAngle();
    
    /// <summary>
    /// Gets the angle minus 360.
    /// </summary>
    public static LinFloat64TurnAngle AngleMinus360 { get; } = Full(-1);

    // -------------------------------------------------------------------------
    // Factory methods
    // -------------------------------------------------------------------------
    
    /// <summary>
    /// Computes the full.
    /// </summary>
    /// <param name="fullTurnCount">The full turn count.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle Full(long fullTurnCount)
    {
        return new LinFloat64TurnAngle(checked((int)fullTurnCount), LinFloat64PolarAngle.Angle0);
    }

    /// <summary>
    /// Computes the c cw.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle CCw(LinFloat64PolarAngle angle)
    {
        return new LinFloat64TurnAngle(0, angle);
    }

    /// <summary>
    /// Computes the c cw.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="fullTurnCount">The full turn count.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle CCw(LinFloat64PolarAngle angle, long fullTurnCount)
    {
        if (fullTurnCount < 0)
            throw new ArgumentOutOfRangeException(nameof(fullTurnCount), "Full turn count must be non-negative.");

        if (fullTurnCount == 0 && angle.IsZero())
            return Angle0;

        return new LinFloat64TurnAngle(checked((int)fullTurnCount), angle);
    }

    /// <summary>
    /// Computes the cw.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle Cw(LinFloat64PolarAngle angle)
    {
        return angle.IsZero()
            ? Angle0
            : new LinFloat64TurnAngle(-1, angle.NegativeAngle());
    }

    /// <summary>
    /// Computes the cw.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="fullTurnCount">The full turn count.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle Cw(LinFloat64PolarAngle angle, long fullTurnCount)
    {
        if (fullTurnCount < 0)
            throw new ArgumentOutOfRangeException(nameof(fullTurnCount), "Full turn count must be non-negative.");

        if (angle.IsZero())
            return new LinFloat64TurnAngle(checked((int)-fullTurnCount), LinFloat64PolarAngle.Angle0);

        return new LinFloat64TurnAngle(checked((int)(-fullTurnCount - 1)), angle.NegativeAngle());
    }

    /// <summary>
    /// Creates an angle from its value in degrees.
    /// </summary>
    /// <param name="degrees">The degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromDegrees(double degrees)
    {
        if (!double.IsFinite(degrees))
            throw new ArgumentException("Value must be a finite number.", nameof(degrees));

        if (degrees.IsZero())
            return Angle0;

        return new LinFloat64TurnAngle(degrees * LinFloat64AngleExtensions.DegreeToRadianFactor);
    }

    /// <summary>
    /// Creates an angle from its value in radians.
    /// </summary>
    /// <param name="radians">The radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromRadians(double radians)
    {
        if (!double.IsFinite(radians))
            throw new ArgumentException("Value must be a finite number.", nameof(radians));

        if (radians.IsZero())
            return Angle0;

        return new LinFloat64TurnAngle(radians);
    }

    /// <summary>
    /// Computes the minimal from degrees.
    /// </summary>
    /// <param name="degrees">The degrees.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle MinimalFromDegrees(double degrees)
    {
        if (!double.IsFinite(degrees))
            throw new ArgumentException("Value must be a finite number.", nameof(degrees));

        if (degrees.IsZero())
            return Angle0;

        var periodic = new PeriodicFloat64(degrees, 360d);
        var angle = periodic.Remainder == 0d
            ? LinFloat64PolarAngle.Angle0
            : LinFloat64PolarAngle.FromDegrees(periodic.Remainder * 360d);

        return new LinFloat64TurnAngle(0, angle);
    }

    /// <summary>
    /// Computes the minimal from radians.
    /// </summary>
    /// <param name="radians">The radians.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle MinimalFromRadians(double radians)
    {
        if (!double.IsFinite(radians))
            throw new ArgumentException("Value must be a finite number.", nameof(radians));

        if (radians.IsZero())
            return Angle0;

        var periodic = new PeriodicFloat64(radians, Math.Tau);
        var angle = periodic.Remainder == 0d
            ? LinFloat64PolarAngle.Angle0
            : LinFloat64PolarAngle.FromRadians(periodic.Remainder * Math.Tau);

        return new LinFloat64TurnAngle(0, angle);
    }

    /// <summary>
    /// Creates an angle from its cosine and sine.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromCosSin(double angleCos, double angleSin)
    {
        return new LinFloat64TurnAngle(0, LinFloat64PolarAngle.FromCosSin(angleCos, angleSin));
    }

    /// <summary>
    /// Creates an angle from its cosine and sine.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <param name="angleSin">The angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromCosSin(double angleCos, double angleSin, LinAngleRange range)
    {
        return new LinFloat64TurnAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Creates an angle from its cosine.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromCos(double angleCos)
    {
        var angleSin = angleCos.CosToRadiansSin();
        return new LinFloat64TurnAngle(0, LinFloat64PolarAngle.FromCosSin(angleCos, angleSin));
    }

    /// <summary>
    /// Creates an angle from its cosine.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromCos(double angleCos, LinAngleRange range)
    {
        var angleSin = angleCos.CosToRadiansSin();
        return new LinFloat64TurnAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Creates an angle from its cosine.
    /// </summary>
    /// <param name="angleCos">The angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromCos(IFloat64Scalar angleCos)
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
    public static LinFloat64TurnAngle FromCos(IFloat64Scalar angleCos, LinAngleRange range)
    {
        return FromCos(angleCos.ScalarValue, range);
    }

    /// <summary>
    /// Creates an angle from its sine.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromSin(double angleSin)
    {
        var angleCos = angleSin.SinToRadiansCos();
        return new LinFloat64TurnAngle(0, LinFloat64PolarAngle.FromCosSin(angleCos, angleSin));
    }

    /// <summary>
    /// Creates an angle from its sine.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromSin(double angleSin, LinAngleRange range)
    {
        var angleCos = angleSin.SinToRadiansCos();
        return new LinFloat64TurnAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Creates an angle from its sine.
    /// </summary>
    /// <param name="angleSin">The angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromSin(IFloat64Scalar angleSin)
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
    public static LinFloat64TurnAngle FromSin(IFloat64Scalar angleSin, LinAngleRange range)
    {
        return FromSin(angleSin.ScalarValue, range);
    }

    /// <summary>
    /// Creates an angle from its tangent.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromTan(double angleTan)
    {
        var (angleCos, angleSin) = angleTan.TanToRadiansCosSin();
        return new LinFloat64TurnAngle(0, LinFloat64PolarAngle.FromCosSin(angleCos, angleSin));
    }

    /// <summary>
    /// Creates an angle from its tangent.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromTan(double angleTan, LinAngleRange range)
    {
        var (angleCos, angleSin) = angleTan.TanToRadiansCosSin();
        return new LinFloat64TurnAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Creates an angle from its tangent.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromTan(IFloat64Scalar angleTan)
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
    public static LinFloat64TurnAngle FromTan(IFloat64Scalar angleTan, LinAngleRange range)
    {
        return FromTan(angleTan.ScalarValue, range);
    }

    /// <summary>
    /// Creates an angle from its squared tangent.
    /// </summary>
    /// <param name="angleTanSquared">The angle tan squared.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromTanSquared(double angleTanSquared)
    {
        var (angleCos, angleSin) = angleTanSquared.TanSquaredToRadiansCosSin();
        return new LinFloat64TurnAngle(0, LinFloat64PolarAngle.FromCosSin(angleCos, angleSin));
    }

    /// <summary>
    /// Creates an angle from its squared tangent.
    /// </summary>
    /// <param name="angleTanSquared">The angle tan squared.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromTanSquared(double angleTanSquared, LinAngleRange range)
    {
        var (angleCos, angleSin) = angleTanSquared.TanSquaredToRadiansCosSin();
        return new LinFloat64TurnAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Creates an angle from its squared tangent.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromTanSquared(IFloat64Scalar angleTan)
    {
        return FromTanSquared(angleTan.ScalarValue);
    }

    /// <summary>
    /// Creates an angle from its squared tangent.
    /// </summary>
    /// <param name="angleTan">The angle tan.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromTanSquared(IFloat64Scalar angleTan, LinAngleRange range)
    {
        return FromTanSquared(angleTan.ScalarValue, range);
    }

    /// <summary>
    /// Computes the half angle from the cosine and the sine of the angle.
    /// </summary>
    /// <param name="doubleAngleCos">The double angle cos.</param>
    /// <param name="doubleAngleSin">The double angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle HalfAngleFromCosSin(double doubleAngleCos, double doubleAngleSin)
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
    public static LinFloat64TurnAngle HalfAngleFromCosSin(double doubleAngleCos, double doubleAngleSin, LinAngleRange range)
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
    public static LinFloat64TurnAngle HalfAngleFromCos(double doubleAngleCos)
    {
        var (angleCos, angleSin) = doubleAngleCos.CosToHalfRadiansCosSin();
        return new LinFloat64TurnAngle(0, LinFloat64PolarAngle.FromCosSin(angleCos, angleSin));
    }

    /// <summary>
    /// Computes the half angle from the cosine of the angle.
    /// </summary>
    /// <param name="doubleAngleCos">The double angle cos.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle HalfAngleFromCos(double doubleAngleCos, LinAngleRange range)
    {
        var (angleCos, angleSin) = doubleAngleCos.CosToHalfRadiansCosSin();
        return new LinFloat64TurnAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the half angle from the cosine of the angle.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle HalfAngleFromCos(IFloat64Scalar halfAngleCos)
    {
        return HalfAngleFromCos(halfAngleCos.ScalarValue);
    }

    /// <summary>
    /// Computes the half angle from the cosine of the angle.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle HalfAngleFromCos(IFloat64Scalar halfAngleCos, LinAngleRange range)
    {
        return HalfAngleFromCos(halfAngleCos.ScalarValue, range);
    }

    /// <summary>
    /// Computes the half angle from the sine of the angle.
    /// </summary>
    /// <param name="doubleAngleSin">The double angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle HalfAngleFromSin(double doubleAngleSin)
    {
        var (angleCos, angleSin) = doubleAngleSin.SinToHalfRadiansCosSin();
        return new LinFloat64TurnAngle(0, LinFloat64PolarAngle.FromCosSin(angleCos, angleSin));
    }

    /// <summary>
    /// Computes the half angle from the sine of the angle.
    /// </summary>
    /// <param name="doubleAngleSin">The double angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle HalfAngleFromSin(double doubleAngleSin, LinAngleRange range)
    {
        var (angleCos, angleSin) = doubleAngleSin.SinToHalfRadiansCosSin();
        return new LinFloat64TurnAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the half angle from the sine of the angle.
    /// </summary>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle HalfAngleFromSin(IFloat64Scalar halfAngleSin)
    {
        return HalfAngleFromSin(halfAngleSin.ScalarValue);
    }

    /// <summary>
    /// Computes the half angle from the sine of the angle.
    /// </summary>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle HalfAngleFromSin(IFloat64Scalar halfAngleSin, LinAngleRange range)
    {
        return HalfAngleFromSin(halfAngleSin.ScalarValue, range);
    }

    /// <summary>
    /// Computes the double angle from the cosine and the sine of the angle.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DoubleAngleFromCosSin(double halfAngleCos, double halfAngleSin)
    {
        var angleCos = 2 * halfAngleCos * halfAngleCos - 1;
        var angleSin = 2 * halfAngleCos * halfAngleSin;
        return new LinFloat64TurnAngle(0, LinFloat64PolarAngle.FromCosSin(angleCos, angleSin));
    }

    /// <summary>
    /// Computes the double angle from the cosine and the sine of the angle.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DoubleAngleFromCosSin(double halfAngleCos, double halfAngleSin, LinAngleRange range)
    {
        var angleCos = 2 * halfAngleCos * halfAngleCos - 1;
        var angleSin = 2 * halfAngleCos * halfAngleSin;
        return new LinFloat64TurnAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the double angle from the cosine of the angle.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DoubleAngleFromCos(double halfAngleCos)
    {
        var (angleCos, angleSin) = halfAngleCos.CosToDoubleRadiansCosSin();
        return new LinFloat64TurnAngle(0, LinFloat64PolarAngle.FromCosSin(angleCos, angleSin));
    }

    /// <summary>
    /// Computes the double angle from the cosine of the angle.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DoubleAngleFromCos(double halfAngleCos, LinAngleRange range)
    {
        var (angleCos, angleSin) = halfAngleCos.CosToDoubleRadiansCosSin();
        return new LinFloat64TurnAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the double angle from the cosine of the angle.
    /// </summary>
    /// <param name="halfAngleCos">The half angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DoubleAngleFromCos(IFloat64Scalar halfAngleCos)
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
    public static LinFloat64TurnAngle DoubleAngleFromCos(IFloat64Scalar halfAngleCos, LinAngleRange range)
    {
        return DoubleAngleFromCos(halfAngleCos.ScalarValue, range);
    }

    /// <summary>
    /// Computes the double angle from the sine of the angle.
    /// </summary>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DoubleAngleFromSin(double halfAngleSin)
    {
        var (angleCos, angleSin) = halfAngleSin.SinToDoubleRadiansCosSin();
        return new LinFloat64TurnAngle(0, LinFloat64PolarAngle.FromCosSin(angleCos, angleSin));
    }

    /// <summary>
    /// Computes the double angle from the sine of the angle.
    /// </summary>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DoubleAngleFromSin(double halfAngleSin, LinAngleRange range)
    {
        var (angleCos, angleSin) = halfAngleSin.SinToDoubleRadiansCosSin();
        return new LinFloat64TurnAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the double angle from the sine of the angle.
    /// </summary>
    /// <param name="halfAngleSin">The half angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DoubleAngleFromSin(IFloat64Scalar halfAngleSin)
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
    public static LinFloat64TurnAngle DoubleAngleFromSin(IFloat64Scalar halfAngleSin, LinAngleRange range)
    {
        return DoubleAngleFromSin(halfAngleSin.ScalarValue, range);
    }

    /// <summary>
    /// Computes the double angle from the tangent of the angle.
    /// </summary>
    /// <param name="halfAngleTan">The half angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DoubleAngleFromTan(double halfAngleTan)
    {
        var (angleCos, angleSin) = halfAngleTan.TanToDoubleRadiansCosSin();
        return new LinFloat64TurnAngle(0, LinFloat64PolarAngle.FromCosSin(angleCos, angleSin));
    }

    /// <summary>
    /// Computes the double angle from the tangent of the angle.
    /// </summary>
    /// <param name="halfAngleTan">The half angle tan.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DoubleAngleFromTan(double halfAngleTan, LinAngleRange range)
    {
        var (angleCos, angleSin) = halfAngleTan.TanToDoubleRadiansCosSin();
        return new LinFloat64TurnAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the double angle from the tangent of the angle.
    /// </summary>
    /// <param name="halfAngleTan">The half angle tan.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle DoubleAngleFromTan(IFloat64Scalar halfAngleTan)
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
    public static LinFloat64TurnAngle DoubleAngleFromTan(IFloat64Scalar halfAngleTan, LinAngleRange range)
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
    public static LinFloat64TurnAngle TripleAngleFromCosSin(double thirdAngleCos, double thirdAngleSin)
    {
        var angleCos = thirdAngleCos.CosToTripleRadiansCos();
        var angleSin = thirdAngleSin.SinToTripleRadiansSin();
        return new LinFloat64TurnAngle(0, LinFloat64PolarAngle.FromCosSin(angleCos, angleSin));
    }

    /// <summary>
    /// Computes the triple angle from the cosine and the sine of the angle.
    /// </summary>
    /// <param name="thirdAngleCos">The third angle cos.</param>
    /// <param name="thirdAngleSin">The third angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle TripleAngleFromCosSin(double thirdAngleCos, double thirdAngleSin, LinAngleRange range)
    {
        var angleCos = thirdAngleCos.CosToTripleRadiansCos();
        var angleSin = thirdAngleSin.SinToTripleRadiansSin();
        return new LinFloat64TurnAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the triple angle from the cosine of the angle.
    /// </summary>
    /// <param name="thirdAngleCos">The third angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle TripleAngleFromCos(double thirdAngleCos)
    {
        var (angleCos, angleSin) = thirdAngleCos.CosToTripleRadiansCosSin();
        return new LinFloat64TurnAngle(0, LinFloat64PolarAngle.FromCosSin(angleCos, angleSin));
    }

    /// <summary>
    /// Computes the triple angle from the cosine of the angle.
    /// </summary>
    /// <param name="thirdAngleCos">The third angle cos.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle TripleAngleFromCos(double thirdAngleCos, LinAngleRange range)
    {
        var (angleCos, angleSin) = thirdAngleCos.CosToTripleRadiansCosSin();
        return new LinFloat64TurnAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the triple angle from the cosine of the angle.
    /// </summary>
    /// <param name="thirdAngleCos">The third angle cos.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle TripleAngleFromCos(IFloat64Scalar thirdAngleCos)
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
    public static LinFloat64TurnAngle TripleAngleFromCos(IFloat64Scalar thirdAngleCos, LinAngleRange range)
    {
        return TripleAngleFromCos(thirdAngleCos.ScalarValue, range);
    }

    /// <summary>
    /// Computes the triple angle from the sine of the angle.
    /// </summary>
    /// <param name="thirdAngleSin">The third angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle TripleAngleFromSin(double thirdAngleSin)
    {
        var (angleCos, angleSin) = thirdAngleSin.SinToTripleRadiansCosSin();
        return new LinFloat64TurnAngle(0, LinFloat64PolarAngle.FromCosSin(angleCos, angleSin));
    }

    /// <summary>
    /// Computes the triple angle from the sine of the angle.
    /// </summary>
    /// <param name="thirdAngleSin">The third angle sin.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle TripleAngleFromSin(double thirdAngleSin, LinAngleRange range)
    {
        var (angleCos, angleSin) = thirdAngleSin.SinToTripleRadiansCosSin();
        return new LinFloat64TurnAngle(angleCos, angleSin, range);
    }

    /// <summary>
    /// Computes the triple angle from the sine of the angle.
    /// </summary>
    /// <param name="thirdAngleSin">The third angle sin.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle TripleAngleFromSin(IFloat64Scalar thirdAngleSin)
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
    public static LinFloat64TurnAngle TripleAngleFromSin(IFloat64Scalar thirdAngleSin, LinAngleRange range)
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
    public static LinFloat64TurnAngle FromVector(double x, double y)
    {
        var r = double.Hypot(x, y);
        Debug.Assert(r.IsValid() && r.IsFinite());
        return r.IsZero() ? Angle0 : new LinFloat64TurnAngle(x / r, y / r);
    }

    /// <summary>
    /// Creates the object from the given vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromVector(double x, double y, LinAngleRange range)
    {
        var r = double.Hypot(x, y);
        Debug.Assert(r.IsValid() && r.IsFinite());
        return r.IsZero() ? Angle0 : new LinFloat64TurnAngle(x / r, y / r, range);
    }

    /// <summary>
    /// Creates the object from the given vector.
    /// </summary>
    /// <param name="x">The x.</param>
    /// <param name="y">The y.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromVector(Float64Scalar x, Float64Scalar y)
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
    public static LinFloat64TurnAngle FromVector(Float64Scalar x, Float64Scalar y, LinAngleRange range)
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
    public static LinFloat64TurnAngle FromVector(IFloat64Scalar x, IFloat64Scalar y)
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
    public static LinFloat64TurnAngle FromVector(IFloat64Scalar x, IFloat64Scalar y, LinAngleRange range)
    {
        return FromVector(x.ScalarValue, y.ScalarValue, range);
    }

    /// <summary>
    /// Creates the object from the given vector.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromVector(IPair<double> vector)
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
    public static LinFloat64TurnAngle FromVector(IPair<double> vector, LinAngleRange range)
    {
        return FromVector(vector.Item1, vector.Item2, range);
    }

    /// <summary>
    /// Creates the object from the given unit vectors.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromUnitVectors(ITriplet<double> v1, ITriplet<double> v2)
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
    public static LinFloat64TurnAngle FromUnitVectors(ITriplet<double> v1, ITriplet<double> v2, LinAngleRange range)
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
    public static LinFloat64TurnAngle FromUnitVectors(IQuad<double> v1, IQuad<double> v2)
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
    public static LinFloat64TurnAngle FromUnitVectors(IQuad<double> v1, IQuad<double> v2, LinAngleRange range)
    {
        var (angleCos, angleSin) = v1.GetAngleCosSin(v2);

        return FromCosSin(angleCos, angleSin, range);
    }


    /// <summary>
    /// Creates the object from the given unit vectors.
    /// </summary>
    /// <param name="v1">The first vector.</param>
    /// <param name="v2">The second vector.</param>
    /// <param name="range">The range.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle FromUnitVectors(IPair<double> v1, IPair<double> v2, LinAngleRange range)
    {
        var cosAngle = v1.Item1 * v2.Item1 + v1.Item2 * v2.Item2;
        var sinAngle = v1.Item1 * v2.Item2 - v1.Item2 * v2.Item1;

        return new LinFloat64TurnAngle(cosAngle, sinAngle, range);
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
    public static implicit operator double(LinFloat64TurnAngle angle)
    {
        return angle.RadiansValue;
    }

    /// <summary>
    /// Implements the <c>LinFloat64TurnAngle</c> operator.
    /// </summary>
    /// <param name="angleInRadians">The angle in radians.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator LinFloat64TurnAngle(double angleInRadians)
    {
        return FromRadians(angleInRadians);
    }

    // -------------------------------------------------------------------------
    // Operators
    // -------------------------------------------------------------------------
    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle operator -(LinFloat64TurnAngle angle)
    {
        return new LinFloat64TurnAngle(-angle.RadiansValue);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle operator +(LinFloat64TurnAngle angle1, ILinFloat64Angle angle2)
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
    public static LinFloat64TurnAngle operator +(ILinFloat64Angle angle1, LinFloat64TurnAngle angle2)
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
    public static LinFloat64TurnAngle operator +(LinFloat64TurnAngle angle1, LinFloat64TurnAngle angle2)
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
    public static LinFloat64TurnAngle operator +(LinFloat64TurnAngle angle1, double angleInRadians2)
    {
        return FromRadians(angle1.RadiansValue + angleInRadians2);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angleInRadians2">The second angle in radians.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle operator +(LinFloat64TurnAngle angle1, Float64Scalar angleInRadians2)
    {
        return FromRadians(angle1.RadiansValue + angleInRadians2.ScalarValue);
    }

    /// <summary>
    /// Adds the operands (unary: returns the operand).
    /// </summary>
    /// <param name="angleInRadians1">The first angle in radians.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle operator +(double angleInRadians1, LinFloat64TurnAngle angle2)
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
    public static LinFloat64TurnAngle operator +(Float64Scalar angleInRadians1, LinFloat64TurnAngle angle2)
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
    public static LinFloat64TurnAngle operator -(LinFloat64TurnAngle angle1, ILinFloat64Angle angle2)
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
    public static LinFloat64TurnAngle operator -(ILinFloat64Angle angle1, LinFloat64TurnAngle angle2)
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
    public static LinFloat64TurnAngle operator -(LinFloat64TurnAngle angle1, LinFloat64TurnAngle angle2)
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
    public static LinFloat64TurnAngle operator -(LinFloat64TurnAngle angle1, double angleInRadians2)
    {
        return FromRadians(angle1.RadiansValue - angleInRadians2);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="angle1">The first angle.</param>
    /// <param name="angleInRadians2">The second angle in radians.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle operator -(LinFloat64TurnAngle angle1, Float64Scalar angleInRadians2)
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
    public static LinFloat64TurnAngle operator -(double angleInRadians1, LinFloat64TurnAngle angle2)
    {
        return FromRadians(angleInRadians1 - angle2.RadiansValue);
    }

    /// <summary>
    /// Subtracts the second operand from the first (unary: negates the operand).
    /// </summary>
    /// <param name="angleInRadians1">The first angle in radians.</param>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle operator -(Float64Scalar angleInRadians1, LinFloat64TurnAngle angle2)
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
    public static LinFloat64TurnAngle operator *(LinFloat64TurnAngle angle, int number)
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
    public static LinFloat64TurnAngle operator *(LinFloat64TurnAngle angle, double number)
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
    public static LinFloat64TurnAngle operator *(LinFloat64TurnAngle angle, Float64Scalar number)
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
    public static LinFloat64TurnAngle operator *(int number, LinFloat64TurnAngle angle)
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
    public static LinFloat64TurnAngle operator *(double number, LinFloat64TurnAngle angle)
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
    public static LinFloat64TurnAngle operator *(Float64Scalar number, LinFloat64TurnAngle angle)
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
    public static LinFloat64TurnAngle operator /(LinFloat64TurnAngle angle, int number)
    {
        // MODIFIED: Removed explicit exception. Native double casting will handle IEEE 754 infinities.
        return FromRadians(angle.RadiansValue / number);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="number">The number.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle operator /(LinFloat64TurnAngle angle, double number)
    {
        // MODIFIED: Removed explicit exception to preserve IEEE 754 standard compliance.
        return FromRadians(angle.RadiansValue / number);
    }

    /// <summary>
    /// Divides the first operand by the second.
    /// </summary>
    /// <param name="angle">The angle.</param>
    /// <param name="number">The number.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64TurnAngle operator /(LinFloat64TurnAngle angle, Float64Scalar number)
    {
        // MODIFIED: Removed explicit exception.
        return FromRadians(angle.RadiansValue / number.ScalarValue);
    }

    // -------------------------------------------------------------------------
    // Core properties (interface implementation)
    // -------------------------------------------------------------------------

    /// <summary>
    /// Gets the periodic radians value.
    /// </summary>
    public PeriodicFloat64 PeriodicRadiansValue { get; }
    
    // Caches Sin and Cos without redundant recalculations, ensuring alignment with domain needs.
    /// <summary>
    /// Gets the polar angle.
    /// </summary>
    public LinFloat64PolarAngle PolarAngle { get; } 

    /// <summary>
    /// Gets the cycles.
    /// </summary>
    public long Cycles => PeriodicRadiansValue.Cycles;

    // A turn represents completely reconstructed ratio (Cycles + Remainder inside period logic natively accounts for this)
    /// <summary>
    /// Gets the turns.
    /// </summary>
    public double Turns => PeriodicRadiansValue.Cycles + PeriodicRadiansValue.Remainder; 

    /// <summary>
    /// Gets a value indicating whether this object is counter clock wise.
    /// </summary>
    public bool IsCounterClockWise => RadiansValue >= 0;
    
    /// <summary>
    /// Gets a value indicating whether this object is clock wise.
    /// </summary>
    public bool IsClockWise => RadiansValue < 0;

    /// <summary>
    /// Gets the sine of the angle.
    /// </summary>
    public double SinValue => PolarAngle.SinValue;

    /// <summary>
    /// Gets the cosine of the angle.
    /// </summary>
    public double CosValue => PolarAngle.CosValue;

    /// <summary>
    /// Gets the tangent of the angle.
    /// </summary>
    public double TanValue => PolarAngle.TanValue;

    /// <summary>
    /// Gets the radians value.
    /// </summary>
    public double RadiansValue => PeriodicRadiansValue.Value;

    /// <summary>
    /// Gets the degrees value.
    /// </summary>
    public double DegreesValue => RadiansValue * LinFloat64AngleExtensions.RadianToDegreeFactor;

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
    /// Gets the scalar value.
    /// </summary>
    public double ScalarValue => RadiansValue;

    // -------------------------------------------------------------------------
    // Constructors (private - use factory methods)
    // -------------------------------------------------------------------------

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64TurnAngle(double radiansValue)
    {
        PeriodicRadiansValue = new PeriodicFloat64(radiansValue, Math.Tau);
        PolarAngle = LinFloat64PolarAngle.FromRadians(PeriodicRadiansValue.Remainder * Math.Tau);
        
        Debug.Assert(IsValid());
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64TurnAngle(int cycles, LinFloat64PolarAngle theta)
    {
        // Reconstruct safely against PeriodicFloat64 logic (Remainder should sit exactly normalized natively).
        PeriodicRadiansValue = new PeriodicFloat64(cycles, theta.RadiansValue / Math.Tau, Math.Tau);
        PolarAngle = theta;

        Debug.Assert(IsValid());
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64TurnAngle(double x, double y)
        : this(0, LinFloat64PolarAngle.FromVector(x, y))
    {
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private LinFloat64TurnAngle(double x, double y, LinAngleRange range)
        // Ensure unambiguous standard coordinate ordering mapping for Atan2
        : this(range.GetRadians(Math.Atan2(y, x)))
    {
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
        return PeriodicRadiansValue.IsValid() && PolarAngle.IsValid();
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
        return CosValue.IsNearZero(tolerance) && SinValue.IsNearOne(tolerance);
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
        return CosValue > tolerance && SinValue > tolerance;
    }

    /// <summary>
    /// Determines whether this angle is obtuse.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsObtuse(double tolerance = Float64Utils.DefaultTolerance)
    {
        return CosValue < -tolerance && SinValue > tolerance;
    }

    /// <summary>
    /// Determines whether this angle is reflex.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsReflex(double tolerance = Float64Utils.DefaultTolerance)
    {
        return SinValue < -tolerance;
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
    public LinFloat64PolarAngle ToPolarAngle()
    {
        return PolarAngle;
    }

    /// <summary>
    /// Negates the angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64TurnAngle NegativeAngle()
    {
        return new LinFloat64TurnAngle(-RadiansValue);
    }

    /// <summary>
    /// Computes the opposite angle.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64TurnAngle OppositeAngle()
    {
        return FromRadians(RadiansValue + Math.PI);
    }

    /// <summary>
    /// Adds to the angle in radians.
    /// </summary>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64TurnAngle RadiansAdd(double angle2)
    {
        return FromRadians(RadiansValue + angle2);
    }

    /// <summary>
    /// Subtracts from the angle in radians.
    /// </summary>
    /// <param name="angle2">The second angle.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64TurnAngle RadiansSubtract(double angle2)
    {
        return FromRadians(RadiansValue - angle2);
    }

    /// <summary>
    /// Multiplies the angle in radians.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64TurnAngle RadiansTimes(double scalingFactor)
    {
        return FromRadians(RadiansValue * scalingFactor);
    }

    /// <summary>
    /// Divides the angle in radians.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64TurnAngle RadiansDivide(double scalingFactor)
    {
        // MODIFIED: Removed explicit exception.
        return FromRadians(RadiansValue / scalingFactor);
    }

    /// <summary>
    /// Adds the turns.
    /// </summary>
    /// <param name="turnCount">The turn count.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public LinFloat64TurnAngle AddTurns(long turnCount)
    {
        if (turnCount == 0)
            return this;

        var newCycles = checked(Cycles + turnCount);
        return new LinFloat64TurnAngle(checked((int)newCycles), PolarAngle);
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
        return PolarAngle.QuadrantIndex();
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
    public int CompareTo(LinFloat64TurnAngle other)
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
        return obj is LinFloat64TurnAngle other
            ? CompareTo(other)
            : throw new ArgumentException($"Object must be of type {nameof(LinFloat64TurnAngle)}");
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
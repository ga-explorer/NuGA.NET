using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.Angles;

/// <summary>
/// Defines the contract for all float64 angle types in the linear algebra framework.
/// This interface replaces the former abstract record ILinFloat64Angle to enable
/// efficient readonly record struct implementations.
/// </summary>
public interface ILinFloat64Angle :
    ILinFloat64PolarVector2D,
    IComparable<ILinFloat64Angle>,
    IComparable
{
    // -------------------------------------------------------------------------
    // Directional properties (must be implemented by each struct)
    // -------------------------------------------------------------------------

    /// <summary>
    /// Gets a value indicating whether this object is clock wise.
    /// </summary>
    bool IsClockWise { get; }

    /// <summary>
    /// Gets a value indicating whether this object is counter clock wise.
    /// </summary>
    bool IsCounterClockWise { get; }

    // -------------------------------------------------------------------------
    // Core trigonometric properties
    // -------------------------------------------------------------------------

    /// <summary>
    /// Gets the sine of the angle.
    /// </summary>
    double SinValue { get; }

    /// <summary>
    /// Gets the cosine of the angle.
    /// </summary>
    double CosValue { get; }

    /// <summary>
    /// Gets the tangent of the angle.
    /// </summary>
    double TanValue { get; }

    /// <summary>
    /// Gets the radians value.
    /// </summary>
    double RadiansValue { get; }

    /// <summary>
    /// Gets the degrees value.
    /// </summary>
    double DegreesValue { get; }
    
    // -------------------------------------------------------------------------
    // Trigonometric values
    // -------------------------------------------------------------------------

    /// <summary>
    /// Computes the cosine of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    double Cos();

    /// <summary>
    /// Computes the sine of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    double Sin();

    /// <summary>
    /// Computes the tangent of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    double Tan();

    /// <summary>
    /// Computes the secant of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    double Sec();

    /// <summary>
    /// Computes the cosecant of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    double Csc();

    /// <summary>
    /// Computes the cotangent of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    double Cot();

    /// <summary>
    /// Computes the squared cosine of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    double CosSquared();

    /// <summary>
    /// Computes the squared sine of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    double SinSquared();

    /// <summary>
    /// Computes the squared tangent of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    double TanSquared();

    /// <summary>
    /// Computes the squared secant of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    double SecSquared();

    /// <summary>
    /// Computes the squared cosecant of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    double CscSquared();

    /// <summary>
    /// Computes the squared cotangent of the angle.
    /// </summary>
    /// <returns>The result.</returns>
    double CotSquared();

    // -------------------------------------------------------------------------
    // Rational Trigonometry
    // -------------------------------------------------------------------------

    /// <summary>
    /// Computes the rt spread.
    /// </summary>
    /// <returns>The result.</returns>
    double RtSpread();

    /// <summary>
    /// Computes the rt cross.
    /// </summary>
    /// <returns>The result.</returns>
    double RtCross();

    /// <summary>
    /// Computes the rt twist.
    /// </summary>
    /// <returns>The result.</returns>
    double RtTwist();
    
    // -------------------------------------------------------------------------
    // Unit conversions
    // -------------------------------------------------------------------------

    /// <summary>
    /// Computes the radians.
    /// </summary>
    /// <returns>The result.</returns>
    double Radians();

    /// <summary>
    /// Computes the degrees.
    /// </summary>
    /// <returns>The result.</returns>
    double Degrees();

    /// <summary>
    /// Computes the arc ratio.
    /// </summary>
    /// <returns>The result.</returns>
    double ArcRatio();

    // -------------------------------------------------------------------------
    // Quadrant
    // -------------------------------------------------------------------------

    /// <summary>
    /// Computes the quadrant index.
    /// </summary>
    /// <returns>The result.</returns>
    int QuadrantIndex();

    /// <summary>
    /// Gets the component.
    /// </summary>
    /// <param name="index">The index.</param>
    /// <returns>The result.</returns>
    double GetComponent(int index);
    
    // -------------------------------------------------------------------------
    // Classification predicates
    // -------------------------------------------------------------------------
    
    /// <summary>
    /// Determines whether this object is zero.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsZero(double tolerance = Float64Utils.DefaultTolerance);
    
    /// <summary>
    /// Determines whether this angle is full.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsFull(double tolerance = Float64Utils.DefaultTolerance);

    /// <summary>
    /// Determines whether this angle is zero or full.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsZeroOrFull(double tolerance = Float64Utils.DefaultTolerance);
    
    /// <summary>
    /// Determines whether this angle is right.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsRight(double tolerance = Float64Utils.DefaultTolerance);
    
    /// <summary>
    /// Determines whether this angle is straight.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsStraight(double tolerance = Float64Utils.DefaultTolerance);
    
    /// <summary>
    /// Determines whether this angle is acute.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsAcute(double tolerance = Float64Utils.DefaultTolerance);
    
    /// <summary>
    /// Determines whether this angle is obtuse.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsObtuse(double tolerance = Float64Utils.DefaultTolerance);
    
    /// <summary>
    /// Determines whether this angle is reflex.
    /// </summary>
    /// <param name="tolerance">The tolerance.</param>
    /// <returns><c>true</c> if the condition holds; otherwise <c>false</c>.</returns>
    bool IsReflex(double tolerance = Float64Utils.DefaultTolerance);


    /// <summary>
    /// Converts this object to a polar angle.
    /// </summary>
    /// <returns>The result.</returns>
    LinFloat64PolarAngle ToPolarAngle();

}

/// <summary>
/// Defines the contract of an angle.
/// </summary>
/// <typeparam name="TAngle">The t angle.</typeparam>
public interface ILinFloat64Angle<out TAngle> :
    ILinFloat64Angle where TAngle : ILinFloat64Angle<TAngle>
{
    // -------------------------------------------------------------------------
    // Geometric transformation methods (must be implemented by each struct)
    // -------------------------------------------------------------------------
    
    /// <summary>
    /// Negates the angle.
    /// </summary>
    /// <returns>The result.</returns>
    TAngle NegativeAngle();

    /// <summary>
    /// Computes the opposite angle.
    /// </summary>
    /// <returns>The result.</returns>
    TAngle OppositeAngle();

    /// <summary>
    /// Adds to the angle in radians.
    /// </summary>
    /// <param name="radians">The radians.</param>
    /// <returns>The result.</returns>
    TAngle RadiansAdd(double radians);

    /// <summary>
    /// Subtracts from the angle in radians.
    /// </summary>
    /// <param name="radians">The radians.</param>
    /// <returns>The result.</returns>
    TAngle RadiansSubtract(double radians);

    /// <summary>
    /// Multiplies the angle in radians.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    TAngle RadiansTimes(double scalingFactor);

    /// <summary>
    /// Divides the angle in radians.
    /// </summary>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    TAngle RadiansDivide(double scalingFactor);
}
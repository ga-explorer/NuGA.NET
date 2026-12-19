using System.Diagnostics;
using System.Runtime.CompilerServices;

// ReSharper disable CompareOfFloatsByEqualityOperator

namespace NuGA.NET.Scalars;

/// <summary>
/// Dual number (a + b ε, ε² = 0) with <see cref="Float256"/> components: the unevaluated sum of
/// a value and its exact first derivative, so f(a + b ε) evaluates to f(a) + b f'(a) ε for every
/// elementary function. Mirrors <see cref="Float64DualNumber"/> from the Float64 folder, with the
/// real part computed in 212-bit quad-double arithmetic.
/// </summary>
public readonly record struct Float256DualNumber :
    IComparable<Float256DualNumber>,
    IComparable<Float256>
{
    #region Constants

    public static Float256DualNumber Zero { get; } = new(0d, 0d);

    public static Float256DualNumber One { get; } = new(1d, 0d);

    public static Float256DualNumber MinusOne { get; } = new(-1d, 0d);

    public static Float256DualNumber Epsilon { get; } = new(0d, 1d);

    public static Float256DualNumber PositiveInfinity { get; } = new(Float256.PositiveInfinity, Float256.PositiveInfinity);

    public static Float256DualNumber NegativeInfinity { get; } = new(Float256.NegativeInfinity, Float256.NegativeInfinity);

    /// <summary>
    /// Not-a-Number. Unlike the arithmetic constructor, this does not throw: the NaN components
    /// are stored through a raw constructor, since NaN itself is the intended value.
    /// </summary>
    public static Float256DualNumber NaN { get; } = CreateRaw(Float256.NaN, Float256.NaN);

    public static Float256DualNumber E { get; } = new(Float256.E, 0d);

    public static Float256DualNumber Pi { get; } = new(Float256.Pi, 0d);

    public static Float256DualNumber TwoPi { get; } = new(Float256.TwoPi, 0d);

    public static Float256DualNumber PiOver2 { get; } = new(Float256.PiOver2, 0d);

    public static Float256DualNumber PiOver4 { get; } = new(Float256.PiOver4, 0d);
    #endregion


    #region Factory Methods
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber Create(Float256 real, Float256 dual)
    {
        return new Float256DualNumber(real, dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber FromReal(Float256 real)
    {
        return new Float256DualNumber(real, 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber FromDual(Float256 dual)
    {
        return new Float256DualNumber(0d, dual);
    }

    /// <summary>
    /// Stores the components without the NaN guard of the arithmetic constructor. Only used for
    /// special values that are valid by construction (NaN, infinities).
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static Float256DualNumber CreateRaw(Float256 real, Float256 dual)
    {
        return new Float256DualNumber(real, dual, true);
    }
    #endregion


    #region Conversions
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator Float256DualNumber(Float256 real)
    {
        return new Float256DualNumber(real, 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator Float256DualNumber(int real)
    {
        return new Float256DualNumber(real, 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator Float256DualNumber(float real)
    {
        return new Float256DualNumber(real, 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static explicit operator Float256(Float256DualNumber d)
    {
        return d.Real;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static explicit operator float(Float256DualNumber d)
    {
        return (float)d.Real;
    }

    /// <summary>
    /// Narrows to the Float64 dual number, keeping about 15 significant digits per component.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static explicit operator Float64DualNumber(Float256DualNumber d)
    {
        return Float64DualNumber.Create((double)d.Real, (double)d.Dual);
    }
    #endregion


    #region Arithmetic Operators
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator +(Float256DualNumber a, Float256DualNumber b)
    {
        return new Float256DualNumber(a.Real + b.Real, a.Dual + b.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator +(Float256DualNumber a, Float256 b)
    {
        return new Float256DualNumber(a.Real + b, a.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator +(Float256 a, Float256DualNumber b)
    {
        return new Float256DualNumber(a + b.Real, b.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator -(Float256DualNumber a, Float256DualNumber b)
    {
        return new Float256DualNumber(a.Real - b.Real, a.Dual - b.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator -(Float256DualNumber a, Float256 b)
    {
        return new Float256DualNumber(a.Real - b, a.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator -(Float256 a, Float256DualNumber b)
    {
        return new Float256DualNumber(a - b.Real, -b.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator -(Float256DualNumber a)
    {
        return new Float256DualNumber(-a.Real, -a.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator *(Float256DualNumber a, Float256DualNumber b)
    {
        // (a + bε)(c + dε) = ac + (ad + bc)ε
        return new Float256DualNumber(
            a.Real * b.Real,
            a.Real * b.Dual + a.Dual * b.Real
        );
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator *(Float256DualNumber a, Float256 b)
    {
        return new Float256DualNumber(a.Real * b, a.Dual * b);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator *(Float256 a, Float256DualNumber b)
    {
        return new Float256DualNumber(a * b.Real, a * b.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator /(Float256DualNumber a, Float256DualNumber b)
    {
        var real = a.Real / b.Real;

        // Reuses 'real' to prevent premature overflow/underflow from squaring b.Real
        var dual = (a.Dual - real * b.Dual) / b.Real;
        return new Float256DualNumber(real, dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator /(Float256 a, Float256DualNumber b)
    {
        var real = a / b.Real;

        // Reuses 'real' to prevent premature overflow/underflow from squaring b.Real
        var dual = (-real * b.Dual) / b.Real;
        return new Float256DualNumber(real, dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator /(Float256DualNumber a, Float256 b)
    {
        return new Float256DualNumber(a.Real / b, a.Dual / b);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator %(Float256DualNumber a, Float256DualNumber b)
    {
        var real = a.Real % b.Real;

        // n is the quotient, treated as a constant for the derivative
        var n = Float256.Truncate(a.Real / b.Real);
        var dual = a.Dual - n * b.Dual;

        return new Float256DualNumber(real, dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float256DualNumber operator %(Float256DualNumber a, Float256 b)
    {
        return new Float256DualNumber(a.Real % b, a.Dual);
    }
    #endregion


    #region Comparison Operators

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator >(Float256DualNumber a, Float256DualNumber b) => a.CompareTo(b) > 0;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator <(Float256DualNumber a, Float256DualNumber b) => a.CompareTo(b) < 0;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator >=(Float256DualNumber a, Float256DualNumber b) => a.CompareTo(b) >= 0;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator <=(Float256DualNumber a, Float256DualNumber b) => a.CompareTo(b) <= 0;

    #endregion


    public Float256 Real { get; }

    public Float256 Dual { get; }


    #region Constructors
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private Float256DualNumber(Float256 real, Float256 dual)
    {
        if (real.IsNaN() || dual.IsNaN())
            throw new ArgumentException();

        Real = real;
        Dual = dual;

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Raw constructor used only by <see cref="CreateRaw"/>: bypasses the NaN guard for values
    /// that are valid by construction.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private Float256DualNumber(Float256 real, Float256 dual, bool raw)
    {
        Debug.Assert(raw);

        Real = real;
        Dual = dual;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Deconstruct(out Float256 real, out Float256 dual)
    {
        real = Real;
        dual = Dual;
    }
    #endregion


    #region Validation
    public bool IsValid()
    {
        return !Real.IsNaN() && !Dual.IsNaN();
    }
    #endregion


    #region Properties

    public bool IsZero()
    {
        return Real.IsZero() && Dual.IsZero();
    }

    /// <summary>
    /// Both components within <paramref name="tolerance"/> of zero (as a Float256 magnitude,
    /// since the components are Float256; the default is the Float64 library tolerance).
    /// </summary>
    public bool IsNearZero(double tolerance = Float64Utils.DefaultTolerance)
    {
        return IsNearZeroComponent(Real, tolerance) && IsNearZeroComponent(Dual, tolerance);
    }

    public bool IsOne()
    {
        return Real.IsOne() && Dual.IsZero();
    }

    public bool IsMinusOne()
    {
        return Real == Float256.NegativeOne && Dual.IsZero();
    }

    public bool IsEpsilon()
    {
        return Real.IsZero() && Dual.IsOne();
    }

    public bool IsReal()
    {
        return Dual.IsZero();
    }

    public bool IsPureDual()
    {
        return Real.IsZero();
    }

    public bool IsInfinity()
    {
        return Real.IsInfinity() || Dual.IsInfinity();
    }

    public bool IsPositiveInfinity()
    {
        return Real.IsPositiveInfinity() || Dual.IsPositiveInfinity();
    }

    public bool IsNegativeInfinity()
    {
        return Real.IsNegativeInfinity() || Dual.IsNegativeInfinity();
    }

    public bool IsFinite()
    {
        return Real.IsFinite() && Dual.IsFinite();
    }

    public bool IsPositive()
    {
        return Real.IsPositive();
    }

    public bool IsNegative()
    {
        return Real.IsNegative();
    }

    public bool IsNearOne()
    {
        return IsNearOneComponent(Real) && IsNearZeroComponent(Dual);
    }

    public Float256DualNumber Conjugate()
    {
        return new Float256DualNumber(Real, -Dual);
    }

    public Float256 Norm()
    {
        return Float256.Abs(Real);
    }

    public Float256 NormSquared()
    {
        return Real * Real;
    }

    public Float256DualNumber Abs()
    {
        // Math.Sign semantics: sign of the real part, applied to the dual component
        return new Float256DualNumber(Float256.Abs(Real), Dual * Float256.Sign(Real));
    }

    private static bool IsNearZeroComponent(Float256 x, double tolerance = Float64Utils.DefaultTolerance)
    {
        return !x.IsNaN() && !x.IsInfinity() && Float256.Abs(x) <= tolerance;
    }

    private static bool IsNearOneComponent(Float256 x, double tolerance = Float64Utils.DefaultTolerance)
    {
        return IsNearZeroComponent(x - 1d, tolerance);
    }

    #endregion


    #region Comparison Methods
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int CompareTo(Float256DualNumber other)
    {
        var realComparison = Real.CompareTo(other.Real);
        return realComparison != 0 ? realComparison : Dual.CompareTo(other.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int CompareTo(Float256 other)
    {
        var realComparison = Real.CompareTo(other);
        return realComparison != 0 ? realComparison : Dual.CompareTo(0d);
    }
    #endregion


    #region Elementary Functions
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Sqrt()
    {
        var sqrtReal = Float256.Sqrt(Real);
        return new Float256DualNumber(sqrtReal, Dual / (2d * sqrtReal));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Cbrt()
    {
        var cbrtReal = Float256.Cbrt(Real);
        return new Float256DualNumber(cbrtReal, Dual / (3d * cbrtReal * cbrtReal));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Exp()
    {
        var expReal = Float256.Exp(Real);
        return new Float256DualNumber(expReal, Dual * expReal);
    }

    public Float256DualNumber Exp2()
    {
        var exp2Real = Float256.Exp2(Real);
        return new Float256DualNumber(exp2Real, Dual * exp2Real * Float256.Ln2);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Exp10()
    {
        var exp10Real = Float256.Exp10(Real);
        return new Float256DualNumber(exp10Real, Dual * exp10Real * Float256.Ln10);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Log()
    {
        return new Float256DualNumber(Float256.Log(Real), Dual / Real);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Log2()
    {
        return new Float256DualNumber(Float256.Log2(Real), Dual / (Real * Float256.Ln2));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Log10()
    {
        return new Float256DualNumber(Float256.Log10(Real), Dual / (Real * Float256.Ln10));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Log(Float256 newBase)
    {
        var lnBase = Float256.Log(newBase);
        return new Float256DualNumber(Float256.Log(Real) / lnBase, Dual / (Real * lnBase));
    }
    #endregion


    #region Pow
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Pow(Float256 exponent)
    {
        if (exponent == 0d)
            return new Float256DualNumber(1d, 0d);

        if (exponent == 1d)
            return this;

        var powReal = Float256.Pow(Real, exponent);
        var dual = Dual * exponent * Float256.Pow(Real, exponent - 1d);

        // Prevent 0 * Infinity = NaN when evaluating limits at Real = 0 for constants
        if (Real == 0d && Dual == 0d)
            dual = 0d;

        return new Float256DualNumber(powReal, dual);
    }

    public Float256DualNumber Pow(Float256DualNumber exponent)
    {
        var powReal = Float256.Pow(Real, exponent.Real);
        Float256 dual;

        if (Real == 0d)
        {
            if (exponent.Real > 1d)
            {
                dual = 0d;
            }
            else if (exponent.Real == 1d)
            {
                dual = Dual;
            }
            else if (exponent.Real > 0d)
            {
                // For 0 < y < 1, the derivative approaches infinity.
                // Multiplying by PositiveInfinity correctly applies the sign of Dual,
                // and Dual == 0 correctly catches the 0 * Infinity NaN case.
                dual = Dual == 0d ? 0d : Float256.PositiveInfinity * Dual;
            }
            else
            {
                // For y <= 0, 0^y is indeterminate or singular.
                dual = Float256.NaN;
            }
        }
        else if (Real > 0d)
        {
            // Standard chain rule works for positive base
            dual = exponent.Real * Float256.Pow(Real, exponent.Real - 1d) * Dual +
                   powReal * Float256.Log(Real) * exponent.Dual;
        }
        else // Real < 0
        {
            var expReal = exponent.Real;
            if (Float256.Truncate(expReal) == expReal && expReal.IsFinite())
            {
                if (exponent.Dual == 0d)
                {
                    // Exponent is constant integer → derivative only from base
                    dual = exponent.Real * Float256.Pow(Real, exponent.Real - 1d) * Dual;
                }
                else
                {
                    // Exponent varies continuously, but log(negative) is complex
                    dual = Float256.NaN;
                }
            }
            else
            {
                // Noninteger exponent → result is complex
                dual = Float256.NaN;
            }
        }

        return new Float256DualNumber(powReal, dual);
    }
    #endregion


    #region Trigonometric Functions
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Sin()
    {
        var (sin, cos) = Float256.SinCos(Real);
        return new Float256DualNumber(sin, Dual * cos);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Cos()
    {
        var (sin, cos) = Float256.SinCos(Real);
        return new Float256DualNumber(cos, -Dual * sin);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public (Float256DualNumber Sin, Float256DualNumber Cos) SinCos()
    {
        var (sin, cos) = Float256.SinCos(Real);
        return (
            new Float256DualNumber(sin, Dual * cos),
            new Float256DualNumber(cos, -Dual * sin)
        );
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Tan()
    {
        var tanReal = Float256.Tan(Real);

        // d/dx tan(x) = 1 + tan²(x). Reusing tanReal avoids an expensive Cos call.
        return new Float256DualNumber(tanReal, Dual * (1d + tanReal * tanReal));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Cot()
    {
        var cotReal = 1d / Float256.Tan(Real);

        // d/dx cot(x) = -(1 + cot²(x)). Reusing cotReal avoids Sin/Cos calls.
        return new Float256DualNumber(cotReal, -Dual * (1d + cotReal * cotReal));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Sec()
    {
        var (sin, cos) = Float256.SinCos(Real);
        return new Float256DualNumber(1d / cos, Dual * sin / (cos * cos));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Csc()
    {
        var (sin, cos) = Float256.SinCos(Real);
        return new Float256DualNumber(1d / sin, -Dual * cos / (sin * sin));
    }
    #endregion


    #region Inverse Trigonometric Functions
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber ArcSin()
    {
        return new Float256DualNumber(Float256.Asin(Real), Dual / Float256.Sqrt(1d - Real * Real));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber ArcCos()
    {
        return new Float256DualNumber(Float256.Acos(Real), -Dual / Float256.Sqrt(1d - Real * Real));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber ArcTan()
    {
        return new Float256DualNumber(Float256.Atan(Real), Dual / (1d + Real * Real));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber ArcCot()
    {
        return new Float256DualNumber(Float256.PiOver2 - Float256.Atan(Real), -Dual / (1d + Real * Real));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber ArcSec()
    {
        return new Float256DualNumber(Float256.Acos(1d / Real), Dual / (Float256.Abs(Real) * Float256.Sqrt(Real * Real - 1d)));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber ArcCsc()
    {
        return new Float256DualNumber(Float256.Asin(1d / Real), -Dual / (Float256.Abs(Real) * Float256.Sqrt(Real * Real - 1d)));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber ArcTan2(Float256DualNumber x)
    {
        var denom = Real * Real + x.Real * x.Real;
        return new Float256DualNumber(
            Float256.Atan2(Real, x.Real),
            (x.Real * Dual - Real * x.Dual) / denom
        );
    }
    #endregion


    #region Hyperbolic Functions
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Sinh()
    {
        return new Float256DualNumber(Float256.Sinh(Real), Dual * Float256.Cosh(Real));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Cosh()
    {
        return new Float256DualNumber(Float256.Cosh(Real), Dual * Float256.Sinh(Real));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Tanh()
    {
        var tanhReal = Float256.Tanh(Real);

        // d/dx tanh(x) = 1 - tanh²(x). Reusing tanhReal avoids an expensive Cosh call.
        return new Float256DualNumber(tanhReal, Dual * (1d - tanhReal * tanhReal));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Coth()
    {
        var cothReal = 1d / Float256.Tanh(Real);

        // d/dx coth(x) = 1 - coth²(x).
        return new Float256DualNumber(cothReal, Dual * (1d - cothReal * cothReal));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Sech()
    {
        var cosh = Float256.Cosh(Real);
        return new Float256DualNumber(1d / cosh, -Dual * Float256.Sinh(Real) / (cosh * cosh));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Csch()
    {
        var sinh = Float256.Sinh(Real);
        return new Float256DualNumber(1d / sinh, -Dual * Float256.Cosh(Real) / (sinh * sinh));
    }
    #endregion


    #region Inverse Hyperbolic Functions
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber ArcSinh()
    {
        return new Float256DualNumber(Float256.Asinh(Real), Dual / Float256.Sqrt(Real * Real + 1d));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber ArcCosh()
    {
        return new Float256DualNumber(Float256.Acosh(Real), Dual / Float256.Sqrt(Real * Real - 1d));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber ArcTanh()
    {
        return new Float256DualNumber(Float256.Atanh(Real), Dual / (1d - Real * Real));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber ArcCoth()
    {
        return new Float256DualNumber(Float256.Atanh(1d / Real), -Dual / (Real * Real - 1d));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber ArcSech()
    {
        return new Float256DualNumber(Float256.Acosh(1d / Real), -Dual / (Real * Float256.Sqrt(1d - Real * Real)));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber ArcCsch()
    {
        return new Float256DualNumber(Float256.Asinh(1d / Real), -Dual / (Float256.Abs(Real) * Float256.Sqrt(1d + Real * Real)));
    }
    #endregion


    #region Utility Methods
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Clamp(Float256 min, Float256 max)
    {
        var clampedReal = Float256.Clamp(Real, min, max);

        // If the value was clamped to a boundary, the derivative with respect to the input is 0.
        var clampedDual = (clampedReal == Real) ? Dual : 0d;
        return new Float256DualNumber(clampedReal, clampedDual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Clamp(Float256DualNumber min, Float256DualNumber max)
    {
        var clampedReal = Float256.Clamp(Real, min.Real, max.Real);

        // If clamped to a boundary, it inherits the derivative (dual) of that boundary.
        var clampedDual = clampedReal == min.Real ? min.Dual :
            clampedReal == max.Real ? max.Dual :
            Dual;
        return new Float256DualNumber(clampedReal, clampedDual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Lerp(Float256DualNumber other, Float256 t)
    {
        return this + t * (other - this);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Ceiling()
    {
        return new Float256DualNumber(Float256.Ceiling(Real), 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Floor()
    {
        return new Float256DualNumber(Float256.Floor(Real), 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Round()
    {
        return new Float256DualNumber(Float256.Round(Real), 0d);
    }

    /// <summary>
    /// Rounds the real part to the given number of decimal digits (ties to even), matching
    /// Math.Round(x, digits): negative digits round to tens, hundreds, and so on. The power
    /// of ten is exact to 212 bits for any practical digit count, so this avoids the
    /// double-rounding caveats of the double version. The dual component is zeroed like the
    /// other rounding methods.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Round(int digits)
    {
        var scale = Float256.Pow(10d, digits);
        return new Float256DualNumber(Float256.Round(Real * scale) / scale, 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Truncate()
    {
        return new Float256DualNumber(Float256.Truncate(Real), 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber CopySign(Float256DualNumber sign)
    {
        // If the sign bit of this number matches the target sign bit, derivative is positive.
        // Otherwise, inverted.
        var sameSign = Real.IsNegative() == sign.Real.IsNegative();
        return new Float256DualNumber(Float256.CopySign(Real, sign.Real), sameSign ? Dual : -Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber CopySign(Float256 sign)
    {
        var sameSign = Real.IsNegative() == sign.IsNegative();
        return new Float256DualNumber(Float256.CopySign(Real, sign), sameSign ? Dual : -Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Max(Float256DualNumber other)
    {
        return Real >= other.Real ? this : other;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Min(Float256DualNumber other)
    {
        return Real <= other.Real ? this : other;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float256DualNumber Inverse()
    {
        var invReal = 1d / Real;
        return new Float256DualNumber(invReal, -Dual * invReal * invReal);
    }
    #endregion


    #region String Representation
    public override string ToString()
    {
        return $"({Real:G}, {Dual:G})";
    }

    public string ToString(string format)
    {
        return $"({Real.ToString(format)}, {Dual.ToString(format)})";
    }

    public string ToString(IFormatProvider provider)
    {
        return $"({Real.ToString(provider)}, {Dual.ToString(provider)})";
    }

    public string ToString(string format, IFormatProvider provider)
    {
        return $"({Real.ToString(format, provider)}, {Dual.ToString(format, provider)})";
    }
    #endregion
}

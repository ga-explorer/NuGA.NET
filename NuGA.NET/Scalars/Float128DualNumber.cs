using System.Diagnostics;
using System.Runtime.CompilerServices;

// ReSharper disable CompareOfFloatsByEqualityOperator

namespace NuGA.NET.Scalars;

/// <summary>
/// Dual number (a + b ε, ε² = 0) with <see cref="Float128"/> components: the unevaluated sum of
/// a value and its exact first derivative, so f(a + b ε) evaluates to f(a) + b f'(a) ε for every
/// elementary function. Mirrors <see cref="Float64DualNumber"/> from the Float64 folder, with the
/// real part computed in 106-bit double-double arithmetic.
/// </summary>
public readonly record struct Float128DualNumber :
    IComparable<Float128DualNumber>,
    IComparable<Float128>
{
    #region Constants

    public static Float128DualNumber Zero { get; } = new(0d, 0d);

    public static Float128DualNumber One { get; } = new(1d, 0d);

    public static Float128DualNumber MinusOne { get; } = new(-1d, 0d);

    public static Float128DualNumber Epsilon { get; } = new(0d, 1d);

    public static Float128DualNumber PositiveInfinity { get; } = new(Float128.PositiveInfinity, Float128.PositiveInfinity);

    public static Float128DualNumber NegativeInfinity { get; } = new(Float128.NegativeInfinity, Float128.NegativeInfinity);

    /// <summary>
    /// Not-a-Number. Unlike the arithmetic constructor, this does not throw: the NaN components
    /// are stored through a raw constructor, since NaN itself is the intended value.
    /// </summary>
    public static Float128DualNumber NaN { get; } = CreateRaw(Float128.NaN, Float128.NaN);

    public static Float128DualNumber E { get; } = new(Float128.E, 0d);

    public static Float128DualNumber Pi { get; } = new(Float128.Pi, 0d);

    public static Float128DualNumber TwoPi { get; } = new(Float128.TwoPi, 0d);

    public static Float128DualNumber PiOver2 { get; } = new(Float128.PiOver2, 0d);

    public static Float128DualNumber PiOver4 { get; } = new(Float128.PiOver4, 0d);
    #endregion


    #region Factory Methods
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber Create(Float128 real, Float128 dual)
    {
        return new Float128DualNumber(real, dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber FromReal(Float128 real)
    {
        return new Float128DualNumber(real, 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber FromDual(Float128 dual)
    {
        return new Float128DualNumber(0d, dual);
    }

    /// <summary>
    /// Stores the components without the NaN guard of the arithmetic constructor. Only used for
    /// special values that are valid by construction (NaN, infinities).
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static Float128DualNumber CreateRaw(Float128 real, Float128 dual)
    {
        return new Float128DualNumber(real, dual, true);
    }
    #endregion


    #region Conversions
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator Float128DualNumber(Float128 real)
    {
        return new Float128DualNumber(real, 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator Float128DualNumber(int real)
    {
        return new Float128DualNumber(real, 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator Float128DualNumber(float real)
    {
        return new Float128DualNumber(real, 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static explicit operator Float128(Float128DualNumber d)
    {
        return d.Real;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static explicit operator float(Float128DualNumber d)
    {
        return (float)d.Real;
    }

    /// <summary>
    /// Narrows to the Float64 dual number, keeping about 15 significant digits per component.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static explicit operator Float64DualNumber(Float128DualNumber d)
    {
        return Float64DualNumber.Create((double)d.Real, (double)d.Dual);
    }
    #endregion


    #region Arithmetic Operators
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator +(Float128DualNumber a, Float128DualNumber b)
    {
        return new Float128DualNumber(a.Real + b.Real, a.Dual + b.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator +(Float128DualNumber a, Float128 b)
    {
        return new Float128DualNumber(a.Real + b, a.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator +(Float128 a, Float128DualNumber b)
    {
        return new Float128DualNumber(a + b.Real, b.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator -(Float128DualNumber a, Float128DualNumber b)
    {
        return new Float128DualNumber(a.Real - b.Real, a.Dual - b.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator -(Float128DualNumber a, Float128 b)
    {
        return new Float128DualNumber(a.Real - b, a.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator -(Float128 a, Float128DualNumber b)
    {
        return new Float128DualNumber(a - b.Real, -b.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator -(Float128DualNumber a)
    {
        return new Float128DualNumber(-a.Real, -a.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator *(Float128DualNumber a, Float128DualNumber b)
    {
        // (a + bε)(c + dε) = ac + (ad + bc)ε
        return new Float128DualNumber(
            a.Real * b.Real,
            a.Real * b.Dual + a.Dual * b.Real
        );
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator *(Float128DualNumber a, Float128 b)
    {
        return new Float128DualNumber(a.Real * b, a.Dual * b);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator *(Float128 a, Float128DualNumber b)
    {
        return new Float128DualNumber(a * b.Real, a * b.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator /(Float128DualNumber a, Float128DualNumber b)
    {
        var real = a.Real / b.Real;

        // Reuses 'real' to prevent premature overflow/underflow from squaring b.Real
        var dual = (a.Dual - real * b.Dual) / b.Real;
        return new Float128DualNumber(real, dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator /(Float128 a, Float128DualNumber b)
    {
        var real = a / b.Real;

        // Reuses 'real' to prevent premature overflow/underflow from squaring b.Real
        var dual = (-real * b.Dual) / b.Real;
        return new Float128DualNumber(real, dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator /(Float128DualNumber a, Float128 b)
    {
        return new Float128DualNumber(a.Real / b, a.Dual / b);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator %(Float128DualNumber a, Float128DualNumber b)
    {
        var real = a.Real % b.Real;

        // n is the quotient, treated as a constant for the derivative
        var n = Float128.Truncate(a.Real / b.Real);
        var dual = a.Dual - n * b.Dual;

        return new Float128DualNumber(real, dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Float128DualNumber operator %(Float128DualNumber a, Float128 b)
    {
        return new Float128DualNumber(a.Real % b, a.Dual);
    }
    #endregion


    #region Comparison Operators

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator >(Float128DualNumber a, Float128DualNumber b) => a.CompareTo(b) > 0;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator <(Float128DualNumber a, Float128DualNumber b) => a.CompareTo(b) < 0;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator >=(Float128DualNumber a, Float128DualNumber b) => a.CompareTo(b) >= 0;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator <=(Float128DualNumber a, Float128DualNumber b) => a.CompareTo(b) <= 0;

    #endregion


    public Float128 Real { get; }

    public Float128 Dual { get; }


    #region Constructors
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private Float128DualNumber(Float128 real, Float128 dual)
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
    private Float128DualNumber(Float128 real, Float128 dual, bool raw)
    {
        Debug.Assert(raw);

        Real = real;
        Dual = dual;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Deconstruct(out Float128 real, out Float128 dual)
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
    /// Both components within <paramref name="tolerance"/> of zero (as a Float128 magnitude,
    /// since the components are Float128; the default is the Float64 library tolerance).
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
        return Real == Float128.NegativeOne && Dual.IsZero();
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

    public Float128DualNumber Conjugate()
    {
        return new Float128DualNumber(Real, -Dual);
    }

    public Float128 Norm()
    {
        return Float128.Abs(Real);
    }

    public Float128 NormSquared()
    {
        return Real * Real;
    }

    public Float128DualNumber Abs()
    {
        // Math.Sign semantics: sign of the real part, applied to the dual component
        return new Float128DualNumber(Float128.Abs(Real), Dual * Real.Sign());
    }

    private static bool IsNearZeroComponent(Float128 x, double tolerance = Float64Utils.DefaultTolerance)
    {
        return !x.IsNaN() && !x.IsInfinity() && Float128.Abs(x) <= tolerance;
    }

    private static bool IsNearOneComponent(Float128 x, double tolerance = Float64Utils.DefaultTolerance)
    {
        return IsNearZeroComponent(x - 1d, tolerance);
    }

    #endregion


    #region Comparison Methods
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int CompareTo(Float128DualNumber other)
    {
        var realComparison = Real.CompareTo(other.Real);
        return realComparison != 0 ? realComparison : Dual.CompareTo(other.Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int CompareTo(Float128 other)
    {
        var realComparison = Real.CompareTo(other);
        return realComparison != 0 ? realComparison : Dual.CompareTo(0d);
    }
    #endregion


    #region Elementary Functions
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Sqrt()
    {
        var sqrtReal = Float128.Sqrt(Real);
        return new Float128DualNumber(sqrtReal, Dual / (2d * sqrtReal));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Cbrt()
    {
        var cbrtReal = Float128.Cbrt(Real);
        return new Float128DualNumber(cbrtReal, Dual / (3d * cbrtReal * cbrtReal));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Exp()
    {
        var expReal = Float128.Exp(Real);
        return new Float128DualNumber(expReal, Dual * expReal);
    }

    public Float128DualNumber Exp2()
    {
        var exp2Real = Float128.Exp2(Real);
        return new Float128DualNumber(exp2Real, Dual * exp2Real * Float128.Ln2);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Exp10()
    {
        var exp10Real = Float128.Exp10(Real);
        return new Float128DualNumber(exp10Real, Dual * exp10Real * Float128.Ln10);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Log()
    {
        return new Float128DualNumber(Float128.Log(Real), Dual / Real);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Log2()
    {
        return new Float128DualNumber(Float128.Log2(Real), Dual / (Real * Float128.Ln2));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Log10()
    {
        return new Float128DualNumber(Float128.Log10(Real), Dual / (Real * Float128.Ln10));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Log(Float128 newBase)
    {
        var lnBase = Float128.Log(newBase);
        return new Float128DualNumber(Float128.Log(Real) / lnBase, Dual / (Real * lnBase));
    }
    #endregion


    #region Pow
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Pow(Float128 exponent)
    {
        if (exponent == 0d)
            return new Float128DualNumber(1d, 0d);

        if (exponent == 1d)
            return this;

        var powReal = Float128.Pow(Real, exponent);
        var dual = Dual * exponent * Float128.Pow(Real, exponent - 1d);

        // Prevent 0 * Infinity = NaN when evaluating limits at Real = 0 for constants
        if (Real == 0d && Dual == 0d)
            dual = 0d;

        return new Float128DualNumber(powReal, dual);
    }

    public Float128DualNumber Pow(Float128DualNumber exponent)
    {
        var powReal = Float128.Pow(Real, exponent.Real);
        Float128 dual;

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
                dual = Dual == 0d ? 0d : Float128.PositiveInfinity * Dual;
            }
            else
            {
                // For y <= 0, 0^y is indeterminate or singular.
                dual = Float128.NaN;
            }
        }
        else if (Real > 0d)
        {
            // Standard chain rule works for positive base
            dual = exponent.Real * Float128.Pow(Real, exponent.Real - 1d) * Dual +
                   powReal * Float128.Log(Real) * exponent.Dual;
        }
        else // Real < 0
        {
            var expReal = exponent.Real;
            if (Float128.Truncate(expReal) == expReal && expReal.IsFinite())
            {
                if (exponent.Dual == 0d)
                {
                    // Exponent is constant integer → derivative only from base
                    dual = exponent.Real * Float128.Pow(Real, exponent.Real - 1d) * Dual;
                }
                else
                {
                    // Exponent varies continuously, but log(negative) is complex
                    dual = Float128.NaN;
                }
            }
            else
            {
                // Noninteger exponent → result is complex
                dual = Float128.NaN;
            }
        }

        return new Float128DualNumber(powReal, dual);
    }
    #endregion


    #region Trigonometric Functions
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Sin()
    {
        var (sin, cos) = Float128.SinCos(Real);
        return new Float128DualNumber(sin, Dual * cos);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Cos()
    {
        var (sin, cos) = Float128.SinCos(Real);
        return new Float128DualNumber(cos, -Dual * sin);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public (Float128DualNumber Sin, Float128DualNumber Cos) SinCos()
    {
        var (sin, cos) = Float128.SinCos(Real);
        return (
            new Float128DualNumber(sin, Dual * cos),
            new Float128DualNumber(cos, -Dual * sin)
        );
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Tan()
    {
        var tanReal = Float128.Tan(Real);

        // d/dx tan(x) = 1 + tan²(x). Reusing tanReal avoids an expensive Cos call.
        return new Float128DualNumber(tanReal, Dual * (1d + tanReal * tanReal));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Cot()
    {
        var cotReal = 1d / Float128.Tan(Real);

        // d/dx cot(x) = -(1 + cot²(x)). Reusing cotReal avoids Sin/Cos calls.
        return new Float128DualNumber(cotReal, -Dual * (1d + cotReal * cotReal));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Sec()
    {
        var (sin, cos) = Float128.SinCos(Real);
        return new Float128DualNumber(1d / cos, Dual * sin / (cos * cos));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Csc()
    {
        var (sin, cos) = Float128.SinCos(Real);
        return new Float128DualNumber(1d / sin, -Dual * cos / (sin * sin));
    }
    #endregion


    #region Inverse Trigonometric Functions
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber ArcSin()
    {
        return new Float128DualNumber(Float128.Asin(Real), Dual / Float128.Sqrt(1d - Real * Real));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber ArcCos()
    {
        return new Float128DualNumber(Float128.Acos(Real), -Dual / Float128.Sqrt(1d - Real * Real));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber ArcTan()
    {
        return new Float128DualNumber(Float128.Atan(Real), Dual / (1d + Real * Real));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber ArcCot()
    {
        return new Float128DualNumber(Float128.PiOver2 - Float128.Atan(Real), -Dual / (1d + Real * Real));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber ArcSec()
    {
        return new Float128DualNumber(Float128.Acos(1d / Real), Dual / (Float128.Abs(Real) * Float128.Sqrt(Real * Real - 1d)));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber ArcCsc()
    {
        return new Float128DualNumber(Float128.Asin(1d / Real), -Dual / (Float128.Abs(Real) * Float128.Sqrt(Real * Real - 1d)));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber ArcTan2(Float128DualNumber x)
    {
        var denom = Real * Real + x.Real * x.Real;
        return new Float128DualNumber(
            Float128.Atan2(Real, x.Real),
            (x.Real * Dual - Real * x.Dual) / denom
        );
    }
    #endregion


    #region Hyperbolic Functions
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Sinh()
    {
        return new Float128DualNumber(Float128.Sinh(Real), Dual * Float128.Cosh(Real));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Cosh()
    {
        return new Float128DualNumber(Float128.Cosh(Real), Dual * Float128.Sinh(Real));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Tanh()
    {
        var tanhReal = Float128.Tanh(Real);

        // d/dx tanh(x) = 1 - tanh²(x). Reusing tanhReal avoids an expensive Cosh call.
        return new Float128DualNumber(tanhReal, Dual * (1d - tanhReal * tanhReal));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Coth()
    {
        var cothReal = 1d / Float128.Tanh(Real);

        // d/dx coth(x) = 1 - coth²(x).
        return new Float128DualNumber(cothReal, Dual * (1d - cothReal * cothReal));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Sech()
    {
        var cosh = Float128.Cosh(Real);
        return new Float128DualNumber(1d / cosh, -Dual * Float128.Sinh(Real) / (cosh * cosh));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Csch()
    {
        var sinh = Float128.Sinh(Real);
        return new Float128DualNumber(1d / sinh, -Dual * Float128.Cosh(Real) / (sinh * sinh));
    }
    #endregion


    #region Inverse Hyperbolic Functions
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber ArcSinh()
    {
        return new Float128DualNumber(Float128.Asinh(Real), Dual / Float128.Sqrt(Real * Real + 1d));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber ArcCosh()
    {
        return new Float128DualNumber(Float128.Acosh(Real), Dual / Float128.Sqrt(Real * Real - 1d));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber ArcTanh()
    {
        return new Float128DualNumber(Float128.Atanh(Real), Dual / (1d - Real * Real));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber ArcCoth()
    {
        return new Float128DualNumber(Float128.Atanh(1d / Real), -Dual / (Real * Real - 1d));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber ArcSech()
    {
        return new Float128DualNumber(Float128.Acosh(1d / Real), -Dual / (Real * Float128.Sqrt(1d - Real * Real)));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber ArcCsch()
    {
        return new Float128DualNumber(Float128.Asinh(1d / Real), -Dual / (Float128.Abs(Real) * Float128.Sqrt(1d + Real * Real)));
    }
    #endregion


    #region Utility Methods
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Clamp(Float128 min, Float128 max)
    {
        var clampedReal = Float128.Clamp(Real, min, max);

        // If the value was clamped to a boundary, the derivative with respect to the input is 0.
        var clampedDual = (clampedReal == Real) ? Dual : 0d;
        return new Float128DualNumber(clampedReal, clampedDual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Clamp(Float128DualNumber min, Float128DualNumber max)
    {
        var clampedReal = Float128.Clamp(Real, min.Real, max.Real);

        // If clamped to a boundary, it inherits the derivative (dual) of that boundary.
        var clampedDual = clampedReal == min.Real ? min.Dual :
            clampedReal == max.Real ? max.Dual :
            Dual;
        return new Float128DualNumber(clampedReal, clampedDual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Lerp(Float128DualNumber other, Float128 t)
    {
        return this + t * (other - this);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Ceiling()
    {
        return new Float128DualNumber(Float128.Ceiling(Real), 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Floor()
    {
        return new Float128DualNumber(Float128.Floor(Real), 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Round()
    {
        return new Float128DualNumber(Float128.Round(Real), 0d);
    }

    /// <summary>
    /// Rounds the real part to the given number of decimal digits (ties to even), matching
    /// Math.Round(x, digits): negative digits round to tens, hundreds, and so on. The power
    /// of ten is exact to 106 bits for any practical digit count, so this avoids the
    /// double-rounding caveats of the double version. The dual component is zeroed like the
    /// other rounding methods.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Round(int digits)
    {
        var scale = Float128.Pow(10d, digits);
        return new Float128DualNumber(Float128.Round(Real * scale) / scale, 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Truncate()
    {
        return new Float128DualNumber(Float128.Truncate(Real), 0d);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber CopySign(Float128DualNumber sign)
    {
        // If the sign bit of this number matches the target sign bit, derivative is positive.
        // Otherwise, inverted.
        var sameSign = Real.IsNegative() == sign.Real.IsNegative();
        return new Float128DualNumber(Float128.CopySign(Real, sign.Real), sameSign ? Dual : -Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber CopySign(Float128 sign)
    {
        var sameSign = Real.IsNegative() == sign.IsNegative();
        return new Float128DualNumber(Float128.CopySign(Real, sign), sameSign ? Dual : -Dual);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Max(Float128DualNumber other)
    {
        return Real >= other.Real ? this : other;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Min(Float128DualNumber other)
    {
        return Real <= other.Real ? this : other;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float128DualNumber Inverse()
    {
        var invReal = 1d / Real;
        return new Float128DualNumber(invReal, -Dual * invReal * invReal);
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

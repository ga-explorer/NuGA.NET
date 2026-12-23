using System.Globalization;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.Matrices
{
    using RealVector = Vector<double>;
    using RealMatrix = Matrix<double>;

    /// <summary>
    /// A determinant, a Pfaffian or another long product of reals, held as m·2ᵉ with 1 ≤ |m| &lt; 2 and a separate
    /// 64-bit exponent. The product of any number of factors can neither overflow nor underflow, and each multiplication
    /// adds one rounding of the mantissa. A sum of logarithms has the same range, but loses about |log₂ x| units in the
    /// last place when the value x is recovered from it, so it is offered only as the derived
    /// property <see cref="LogOfAbs"/>.
    /// </summary>
    public readonly record struct DeterminantData
    {
        /// <summary>The number 0. It is also the default value of this type.</summary>
        public static DeterminantData Zero { get; } = default;

        /// <summary>The number 1, which is also the determinant of an empty matrix.</summary>
        public static DeterminantData One { get; } = new(1d, 0L);

        /// <summary>The number −1.</summary>
        public static DeterminantData NegativeOne { get; } = new(-1d, 0L);

        /// <summary>Stores a double exactly.</summary>
        /// <param name="value">A finite number.</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static DeterminantData FromValue(double value)
            => Normalized(value, 0L);

        /// <summary>The product of a list of numbers. The empty product is 1.</summary>
        /// <param name="factors">The finite factors, in the order of multiplication.</param>
        public static DeterminantData FromProduct(IEnumerable<double> factors)
        {
            var product = One;
            foreach (var factor in factors)
                product = product.Times(factor);

            return product;
        }

        /// <summary>
        /// The determinant of a diagonal matrix. It is zero if an entry is at most the tolerance in magnitude.
        /// </summary>
        /// <param name="matrixDiagonal">The diagonal entries.</param>
        /// <param name="tolerance">The absolute threshold for a zero entry.</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static DeterminantData FromDiagonalMatrix(RealVector matrixDiagonal, double tolerance = Float64Utils.DefaultTolerance)
        {
            return matrixDiagonal.GetDiagonalMatrixDeterminantData(tolerance);
        }

        /// <summary>
        /// The determinant of a square matrix from its LU decomposition. It is zero if a pivot is at most the tolerance
        /// in magnitude.
        /// </summary>
        /// <param name="matrix">The square matrix.</param>
        /// <param name="tolerance">The absolute threshold for a zero pivot.</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static DeterminantData FromSquareMatrix(RealMatrix matrix, double tolerance = Float64Utils.DefaultTolerance)
        {
            return matrix.GetSquareMatrixDeterminantData(tolerance);
        }

        /// <summary>Brings m·2ᵉ to the stored form. A non-finite mantissa is stored unchanged.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static DeterminantData Normalized(double mantissa, long exponent)
        {
            // Results of one product or quotient of mantissas are normal numbers, so this is the usual path.
            var bits = BitConverter.DoubleToInt64Bits(mantissa);
            var biased = (int)(bits >> 52) & 0x7FF;
            if (biased is > 0 and < 0x7FF)
                return new DeterminantData(
                    BitConverter.Int64BitsToDouble((bits & ~(0x7FFL << 52)) | (0x3FFL << 52)),
                    exponent + biased - 0x3FF
                );

            if (mantissa == 0d) return default;
            if (!double.IsFinite(mantissa)) return new DeterminantData(mantissa, exponent);

            // A subnormal number: make it normal first.
            return Normalized(mantissa * 18014398509481984d, exponent - 54);
        }


        /// <summary>The same number.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static DeterminantData operator +(DeterminantData a)
            => a;

        /// <summary>The number with the opposite sign.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static DeterminantData operator -(DeterminantData a)
            => a.Negative();

        /// <summary>The product a·b.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static DeterminantData operator *(DeterminantData a, DeterminantData b)
            => a.Times(b);

        /// <summary>The product a·b.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static DeterminantData operator *(DeterminantData a, double b)
            => a.Times(b);

        /// <summary>The product a·b.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static DeterminantData operator *(double a, DeterminantData b)
            => b.Times(a);

        /// <summary>The quotient a/b. Throws <see cref="DivideByZeroException"/> if b is zero.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static DeterminantData operator /(DeterminantData a, DeterminantData b)
            => a.Divide(b);

        /// <summary>The quotient a/b. Throws <see cref="DivideByZeroException"/> if b is zero.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static DeterminantData operator /(DeterminantData a, double b)
            => a.Divide(b);

        /// <summary>The quotient a/b. Throws <see cref="DivideByZeroException"/> if b is zero.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static DeterminantData operator /(double a, DeterminantData b)
            => FromValue(a).Divide(b);


        /// <summary>The signed mantissa m with 1 ≤ |m| &lt; 2, or 0 for the number zero.</summary>
        public double Mantissa { get; }

        /// <summary>The exponent e in m·2ᵉ.</summary>
        public long Exponent { get; }

        /// <summary>The sign of the number.</summary>
        public IntegerSign Sign
            => Mantissa > 0d ? IntegerSign.Positive : Mantissa < 0d ? IntegerSign.Negative : IntegerSign.Zero;

        /// <summary>The natural logarithm of the absolute value, or −∞ for the number zero.</summary>
        public double LogOfAbs
        {
            get
            {
                if (Mantissa == 0d) return double.NegativeInfinity;

                // One logarithm of the value itself, when it is representable, is correctly small near 1.
                return Exponent is > -1000 and < 1000
                    ? Math.Log(Math.Abs(Value))
                    : Math.Log(Math.Abs(Mantissa)) + Exponent * 0.69314718055994530942;
            }
        }

        /// <summary>The number as a double. It is ±∞ or 0 outside the range of doubles, and exact inside it.</summary>
        public double Value
            => Math.ScaleB(Mantissa, ClampedExponent(Exponent));

        /// <summary>The reciprocal 1/x as a double, or +∞ for the number zero.</summary>
        public double ValueInverse
            => Mantissa == 0d
                ? double.PositiveInfinity
                : Inverse().Value;


        private DeterminantData(double mantissa, long exponent)
        {
            Mantissa = mantissa;
            Exponent = exponent;
        }

        /// <summary>
        /// Creates a number from its sign and the natural logarithm of its absolute value. Prefer
        /// <see cref="FromProduct"/> or <see cref="Times(double)"/> when the factors are known, because the logarithm
        /// has already lost about |log₂ x| units in the last place.
        /// </summary>
        /// <param name="sign">The sign of the number.</param>
        /// <param name="logOfAbs">The natural logarithm of the absolute value.</param>
        public DeterminantData(IntegerSign sign, double logOfAbs)
        {
            if (sign.IsZero || double.IsNegativeInfinity(logOfAbs))
            {
                this = default;
                return;
            }

            // log|x| = k·ln 2 + r with |r| ≤ ln 2/2. The first part of ln 2 has trailing zeros, so k·ln2High is exact.
            const double ln2High = 0.693147180369123816490;
            const double ln2Low = 1.90821492927058770002e-10;
            var k = Math.Round(logOfAbs / 0.69314718055994530942);
            var r = (logOfAbs - k * ln2High) - k * ln2Low;

            this = double.IsFinite(k)
                ? Normalized(sign.IsNegative ? -Math.Exp(r) : Math.Exp(r), (long)k)
                : new DeterminantData(sign.IsNegative ? -logOfAbs : logOfAbs, 0L);
        }

        /// <summary>The exponent as an int. Clamping cannot change a result, because the range of doubles is far smaller.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static int ClampedExponent(long exponent)
            => (int)Math.Clamp(exponent, -10000L, 10000L);


        /// <summary>True if the number is greater than zero.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool IsPositive() => Mantissa > 0d;

        /// <summary>True if the number is less than zero.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool IsNegative() => Mantissa < 0d;

        /// <summary>True if the number is exactly zero.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool IsZero() => Mantissa == 0d;

        /// <summary>True if the number is exactly 1.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool IsOne() => Mantissa == 1d && Exponent == 0L;

        /// <summary>True if the number is exactly −1.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool IsMinusOne() => Mantissa == -1d && Exponent == 0L;

        /// <summary>True if the number is positive and |log x| is at most the tolerance.</summary>
        /// <param name="tolerance">The tolerance, which is relative because it applies to the logarithm.</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool IsNearOne(double tolerance = Float64Utils.DefaultTolerance)
            => IsPositive() && LogOfAbs.IsNearZero(tolerance);

        /// <summary>True if the number is negative and |log|x|| is at most the tolerance.</summary>
        /// <param name="tolerance">The tolerance, which is relative because it applies to the logarithm.</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public bool IsNearMinusOne(double tolerance = Float64Utils.DefaultTolerance)
            => IsNegative() && LogOfAbs.IsNearZero(tolerance);


        /// <summary>The square x².</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public DeterminantData Squared() => Times(this);

        /// <summary>
        /// The square root √|x| as a double. The root of a Gram determinant is a volume.
        /// </summary>
        public double SqrtOfAbs()
        {
            // An odd exponent gives one factor 2 to the mantissa.
            var half = Exponent >> 1;
            var mantissa = (Exponent & 1L) == 0L ? Math.Abs(Mantissa) : 2d * Math.Abs(Mantissa);

            return Math.ScaleB(Math.Sqrt(mantissa), ClampedExponent(half));
        }

        /// <summary>
        /// The quotient x/y as a double. It is NaN for 0/0, and ±∞ with the sign of x if only y is zero.
        /// </summary>
        /// <param name="other">The divisor y.</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public double GetRatioTo(DeterminantData other)
        {
            if (Mantissa == 0d)
                return other.Mantissa == 0d ? double.NaN : 0d;

            if (other.Mantissa == 0d)
                return Mantissa > 0d ? double.PositiveInfinity : double.NegativeInfinity;

            return Math.ScaleB(Mantissa / other.Mantissa, ClampedExponent(Exponent - other.Exponent));
        }


        /// <summary>The number with the opposite sign.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public DeterminantData Negative()
            => Mantissa == 0d ? this : new DeterminantData(-Mantissa, Exponent);

        /// <summary>The product with a double.</summary>
        /// <param name="scalingFactor">The second factor.</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public DeterminantData Times(double scalingFactor)
            => Times(FromValue(scalingFactor));

        /// <summary>The product with another number.</summary>
        /// <param name="scalingFactor">The second factor.</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public DeterminantData Times(DeterminantData scalingFactor)
            => Normalized(Mantissa * scalingFactor.Mantissa, Exponent + scalingFactor.Exponent);

        /// <summary>The reciprocal 1/x. Throws <see cref="DivideByZeroException"/> for the number zero.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public DeterminantData Inverse()
        {
            if (Mantissa == 0d)
                throw new DivideByZeroException("Cannot invert a zero determinant.");

            return Normalized(1d / Mantissa, -Exponent);
        }

        /// <summary>The quotient by another number. Throws <see cref="DivideByZeroException"/> if it is zero.</summary>
        /// <param name="divisor">The divisor.</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public DeterminantData Divide(DeterminantData divisor)
        {
            if (divisor.Mantissa == 0d)
                throw new DivideByZeroException("Cannot divide by a zero determinant.");

            return Normalized(Mantissa / divisor.Mantissa, Exponent - divisor.Exponent);
        }

        /// <summary>The quotient by a double. Throws <see cref="DivideByZeroException"/> if it is zero.</summary>
        /// <param name="divisor">The divisor.</param>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public DeterminantData Divide(double divisor)
            => Divide(FromValue(divisor));

        /// <summary>
        /// The integer power xᵏ, by repeated squaring. x⁰ is 1. Throws <see cref="DivideByZeroException"/> for a
        /// negative power of zero.
        /// </summary>
        /// <param name="exponent">The power k.</param>
        public DeterminantData Power(int exponent)
        {
            if (exponent < 0 && Mantissa == 0d)
                throw new DivideByZeroException("Cannot raise a zero determinant to a negative power.");

            var result = One;
            var square = this;
            for (var k = Math.Abs((long)exponent); k > 0; k >>= 1)
            {
                if ((k & 1L) != 0L) result = result.Times(square);
                square = square.Times(square);
            }

            return exponent < 0 ? result.Inverse() : result;
        }

        /// <summary>The absolute value |x|.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public DeterminantData Abs()
            => new(Math.Abs(Mantissa), Exponent);


        /// <summary>The value as a double, in the invariant culture.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override string ToString()
        {
            return Value.ToString(CultureInfo.InvariantCulture);
        }
    }
}

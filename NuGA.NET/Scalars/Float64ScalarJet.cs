using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.QuadraticSpaces.Calculus;

namespace NuGA.NET.Scalars;

/// <summary>
/// A real number with its derivatives. <see cref="Value"/> is the number and <see cref="Derivative"/> gives its
/// derivatives, which every operation computes by exact rules. <see cref="Float64DualNumber"/> holds one first derivative;
/// this class holds higher derivatives or the derivatives along several directions. Comparisons use the value only.
/// </summary>
public sealed class Float64ScalarJet : IQuadraticTangent<double>
{
    private readonly double[] _c;

    /// <summary>Creates a jet from the coefficients of its series.</summary>
    /// <param name="truncation">The truncation.</param>
    /// <param name="coefficients">One coefficient for each term of the truncation. The first one is the value.</param>
    public Float64ScalarJet(JetTruncation truncation, params double[] coefficients)
    {
        if (coefficients.Length != truncation.Size)
            throw new ArgumentException($"Expected {truncation.Size} coefficients, got {coefficients.Length}.", nameof(coefficients));

        Truncation = truncation;
        _c = (double[])coefficients.Clone();
    }

    private Float64ScalarJet(double[] coefficients, JetTruncation truncation)
    {
        Truncation = truncation;
        _c = coefficients;
    }

    /// <summary>A number whose derivatives are zero.</summary>
    public static Float64ScalarJet Constant(JetTruncation truncation, double value)
    {
        var c = new double[truncation.Size];
        c[0] = value;

        return new Float64ScalarJet(c, truncation);
    }

    /// <summary>value + rate·t up to the given order in t.</summary>
    public static Float64ScalarJet Variable(double value, double rate = 1, int order = 1)
    {
        var c = new double[order + 1];
        c[0] = value;
        if (order > 0) c[1] = rate;

        return new Float64ScalarJet(c, JetTruncation.Taylor(order));
    }

    /// <summary>A number with its first derivatives along several directions.</summary>
    public static Float64ScalarJet FromRates(double value, IEnumerable<double> rates)
    {
        double[] c = [value, .. rates];

        return new Float64ScalarJet(c, JetTruncation.Directions(c.Length - 1));
    }

    int IQuadraticTangent<double>.Count => Truncation.Size - 1;

    Vector<double> IQuadraticTangent<double>.GetCoordinates(int k) => Vector<double>.Build.Dense(1, Derivative(k));

    double IQuadraticTangent<double>.FromCoordinates(Vector<double> coordinates) => coordinates[0];

    /// <summary>The truncation of the series.</summary>
    public JetTruncation Truncation { get; }

    /// <summary>The coefficients of the series.</summary>
    public IReadOnlyList<double> Coefficients => _c;

    /// <summary>The number itself.</summary>
    public double Value => _c[0];

    /// <summary>
    /// Derivative number k: the k-th derivative of a Taylor jet, or the derivative along direction k.
    /// </summary>
    public double Derivative(int k = 1) => _c[k] * Truncation.Factors[k];

    private Float64ScalarJet Map(Func<double, double> f) => new(Array.ConvertAll(_c, x => f(x)), Truncation);

    /// <summary>The same number in a product that begins with its truncation. It does not depend on the other variables.</summary>
    internal Float64ScalarJet Embedded(JetTruncation truncation)
    {
        if (ReferenceEquals(Truncation, truncation)) return this;
        var stride = Truncation.StrideIn(truncation);
        if (stride == 0)
            throw new ArgumentException("The jets have different truncations.");

        var c = new double[truncation.Size];
        for (var i = 0; i < _c.Length; i++) c[i * stride] = _c[i];

        return new Float64ScalarJet(c, truncation);
    }

    /// <summary>
    /// Derivative k of the inner series of a <see cref="JetTruncation.Product"/>, as a series in the outer variables.
    /// </summary>
    public Float64ScalarJet InnerDerivative(int k = 1)
    {
        var (outer, inner) = (Truncation.Outer, Truncation.Inner);
        if (outer is null || inner is null)
            throw new InvalidOperationException("The jet has no inner series.");

        var c = new double[outer.Size];
        for (var i = 0; i < c.Length; i++) c[i] = _c[i * inner.Size + k] * inner.Factors[k];

        return new Float64ScalarJet(c, outer);
    }

    private static JetTruncation Align(ref Float64ScalarJet a, ref Float64ScalarJet b)
    {
        if (ReferenceEquals(a.Truncation, b.Truncation)) return a.Truncation;
        var t = JetTruncation.Common(a.Truncation, b.Truncation);
        (a, b) = (a.Embedded(t), b.Embedded(t));

        return t;
    }

    private static Float64ScalarJet Zip(Float64ScalarJet a, Float64ScalarJet b, Func<double, double, double> f)
    {
        var t = Align(ref a, ref b);
        var c = new double[a._c.Length];
        for (var i = 0; i < c.Length; i++) c[i] = f(a._c[i], b._c[i]);

        return new Float64ScalarJet(c, t);
    }

    private Float64ScalarJet WithValue(double value)
    {
        var c = (double[])_c.Clone();
        c[0] = value;

        return new Float64ScalarJet(c, Truncation);
    }

    /// <summary>The same number.</summary>
    public static Float64ScalarJet operator +(Float64ScalarJet a) => a;

    /// <summary>The negative.</summary>
    public static Float64ScalarJet operator -(Float64ScalarJet a) => a.Map(x => -x);

    /// <summary>The sum.</summary>
    public static Float64ScalarJet operator +(Float64ScalarJet a, Float64ScalarJet b) => Zip(a, b, (x, y) => x + y);

    /// <summary>The sum.</summary>
    public static Float64ScalarJet operator +(Float64ScalarJet a, double b) => a.WithValue(a.Value + b);

    /// <summary>The sum.</summary>
    public static Float64ScalarJet operator +(double a, Float64ScalarJet b) => b + a;

    /// <summary>The difference.</summary>
    public static Float64ScalarJet operator -(Float64ScalarJet a, Float64ScalarJet b) => Zip(a, b, (x, y) => x - y);

    /// <summary>The difference.</summary>
    public static Float64ScalarJet operator -(Float64ScalarJet a, double b) => a.WithValue(a.Value - b);

    /// <summary>The difference.</summary>
    public static Float64ScalarJet operator -(double a, Float64ScalarJet b) => (-b).WithValue(a - b.Value);

    /// <summary>The product.</summary>
    public static Float64ScalarJet operator *(Float64ScalarJet a, double b) => a.Map(x => x * b);

    /// <summary>The product.</summary>
    public static Float64ScalarJet operator *(double a, Float64ScalarJet b) => b * a;

    /// <summary>The product.</summary>
    public static Float64ScalarJet operator *(Float64ScalarJet a, Float64ScalarJet b)
    {
        Align(ref a, ref b);
        var c = new double[a._c.Length];
        for (var k = 0; k < c.Length; k++)
            foreach (var (i, j) in a.Truncation.Pairs[k])
                c[k] += a._c[i] * b._c[j];

        return new Float64ScalarJet(c, a.Truncation);
    }

    /// <summary>The quotient.</summary>
    public static Float64ScalarJet operator /(Float64ScalarJet a, double b) => a.Map(x => x / b);

    /// <summary>The quotient.</summary>
    public static Float64ScalarJet operator /(double a, Float64ScalarJet b) => Constant(b.Truncation, a) / b;

    /// <summary>The quotient.</summary>
    public static Float64ScalarJet operator /(Float64ScalarJet a, Float64ScalarJet b)
    {
        Align(ref a, ref b);
        var q = new double[a._c.Length];
        for (var k = 0; k < q.Length; k++)
        {
            var sum = a._c[k];
            foreach (var (i, j) in a.Truncation.Pairs[k])
                if (j != 0)
                    sum -= q[i] * b._c[j];

            q[k] = sum / b._c[0];
        }

        return new Float64ScalarJet(q, a.Truncation);
    }

    /// <summary>Compares the values.</summary>
    public static bool operator <(Float64ScalarJet a, double b) => a.Value < b;

    /// <summary>Compares the values.</summary>
    public static bool operator >(Float64ScalarJet a, double b) => a.Value > b;

    /// <summary>Compares the values.</summary>
    public static bool operator <(Float64ScalarJet a, Float64ScalarJet b) => a.Value < b.Value;

    /// <summary>Compares the values.</summary>
    public static bool operator >(Float64ScalarJet a, Float64ScalarJet b) => a.Value > b.Value;

    /// <summary>Σ series[k]·(x − value)^k, the function whose Taylor coefficients at the value are given.</summary>
    private Float64ScalarJet Compose(IReadOnlyList<double> series)
    {
        var nilpotent = WithValue(0);
        var result = Constant(Truncation, series[^1]);
        for (var k = series.Count - 2; k >= 0; k--) result = result * nilpotent + series[k];

        return result.WithValue(series[0]);
    }

    /// <summary>The function with the given value whose derivative is known as a function.</summary>
    private Float64ScalarJet ByIntegration(double value, Func<Float64ScalarJet, Float64ScalarJet> derivative)
    {
        var order = Truncation.Order;
        if (order == 0) return WithValue(value);
        var d = derivative(Variable(Value, 1, order - 1));
        var series = new double[order + 1];
        series[0] = value;
        for (var k = 1; k <= order; k++) series[k] = d._c[k - 1] / k;

        return Compose(series);
    }

    private Float64ScalarJet Periodic(params double[] cycle)
    {
        var series = new double[Truncation.Order + 1];
        var factorial = 1d;
        for (var k = 0; k < series.Length; k++)
        {
            if (k > 0) factorial *= k;
            series[k] = cycle[k % cycle.Length] / factorial;
        }

        return Compose(series);
    }

    /// <summary>The solution of y' = 1 + sign·y².</summary>
    private Float64ScalarJet Riccati(double value, double sign)
    {
        var c = new double[Truncation.Order + 1];
        c[0] = value;
        for (var k = 0; k + 1 < c.Length; k++)
        {
            var square = 0d;
            for (var i = 0; i <= k; i++) square += c[i] * c[k - i];
            c[k + 1] = ((k == 0 ? 1 : 0) + sign * square) / (k + 1);
        }

        return Compose(c);
    }

    /// <summary>The power with a constant exponent.</summary>
    /// <exception cref="ArgumentException">The base is negative and the exponent has a fraction, or the derivative at zero does not exist.</exception>
    public Float64ScalarJet Pow(double exponent)
    {
        var x = Value;
        var whole = Math.Floor(exponent) == exponent;
        if (x < 0 && !whole)
            throw new ArgumentException("A negative number has no real power with a fractional exponent.");

        var series = new double[Truncation.Order + 1];
        var binomial = 1d;
        for (var k = 0; k < series.Length; k++)
        {
            if (k > 0) binomial *= (exponent - k + 1) / k;
            if (whole && exponent >= 0 && exponent < k) continue;
            if (x == 0 && exponent < k)
                throw new ArgumentException($"x^{exponent} has no derivative of order {k} at zero.");

            series[k] = binomial * Math.Pow(x, exponent - k);
        }

        return Compose(series);
    }

    /// <summary>The power.</summary>
    public Float64ScalarJet Pow(Float64ScalarJet exponent) => (exponent * Log()).Exp();

    /// <summary>The absolute value.</summary>
    /// <exception cref="ArgumentException">The value is zero, where |x| has no derivative.</exception>
    public Float64ScalarJet Abs()
    {
        if (Value == 0 && _c.Any(x => x != 0))
            throw new ArgumentException("|x| has no derivative at zero.");

        return Value < 0 ? -this : this;
    }

    /// <summary>The exponential.</summary>
    public Float64ScalarJet Exp() => Periodic(Math.Exp(Value));

    /// <summary>The natural logarithm.</summary>
    public Float64ScalarJet Log() => ByIntegration(Math.Log(Value), x => 1 / x);

    /// <summary>The square root.</summary>
    public Float64ScalarJet Sqrt() => Pow(0.5);

    /// <summary>The sine.</summary>
    public Float64ScalarJet Sin() => Periodic(Math.Sin(Value), Math.Cos(Value), -Math.Sin(Value), -Math.Cos(Value));

    /// <summary>The cosine.</summary>
    public Float64ScalarJet Cos() => Periodic(Math.Cos(Value), -Math.Sin(Value), -Math.Cos(Value), Math.Sin(Value));

    /// <summary>The tangent.</summary>
    public Float64ScalarJet Tan() => Riccati(Math.Tan(Value), 1);

    /// <summary>The hyperbolic sine.</summary>
    public Float64ScalarJet Sinh() => Periodic(Math.Sinh(Value), Math.Cosh(Value));

    /// <summary>The hyperbolic cosine.</summary>
    public Float64ScalarJet Cosh() => Periodic(Math.Cosh(Value), Math.Sinh(Value));

    /// <summary>The hyperbolic tangent.</summary>
    public Float64ScalarJet Tanh() => Riccati(Math.Tanh(Value), -1);

    /// <summary>The inverse sine.</summary>
    public Float64ScalarJet Asin() => ByIntegration(Math.Asin(Value), x => ((1 - x) * (1 + x)).Pow(-0.5));

    /// <summary>The inverse cosine.</summary>
    public Float64ScalarJet Acos() => ByIntegration(Math.Acos(Value), x => -((1 - x) * (1 + x)).Pow(-0.5));

    /// <summary>The inverse tangent.</summary>
    public Float64ScalarJet Atan() => ByIntegration(Math.Atan(Value), x => 1 / (1 + x * x));

    /// <summary>The inverse hyperbolic sine.</summary>
    public Float64ScalarJet Asinh() => ByIntegration(Math.Asinh(Value), x => (1 + x * x).Pow(-0.5));

    /// <summary>The inverse hyperbolic cosine.</summary>
    public Float64ScalarJet Acosh() => ByIntegration(Math.Acosh(Value), x => ((x - 1) * (x + 1)).Pow(-0.5));

    /// <summary>The inverse hyperbolic tangent.</summary>
    public Float64ScalarJet Atanh() => ByIntegration(Math.Atanh(Value), x => 1 / ((1 - x) * (1 + x)));

    /// <summary>The angle of the point (x, y).</summary>
    public static Float64ScalarJet Atan2(Float64ScalarJet y, Float64ScalarJet x)
    {
        var size = Math.Sqrt(x.Value * x.Value + y.Value * y.Value);
        if (size == 0)
            throw new ArgumentException("The angle has no derivative at the origin.");

        var (c, s) = (x.Value / size, y.Value / size);

        // The rotation by −angle puts the point on the positive x axis, where only the tangent of a tiny angle is left.
        return ((y * c - x * s) / (x * c + y * s)).Atan().WithValue(Math.Atan2(y.Value, x.Value));
    }

    /// <inheritdoc />
    public override string ToString() => $"({string.Join(", ", _c)})";
}

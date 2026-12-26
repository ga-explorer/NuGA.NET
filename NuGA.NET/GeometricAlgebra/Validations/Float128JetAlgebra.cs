using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Validations;

/// <summary>
/// Truncated power series x₀ + x₁t + … with multivector coefficients in 128-bit arithmetic: the reference for the derivatives
/// of functions of multivectors. It shares no code with the jets of the library. The derivative of order k is k!·x_k.
/// </summary>
/// <param name="algebra">The algebra of the coefficients.</param>
public sealed class Float128JetAlgebra(Float128Algebra algebra)
{
    /// <summary>The algebra of the coefficients.</summary>
    public Float128Algebra Algebra { get; } = algebra;

    /// <summary>A bilinear product of two series.</summary>
    public static Float128[][] Product(Func<Float128[], Float128[], Float128[]> product, Float128[][] x, Float128[][] y)
        => x.Select((_, k) => Enumerable.Range(0, k + 1)
            .Select(i => product(x[i], y[k - i]))
            .Aggregate((a, b) => Float128Algebra.Combine(1d, a, 1d, b))).ToArray();

    /// <summary>The geometric product.</summary>
    public Float128[][] Gp(Float128[][] x, Float128[][] y) => Product(Algebra.Gp, x, y);

    /// <summary>The outer product.</summary>
    public Float128[][] Op(Float128[][] x, Float128[][] y) => Product(Algebra.Op, x, y);

    /// <summary>The left contraction.</summary>
    public Float128[][] Lcp(Float128[][] x, Float128[][] y) => Product(Algebra.Lcp, x, y);

    /// <summary>The right contraction.</summary>
    public Float128[][] Rcp(Float128[][] x, Float128[][] y) => Product(Algebra.Rcp, x, y);

    /// <summary>The sum s·x + t·y.</summary>
    public static Float128[][] Combine(Float128 s, Float128[][] x, Float128 t, Float128[][] y)
        => x.Zip(y, (a, b) => Float128Algebra.Combine(s, a, t, b)).ToArray();

    /// <summary>A linear map of each coefficient.</summary>
    public static Float128[][] Map(Float128[][] x, Func<Float128[], Float128[]> linear) => x.Select(linear).ToArray();

    /// <summary>The coefficients of the scalar part.</summary>
    public static Float128[] Scalar(Float128[][] x) => x.Select(a => a[0]).ToArray();

    /// <summary>A series of numbers as a series of multivectors.</summary>
    public Float128[][] FromScalar(Float128[] s) => s.Select(Algebra.Scalar).ToArray();

    /// <summary>The reciprocal of a series of numbers.</summary>
    public static Float128[] Reciprocal(Float128[] s)
    {
        var y = new Float128[s.Length];
        y[0] = Float128.One / s[0];
        for (var k = 1; k < s.Length; k++)
        {
            var sum = Float128.Zero;
            for (var i = 1; i <= k; i++) sum += s[i] * y[k - i];
            y[k] = -(sum * y[0]);
        }

        return y;
    }

    /// <summary>The square root of a series of numbers with a positive value.</summary>
    public static Float128[] Sqrt(Float128[] s)
    {
        var y = new Float128[s.Length];
        y[0] = Float128.Sqrt(s[0]);
        for (var k = 1; k < s.Length; k++)
        {
            var sum = s[k];
            for (var i = 1; i < k; i++) sum -= y[i] * y[k - i];
            y[k] = sum / (y[0] * 2d);
        }

        return y;
    }

    /// <summary>The product with a series of numbers.</summary>
    public Float128[][] Scale(Float128[] s, Float128[][] x) => Gp(FromScalar(s), x);

    /// <summary>The inverse x̃/(x x̃) of a versor or a blade that is not null.</summary>
    public Float128[][] VersorInverse(Float128[][] x)
    {
        var reverse = Map(x, Float128Algebra.Reverse);

        return Scale(Reciprocal(Scalar(Gp(x, reverse))), reverse);
    }

    /// <summary>The inverse of a multivector, or null if it has none.</summary>
    public Float128[][]? Inverse(Float128[][] x)
    {
        var size = Algebra.Size;
        var product = new Float128Matrix(size, size);
        for (var j = 0; j < size; j++)
        {
            var blade = Algebra.Zero();
            blade[j] = Float128.One;
            var column = Algebra.Gp(x[0], blade);
            for (var i = 0; i < size; i++) product[i, j] = column[i];
        }

        Float128Matrix inverse;
        try
        {
            inverse = product.Inverse();
        }
        catch (Exception)
        {
            return null;
        }

        if (!inverse.IsFinite() || inverse.Norm * product.Norm > 1e9) return null;
        var y = new Float128[x.Length][];
        y[0] = Enumerable.Range(0, size).Select(i => inverse[i, 0]).ToArray();
        for (var k = 1; k < x.Length; k++)
        {
            var sum = Algebra.Zero();
            for (var i = 1; i <= k; i++) sum = Float128Algebra.Combine(1d, sum, 1d, Algebra.Gp(x[i], y[k - i]));
            y[k] = Float128Algebra.Scale(-1d, Algebra.Gp(y[0], sum));
        }

        return y;
    }

    /// <summary>The exponential, by scaling, a Taylor series and repeated squaring.</summary>
    public Float128[][] Exp(Float128[][] x)
    {
        var norm = x.Max(c => Math.Sqrt(c.Sum(a => a.ToDouble() * a.ToDouble())));
        var steps = Math.Max(0, (int)Math.Ceiling(Math.Log2(Math.Max(norm, 1e-300))) + 4);
        var scaled = Map(x, c => Float128Algebra.Scale(Math.ScaleB(1d, -steps), c));
        var result = x.Select((_, k) => k == 0 ? Algebra.Scalar(Float128.One) : Algebra.Zero()).ToArray();
        var term = result;
        for (var k = 1; k <= 26; k++)
        {
            term = Map(Gp(term, scaled), c => Float128Algebra.Scale(Float128.One / k, c));
            result = Combine(1d, result, 1d, term);
        }

        for (var i = 0; i < steps; i++) result = Gp(result, result);

        return result;
    }
}

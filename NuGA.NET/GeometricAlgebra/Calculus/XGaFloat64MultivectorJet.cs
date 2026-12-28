using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Calculus;

/// <summary>
/// A multivector with its derivatives, stored as the coefficients of a truncated series.
/// </summary>
/// <remarks>
/// The operations have the names of the operations of <see cref="XGaFloat64Multivector"/>. A function of this type returns
/// its value together with its exact derivatives. The products follow the product rule A∗∂(FG) = (A∗∂F)G + F(A∗∂G) and
/// keep the order of the factors. The class is not called a dual multivector, because <see cref="Dual"/> is the dual of
/// geometric algebra.
/// </remarks>
public sealed class XGaFloat64MultivectorJet
{
    private readonly XGaFloat64Multivector[] _c;

    /// <summary>Creates a jet from the coefficients of its series.</summary>
    /// <param name="truncation">The truncation.</param>
    /// <param name="coefficients">One multivector for each term of the truncation. The first one is the value.</param>
    public XGaFloat64MultivectorJet(JetTruncation truncation, params XGaFloat64Multivector[] coefficients)
        : this((XGaFloat64Multivector[])coefficients.Clone(), truncation)
    {
        if (coefficients.Length != truncation.Size)
            throw new ArgumentException($"Expected {truncation.Size} coefficients, got {coefficients.Length}.", nameof(coefficients));

        if (coefficients.Any(c => !c.HasSameMetric(coefficients[0])))
            throw new ArgumentException("The coefficients have different metrics.", nameof(coefficients));
    }

    private XGaFloat64MultivectorJet(XGaFloat64Multivector[] coefficients, JetTruncation truncation)
    {
        Truncation = truncation;
        _c = coefficients;
    }

    /// <summary>A multivector whose derivatives are zero.</summary>
    public static XGaFloat64MultivectorJet Constant(JetTruncation truncation, XGaFloat64Multivector value)
    {
        var c = new XGaFloat64Multivector[truncation.Size];
        Array.Fill(c, value.Processor.ScalarZero);
        c[0] = value;

        return new XGaFloat64MultivectorJet(c, truncation);
    }

    /// <summary>value + t·direction up to the given order in t.</summary>
    public static XGaFloat64MultivectorJet Variable(XGaFloat64Multivector value, XGaFloat64Multivector direction, int order = 1)
    {
        var jet = Constant(JetTruncation.Taylor(order), value);
        if (order > 0) jet._c[1] = direction;

        return jet;
    }

    /// <summary>value + Σ t_i·directions[i] to first order.</summary>
    public static XGaFloat64MultivectorJet FromDirections(XGaFloat64Multivector value, IEnumerable<XGaFloat64Multivector> directions)
    {
        XGaFloat64Multivector[] c = [value, .. directions];

        return new XGaFloat64MultivectorJet(c, JetTruncation.Directions(c.Length - 1));
    }

    /// <summary>A number as a multivector of grade 0.</summary>
    public static XGaFloat64MultivectorJet FromScalar(XGaFloat64Processor processor, Float64ScalarJet scalar)
        => new(scalar.Coefficients.Select(x => (XGaFloat64Multivector)processor.Scalar(x)).ToArray(), scalar.Truncation);

    /// <summary>The truncation of the series.</summary>
    public JetTruncation Truncation { get; }

    /// <summary>The coefficients of the series.</summary>
    public IReadOnlyList<XGaFloat64Multivector> Coefficients => _c;

    /// <summary>The multivector itself.</summary>
    public XGaFloat64Multivector Value => _c[0];

    /// <summary>The processor of the multivectors.</summary>
    public XGaFloat64Processor Processor => _c[0].Processor;

    /// <summary>Derivative number k: the k-th derivative of a Taylor jet, or the derivative along direction k.</summary>
    public XGaFloat64Multivector Derivative(int k = 1)
        => Truncation.Factors[k] == 1 ? _c[k] : _c[k].Times(Truncation.Factors[k]);

    /// <summary>The coefficient of the basis blade with the given indices.</summary>
    public Float64ScalarJet this[params int[] indices]
        => new(Truncation, Array.ConvertAll(_c, x => indices.Length == 0 ? x.Scalar() : x.Scalar(indices)));

    /// <summary>The scalar part.</summary>
    public Float64ScalarJet Scalar() => new(Truncation, Array.ConvertAll(_c, x => x.Scalar()));

    private XGaFloat64MultivectorJet Lift(XGaFloat64Multivector value) => Constant(Truncation, value);

    private XGaFloat64MultivectorJet Lift(double value) => Constant(Truncation, Processor.Scalar(value));

    private XGaFloat64MultivectorJet Lift(Float64ScalarJet value) => FromScalar(Processor, value);

    /// <summary>The same multivector in a product that begins with its truncation. It does not depend on the other variables.</summary>
    internal XGaFloat64MultivectorJet Embedded(JetTruncation truncation)
    {
        if (ReferenceEquals(Truncation, truncation)) return this;
        var stride = Truncation.StrideIn(truncation);
        if (stride == 0)
            throw new ArgumentException("The jets have different truncations.");

        var c = new XGaFloat64Multivector[truncation.Size];
        Array.Fill(c, Processor.ScalarZero);
        for (var i = 0; i < _c.Length; i++) c[i * stride] = _c[i];

        return new XGaFloat64MultivectorJet(c, truncation);
    }

    private static JetTruncation Align(ref XGaFloat64MultivectorJet a, ref XGaFloat64MultivectorJet b)
    {
        if (ReferenceEquals(a.Truncation, b.Truncation)) return a.Truncation;
        var t = JetTruncation.Common(a.Truncation, b.Truncation);
        (a, b) = (a.Embedded(t), b.Embedded(t));

        return t;
    }

    /// <summary>
    /// For each value the jet value + Σ t_k·terms[k] with the coefficients k of a truncation. If the values and terms carry
    /// derivatives, the results have a <see cref="JetTruncation.Product"/>, and <see cref="InnerDerivative"/> gives the new
    /// derivatives as jets.
    /// </summary>
    internal static XGaFloat64MultivectorJet[] Nested(
        JetTruncation outer, JetTruncation truncation, IReadOnlyList<XGaFloat64MultivectorJet> values,
        Func<int, IEnumerable<(int Index, XGaFloat64MultivectorJet Term)>> terms)
    {
        var t = JetTruncation.Product(outer, truncation);

        return values.Select((value, i) =>
        {
            var c = new XGaFloat64Multivector[t.Size];
            Array.Fill(c, value.Processor.ScalarZero);
            foreach (var (k, term) in terms(i).Prepend((0, value)))
            {
                var x = term.Embedded(outer);
                for (var j = 0; j < outer.Size; j++) c[j * truncation.Size + k] = x._c[j];
            }

            return new XGaFloat64MultivectorJet(c, t);
        }).ToArray();
    }

    /// <summary>
    /// Derivative k of the inner series of a <see cref="JetTruncation.Product"/>, as a series in the outer variables.
    /// </summary>
    public XGaFloat64MultivectorJet InnerDerivative(int k = 1)
    {
        var (outer, inner) = (Truncation.Outer, Truncation.Inner);
        if (outer is null || inner is null)
            throw new InvalidOperationException("The jet has no inner series.");

        var c = new XGaFloat64Multivector[outer.Size];
        var factor = inner.Factors[k];
        for (var i = 0; i < c.Length; i++)
            c[i] = factor == 1 ? _c[i * inner.Size + k] : _c[i * inner.Size + k].Times(factor);

        return new XGaFloat64MultivectorJet(c, outer);
    }

    /// <summary>
    /// The image under a fixed linear map. The map is applied to every coefficient, so the result is wrong for a function
    /// that is not linear.
    /// </summary>
    public XGaFloat64MultivectorJet MapLinear(Func<XGaFloat64Multivector, XGaFloat64Multivector> linear)
        => new(Array.ConvertAll(_c, x => linear(x)), Truncation);

    /// <summary>The part of one grade.</summary>
    public XGaFloat64MultivectorJet GetKVectorPart(int grade) => MapLinear(x => x.GetKVectorPart(grade));

    /// <summary>The part of the even grades.</summary>
    public XGaFloat64MultivectorJet GetEvenPart() => MapLinear(x => x.GetEvenPart());

    /// <summary>The part of the odd grades.</summary>
    public XGaFloat64MultivectorJet GetOddPart() => MapLinear(x => x.GetOddPart());

    /// <summary>The negative.</summary>
    public XGaFloat64MultivectorJet Negative() => MapLinear(x => x.Negative());

    /// <summary>The reverse.</summary>
    public XGaFloat64MultivectorJet Reverse() => MapLinear(x => x.Reverse());

    /// <summary>The grade involution.</summary>
    public XGaFloat64MultivectorJet GradeInvolution() => MapLinear(x => x.GradeInvolution());

    /// <summary>The Clifford conjugate.</summary>
    public XGaFloat64MultivectorJet CliffordConjugate() => MapLinear(x => x.CliffordConjugate());

    /// <summary>The dual in a space with the given number of dimensions.</summary>
    public XGaFloat64MultivectorJet Dual(int vSpaceDimensions) => MapLinear(x => x.Dual(vSpaceDimensions));

    /// <summary>The inverse of <see cref="Dual"/>.</summary>
    public XGaFloat64MultivectorJet UnDual(int vSpaceDimensions) => MapLinear(x => x.UnDual(vSpaceDimensions));

    /// <summary>The dual in the Euclidean metric.</summary>
    public XGaFloat64MultivectorJet EDual(int vSpaceDimensions) => MapLinear(x => x.EDual(vSpaceDimensions));

    /// <summary>The inverse of <see cref="EDual"/>.</summary>
    public XGaFloat64MultivectorJet EUnDual(int vSpaceDimensions) => MapLinear(x => x.EUnDual(vSpaceDimensions));

    /// <summary>Any product that is linear in both factors, by the product rule.</summary>
    public XGaFloat64MultivectorJet Bilinear(
        XGaFloat64MultivectorJet other,
        Func<XGaFloat64Multivector, XGaFloat64Multivector, XGaFloat64Multivector> product)
    {
        var a = this;
        var t = Align(ref a, ref other);
        var c = new XGaFloat64Multivector[t.Size];
        for (var k = 0; k < c.Length; k++)
        {
            XGaFloat64Multivector? sum = null;
            foreach (var (i, j) in t.Pairs[k])
            {
                if (a._c[i].IsZero || other._c[j].IsZero) continue;
                var term = product(a._c[i], other._c[j]);
                sum = sum is null ? term : sum.Add(term);
            }

            c[k] = sum ?? Processor.ScalarZero;
        }

        return new XGaFloat64MultivectorJet(c, t);
    }

    private Float64ScalarJet ScalarBilinear(XGaFloat64MultivectorJet other, Func<XGaFloat64Multivector, XGaFloat64Multivector, double> product)
    {
        var a = this;
        var t = Align(ref a, ref other);

        return new Float64ScalarJet(t, Array.ConvertAll(t.Pairs, pairs =>
            pairs.Sum(p => a._c[p.First].IsZero || other._c[p.Second].IsZero ? 0d : product(a._c[p.First], other._c[p.Second]))));
    }

    /// <summary>The geometric product.</summary>
    public XGaFloat64MultivectorJet Gp(XGaFloat64MultivectorJet other) => Bilinear(other, (a, b) => a.Gp(b));

    /// <summary>The geometric product.</summary>
    public XGaFloat64MultivectorJet Gp(XGaFloat64Multivector other) => Gp(Lift(other));

    /// <summary>The outer product.</summary>
    public XGaFloat64MultivectorJet Op(XGaFloat64MultivectorJet other) => Bilinear(other, (a, b) => a.Op(b));

    /// <summary>The outer product.</summary>
    public XGaFloat64MultivectorJet Op(XGaFloat64Multivector other) => Op(Lift(other));

    /// <summary>The left contraction.</summary>
    public XGaFloat64MultivectorJet Lcp(XGaFloat64MultivectorJet other) => Bilinear(other, (a, b) => a.Lcp(b));

    /// <summary>The left contraction.</summary>
    public XGaFloat64MultivectorJet Lcp(XGaFloat64Multivector other) => Lcp(Lift(other));

    /// <summary>The right contraction.</summary>
    public XGaFloat64MultivectorJet Rcp(XGaFloat64MultivectorJet other) => Bilinear(other, (a, b) => a.Rcp(b));

    /// <summary>The right contraction.</summary>
    public XGaFloat64MultivectorJet Rcp(XGaFloat64Multivector other) => Rcp(Lift(other));

    /// <summary>The fat dot product.</summary>
    public XGaFloat64MultivectorJet Fdp(XGaFloat64MultivectorJet other) => Bilinear(other, (a, b) => a.Fdp(b));

    /// <summary>The fat dot product.</summary>
    public XGaFloat64MultivectorJet Fdp(XGaFloat64Multivector other) => Fdp(Lift(other));

    /// <summary>The Hestenes inner product.</summary>
    public XGaFloat64MultivectorJet Hip(XGaFloat64MultivectorJet other) => Bilinear(other, (a, b) => a.Hip(b));

    /// <summary>The Hestenes inner product.</summary>
    public XGaFloat64MultivectorJet Hip(XGaFloat64Multivector other) => Hip(Lift(other));

    /// <summary>The commutator product.</summary>
    public XGaFloat64MultivectorJet Cp(XGaFloat64MultivectorJet other) => Bilinear(other, (a, b) => a.Cp(b));

    /// <summary>The commutator product.</summary>
    public XGaFloat64MultivectorJet Cp(XGaFloat64Multivector other) => Cp(Lift(other));

    /// <summary>The anti-commutator product.</summary>
    public XGaFloat64MultivectorJet Acp(XGaFloat64MultivectorJet other) => Bilinear(other, (a, b) => a.Acp(b));

    /// <summary>The anti-commutator product.</summary>
    public XGaFloat64MultivectorJet Acp(XGaFloat64Multivector other) => Acp(Lift(other));

    /// <summary>The scalar part of the geometric product.</summary>
    public Float64ScalarJet Sp(XGaFloat64MultivectorJet other) => ScalarBilinear(other, (a, b) => a.Sp(b));

    /// <summary>The scalar part of the geometric product.</summary>
    public Float64ScalarJet Sp(XGaFloat64Multivector other) => Sp(Lift(other));

    /// <summary>The geometric product in the Euclidean metric.</summary>
    public XGaFloat64MultivectorJet EGp(XGaFloat64MultivectorJet other) => Bilinear(other, (a, b) => a.EGp(b));

    /// <summary>The left contraction in the Euclidean metric.</summary>
    public XGaFloat64MultivectorJet ELcp(XGaFloat64MultivectorJet other) => Bilinear(other, (a, b) => a.ELcp(b));

    /// <summary>The right contraction in the Euclidean metric.</summary>
    public XGaFloat64MultivectorJet ERcp(XGaFloat64MultivectorJet other) => Bilinear(other, (a, b) => a.ERcp(b));

    /// <summary>The scalar part of the geometric product in the Euclidean metric.</summary>
    public Float64ScalarJet ESp(XGaFloat64MultivectorJet other) => ScalarBilinear(other, (a, b) => a.ESp(b));

    /// <summary>X ∗ X̃ in the metric.</summary>
    public Float64ScalarJet NormSquared() => Sp(Reverse());

    /// <summary>√|X ∗ X̃|. It has no derivative at a null multivector, where it throws <see cref="ArgumentException"/>.</summary>
    public Float64ScalarJet Norm() => NormSquared().Abs().Sqrt();

    /// <summary>The sum of the squared coefficients.</summary>
    public Float64ScalarJet ENormSquared() => ESp(Reverse());

    /// <summary>The Euclidean norm of the coefficients.</summary>
    public Float64ScalarJet ENorm() => ENormSquared().Sqrt();

    /// <summary>
    /// X̃ / (X ∗ X̃). This is the inverse only while X stays a versor or a blade. Use <see cref="Inverse"/> if the
    /// derivatives point out of the set of versors.
    /// </summary>
    public XGaFloat64MultivectorJet VersorInverse() => Reverse() / NormSquared();

    /// <summary>The inverse Y of any invertible multivector, with the derivatives from (XY)′ = 0.</summary>
    public XGaFloat64MultivectorJet Inverse()
    {
        var y = new XGaFloat64Multivector[_c.Length];
        y[0] = Value.InverseByMatrix();
        for (var k = 1; k < y.Length; k++)
        {
            XGaFloat64Multivector sum = Processor.ScalarZero;
            foreach (var (i, j) in Truncation.Pairs[k])
                if (i != 0 && !_c[i].IsZero)
                    sum = sum.Add(_c[i].Gp(y[j]));

            y[k] = y[0].Gp(sum).Negative();
        }

        return new XGaFloat64MultivectorJet(y, Truncation);
    }

    /// <summary>The power with a whole exponent. A negative exponent uses <see cref="Inverse"/>.</summary>
    public XGaFloat64MultivectorJet IntPower(int n)
    {
        var x = n >= 0 ? this : Inverse();
        var result = Lift(1);
        for (var m = Math.Abs((long)n); m > 0; m >>= 1)
        {
            if ((m & 1) != 0) result = result.Gp(x);
            if (m > 1) x = x.Gp(x);
        }

        return result;
    }

    /// <summary>
    /// The exponential for the geometric product. Its derivatives are right for arguments that do not commute with their
    /// derivatives.
    /// </summary>
    public XGaFloat64MultivectorJet Exp()
    {
        var scalar = Scalar();
        var x = this - scalar;
        var size = x.Value.EMagnitude();
        if (!double.IsFinite(size))
            throw new ArgumentException("The exponential needs finite coefficients.");

        var halvings = size > 0.5 ? Math.Max(0, (int)Math.Ceiling(Math.Log2(2 * size))) : 0;
        var r = (x * Math.ScaleB(1, -halvings)).PowerSeries(0, 1, n => 1d / n);
        for (var i = 0; i < halvings; i++) r = r.Gp(r);

        return r * scalar.Exp();
    }

    /// <summary>The sine by its power series.</summary>
    public XGaFloat64MultivectorJet Sin() => PowerSeries(1, 2, n => -1d / (2 * n * (2 * n + 1)));

    /// <summary>The cosine by its power series.</summary>
    public XGaFloat64MultivectorJet Cos() => PowerSeries(0, 2, n => -1d / ((2 * n - 1) * 2 * n));

    /// <summary>The hyperbolic sine by its power series.</summary>
    public XGaFloat64MultivectorJet Sinh() => PowerSeries(1, 2, n => 1d / (2 * n * (2 * n + 1)));

    /// <summary>The hyperbolic cosine by its power series.</summary>
    public XGaFloat64MultivectorJet Cosh() => PowerSeries(0, 2, n => 1d / ((2 * n - 1) * 2 * n));

    private XGaFloat64MultivectorJet PowerSeries(int first, int step, Func<int, double> ratio)
    {
        var factor = step == 1 ? this : Gp(this);
        var power = first == 0 ? Lift(1) : this;
        var total = power;
        var c = 1d;
        for (var n = 1; n <= 300; n++)
        {
            c *= ratio(n);
            power = factor.Gp(power);
            var term = power * c;
            total += term;
            if (term._c.Zip(total._c).All(p => p.First.EMagnitude() <= 1e-19 * p.Second.EMagnitude())) return total;
        }

        throw new ArithmeticException("The power series did not converge.");
    }

    private static XGaFloat64MultivectorJet Combine(XGaFloat64MultivectorJet a, XGaFloat64MultivectorJet b, bool subtract)
    {
        var t = Align(ref a, ref b);

        return new XGaFloat64MultivectorJet(a._c.Zip(b._c, (x, y) => subtract ? x.Subtract(y) : x.Add(y)).ToArray(), t);
    }

    /// <summary>The negative.</summary>
    public static XGaFloat64MultivectorJet operator -(XGaFloat64MultivectorJet a) => a.Negative();

    /// <summary>The sum.</summary>
    public static XGaFloat64MultivectorJet operator +(XGaFloat64MultivectorJet a, XGaFloat64MultivectorJet b) => Combine(a, b, false);

    /// <summary>The sum.</summary>
    public static XGaFloat64MultivectorJet operator +(XGaFloat64MultivectorJet a, XGaFloat64Multivector b) => a + a.Lift(b);

    /// <summary>The sum.</summary>
    public static XGaFloat64MultivectorJet operator +(XGaFloat64Multivector a, XGaFloat64MultivectorJet b) => b.Lift(a) + b;

    /// <summary>The sum.</summary>
    public static XGaFloat64MultivectorJet operator +(XGaFloat64MultivectorJet a, Float64ScalarJet b) => a + a.Lift(b);

    /// <summary>The sum.</summary>
    public static XGaFloat64MultivectorJet operator +(XGaFloat64MultivectorJet a, double b) => a + a.Lift(b);

    /// <summary>The sum.</summary>
    public static XGaFloat64MultivectorJet operator +(double a, XGaFloat64MultivectorJet b) => b + a;

    /// <summary>The difference.</summary>
    public static XGaFloat64MultivectorJet operator -(XGaFloat64MultivectorJet a, XGaFloat64MultivectorJet b) => Combine(a, b, true);

    /// <summary>The difference.</summary>
    public static XGaFloat64MultivectorJet operator -(XGaFloat64MultivectorJet a, XGaFloat64Multivector b) => a - a.Lift(b);

    /// <summary>The difference.</summary>
    public static XGaFloat64MultivectorJet operator -(XGaFloat64Multivector a, XGaFloat64MultivectorJet b) => b.Lift(a) - b;

    /// <summary>The difference.</summary>
    public static XGaFloat64MultivectorJet operator -(XGaFloat64MultivectorJet a, Float64ScalarJet b) => a - a.Lift(b);

    /// <summary>The difference.</summary>
    public static XGaFloat64MultivectorJet operator -(XGaFloat64MultivectorJet a, double b) => a - a.Lift(b);

    /// <summary>The difference.</summary>
    public static XGaFloat64MultivectorJet operator -(double a, XGaFloat64MultivectorJet b) => b.Lift(a) - b;

    /// <summary>The product with a number.</summary>
    public static XGaFloat64MultivectorJet operator *(XGaFloat64MultivectorJet a, double b) => a.MapLinear(x => x.Times(b));

    /// <summary>The product with a number.</summary>
    public static XGaFloat64MultivectorJet operator *(double a, XGaFloat64MultivectorJet b) => b * a;

    /// <summary>The product with a number.</summary>
    public static XGaFloat64MultivectorJet operator *(XGaFloat64MultivectorJet a, Float64ScalarJet b) => a.Gp(a.Lift(b));

    /// <summary>The product with a number.</summary>
    public static XGaFloat64MultivectorJet operator *(Float64ScalarJet a, XGaFloat64MultivectorJet b) => b * a;

    /// <summary>The product of a constant multivector with a number that has derivatives.</summary>
    public static XGaFloat64MultivectorJet FromScalar(XGaFloat64Multivector factor, Float64ScalarJet scalar)
        => new(scalar.Coefficients.Select(factor.Times).ToArray(), scalar.Truncation);

    /// <summary>The quotient by a number.</summary>
    public static XGaFloat64MultivectorJet operator /(XGaFloat64MultivectorJet a, double b) => a.MapLinear(x => x.Divide(b));

    /// <summary>The quotient by a number.</summary>
    public static XGaFloat64MultivectorJet operator /(XGaFloat64MultivectorJet a, Float64ScalarJet b) => a * (1 / b);

    /// <inheritdoc />
    public override string ToString() => $"({string.Join("; ", _c.Select(x => x.ToString()))})";
}

using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Calculus;

using Jet = XGaFloat64MultivectorJet;
using JetFunction = Func<XGaFloat64MultivectorJet, XGaFloat64MultivectorJet>;
using ScalarJetFunction = Func<XGaFloat64MultivectorJet, Float64ScalarJet>;

/// <content>The derivatives at points that carry derivatives already.</content>
public static partial class XGaFloat64Calculus
{
    /// <summary>The truncation of the derivative that this thread computes now.</summary>
    [ThreadStatic]
    private static JetTruncation? _active;

    /// <summary>The result of a function whose arguments carry derivatives in the variables of one operator.</summary>
    /// <remarks>
    /// The function may contain the variable of an outer derivative. Its derivatives must not mix with the new ones, so the
    /// new series always goes inside the series of the outer derivative.
    /// </remarks>
    internal readonly struct Evaluation
    {
        private readonly Jet _result;
        private readonly JetTruncation _truncation;

        /// <summary>The evaluation at points without derivatives.</summary>
        internal Evaluation(
            Func<IReadOnlyList<Jet>, Jet> f, JetTruncation inner, IReadOnlyList<XGaFloat64Multivector> x,
            Func<int, IEnumerable<(int Index, XGaFloat64Multivector Term)>> terms)
        {
            if (_active is { } outer)
            {
                (_result, _truncation) = Evaluate(f, Jet.Nested(outer, inner, x.Select(v => Jet.Constant(outer, v)).ToArray(),
                    i => terms(i).Select(t => (t.Index, Jet.Constant(outer, t.Term)))));

                return;
            }

            (_result, _truncation) = Evaluate(f, x.Select((v, i) =>
            {
                var c = new XGaFloat64Multivector[inner.Size];
                Array.Fill(c, v.Processor.ScalarZero);
                foreach (var (k, term) in terms(i)) c[k] = term;
                c[0] = v;

                return new Jet(inner, c);
            }).ToArray());
        }

        /// <summary>The evaluation at points with derivatives.</summary>
        internal Evaluation(
            Func<IReadOnlyList<Jet>, Jet> f, JetTruncation inner, IReadOnlyList<Jet> x, Func<int, IEnumerable<(int Index, Jet Term)>> terms)
        {
            var outer = x.Select(v => v.Truncation)
                .Concat(Enumerable.Range(0, x.Count).SelectMany(i => terms(i).Select(t => t.Term.Truncation)))
                .Aggregate(_active ?? x[0].Truncation, JetTruncation.Common);

            (_result, _truncation) = Evaluate(f, Jet.Nested(outer, inner, x, terms));
        }

        private static (Jet, JetTruncation) Evaluate(Func<IReadOnlyList<Jet>, Jet> f, Jet[] jets)
        {
            var outer = _active;
            _active = jets[0].Truncation;
            try
            {
                return (f(jets), jets[0].Truncation);
            }
            finally
            {
                _active = outer;
            }
        }

        /// <summary>Derivative k with its derivatives by the outer variables.</summary>
        internal Jet InnerDerivative(int k)
        {
            if (ReferenceEquals(_result.Truncation, _truncation)) return _result.InnerDerivative(k);

            // The result depends on the outer variables only.
            return k == 0 ? _result : Jet.Constant(_truncation.Outer!, _result.Processor.ScalarZero);
        }

        /// <summary>Derivative k.</summary>
        internal XGaFloat64Multivector Derivative(int k)
        {
            if (_truncation.Outer is null) return _result.Derivative(k);
            var d = InnerDerivative(k);
            if (d.Coefficients.Skip(1).Any(c => !c.IsZero))
                throw new InvalidOperationException(
                    "The function contains the variable of an outer derivative. Give the point as XGaFloat64MultivectorJet, for " +
                    "example XGaFloat64MultivectorJet.Constant(y.Truncation, x), so that the result keeps the outer derivatives.");

            return d.Value;
        }
    }

    private static Evaluation Along(JetFunction f, XGaFloat64Multivector x, XGaFloat64Multivector a, int order)
        => new(y => f(y[0]), JetTruncation.Taylor(order), [x], _ => order == 0 ? [] : [(1, a)]);

    private static Evaluation Along(JetFunction f, Jet x, Jet a, int order)
        => new(y => f(y[0]), JetTruncation.Taylor(order), [x], _ => order == 0 ? [] : [(1, a)]);

    private static Jet SumOverBasis(
        JetFunction f, Jet x, int n, IEnumerable<int>? grades, DerivativePairing pairing, Func<XGaFloat64Multivector, Jet, Jet> term)
    {
        var basis = BasisAndReciprocals(BasisVectors(x.Processor, n), grades, pairing);
        var result = new Evaluation(y => f(y[0]), JetTruncation.Directions(basis.Count), [x],
            _ => basis.Select((b, i) => (i + 1, Jet.Constant(x.Truncation, b.Blade))));

        return basis.Select((b, i) => term(b.Reciprocal, result.InnerDerivative(i + 1))).Aggregate((a, b) => a + b);
    }

    /// <summary>A ∗ ∂F(X) at a point with derivatives.</summary>
    public static Jet Differential(JetFunction f, Jet x, Jet a) => Along(f, x, a, 1).InnerDerivative(1);

    /// <summary>A ∗ ∂φ(X) at a point with derivatives, for a function with real values.</summary>
    public static Float64ScalarJet Differential(ScalarJetFunction f, Jet x, Jet a) => Differential(Lift(f), x, a).Scalar();

    /// <summary>(A ∗ ∂)^order F(X) at a point with derivatives.</summary>
    public static Jet HigherDifferential(JetFunction f, Jet x, Jet a, int order) => Along(f, x, a, order).InnerDerivative(order);

    /// <summary>(A ∗ ∂)^order φ(X) at a point with derivatives, for a function with real values.</summary>
    public static Float64ScalarJet HigherDifferential(ScalarJetFunction f, Jet x, Jet a, int order)
        => HigherDifferential(Lift(f), x, a, order).Scalar();

    /// <summary>A₁∗∂ A₂∗∂ … F(X) at a point with derivatives.</summary>
    public static Jet MixedDifferential(JetFunction f, Jet x, params Jet[] directions)
    {
        var truncation = JetTruncation.Multilinear(directions.Length);

        return new Evaluation(y => f(y[0]), truncation, [x], _ => directions.Select((d, i) => (1 << i, d)))
            .InnerDerivative(truncation.Size - 1);
    }

    /// <summary>The multivector derivative ∂F(X) at a point with derivatives.</summary>
    /// <param name="f">The function.</param>
    /// <param name="x">The point X.</param>
    /// <param name="n">The number of dimensions of the space of the variable.</param>
    /// <param name="grades">The grades of the variable, or null for all grades.</param>
    /// <param name="side">The side of the reciprocal blades.</param>
    /// <param name="pairing">The metric of the reciprocal vectors.</param>
    public static Jet Derivative(
        JetFunction f, Jet x, int n, IEnumerable<int>? grades = null, DerivativeSide side = DerivativeSide.Left,
        DerivativePairing pairing = DerivativePairing.Metric)
        => SumOverBasis(f, x, n, grades, pairing, (up, d) => side == DerivativeSide.Left ? up.Gp(d) : d.Gp(up));

    /// <summary>∂φ(x) at a point with derivatives, for a function with real values.</summary>
    public static Jet Gradient(ScalarJetFunction f, Jet x, int n, DerivativePairing pairing = DerivativePairing.Metric)
        => VectorDerivative(Lift(f), x, n, pairing);

    /// <summary>∂F(x) at a point with derivatives.</summary>
    public static Jet VectorDerivative(JetFunction f, Jet x, int n, DerivativePairing pairing = DerivativePairing.Metric)
        => SumOverBasis(f, x, n, [1], pairing, (up, d) => up.Gp(d));

    /// <summary>∂·F(x) at a point with derivatives.</summary>
    public static Jet Divergence(JetFunction f, Jet x, int n, DerivativePairing pairing = DerivativePairing.Metric)
        => SumOverBasis(f, x, n, [1], pairing, (up, d) => up.Lcp(d));

    /// <summary>∂∧F(x) at a point with derivatives.</summary>
    public static Jet Curl(JetFunction f, Jet x, int n, DerivativePairing pairing = DerivativePairing.Metric)
        => SumOverBasis(f, x, n, [1], pairing, (up, d) => up.Op(d));

    /// <summary>∂²F(x) at a point with derivatives.</summary>
    public static Jet Laplacian(JetFunction f, Jet x, int n, DerivativePairing pairing = DerivativePairing.Metric)
        => BasisAndReciprocals(BasisVectors(x.Processor, n), [1], pairing).Select(b =>
        {
            var e = Jet.Constant(x.Truncation, b.Blade);

            // The basis vectors are orthogonal, so the reciprocal vector is e/e².
            return HigherDifferential(f, x, e, 2) * b.Reciprocal.ESp(b.Blade);
        }).Aggregate((a, b) => a + b);

    /// <summary>∂²φ(x) at a point with derivatives, for a function with real values.</summary>
    public static Float64ScalarJet Laplacian(ScalarJetFunction f, Jet x, int n, DerivativePairing pairing = DerivativePairing.Metric)
        => Laplacian(Lift(f), x, n, pairing).Scalar();
}

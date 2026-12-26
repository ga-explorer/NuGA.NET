using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.IndexSets;
using Xunit;
using static NuGA.NET.GeometricAlgebra.Calculus.XGaFloat64Calculus;

namespace NuGA.NET.Tests.Calculus;

using Jet = XGaFloat64MultivectorJet;
using Mv = XGaFloat64Multivector;

/// <summary>
/// Checks the derivatives of functions of multivectors with the identities of Hestenes and Sobczyk (chapter 2) and Hitzer.
/// </summary>
public class MultivectorCalculusTests
{
    private const int N = 4;

    public static TheoryData<int, int> Metrics => new() { { 0, 0 }, { 1, 0 }, { 2, 0 }, { 0, 1 }, { 1, 1 } };

    public static TheoryData<int, int> RegularMetrics => new() { { 0, 0 }, { 1, 0 }, { 2, 0 } };

    private readonly Random _random = new(7);

    private Mv Multivector(XGaFloat64Processor ga, params int[] grades)
    {
        var composer = ga.CreateMultivectorComposer();
        for (var id = 0; id < 1 << N; id++)
        {
            var blade = (IndexSet)id;
            if (grades.Length == 0 || grades.Contains(blade.Count)) composer.SetTerm(blade, 2 * _random.NextDouble() - 1);
        }

        return composer.GetMultivector();
    }

    private XGaFloat64Vector Vector(XGaFloat64Processor ga) => Multivector(ga, 1).GetVectorPart();

    private static void Near(Mv expected, Mv actual, double tolerance = 1e-12)
        => Assert.True((expected - actual).EMagnitude() <= tolerance * Math.Max(1, expected.EMagnitude()),
            $"error {(expected - actual).EMagnitude():E2}\n{expected}\n{actual}");

    private static void Near(double expected, double actual, double tolerance = 1e-12)
        => Assert.True(Math.Abs(expected - actual) <= tolerance * Math.Max(1, Math.Abs(expected)), $"{expected} and {actual}");

    [Theory, MemberData(nameof(Metrics))]
    public void DifferentialsOfPolynomials(int q, int r)
    {
        var ga = XGaFloat64Processor.Create(q, r);
        var (x, a, b, c) = (Multivector(ga), Multivector(ga), Multivector(ga), Multivector(ga));

        Near(a.Gp(x).Gp(x) + x.Gp(a).Gp(x) + x.Gp(x).Gp(a), Differential(y => y.IntPower(3), x, a));
        Near(a.Op(b).Lcp(x) + x.Op(b).Lcp(a), Differential(y => y.Op(b).Lcp(y), x, a));
        Near(a.Rcp(c) - c.Gp(a.Reverse()), Differential(y => y.Rcp(c) - c.Gp(y.Reverse()), x, a));
        Near(a.Sp(c) + 2 * x.Sp(a), Differential(y => y.Sp(c) + y.Sp(y), x, a));

        // Second derivatives commute, and the second derivative along one direction is a special case.
        Near(MixedDifferential(y => y.IntPower(4), x, a, b), MixedDifferential(y => y.IntPower(4), x, b, a));
        Near(HigherDifferential(y => y.IntPower(4), x, a, 2), MixedDifferential(y => y.IntPower(4), x, a, a));

        // The chain rule.
        Mv G(Mv y) => y.Gp(b).Gp(y);
        var chain = Differential(z => z.IntPower(2), G(x), Differential(y => y.Gp(b).Gp(y), x, a));
        Near(chain, Differential(y => y.Gp(b).Gp(y).IntPower(2), x, a));
    }

    [Theory, MemberData(nameof(Metrics))]
    public void InversesAndExponentials(int q, int r)
    {
        var ga = XGaFloat64Processor.Create(q, r);
        var x = Multivector(ga).Times(0.1).Add(ga.Scalar(1.5));
        var a = Multivector(ga);
        var inverse = x.InverseByMatrix();
        Near(-inverse.Gp(a).Gp(inverse), Differential(y => y.Inverse(), x, a), 1e-11);
        Near(2 * inverse.Gp(a).Gp(inverse).Gp(a).Gp(inverse), HigherDifferential(y => y.Inverse(), x, a, 2), 1e-11);

        // exp(X)' = ∫ exp(sX) A exp((1-s)X) ds by the Gauss rule with 8 points.
        double[] nodes = [0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363];
        double[] weights = [0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763];
        Mv integral = ga.ScalarZero;
        for (var i = 0; i < 8; i++)
        {
            var s = 0.5 * (1 + (i % 2 == 0 ? 1 : -1) * nodes[i / 2]);
            integral += 0.5 * weights[i / 2] * x.Times(s).ExpByTaylor().Gp(a).Gp(x.Times(1 - s).ExpByTaylor());
        }

        Near(integral, Differential(y => y.Exp(), x, a), 1e-11);

        // sin² + cos² = 1 and cosh + sinh = exp hold for the derivatives as well.
        Near(ga.ScalarZero, Differential(y => y.Sin().IntPower(2) + y.Cos().IntPower(2), x, a), 1e-11);
        Near(Differential(y => y.Exp(), x, a), Differential(y => y.Sinh() + y.Cosh(), x, a), 1e-11);
    }

    [Theory, MemberData(nameof(RegularMetrics))]
    public void VectorDerivatives(int q, int r)
    {
        var ga = XGaFloat64Processor.Create(q, r);
        var (x, a) = (Vector(ga), Vector(ga));
        Mv mx = x, ma = a;
        var square = mx.Sp(mx);

        Near(ga.Scalar(N), VectorDerivative(y => y, x, N));
        Near(2 * mx, Gradient(y => y.Sp(y), x, N));
        Near(ma, Gradient(y => y.Sp(ma), x, N));
        Near(ga.ScalarZero, Curl(y => y, x, N));
        Near((2 - N) * ma, VectorDerivative(y => ma.Gp(y), x, N)); // ∂(ax) = 2a - na
        Near(mx.Times(1 / Math.Sqrt(Math.Abs(square)) * Math.Sign(square)), Gradient(y => y.Norm(), x, N));
        Near(ga.ScalarZero, Curl(y => Lift(y, y.Sp(y).Sin()), x, N)); // the curl of a gradient field is zero
        Near(2d * N, Laplacian(y => y.Sp(y), x, N));
        for (var k = 0; k <= N; k++)
        {
            // Hitzer: ∂(x ⌋ A) = kA and ∂(x ∧ A) = (n - k)A for a k-vector A.
            var c = Multivector(ga, k);
            Near(k * c, VectorDerivative(y => y.Lcp(c), x, N));
            Near((N - k) * c, VectorDerivative(y => y.Op(c), x, N));
        }
    }

    private static Jet Lift(Jet x, NuGA.NET.Scalars.Float64ScalarJet phi) => x * phi;

    [Theory, MemberData(nameof(RegularMetrics))]
    public void MultivectorDerivatives(int q, int r)
    {
        var ga = XGaFloat64Processor.Create(q, r);
        var (x, a) = (Multivector(ga), Multivector(ga));

        Near(ga.Scalar(1 << N), Derivative(y => y, x, N));
        Near(a, Derivative(y => y.Sp(a), x, N));
        Near(a.Reverse(), Derivative(y => y.Reverse().Sp(a), x, N));
        Near(2 * x.Reverse(), Derivative(y => y.NormSquared(), x, N));
        double[] binomials = [1, 4, 6, 4, 1];
        for (var k = 0; k <= N; k++)
        {
            Near(ga.Scalar(binomials[k]), Derivative(y => y.GetKVectorPart(k), x, N));
            Near(a.GetKVectorPart(k), Derivative(y => y.Sp(a), x, N, [k]));
        }

        // The adjoint: B ∗ F(A) = F̄(B) ∗ A.
        var b = Multivector(ga);
        Jet F(Jet y) => y.Gp(a).Gp(y);
        var direction = Multivector(ga);
        Near(b.Sp(Differential(F, x, direction)), Adjoint(F, x, b, N).Sp(direction));

        // The reverse swaps the sides.
        Near(Derivative(y => F(y.Reverse()).Reverse(), x.Reverse(), N).Reverse(), Derivative(F, x, N, null, DerivativeSide.Right));

        // A variable in a plane has the derivative ∂X = 2².
        Near(ga.Scalar(4), Derivative(y => y, ga.ScalarOne, [Vector(ga), Vector(ga)]), 1e-10);

        // The simplicial derivative of a linear function of a bivector is its derivative by the bivector.
        var (u, v) = (Vector(ga), Vector(ga));
        Near(Derivative(y => y.Gp(a), u.Op(v), N, [2]),
            SimplicialDerivative(y => y[0].Op(y[1]).Gp(a), [u, v], N));
    }

    [Theory, MemberData(nameof(Metrics))]
    public void JacobiansWorkInEveryMetric(int q, int r)
    {
        var ga = XGaFloat64Processor.Create(q, r);
        var (x, a, b) = (Multivector(ga), Multivector(ga), Multivector(ga));
        var jacobian = Jacobian(y => y.Gp(a).Gp(y), x, N);
        var d = Differential(y => y.Gp(a).Gp(y), x, b);
        for (var i = 0; i < jacobian.OutputBlades.Count; i++)
        {
            var sum = jacobian.InputBlades.Select((blade, j) => jacobian.Matrix[i, j] * b.GetBasisBladeScalar(blade)).Sum();
            Near(d.GetBasisBladeScalar(jacobian.OutputBlades[i]), sum);
        }

        if (r == 0) return;
        Assert.Throws<InvalidOperationException>(() => Derivative(y => y, x, N));
        Assert.Throws<InvalidOperationException>(() => Laplacian(y => y, Vector(ga), N));
        // The Euclidean pairing gives a derivative by every component.
        Near(ga.ScalarZero, Curl(y => y, Vector(ga), N, DerivativePairing.Euclidean));
        Near(a, Derivative(y => y.ESp(Jet.Constant(y.Truncation, a)), x, N, null, DerivativeSide.Left, DerivativePairing.Euclidean));
    }

    [Theory, MemberData(nameof(Metrics))]
    public void MapsWithDerivatives(int q, int r)
    {
        var ga = XGaFloat64Processor.Create(q, r);
        var (b, db, x, dx) = (Multivector(ga, 2).Times(0.4), Multivector(ga, 2), Multivector(ga), Multivector(ga));

        // V = exp(B): the derivative of V X V⁻¹ by hand.
        var d = Differential(y => VersorMap(y[0].Exp(), y[1]), [b, x], [db, dx]);
        var v = b.ExpByTaylor();
        var dv = Differential(y => y.Exp(), b, db);
        var w = v.Reverse();
        Near(dv.Gp(x).Gp(w) + v.Gp(dx).Gp(w) + v.Gp(x).Gp(dv.Reverse()), d, 1e-11);

        // An odd versor: V X̂ V⁻¹ for a vector V is a reflection.
        if (r == 0)
        {
            var (n, dn) = ((Mv)Vector(ga), (Mv)Vector(ga));
            var reflected = Differential(y => VersorMap(y, Jet.Constant(y.Truncation, x)), n, dn);
            var step = 1e-6;
            Mv Reflect(Mv m) => m.Gp(x.GradeInvolution()).Gp(m).Divide(m.Sp(m));
            Near((Reflect(n + dn.Times(step)) - Reflect(n - dn.Times(step))).Divide(2 * step), reflected, 1e-6);
        }

        // An outermorphism with images that change: the derivative of a determinant.
        var images = Enumerable.Range(0, N).Select(_ => (Mv)Vector(ga)).ToArray();
        var rates = Enumerable.Range(0, N).Select(_ => (Mv)Vector(ga)).ToArray();
        var pseudoscalar = Enumerable.Range(0, N).Aggregate((Mv)ga.ScalarOne, (p, i) => p.Op(ga.VectorTerm(i)));
        var volume = Differential(y => OutermorphismMap(y, Jet.Constant(y[0].Truncation, pseudoscalar)), images, rates);
        Mv expected = ga.ScalarZero;
        for (var i = 0; i < N; i++)
            expected += images.Select((m, j) => i == j ? rates[j] : m).Aggregate((Mv)ga.ScalarOne, (p, m) => p.Op(m));
        Near(expected, volume);
    }

    [Fact]
    public void Errors()
    {
        var ga = XGaFloat64Processor.Euclidean;
        Mv x = ga.Vector(1, 2, 3);
        Assert.Throws<ArgumentException>(() => Differential(y => y + Jet.Variable(x, x, 2), x, x));
        Assert.Throws<ArgumentException>(() => Differential(y => y.Norm(), ga.VectorZero, x));
        Assert.Throws<ArgumentException>(() => new Jet(NuGA.NET.Scalars.JetTruncation.Taylor(1), x));
        Assert.Throws<ArgumentException>(() => new Jet(NuGA.NET.Scalars.JetTruncation.Taylor(1), x, XGaFloat64Processor.Conformal.VectorTerm(0)));
        Assert.Throws<ArgumentOutOfRangeException>(() => Derivative(y => y, x, 3, [4]));
    }
}

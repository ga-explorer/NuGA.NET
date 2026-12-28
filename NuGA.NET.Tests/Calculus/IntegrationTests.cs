using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Calculus.Integration;
using NuGA.NET.GeometricAlgebra.Forms;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.QuadraticSpaces.Forms;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.Scalars;
using MathNet.Numerics.LinearAlgebra.Double;
using Xunit;
using static System.Math;

namespace NuGA.NET.Tests.Calculus;

using Alternating = XGaFloat64AlternatingForm;
using Calc = XGaFloat64Calculus;
using Domain = XGaFloat64IntegrationDomain;
using Form = XGaFloat64DifferentialForm;
using Jet = XGaFloat64MultivectorJet;
using Mv = XGaFloat64Multivector;

/// <summary>Derivatives of derivatives, integrals, and alternating and differential forms.</summary>
public class IntegrationTests
{
    private const int N = 3;

    private static readonly XGaFloat64Processor Ga = XGaFloat64Processor.Euclidean;

    private static readonly XGaFloat64Processor Mixed = XGaFloat64Processor.Create(1, 0);

    private static readonly XGaFloat64Processor Degenerate = XGaFloat64Processor.Create(0, 1);

    private static readonly XGaFloat64Vector[] E = [Ga.VectorTerm(0), Ga.VectorTerm(1), Ga.VectorTerm(2)];

    private readonly Random _random = new(5);

    public static TheoryData<int> Metrics => [0, 1, 2];

    private static XGaFloat64Processor Algebra(int metric) => metric switch { 0 => Ga, 1 => Mixed, _ => Degenerate };

    private double Draw() => MathNet.Numerics.Distributions.Normal.Sample(_random, 0, 1);

    private XGaFloat64Vector DrawVector(XGaFloat64Processor ga, int n = N) => ga.Vector(Enumerable.Range(0, n).Select(_ => Draw()).ToArray());

    private XGaFloat64KVector DrawKVector(XGaFloat64Processor ga, int grade)
        => DrawMultivector(ga).GetKVectorPart(grade);

    private Mv DrawMultivector(XGaFloat64Processor ga)
        => Enumerable.Range(0, 1 << N).Select(mask => Enumerable.Range(0, N).Where(i => (mask >> i & 1) != 0)
            .Aggregate((Mv)ga.Scalar(Draw()), (b, i) => b.Op((Mv)ga.VectorTerm(i)))).Aggregate((a, b) => a.Add(b));

    private static void Near(Mv expected, Mv actual, double tolerance = 1e-11)
        => Assert.True((expected - actual).EMagnitude() <= tolerance * (1 + expected.EMagnitude()),
            $"error {(expected - actual).EMagnitude():E2}\n{expected}\n{actual}");

    private static void Near(double expected, double actual, double tolerance = 1e-11)
        => Assert.True(Abs(expected - actual) <= tolerance * (1 + Abs(expected)), $"{expected} and {actual}");

    private static Domain Sphere(double radius, XGaFloat64Vector center) => Domain.FromParametrization(Ga, N, u =>
        (Jet.FromScalar(E[0], u[0].Sin() * u[1].Cos()) + Jet.FromScalar(E[1], u[0].Sin() * u[1].Sin()) + Jet.FromScalar(E[2], u[0].Cos()))
        * radius + center, [(0, PI), (0, 2 * PI)], [false, true]);

    private Func<IReadOnlyList<Float64ScalarJet>, Jet> DrawMap(XGaFloat64Processor ga, int m)
    {
        var c = Enumerable.Range(0, m + 1).Select(_ => DrawVector(ga)).ToArray();

        return u => u.Select((t, i) => Jet.FromScalar(c[i], t + 0.3 * (t * u[(i + 1) % m]).Sin())).Aggregate((a, b) => a + b) + c[m];
    }

    private Form DrawForm(XGaFloat64Processor ga, int k)
    {
        var a = Enumerable.Range(0, 3).Select(_ => DrawKVector(ga, k)).ToArray();
        var v = Enumerable.Range(0, 2).Select(_ => Enumerable.Range(0, N).Select(_ => Draw()).ToArray()).ToArray();

        return new Form(ga, N, k, x =>
        {
            Float64ScalarJet Along(double[] w) => w[0] * x[0] + w[1] * x[1] + w[2] * x[2];
            var (s, t) = (Along(v[0]), Along(v[1]));

            return Jet.FromScalar(a[0], s * s) + Jet.FromScalar(a[1], t.Sin()) + a[2];
        });
    }

    [Theory]
    [InlineData(0)]
    [InlineData(1)]
    public void DerivativesOfDerivatives(int metric)
    {
        var ga = Algebra(metric);
        var (a, b, x) = (DrawMultivector(ga), DrawMultivector(ga), DrawVector(ga));
        Jet F(Jet y) => a.Gp(y).Gp(b).Gp(y).Gp(y) + b.Times(y.Gp(y).Scalar().Sin());
        Float64ScalarJet Phi(Jet y) => y.Gp(y).Scalar().Pow(2);
        Near(ga.ScalarZero, Calc.Curl(y => Calc.Curl(F, y, N), x, N), 1e-10);
        Near(ga.ScalarZero, Calc.Divergence(y => Calc.Divergence(F, y, N), x, N), 1e-10);
        Near(Calc.Laplacian(F, x, N), Calc.VectorDerivative(y => Calc.VectorDerivative(F, y, N), x, N), 1e-10);
        Near(Calc.MixedDifferential(F, x, a, b), Calc.Differential(y => Calc.Differential(F, y, Jet.Constant(y.Truncation, a)), x, b), 1e-10);
        Near(Calc.HigherDifferential(F, x, a, 3), Calc.Differential(y => Calc.HigherDifferential(F, y, Jet.Constant(y.Truncation, a), 2), x, a), 1e-10);
        Near(Calc.Laplacian(Phi, x, N), Calc.Divergence(y => Calc.Gradient(Phi, y, N), x, N).Scalar(), 1e-10);
        Near(Calc.Laplacian(y => Calc.Laplacian(F, y, N), x, N),
            Calc.VectorDerivative(y => Calc.VectorDerivative(z => Calc.Laplacian(F, z, N), y, N), x, N), 1e-9);
    }

    [Fact]
    public void TheVariablesOfNestedDerivativesDoNotMix()
    {
        var (a, b, x) = (DrawMultivector(Mixed), DrawMultivector(Mixed), DrawVector(Mixed));
        // d/dy of the derivative along b of z ↦ y z y, at the fixed point a
        Near(a.Gp(b).Gp(x) + ((Mv)x).Gp(b).Gp(a), Calc.Differential(
            y => Calc.Differential(z => y.Gp(z).Gp(y), Jet.Constant(y.Truncation, a), Jet.Constant(y.Truncation, b)), x, a), 1e-10);
        Near(a.Gp(x) + ((Mv)x).Gp(a), Calc.Differential(y => Calc.Differential(z => z.Gp(z), Jet.Constant(y.Truncation, x), y), x, a));
        // The point is not a jet, so the derivative by y would be lost.
        Assert.Throws<InvalidOperationException>(() => Calc.Differential(y => y + Calc.Differential(z => y.Gp(z).Gp(y), a, b), x, a));
        // Without y in the inner function there is nothing to lose, and an exception leaves no trace.
        Near(a, Calc.Differential(y => y + Calc.Differential(z => z.Gp(z), a, b), x, a));
        Assert.Throws<DivideByZeroException>(() => Calc.Differential(Jet (_) => throw new DivideByZeroException(), x, a));
        Near(a.Gp(b) + b.Gp(a), Calc.Differential(z => z.Gp(z), a, b));
    }

    [Fact]
    public void RulesAreExactForPolynomials()
    {
        foreach (var n in new[] { 1, 2, 5, 16, 101 })
        {
            var rule = QuadratureRule.GaussLegendre(n);
            for (var p = 0; p < Min(2 * n, 40); p++)
                Near(1d / (p + 1), rule.Nodes.Zip(rule.Weights, (x, w) => w * Pow(x[0], p)).Sum(), 1e-13);
        }

        var simplex = QuadratureRule.Simplex(3, 4);
        double Factorial(int k) => Enumerable.Range(1, k).Aggregate(1d, (a, b) => a * b);
        for (var p = 0; p <= 5; p++)
            for (var q = 0; p + q <= 5; q++)
                for (var r = 0; p + q + r <= 5; r++)
                    Near(Factorial(p) * Factorial(q) * Factorial(r) / Factorial(p + q + r + 3), simplex.Nodes
                        .Zip(simplex.Weights, (x, w) => w * Pow(x[0], p) * Pow(x[1], q) * Pow(x[2], r)).Sum(), 1e-14);
        Assert.Throws<ArgumentOutOfRangeException>(() => QuadratureRule.GaussLegendre(0));
    }

    [Fact]
    public void KnownSizesAndMoments()
    {
        var sphere = Sphere(2, E[0]);
        Near(16 * PI, sphere.GetMeasure(12));
        Near(Ga.BivectorZero, sphere.GetDirectedMeasure());
        var solid = sphere.GetCone(Ga.Vector(0, 0, 5)).GetMoments(isSigned: true, order: 12);
        Near(32 * PI / 3, solid.Mass);
        Near(E[0], solid.Centroid);
        Near(4 * PI / 15 * 32, solid.GetSecondMoment()[1, 1]);

        var ring = Domain.Curve(Ga, N, t => Jet.FromScalar(E[0], 3 * t.Cos()) + Jet.FromScalar(E[1], 3 * t.Sin()), 0, 2 * PI, true);
        Assert.Null(ring.GetBoundary());
        Near(((Mv)E[0]).Op((Mv)E[1]).Times(9 * PI), ring.GetCone(Ga.VectorZero).GetDirectedMeasure());
        var brick = Domain.Box(N, E[0], (E[0] * 2).GetVectorPart(), (E[1] * 3).GetVectorPart(), Ga.Vector(1, 0, 4));
        Near(24, brick.GetMeasure());
        Assert.Equal(6, brick.GetBoundary()!.Count);
        var time = Domain.Simplex(2, Mixed.VectorZero, Mixed.Vector(5, 3));
        Near(4, time.GetMeasure());
        Near(4, time.IntegrateAdaptive(_ => 1d).Value);
    }

    [Fact]
    public void ClosedMesh()
    {
        var points = Enumerable.Range(0, 8).Select(i => new double[] { i >> 2, i >> 1 & 1, i & 1 }).ToArray();
        int[][] quads = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]];
        var cube = Domain.Mesh(Ga, points, quads.SelectMany(q => new[] { new[] { q[0], q[1], q[2] }, [q[0], q[2], q[3]] }));
        Near(6, cube.GetMeasure());
        Assert.Null(cube.GetBoundary());
        var solid = cube.GetCone(Ga.Vector(3, -1, 0.4)).GetMoments(isSigned: true);
        Near(1, solid.Mass);
        Near(Ga.Vector(0.5, 0.5, 0.5), solid.Centroid);
        Near(1 / 6d, solid.GetInertia().GetMatrix()[2, 2]);
        Near(2 / 3d, solid.GetInertia(Ga.VectorZero).GetMatrix()[2, 2]);
        Near(-0.25, solid.GetInertia(Ga.VectorZero).GetMatrix()[0, 1]);
        // The formula of the mesh and the quadrature agree.
        var open = Domain.Mesh(Ga, points, [[0, 1, 2], [1, 3, 2], [2, 3, 4]]);
        Near(0, (open.GetMoments().GetSecondMoment() - open.GetMoments(_ => 1).GetSecondMoment()).FrobeniusNorm());
        Assert.Equal(5, open.GetBoundary()!.Count);
        Assert.Null(open.GetBoundary()!.GetBoundary());
        Assert.Throws<ArgumentException>(() => Domain.Mesh(Ga, points, [[0, 1, 1]]));
        Assert.Throws<InvalidOperationException>(() => open.GetMoments(isSigned: true));
    }

    [Fact]
    public void AdaptiveIntegrals()
    {
        var line = Domain.Curve(Ga, N, t => Jet.FromScalar(E[0], t), -1, 2);
        var peak = line.IntegrateAdaptive(x => 1 / (1e-4 + x[0] * x[0]));
        var exact = 100 * (Atan(200) + Atan(100));
        Assert.True(peak.HasConverged && Abs(peak.Value - exact) <= peak.Error && peak.Error <= 1e-10 * exact);
        var root = line.IntegrateAdaptive(x => Sqrt(Abs(x[0])), new AdaptiveIntegrationOptions { RelativeTolerance = 1e-15, MaxEvaluations = 500 });
        Assert.True(!root.HasConverged && root.Error > 0);
        var triangle = Domain.Simplex(N, Ga.VectorZero, E[0], E[1]);
        var part = triangle.IntegrateDirectedAdaptive((x, s) => Exp(-10 * x[0]) * s[0, 1]);
        Assert.True(part.HasConverged);
        Near((9 + Exp(-10)) / 100, part.Value);
        Near(E[2], line.IntegrateAdaptive(_ => (Mv)E[2]).Value / 3);
        Assert.Throws<ArithmeticException>(() => line.IntegrateAdaptive(_ => double.NaN));
    }

    [Theory]
    [MemberData(nameof(Metrics))]
    public void StokesTheorem(int metric)
    {
        var ga = Algebra(metric);
        for (var k = 0; k < N; k++)
        {
            var (w, map) = (DrawForm(ga, k), DrawMap(ga, k + 1));
            var bounds = Enumerable.Repeat((0d, 1d), k + 1).ToArray();
            Domain[] domains =
            [
                Domain.FromParametrization(ga, N, map, bounds), Domain.FromParametrization(ga, N, map, bounds, isSimplex: true),
                Domain.Simplex(N, Enumerable.Range(0, k + 2).Select(_ => DrawVector(ga)).ToArray())
            ];
            foreach (var d in domains)
            {
                var (left, right) = (w.ExteriorDerivative().Integrate(d, 9), w.Integrate(d.GetBoundary()!, 12));
                Near(right, left, 1e-7);
                Near(-left, w.ExteriorDerivative().Integrate(-d, 9));
            }
        }
    }

    [Theory]
    [MemberData(nameof(Metrics))]
    public void ExteriorDerivativesPullbacksAndPotentials(int metric)
    {
        var ga = Algebra(metric);
        for (var k = 0; k <= N; k++)
        {
            var (w, z, x, center) = (DrawForm(ga, k), DrawForm(ga, 1), DrawVector(ga), DrawVector(ga));
            var d = w.ExteriorDerivative();
            Near(ga.ScalarZero, d.ExteriorDerivative().At(x).Components);
            if (k == N) continue;
            var sign = k % 2 == 0 ? 1d : -1d;
            Near((d.Wedge(z) + sign * w.Wedge(z.ExteriorDerivative())).At(x).Components, w.Wedge(z).ExteriorDerivative().At(x).Components, 1e-10);
            Assert.True(d.IsClosed([x]) && !w.IsClosed([x]));
            Near(d.At(x).Components, d.GetPotential(center).ExteriorDerivative().At(x).Components, 1e-10);
            Assert.True((w - d.GetPotential(center)).IsClosed([x], 1e-9));
            var map = DrawMap(ga, 2);
            Jet Flat(Jet y) => map([y[0], y[1]]);
            var p = Ga.Vector(0.4, 0.7);
            if (k < 2)
                Near(d.PullBack(Flat, Ga, 2).At(p).Components, w.PullBack(Flat, Ga, 2).ExteriorDerivative().At(p).Components, 1e-10);
            else
                Near(w.Integrate(Domain.FromParametrization(ga, N, map, [(0, 1), (0, 1)])),
                    w.PullBack(Flat, Ga, 2).Integrate(Domain.Box(2, Ga.VectorZero, E[0], E[1])), 1e-10);
        }
    }

    [Theory]
    [InlineData(0)]
    [InlineData(1)]
    public void MetricOperations(int metric)
    {
        var ga = Algebra(metric);
        var (x, s) = (DrawVector(ga), metric == 0 ? 1d : -1d);
        for (var k = 0; k <= N; k++)
        {
            var (a, b) = (new Alternating(DrawKVector(ga, k), N), new Alternating(DrawKVector(ga, k), N));
            Near((Alternating.Volume(ga, N) * a.InnerProduct(b)).Components, a.Wedge(b.HodgeDual()).Components);
            Near(a.Components, Alternating.FromKVector(a.ToKVector(), N).Components);
            Near((a * (s * Pow(-1, k * (N - k)))).Components, a.HodgeDual().HodgeDual().Components);
            var w = DrawForm(ga, k);
            Near(Calc.Laplacian(w.GetComponents, x, N), w.Laplacian().At(x).Components, 1e-10);
            Near(w.At(x).Components, Form.FromField(ga, N, k, w.ToField()).At(x).Components);
            if (k > 0)
                Near((w.HodgeDual().ExteriorDerivative().HodgeDual().At(x) * (s * Pow(-1, N * (k + 1) + 1))).Components,
                    w.Codifferential().At(x).Components, 1e-10);
        }

        var c = DrawMultivector(ga);
        Jet Field(Jet y) => y.Gp(c).Gp(y).GetKVectorPart(1);
        Near(Calc.Divergence(Field, x, N).Negative(), Form.FromField(ga, N, 1, Field).Codifferential().At(x).Components, 1e-10);
        Near(Alternating.Volume(ga, N).Components.Times(Calc.Divergence(Field, x, N).Scalar()),
            Form.Flux(ga, N, Field).ExteriorDerivative().At(x).Components, 1e-10);
    }

    [Fact]
    public void AlternatingForms()
    {
        var (u, v, w) = (DrawVector(Degenerate), DrawVector(Degenerate), new Alternating(DrawKVector(Degenerate, 2), N));
        var (a, b) = (Alternating.Linear(Degenerate, 1, 2, 3), Alternating.Linear(Degenerate, -1, 0.5, 2));
        Near(a.Evaluate(u) * b.Evaluate(v) - a.Evaluate(v) * b.Evaluate(u), a.Wedge(b).Evaluate(u, v));
        Near(w.Evaluate(u, v), -w.Evaluate(v, u));
        Near(w.Evaluate(u, v), w.InteriorProduct(u).Evaluate(v));
        Near(w.Evaluate(u, v), Enumerable.Range(0, 9).Sum(i => w[i / 3, i % 3] * u[i / 3] * v[i % 3]));
        var m = DenseMatrix.Create(3, 2, (_, _) => Draw());
        var (p, q) = (Ga.Vector(1, 2), Ga.Vector(-0.5, 3));
        XGaFloat64Vector Image(XGaFloat64Vector y) => Degenerate.Vector((m * DenseVector.OfArray([y[0], y[1]])).ToArray());
        Near(w.Evaluate(Image(p), Image(q)), w.PullBack(m, Ga).Evaluate(p, q));
        Assert.Throws<InvalidOperationException>(() => a.ToKVector());
        Assert.Throws<InvalidOperationException>(() => a.HodgeDual());
        Assert.Throws<ArgumentException>(() => a.Evaluate(u, v));
        var space = EuclideanQuadraticSpace.Euclidean(3);
        var form = BilinearForm.FromMatrix(space, DenseMatrix.Create(3, 3, (_, _) => Draw()));
        Near(0, (form.SkewPart() - Alternating.FromBilinear(form, Ga).ToBilinear(space)).GetMatrix().FrobeniusNorm());
    }

    [Fact]
    public void WorkFluxAndElectrodynamics()
    {
        Near(32 * PI, Form.Flux(Ga, N, x => x).Integrate(Sphere(2, Ga.VectorZero), 12));
        var path = Domain.Curve(Ga, N, t =>
            Jet.FromScalar(E[0], (1 + t) * t.Cos()) + Jet.FromScalar(E[1], (1 + t) * t.Sin()) + Jet.FromScalar(E[2], t * t), 0, 3);
        var work = Form.FromField(Ga, N, 1, x => x * -x.Gp(x).Scalar().Pow(-1.5));
        var end = 1 / Sqrt(16 + 81);
        Near(end - 1, work.Integrate(path, 40));
        Near(end - 1, work.IntegrateAdaptive(path).Value);
        Near(1 / Sqrt(2) - 1, work.GetPotential(E[0], 40).At(Ga.Vector(1, 1, 0)).Components.Scalar());
        var height = Form.Function(Ga, N, x => x[2]);
        Near(9, height.Integrate(path.GetBoundary()!));

        // A plane wave: dF = 0 is Faraday's law, and δF = 0 the law without sources.
        var potential = Form.FromComponents(Mixed, 4, 1, ([1], x => (2 * (x[3] - x[0])).Sin()), ([2], x => (2 * (x[3] - x[0])).Cos()));
        var (f, p) = (potential.ExteriorDerivative(), Mixed.Vector(0.3, 1, -2, 0.7));
        Assert.True(f.IsClosed([p]) && f.At(p).Components.EMagnitude() > 1);
        Near(Mixed.VectorZero, f.Codifferential().At(p).Components);
        var tube = Domain.Box(4, p, Mixed.Vector(1, 0.2, 0, 0.1), Mixed.Vector(0, 1, 0, 1), Mixed.Vector(0, 0, 1, 0.5));
        Near(0, f.Integrate(tube.GetBoundary()!, 10));
        Assert.Throws<ArgumentException>(() => f.Integrate(tube));
    }
}

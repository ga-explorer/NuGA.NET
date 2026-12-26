using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;
using Xunit;
using static System.Math;

namespace NuGA.NET.Tests.Calculus;

using Jet = XGaFloat64MultivectorJet;
using Manifold = XGaFloat64VectorManifold;
using Mv = XGaFloat64Multivector;
using ScalarJet = Float64ScalarJet;

/// <summary>Curved surfaces: tangent spaces, derivatives of fields and curvature, against known values and identities.</summary>
public class VectorManifoldTests
{
    private const double R = 2, S = 0.7;

    private static readonly XGaFloat64Processor Ga = XGaFloat64Processor.Create(0, 0);

    private static readonly XGaFloat64Vector[] E = [Ga.VectorTerm(0), Ga.VectorTerm(1), Ga.VectorTerm(2)];

    private static readonly XGaFloat64ParametricManifold Torus = Manifold.FromParametrization(Ga, 3, 2, p =>
    {
        var (u, v) = (p[0], p[1]);
        var w = R + S * v.Cos();
        return Jet.FromScalar(E[0], w * u.Cos()) + Jet.FromScalar(E[1], w * u.Sin()) + Jet.FromScalar(E[2], S * v.Sin());
    });

    private static readonly XGaFloat64ImplicitManifold TorusEquation = Manifold.FromEquations(Ga, 3, x =>
        (Rho(x) - R).Pow(2) + x[2] * x[2]);

    private static ScalarJet Rho(Jet x) => (x[0] * x[0] + x[1] * x[1]).Sqrt();

    private static void Near(Mv expected, Mv actual, double tolerance = 1e-11)
        => Assert.True((expected - actual).EMagnitude() <= tolerance * (1 + expected.EMagnitude()),
            $"error {(expected - actual).EMagnitude():E2}\n{expected}\n{actual}");

    private static void Near(double expected, double actual, double tolerance = 1e-11)
        => Assert.True(Abs(expected - actual) <= tolerance * (1 + Abs(expected)), $"{expected} and {actual}");

    public static TheoryData<double, double> Points => new() { { 0.3, 1.1 }, { 2.4, 3.9 }, { 4.1, 0.2 }, { 5.8, 5.0 } };

    /// <summary>A tangent vector field on the torus.</summary>
    private static Jet Field(Jet x)
    {
        var normal = (x - (x - Jet.FromScalar(E[2], x[2])) * (R / Rho(x))) / S;
        var y = Jet.FromScalar(E[0], x[1]) + Jet.FromScalar(E[1], x[0] * x[2]) + Jet.FromScalar(E[2], x[0] * x[1]);
        return y - normal * y.Sp(normal);
    }

    private static ScalarJet Function(Jet x) => x[0] * x[1] + x[2].Pow(3);

    [Theory, MemberData(nameof(Points))]
    public void CurvatureOfTheTorus(double u, double v)
    {
        var p = Torus.At(u, v);
        var q = TorusEquation.At(p.Position);
        var gaussian = Cos(v) / (S * (R + S * Cos(v)));
        var mean = 0.5 * (1 / S + Cos(v) / (R + S * Cos(v)));
        foreach (var g in new[] { p, q })
        {
            Assert.Equal(2, g.Dimension);
            Near(gaussian, g.SectionalCurvature(g.TangentVectors[0], g.TangentVectors[1]));
            Near(2 * gaussian, g.ScalarCurvature());
            Near(mean, Abs(g.MeanCurvature()));
            var principal = g.PrincipalCurvatures();
            Near(gaussian, principal[0].Value * principal[1].Value);
            foreach (var (value, direction) in principal)
            {
                Near(1, direction.Sp(direction));
                Near(direction.Times(value), g.ShapeOperator(direction));
            }
        }

        // Both descriptions give the same geometry.
        Near(p.TangentBlade, q.TangentBlade);
        Near(p.GetNormal(), q.GetNormal());
        var a = p.Project(E[0]).GetVectorPart();
        var b = p.Project(E[1] + E[2]).GetVectorPart();
        Near(p.SecondFundamentalForm(a, b), q.SecondFundamentalForm(a, b));
        Near(p.ShapeBivector(a), q.ShapeBivector(a));
        Near(p.SecondFundamentalForm(a, b), b.Lcp(p.ShapeBivector(a)));
        Near(p.CurvatureBivector(a, b), q.CurvatureBivector(a, b));
        Near(a.Op(b).Times(gaussian), p.CurvatureBivector(a, b));
    }

    [Theory, MemberData(nameof(Points))]
    public void FieldsDoNotDependOnTheDescription(double u, double v)
    {
        var p = Torus.At(u, v);
        var q = TorusEquation.At(p.Position);
        var a = p.Project(E[1]).GetVectorPart();
        Near(p.Gradient(Function), q.Gradient(Function));
        Near(p.Laplacian(Function), q.Laplacian(Function));
        Near(p.DirectionalDerivative(Function, a), p.Gradient(Function).Sp(a));
        Near(p.Divergence(Field), q.Divergence(Field));
        Near(p.Curl(Field), q.Curl(Field));
        Near(p.Laplacian(Field), q.Laplacian(Field));
        Near(p.VectorDerivative(Field), q.VectorDerivative(Field));
        Near(p.CovariantDerivative(Field, a), q.CovariantDerivative(Field, a));
        Near(p.CovariantVectorDerivative(Field), p.Divergence(Field) + p.Curl(Field));

        // The normal part of the derivative of a tangent field is the second fundamental form.
        var value = Field(Jet.Variable(p.Position, a)).Value.GetVectorPart();
        Near(p.SecondFundamentalForm(a, value), p.DirectionalDerivative(Field, a) - p.CovariantDerivative(Field, a));
    }

    [Theory, MemberData(nameof(Points))]
    public void FieldsInCoordinates(double u, double v)
    {
        var p = Torus.At(u, v);
        var w = R + S * Cos(v);
        var expected = -Sin(u) * Cos(v) / (w * w) - Sin(u) * Cos(v) / (S * S) + Sin(v) * Sin(u) * Sin(v) / (S * w);
        Near(expected, p.LaplacianInCoordinates(c => c[0].Sin() * c[1].Cos()));

        // The field of the rotation about the axis has no divergence.
        Jet Turn(IReadOnlyList<ScalarJet> c)
        {
            var size = R + S * c[1].Cos();
            return Jet.FromScalar(E[1], size * c[0].Cos()) - Jet.FromScalar(E[0], size * c[0].Sin());
        }

        Jet TurnAt(Jet x) => Jet.FromScalar(E[1], x[0]) - Jet.FromScalar(E[0], x[1]);
        Near(Ga.Scalar(0), p.DivergenceInCoordinates(Turn));
        Near(p.Curl(TurnAt), p.CurlInCoordinates(Turn));
        Near(p.Laplacian(TurnAt), p.LaplacianInCoordinates(Turn));
        Near(p.VectorDerivative(TurnAt), p.VectorDerivativeInCoordinates(Turn));
        Near(p.CovariantDerivative(TurnAt, E[0]), p.CovariantDerivativeInCoordinates(Turn, E[0]));
        Near(p.Gradient(x => x[2]), p.GradientInCoordinates(c => S * c[1].Sin()));
    }

    [Theory, InlineData(3), InlineData(4), InlineData(5)]
    public void Spheres(int n)
    {
        var random = new Random(n);
        XGaFloat64Vector Next() => Ga.Vector(Enumerable.Range(0, n).Select(_ => 2 * random.NextDouble() - 1).ToArray());
        var (x, c) = (Next(), Next());
        x = x.Times(1.5 / x.EMagnitude());
        var p = Manifold.FromEquations(Ga, n, y => y.Sp(y)).At(x);
        const double k = 1 / 2.25;
        var a = p.Project(Next()).GetVectorPart();
        var b = p.Project(Next()).GetVectorPart();
        Near(k, p.SectionalCurvature(a, b));
        Near((n - 2) * k * a.Sp(b), p.RicciCurvature(a, b));
        Near((n - 1) * (n - 2) * k, p.ScalarCurvature());
        Near(a.Op(b).Times(k), p.CurvatureBivector(a, b));
        Near(x.Divide(1.5), p.GetNormal());
        Near(x.Times(-k), p.MeanCurvatureVector());
        Near(a.Divide(-1.5), p.ShapeOperator(a));
        Near(p.SecondFundamentalForm(a, b), b.Lcp(p.ShapeBivector(a)));

        // A linear function is an eigenfunction. Its gradient V has ∇·∇V = ∇(∇²φ) + Ric V.
        Near(-(n - 1) * k * x.Sp(c), p.Laplacian(y => y.Sp(c)));
        Near(p.Project(c), p.Gradient(y => y.Sp(c)));
        Near(p.Project(c).Times(-k), p.Laplacian(y => c - y * (y.Sp(c) / y.Sp(y))));

        // A rotation has no divergence, and ∇·∇V = −Ric V.
        var plane = Next().Op(Next());
        Near(x.Lcp(plane).Times(-(n - 2) * k), p.Laplacian(y => y.Lcp(plane)));
        Near(Ga.Scalar(0), p.Divergence(y => y.Lcp(plane)));

        // The tangent blade is constant for the covariant derivative.
        var pseudoscalar = x.Gp(p.TangentBlade);
        Near(Ga.Scalar(0), p.Laplacian(y => y.Lcp(pseudoscalar) / y.Sp(y)));
    }

    [Fact]
    public void HyperbolicPlane()
    {
        // The first basis vector has a negative square.
        var ga = XGaFloat64Processor.Create(1, 0);
        var e = Enumerable.Range(0, 3).Select(i => ga.VectorTerm(i)).ToArray();
        Assert.Equal(-1, e[0].Sp(e[0]));
        var p = Manifold.FromParametrization(ga, 3, 2, c => Jet.FromScalar(e[0], c[0].Cosh())
            + Jet.FromScalar(e[1], c[0].Sinh() * c[1].Cos()) + Jet.FromScalar(e[2], c[0].Sinh() * c[1].Sin())).At(0.8, 0.4);
        var surface = Manifold.FromEquations(ga, 3, x => x.Sp(x));
        foreach (var g in new[] { p, surface.At(p.Position) })
        {
            Near(-1, g.SectionalCurvature(g.TangentVectors[0], g.TangentVectors[1]));
            Near(-2, g.ScalarCurvature());
            Near(2 * Cosh(0.8), g.Laplacian(x => x[0]));
            var b = g.Project(e[2]);
            Near(g.SecondFundamentalForm(e[1], e[2]), b.Lcp(g.ShapeBivector(e[1])));
        }

        Assert.Throws<InvalidOperationException>(() => surface.At(e[0] + e[1]));
    }

    [Fact]
    public void OtherSurfaces()
    {
        // A flat torus in four dimensions, from two equations.
        var p = Manifold.FromEquations(Ga, 4, x => x[0] * x[0] + x[1] * x[1], x => x[2] * x[2] + x[3] * x[3])
            .At(Ga.Vector(0.6, 0.8, 1.2, 1.6));
        Assert.Equal(2, p.Dimension);
        Near(0, p.ScalarCurvature());
        Near(Ga.Vector(-0.3, -0.4, -0.15, -0.2), p.MeanCurvatureVector());

        // A helicoid is a minimal surface.
        p = Manifold.FromParametrization(Ga, 3, 2, c => Jet.FromScalar(E[0], c[0] * c[1].Cos())
            + Jet.FromScalar(E[1], c[0] * c[1].Sin()) + Jet.FromScalar(E[2], 0.8 * c[1])).At(1.3, 0.4);
        Near(0, p.MeanCurvatureVector().EMagnitude());
        Near(-1.28 / Pow(1.69 + 0.64, 2), p.ScalarCurvature());

        // A curve, and a whole plane in polar coordinates.
        p = Manifold.FromParametrization(Ga, 3, 1, c => Jet.FromScalar(E[0], 2 * c[0].Cos())
            + Jet.FromScalar(E[1], 2 * c[0].Sin()) + Jet.FromScalar(E[2], c[0])).At(0.3);
        Near(0.4, p.MeanCurvatureVector().EMagnitude());
        p = Manifold.FromParametrization(Ga, 2, 2, c => Jet.FromScalar(E[0], c[0] * c[1].Cos())
            + Jet.FromScalar(E[1], c[0] * c[1].Sin())).At(1.2, 0.5);
        Near(0, p.ScalarCurvature());
        Near(9 * 1.2, p.LaplacianInCoordinates(c => c[0].Pow(3)));
    }

    [Fact]
    public void Errors()
    {
        var sphere = Manifold.FromEquations(Ga, 3, x => x.Sp(x));
        Assert.Throws<InvalidOperationException>(() => sphere.At(Ga.VectorZero));
        Assert.Throws<InvalidOperationException>(() => Manifold.FromParametrization(Ga, 3, 2, c => Jet.FromScalar(E[0], c[0])).At(1, 1));
        var p = sphere.At(E[2]);
        Assert.Throws<InvalidOperationException>(() => p.LaplacianInCoordinates(c => c[0]));
        Assert.Throws<ArgumentException>(() => p.SectionalCurvature(E[0], E[0].Times(2)));
    }
}

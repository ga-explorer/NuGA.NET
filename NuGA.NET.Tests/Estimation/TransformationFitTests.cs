using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using Xunit;

namespace NuGA.NET.Tests.Estimation;

/// <summary>Fits of motors, similarities and conformal maps against closed forms and known transformations.</summary>
/// <remarks>The geometric space, the fit and the versors are dynamic, so one test covers the three geometric spaces.</remarks>
public class TransformationFitTests
{
    private sealed class Data
    {
        private readonly Random _random;

        public Data(string space, TransformationGroup group, int n = 3, int seed = 1, double far = 0, double noise = 0, int count = 12)
        {
            _random = new Random(seed);
            Space = space switch
            {
                "PGA" => PGaGeometricSpace.Create(n),
                "CGA" => CanonicalCGaGeometricSpace.Create(n),
                _ => WittCGaGeometricSpace.Create(n)
            };
            Fit = TransformationFit.Create(Space, group);
            Group = group;
            var q = DenseMatrix.Create(n, n, (_, _) => Normal()).QR().Q;
            if (q.Determinant() < 0) q.SetColumn(0, -q.Column(0));
            Rotation = group == TransformationGroup.Translation ? DenseMatrix.CreateIdentity(n) : q;
            Scale = group is TransformationGroup.Similarity or TransformationGroup.Conformal ? 1.7 : 1;
            Translation = group == TransformationGroup.Rotation ? new DenseVector(n) : Vector(n);
            X = Vectors(n, count).Select(v => v + far).ToArray();
            Y = X.Select(x => Scale * (Rotation * x) + Translation + noise * Vector(n)).ToArray();
        }

        public dynamic Space { get; }
        public dynamic Fit { get; }
        public TransformationGroup Group { get; }
        public Matrix<double> Rotation { get; }
        public Vector<double> Translation { get; }
        public double Scale { get; }
        public Vector<double>[] X { get; }
        public Vector<double>[] Y { get; }

        public double Normal() => MathNet.Numerics.Distributions.Normal.Sample(_random, 0, 1);
        public double Uniform(double a, double b) => a + (b - a) * _random.NextDouble();
        public Vector<double> Vector(int n) => DenseVector.Create(n, _ => Normal());
        public Vector<double>[] Vectors(int n, int count) => Enumerable.Range(0, count).Select(_ => Vector(n)).ToArray();

        public Vector<double>[] Image(dynamic versor)
        {
            if (Group == TransformationGroup.Conformal)
                return X.Select(p => (Vector<double>)Space.DecodeIpnsHyperSphereCenter(versor.MapSubspace(Space.Point(p)))).ToArray();

            EuclideanMotion motion = Space.DecodeMotion(versor);

            return X.Select(x => motion.ScalingFactor * (motion.Rotation * x) + motion.Translation).ToArray();
        }
    }

    private static double Distance(Vector<double>[] a, Vector<double>[] b)
        => Math.Sqrt(a.Zip(b, (x, y) => (x - y).DotProduct(x - y)).Sum());

    private static void Near(double expected, double actual, double tolerance = 1e-10)
        => Assert.InRange(Math.Abs(actual - expected), 0, tolerance * Math.Abs(expected));

    public static IEnumerable<object[]> Cases =>
    [
        ["PGA", TransformationGroup.Translation], ["PGA", TransformationGroup.Rotation], ["PGA", TransformationGroup.Rigid],
        ["CGA", TransformationGroup.Rigid], ["CGA", TransformationGroup.Similarity], ["Witt", TransformationGroup.Similarity]
    ];

    [Theory]
    [MemberData(nameof(Cases))]
    [InlineData("Witt", TransformationGroup.Conformal)]
    public void Points(string space, TransformationGroup group)
    {
        for (var n = 2; n <= 4; n++)
            for (var seed = 0; seed < 5; seed++)
            {
                var d = new Data(space, group, n, seed, noise: 0.02, count: 20);
                var closed = d.Fit.FitPoints(d.X, d.Y);
                Assert.True(closed.IsConverged);
                Near(closed.Error, Distance(d.Image(closed.Transformation), d.Y));
                if (group == TransformationGroup.Conformal) continue;

                // The method reaches the closed-form optimum from a start near it.
                var rotation = d.Space.EuclideanRotation(d.Rotation);
                var start = group == TransformationGroup.Rotation ? rotation : d.Space.Translation(d.Translation + 0.1).Compose(rotation);
                var iterated = d.Fit.FitPoints(d.X, d.Y, start: start);
                Assert.True(iterated.IsConverged && iterated.Iterations > 0);
                Near(closed.Error, iterated.Error);
            }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void LinesPlanesAndSpheres(string space, TransformationGroup group)
    {
        foreach (var far in group == TransformationGroup.Rotation ? new[] { 0d } : [0, 1000])
        {
            var d = new Data(space, group, far: far);
            var a = d.Vectors(3, d.X.Length);
            var b = a.Select(v => 2 * (d.Rotation * v)).ToArray();
            var inPlane = b.Select((v, i) => d.Vector(3)).Select((v, i) => d.Y[i] + v - v.DotProduct(b[i]) / b[i].DotProduct(b[i]) * b[i]).ToArray();
            var onLine = d.Y.Zip(b, (y, v) => y + 0.7 * v).ToArray();
            var radii = d.X.Select(_ => d.Uniform(0.5, 1)).ToArray();
            var weights = d.X.Select(_ => d.Uniform(1, 2)).ToArray();
            foreach (var r in new[]
                     {
                         d.Fit.FitLines(d.X, a, onLine, b, weights), d.Fit.FitPlanes(d.X, a, inPlane, b, weights),
                         d.Fit.FitPointsToPlanes(d.X, inPlane, b, weights),
                         d.Fit.FitSpheres(d.X, radii, d.Y, radii.Select(x => d.Scale * x).ToArray(), weights)
                     })
            {
                Assert.True(r.IsConverged);
                Assert.InRange((double)r.Error, 0, 1e-14 * (100 + 10 * far));
                Assert.InRange(Distance(d.Image(r.Transformation), d.Y), 0, 1e-13 * (30 + 30 * far));
            }
        }
    }

    [Fact]
    public void NoisyObjectsReachAStationaryPoint()
    {
        var d = new Data("CGA", TransformationGroup.Similarity, noise: 0.05);
        var a = d.Vectors(3, d.X.Length);
        var b = a.Select(v => 2 * (d.Rotation * v) + 0.05 * d.Vector(3)).ToArray();
        var radii = d.X.Select(_ => d.Uniform(0.5, 1)).ToArray();
        var target = radii.Select(r => d.Scale * r + 0.05).ToArray();
        Func<dynamic?, dynamic>[] fits =
        [
            s => d.Fit.FitLines(d.X, a, d.Y, b, start: s), s => d.Fit.FitPlanes(d.X, a, d.Y, b, start: s),
            s => d.Fit.FitPointsToPlanes(d.X, d.Y, b, start: s), s => d.Fit.FitSpheres(d.X, radii, d.Y, target, start: s)
        ];
        foreach (var fit in fits)
        {
            var best = fit(null);
            Assert.True(best.IsConverged);
            var start = best.Transformation.Compose(d.Space.Scaling(1.01)).Compose(d.Space.Translation(DenseVector.OfArray([0.01, 0.02, -0.01])));
            var near = fit(start);
            Assert.True(near.IsConverged);
            Near(best.Error, near.Error);
        }
    }

    [Theory]
    [InlineData(0.2)]
    [InlineData(1)]
    public void ConformalMap(double size)
    {
        for (var seed = 0; seed < 5; seed++)
        {
            var d = new Data("Witt", TransformationGroup.Conformal, seed: seed);
            var versor = d.Space.Transversion(size * d.Vector(3)).Compose(d.Space.Scaling(1.3)).Compose(d.Space.Translation(d.Vector(3)));
            Vector<double>[] y = d.Image(versor);
            var norm = Math.Sqrt(y.Sum(v => v.DotProduct(v)));
            var r = d.Fit.FitPoints(d.X, y);
            Assert.True(r.IsConverged);
            Assert.InRange((double)r.Error, 0, 1e-11 * norm);
            var noisy = d.Fit.FitPoints(d.X, y.Select(v => v + 1e-3 * d.Vector(3)).ToArray());
            Assert.True(noisy.IsConverged);
            Assert.InRange((double)noisy.Error, 0, 1e-2);
            // The result is a good start.
            var again = d.Fit.FitPoints(d.X, y, start: r.Transformation);
            Assert.True(again.IsConverged && again.Error <= 1e-11 * norm);
        }
    }

    [Fact]
    public void OwnFunction()
    {
        var p = new Data("PGA", TransformationGroup.Rigid, noise: 0.01, count: 4);
        var pga = (PGaGeometricSpace)p.Space;
        var points = p.X.Select(x => pga.Point(x)).ToArray();
        var motor = TransformationFit.Create(pga).FitFunction(m => points.Select((x, i) => pga.DecodePoint(m.MapSubspace(x)) - p.Y[i]));
        Assert.True(motor.IsConverged);
        Near(p.Fit.FitPoints(p.X, p.Y).Error, motor.Error);

        var c = new Data("Witt", TransformationGroup.Similarity, noise: 0.01, count: 4);
        var cga = (WittCGaGeometricSpace)c.Space;
        var spheres = c.X.Select(x => cga.Point(x)).ToArray();
        var versor = TransformationFit.Create(cga, TransformationGroup.Similarity)
            .FitFunction(m => spheres.Select((x, i) => cga.DecodeIpnsHyperSphereCenter(m.MapSubspace(x)) - c.Y[i]));
        Assert.True(versor.IsConverged);
        Near(c.Fit.FitPoints(c.X, c.Y).Error, versor.Error);
    }

    [Fact]
    public void FailedFitReturnsItsBestResult()
    {
        var d = new Data("PGA", TransformationGroup.Rigid, noise: 0.1);
        var space = (PGaGeometricSpace)d.Space;
        var fit = TransformationFit.Create(space).FitPoints(d.X, d.Y, start: space.Translation(DenseVector.Create(3, 1)));
        Assert.True(fit.IsConverged);

        var limited = new Data("PGA", TransformationGroup.Rigid, noise: 0.1);
        var one = CreateLimited(space).FitPoints(limited.X, limited.Y, start: space.Translation(DenseVector.Create(3, 1)));
        Assert.False(one.IsConverged);
        Assert.True(one.Error < Distance(limited.X.Select(x => x + 1).ToArray(), limited.Y));
    }

    private static dynamic CreateLimited(PGaGeometricSpace space)
        => TransformationFit.Create(space, TransformationGroup.Rigid, new LeastSquaresOptions(1));

    [Fact]
    public void Arguments()
    {
        Assert.Throws<ArgumentException>(() => TransformationFit.Create(PGaGeometricSpace.Create(3), TransformationGroup.Similarity));
        var x = Enumerable.Range(0, 4).Select(_ => (Vector<double>)DenseVector.Create(3, 1)).ToArray();
        var fit = TransformationFit.Create(CanonicalCGaGeometricSpace.Create(3), TransformationGroup.Conformal);
        Assert.Throws<InvalidOperationException>(() => fit.FitLines(x, x, x, x));
        Assert.Throws<ArgumentException>(() => fit.FitPoints(x, x[..3]));
        Assert.Throws<ArgumentException>(() => fit.FitPoints(x, x, new double[4]));
    }

    [Fact]
    public void LeastSquaresWithOwnState()
    {
        // The Rosenbrock function as a sum of squares.
        var result = LeastSquares.Minimize<Vector<double>>(
            (x, withRates) => (DenseVector.OfArray([10 * (x[1] - x[0] * x[0]), 1 - x[0]]),
                withRates ? DenseMatrix.OfArray(new[,] { { -20 * x[0], 10 }, { -1, 0 } }) : null),
            (x, d) => x + d, DenseVector.OfArray([-1.2, 1]));
        Assert.True(result.IsConverged);
        Assert.InRange((result.State - 1).L2Norm(), 0, 1e-12);
    }
}

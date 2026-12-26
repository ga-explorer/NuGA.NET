using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.Scalars;
using Xunit;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

namespace NuGA.NET.Tests.Calculus;

/// <summary>The examples of the README files of the calculus, the geometry rates and the fits.</summary>
public class CalculusExamples
{
    [Fact]
    public void Multivectors()
    {
        var ga = XGaFloat64Processor.Euclidean;
        var x = ga.Vector(1, 2, 3);
        var a = ga.Vector(0, 1, 0);

        // The derivative of x² along a is 2 a·x.
        var value = XGaFloat64Calculus.Differential(y => y.Gp(y), x, a);

        // ∂(log|x|) = x / x²
        var gradient = XGaFloat64Calculus.Gradient(y => y.Norm().Log(), x, 3);

        // The second derivative of the inverse along a.
        var second = XGaFloat64Calculus.HigherDifferential(y => y.Inverse(), x, a, 2);

        Assert.Equal(4, value.Scalar(), 1e-14);
        Assert.True(gradient.Subtract(x.Times(1 / 14d)).EMagnitude() < 1e-15);
        // x⁻¹ = x/x², and x² = 14 + 4t + t² along a.
        Assert.True(second.Subtract(x.Times(2 * (16d / 2744 - 1d / 196)).Add(a.Times(-8d / 196))).EMagnitude() < 1e-15);
    }

    [Fact]
    public void QuadraticSpaces()
    {
        var space = EuclideanQuadraticSpace.Euclidean(3);
        var calculus = space.GetCalculus();
        var p = DenseVector.OfArray([1, 2, 3]);
        var plane = space.Subspace([DenseVector.OfArray([1, 0, 0]), DenseVector.OfArray([0, 1, 0])]);
        var spin = space.BivectorFromOuterProduct(DenseVector.OfArray([1, 0, 0]), DenseVector.OfArray([0, 0, 1]));

        // The image of a point under exp(B), and its derivative when B changes.
        var velocity = calculus.Differential(b => b.Exp().MapVector(p), spin * 0.5, spin);

        // A function of two variables: the projection of a moving point on a moving plane.
        var variable = calculus.Variable(plane).And(calculus.Variable(p));
        var tilt = calculus.Rate(plane, 0, DenseMatrix.OfArray(new double[,] { { 0, 0 }, { 0, 0 }, { 1, 0 } }));
        var shadow = variable.Differential(v => v.Item1.ProjectVector(v.Item2), (tilt, DenseVector.OfArray([0, 1, 0])));

        // The gradient with respect to a blade is the rate of steepest ascent. A fixed object enters through Constant.
        var gradient = calculus.Variable(plane).Gradient(u => u.ProjectVector(p).NormSquared());

        // The shortest path between two planes, and the point in the middle of it.
        var other = space.Subspace([DenseVector.OfArray([1, 0, 0]), DenseVector.OfArray([0, 1, 1])]);
        var direction = calculus.GeodesicLogarithm(plane, other);
        var middle = calculus.GeodesicExponential(plane, direction * 0.5);

        // How the distance of the planes changes when the first one tilts. It is the root of the mean of the squared principal angles.
        var distanceRate = calculus.Variable(plane).Differential(u => u.GetGeodesicDistance(other), tilt);

        // A condition number of 10^k means that the logarithm can lose about k digits.
        var condition = calculus.LogarithmCondition((spin * 3).Exp());

        Assert.True((velocity - spin.GetIsometryGeneratorMatrix() * (spin * 0.5).Exp().MapVector(p)).L2Norm() < 1e-14);
        Assert.True((shadow - DenseVector.OfArray([3, 1, 1])).L2Norm() < 1e-14);
        Assert.Equal(0, gradient.RelativeWeightRate, 1e-14);
        Assert.Equal(6, Math.Abs(gradient.BasisRate[2, 0]), 1e-13);
        Assert.Equal(Math.PI / 4 / Math.Sqrt(2), plane.GetGeodesicDistance(other), 1e-14);
        Assert.Equal(Math.PI / 8 / Math.Sqrt(2), plane.GetGeodesicDistance(middle), 1e-14);
        Assert.Equal(1, condition, 0.5);
    }

    [Fact]
    public void GeometryRates()
    {
        var pga = PGaGeometricSpace.Create(3);
        var calculus = pga.EuclideanSpaceBase.GetCalculus();

        // A body turns by 0.8 rad about a moving axis. The rate of the angle is 2 rad/s.
        var axisPoint = calculus.Variable(DenseVector.OfArray([1, 0, 0])).WithRates(DenseVector.OfArray([0, 0.5, 0]));
        var angle = Float64ScalarJet.FromRates(0.8, [2]);
        var motor = pga.ScrewMotion3D(axisPoint, DenseVector.OfArray([0, 0, 1]), angle, 0.3);
        var corner = pga.DecodePoint(motor.MapSubspace(pga.Point(DenseVector.OfArray([2, 1, 0]))));
        var velocity = corner.Derivative();

        // The motion of the whole body: angular velocity, screw axis and pitch.
        var twist = pga.GetVelocity(motor);
        var same = twist.At(corner.Value);

        // The circle through three points, one of which moves.
        var cga = CanonicalCGaGeometricSpace.Create(3);
        var center = calculus.Differential(
            p => cga.DecodeOpnsRound(cga.OpnsRealRound(cga.EuclideanSpaceBase,
                p, DenseVector.OfArray([0, 1, 0]), DenseVector.OfArray([-1, 0, 0]))).Center,
            DenseVector.OfArray([1, 0, 0]), DenseVector.OfArray([1, 0, 0]));

        Assert.True((velocity - same).L2Norm() < 1e-13);
        Assert.Equal(2, twist.AngularSpeed, 1e-14);
        Assert.Equal(0, twist.Pitch, 1e-14);
        // The centre of the circle through (x, 0, 0), (0, 1, 0) and (-1, 0, 0) is ((x - 1)/2, (1 - x)/2, 0).
        Assert.True((center - DenseVector.OfArray([0.5, -0.5, 0])).L2Norm() < 1e-13);
    }

    [Fact]
    public void Fits()
    {
        var pga = PGaGeometricSpace.Create(3);
        RealVector[] points = [DenseVector.OfArray([0, 0, 0]), DenseVector.OfArray([1, 0, 0]), DenseVector.OfArray([0, 2, 0]), DenseVector.OfArray([0, 0, 3])];
        RealVector[] measured = [DenseVector.OfArray([1, 0, 0]), DenseVector.OfArray([1, 1, 0.01]), DenseVector.OfArray([-1, 0, 0]), DenseVector.OfArray([1, 0, 3])];

        // The motor that moves the points nearest to their measured places.
        var fit = TransformationFit.Create(pga).FitPoints(points, measured);
        var motion = pga.DecodeMotion(fit.Transformation);

        // The same fit with an error function of your own.
        var own = TransformationFit.Create(pga).FitFunction(versor => points.Zip(measured,
            (p, q) => pga.DecodePoint(versor.MapSubspace(pga.Point(p))) - q));

        // The best plane through points, and its rates when the last point moves up.
        RealVector[] corners = [DenseVector.OfArray([0, 0, 0]), DenseVector.OfArray([1, 0, 0]), DenseVector.OfArray([0, 1, 0]), DenseVector.OfArray([1, 1, 0])];
        RealVector[] rates = [new DenseVector(3), new DenseVector(3), new DenseVector(3), DenseVector.OfArray([0, 0, 1])];
        var plane = FittedObjects.FitFlat(FittedObjects.WithRates(corners, rates), 2);
        var centerRate = plane.Center.Derivative();

        Assert.True(fit.IsConverged && own.IsConverged);
        Assert.InRange(fit.Error, 1e-4, 0.01);
        Assert.Equal(fit.Error, own.Error, 1e-10);
        Assert.True((motion.MapPoint(points[1]) - measured[1]).L2Norm() < 0.01);
        Assert.True((centerRate - DenseVector.OfArray([0, 0, 0.25])).L2Norm() < 1e-14);
    }

    [Fact]
    public void CurvedSurfaces()
    {
        var ga = XGaFloat64Processor.Euclidean;
        XGaFloat64Vector e1 = ga.VectorTerm(0), e2 = ga.VectorTerm(1), e3 = ga.VectorTerm(2);

        // A torus from a parametrisation.
        var torus = XGaFloat64VectorManifold.FromParametrization(ga, 3, 2, c =>
        {
            var w = 2 + 0.5 * c[1].Cos();
            return XGaFloat64MultivectorJet.FromScalar(e1, w * c[0].Cos())
                   + XGaFloat64MultivectorJet.FromScalar(e2, w * c[0].Sin())
                   + XGaFloat64MultivectorJet.FromScalar(e3, 0.5 * c[1].Sin());
        });
        var p = torus.At(0.3, 1.0);
        var gaussian = p.SectionalCurvature(p.TangentVectors[0], p.TangentVectors[1]);

        // The same surface from an equation, and the Laplacian of a function on it.
        var surface = XGaFloat64VectorManifold.FromEquations(ga, 3,
            y => ((y[0] * y[0] + y[1] * y[1]).Sqrt() - 2).Pow(2) + y[2] * y[2]);
        var laplacian = surface.At(p.Position).Laplacian(y => y[0] * y[2]);

        Assert.Equal(Math.Cos(1) / (0.5 * (2 + 0.5 * Math.Cos(1))), gaussian, 1e-12);
        Assert.Equal(-5.438952, laplacian, 1e-6);
    }
}

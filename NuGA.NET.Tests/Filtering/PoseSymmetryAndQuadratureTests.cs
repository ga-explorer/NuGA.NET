using System.Numerics;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.SymmetryOperators.Filtering;
using Xunit;
using static NuGA.NET.Tests.Filtering.FilterTesting;

namespace NuGA.NET.Tests.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The symmetry of pose estimates and the best linear part of a function.</summary>
public class PoseSymmetryAndQuadratureTests
{
    private static readonly RealVector[] Tetrahedron = [V(2, 2, 2), V(2, -2, -2), V(-2, 2, -2), V(-2, -2, 2)];
    private static readonly RealVector[] Square = [V(1, 0), V(0, 1), V(-1, 0), V(0, -1)];

    private static bool IsDiagonal(bool[,] pattern) => Enumerable.Range(0, 36).All(k => pattern[k / 6, k % 6] == (k / 6 == k % 6));

    [Fact]
    public void SymmetriesOfMarkers()
    {
        var turn = new Random(1).Matrix(3, 3).QR().Q;
        var cube = Enumerable.Range(0, 8).Select(i => turn * V(2 * (i & 1) - 1, (i & 2) - 1, (i & 4) / 2 - 1)).ToArray();
        Assert.Equal(new[] { 24, 48, 8, 2, 8 }, new[] { Tetrahedron, cube, Square, Square[..1], Tetrahedron.Select(p => V(p[0], p[1], 2 * p[2])).ToArray() }
            .Select(p => PoseSymmetry.GetMarkerSymmetries(p).Count));
        Assert.Equal(4, PoseSymmetry.GetMarkerSymmetries(Square, [0, 1, 0, 1]).Count);
        // A square in space also has the reflection at its plane.
        Assert.Equal(16, PoseSymmetry.GetMarkerSymmetries(Square.Select(p => V(p[0], p[1], 0)).ToArray()).Count);
        foreach (var r in PoseSymmetry.GetMarkerSymmetries(cube))
            Assert.All(cube, p => Assert.Contains(cube, q => (r * p - q).L2Norm() < 1e-14));
    }

    [Theory]
    [InlineData(ErrorSide.Body)]
    [InlineData(ErrorSide.World)]
    public void CovarianceOfAPose(ErrorSide side)
    {
        var s = MotorStates.Create(Pga, side: side);
        var x = s.Exp(V(1, 2, 3, 0.4, -0.7, 0.3));
        var map = s.Decode(x);
        foreach (var shift in new[] { V(0, 0, 0), V(1, 2, 0) })
        {
            var markers = Tetrahedron.Select(p => p + shift).ToArray();
            var f = MotorFilter.Create(s.CreateGaussian(x, Covariance.FromVariance(6, 1e4)));
            var r = Covariance.FromVariance(3, 0.01);
            f.Update(side == ErrorSide.Body
                ? f.Measurements.Points(markers, markers.Select(map.MapPoint).ToArray(), r, Frame.World)
                : f.Measurements.Points(markers, markers.Select(p => map.Rotation.TransposeThisAndMultiply(p - map.Translation)).ToArray(), r));
            var symmetry = PoseSymmetry.Create(s, markers);
            Near(shift, symmetry.Center, 1e-15);
            Assert.Equal(24, symmetry.Group.Order);
            // Position and angles of the centre are two different modes, so they are not correlated.
            Assert.All(symmetry.Modes.Modes, m => Assert.Equal((3, 1), (m.IrrepDimension, m.Multiplicity)));
            Assert.True(symmetry.Modes.Modes.Count == 2 && IsDiagonal(symmetry.Pattern));
            Assert.True(symmetry.GetDefect(f.Covariance) < 1e-6);
            // Four markers with the variance 0.01, and Σ |p|² − p·pᵀ = 32.
            var p = symmetry.GetCenterCovariance(f.Covariance).Matrix;
            for (var i = 0; i < 6; i++) Assert.Equal(1, p[i, i] / (i < 3 ? 0.0025 : 0.01 / 32), 1e-4);
            Near(f.Covariance.Matrix, symmetry.Average(f.Covariance).Matrix, 1e-8);
            // Seen from another point than the centre, they are correlated.
            Assert.Equal(shift.L2Norm() > 0, f.Covariance.Matrix.SubMatrix(0, 3, 3, 3).Enumerate().Any(v => Math.Abs(v) > 1e-4));
        }
    }

    [Fact]
    public void PatternsOfOtherMarkers()
    {
        var (s, random) = (MotorStates.Create(Pga), new Random(3));
        (int, int)[] GetModes(PoseSymmetry p) => p.Modes.Modes.Select(m => (m.IrrepDimension, m.Multiplicity)).Order().ToArray();
        // Without a symmetry every entry can be different from zero.
        Assert.All(PoseSymmetry.Create(s, Enumerable.Range(0, 5).Select(_ => random.Vector(3)).ToArray()).Pattern.Cast<bool>(), Assert.True);
        // A square with the normal vector z: the errors of the position in the plane, along z, the tilt and the rotation in the plane.
        var square = Square.Select(p => (RealVector)V(p[0], p[1], 0)).ToArray();
        Assert.True(IsDiagonal(PoseSymmetry.Create(s, square).Pattern));
        Assert.Equal([(1, 1), (1, 1), (2, 1), (2, 1)], GetModes(PoseSymmetry.Create(s, square)));
        // A pyramid has no reflection at the plane of its base, so tilt and sideways motion are correlated.
        Assert.Equal([(1, 1), (1, 1), (2, 2)], GetModes(PoseSymmetry.Create(s, [.. square, V(0, 0, 1)])));
    }

    [Theory]
    [InlineData(0.01, 2.109, 28.0)]
    [InlineData(0.1, 1.777, 17.0)]
    [InlineData(0.3, 1.365, 11.9)]
    public void GainOfAnAmplifier(double power, double expected, double ratio)
    {
        // The travelling-wave tube of Example C.12.
        static RealVector Amplify(RealVector x)
        {
            var z = new Complex(x[0], x[1]);
            var p = x * x;
            var y = 2.1587 * z / (1 + 1.1517 * p) * Complex.FromPolarCoordinates(1, 4.0033 * p / (1 + 9.104 * p));

            return V(y.Real, y.Imaginary);
        }

        var part = Gaussian.OfVector(V(0, 0), Covariance.FromVariance(2, 0.5 * power)).GetBestLinearPart(Amplify, new VectorStates(2), 40);
        var g = part.Gain;
        Assert.Equal(g[0, 0], g[1, 1], 1e-14);
        Assert.Equal(-g[0, 1], g[1, 0], 1e-14);
        Assert.Equal(expected, Math.Sqrt(g[0, 0] * g[0, 0] + g[1, 0] * g[1, 0]), 2e-3);
        Assert.Equal(ratio, 10 * Math.Log10(part.LinearShare / (1 - part.LinearShare)), 0.06);
        Near(part.Covariance.Matrix, g * g.Transpose() * 0.5 * power + part.Distortion.Matrix, 1e-14);
    }

    [Fact]
    public void PolynomialsAndTwoChannels()
    {
        // For x³, the best line is 3·σ²·x, and the mean of x⁶ is 15·σ⁶.
        var cube = Gaussian.OfVector(V(0), Covariance.FromVariance(1, 0.7)).GetBestLinearPart(x => V(x[0] * x[0] * x[0]), new VectorStates(1), 4);
        Assert.Equal(2.1, cube.Gain[0, 0], 1e-13);
        Assert.Equal(15 * 0.343, cube.Covariance.Matrix[0, 0], 1e-12);
        Assert.Equal(0.6, cube.LinearShare, 1e-13);
        // Two channels with a common phase and correlated amplitudes.
        var random = new Random(4);
        var (a, b) = (random.Matrix(2, 2), random.Matrix(2, 2));
        var root = RealMatrix.Build.DenseOfMatrixArray(new[,] { { a, -b }, { b, a } });
        var g = Gaussian.OfVector(new DenseVector(4), new Covariance(root)).GetBestLinearPart(x =>
        {
            var (p, q) = (Math.Tanh(x[1] * x[1] + x[3] * x[3]), Math.Tanh(x[0] * x[0] + x[2] * x[2]));

            return V(p * x[0], q * x[1], p * x[2], q * x[3]);
        }, new VectorStates(4)).Gain;
        var j = DenseMatrix.Create(4, 4, (r, c) => r == c + 2 ? 1 : c == r + 2 ? -1 : 0);
        Near(g * j, j * g, 1e-13);
    }

    [Fact]
    public void ImagesOfFunctions()
    {
        // An angle with a large error, where the mean of the cosine is e^{−σ²/2}.
        var g = Gaussian.OfVector(V(0.3), Covariance.FromVariance(1, 1));
        var (to, exact) = (new VectorStates(2), Math.Exp(-0.5) * V(Math.Cos(0.3), Math.Sin(0.3)));
        RealVector F(RealVector x) => V(Math.Cos(x[0]), Math.Sin(x[0]));
        Near(exact, g.MapQuadrature(F, to, order: 12).Mean, 1e-9);
        Assert.True((g.MapUnscented(F, to).Mean - exact).L2Norm() > 1e-3);
        var flat = Gaussian.OfVector(V(1, 2), Covariance.FromMatrix(DenseMatrix.Create(2, 2, 1)));
        Assert.Equal(3, flat.GetQuadraturePoints(3).Count);
        Near(DenseMatrix.Create(2, 2, 1), flat.MapQuadrature(x => x, to).Covariance.Matrix, 1e-14);
        Assert.Throws<ArgumentOutOfRangeException>(() => Gaussian.OfVector(new DenseVector(9), Covariance.FromVariance(9, 1)).GetQuadraturePoints(8));
    }

    [Fact]
    public void UpdateWithQuadrature()
    {
        var start = Gaussian.OfVector(V(1, 0.5), Covariance.FromMatrix(DenseMatrix.CreateDiagonal(2, 2, i => i == 0 ? 0.3 : 0.2)));
        var (h, r) = (DenseMatrix.OfArray(new double[,] { { 1, 2 } }), Covariance.FromVariance(1, 0.1));
        // A linear measurement gives the exact filter.
        var exact = new LinearKalmanFilter(start.Mean, start.Covariance);
        exact.Predict(DenseMatrix.CreateIdentity(2), Covariance.FromVariance(2, 0.1));
        exact.Update(V(2.5), h, r);
        KalmanFilter<RealVector, VectorTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>> Create() => new(start, UpdateMode.Quadrature);

        var f = Create();
        f.PredictQuadrature(x => x, Covariance.FromVariance(2, 0.1), 3);
        f.Update(StateMeasurement.OfNumbers(start.States, x => h * x, V(2.5), r));
        Near(exact.Mean, f.Mean, 1e-13);
        Near(exact.Covariance.Matrix, f.Covariance.Matrix, 1e-13);
        Assert.Equal(exact.LogLikelihood, f.LogLikelihood, 1e-12);
        // The prediction of |x|² has the mean and the variance of the exact distribution, which the sigma points do not have.
        f = Create();
        var result = f.Update(StateMeasurement.OfNumbers(start.States, x => V(x * x), V(2), Covariance.Zero(1)));
        Assert.Equal(0.25, result.Innovation[0], 1e-13);
        Assert.Equal(0.25 / Math.Sqrt(4 * (0.3 + 0.25 * 0.2) + 2 * (0.09 + 0.04)), Math.Abs(result.NormalizedInnovation[0]), 1e-13);
        Assert.Single(f.Smooth());
    }
}

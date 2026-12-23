using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using MathNet.Numerics.LinearAlgebra.Factorization;
using NuGA.NET.Matrices;
using NuGA.NET.Matrices.MatrixFunctions;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Spaces;
using Xunit;

namespace NuGA.NET.Tests.QuadraticSpaceClasses;

/// <summary>
/// Regression tests for the accuracy of QuadraticSpaces. Each limit is a small multiple of the rounding error of the
/// inputs, and the earlier implementations exceeded it by several orders of magnitude or stopped with an exception.
/// </summary>
public class AccuracyTests
{
    private static double NextGaussian(Random random)
        => Math.Sqrt(-2 * Math.Log(1 - random.NextDouble())) * Math.Cos(2 * Math.PI * random.NextDouble());

    private static Matrix<double> RandomMatrix(Random random, int rows, int columns)
        => DenseMatrix.Create(rows, columns, (_, _) => NextGaussian(random));

    private static Vector<double> RandomVector(Random random, int n)
        => DenseVector.Create(n, _ => NextGaussian(random));

    private static Matrix<double> RandomRotation(Random random, int n)
    {
        var q = RandomMatrix(random, n, n).QR().Q;
        if (q.Determinant() < 0) q.SetColumn(0, -q.Column(0));

        return q;
    }

    private static double RelativeError(Matrix<double> actual, Matrix<double> expected)
        => (actual - expected).FrobeniusNorm() / expected.FrobeniusNorm();


    [Theory]
    [InlineData(1.0)]
    [InlineData(1e3)]
    [InlineData(1e5)]
    public void RoundsFarFromTheOriginKeepCenterAndRadius(double distance)
    {
        var random = new Random(1);
        const int n = 3;
        var canonical = CanonicalCGaGeometricSpace.Create(n);
        var witt = WittCGaGeometricSpace.Create(n);
        var euclidean = EuclideanQuadraticSpace.Euclidean(n);

        for (var trial = 0; trial < 100; trial++)
        {
            var direction = RandomVector(random, n);
            var center = direction * (distance / direction.L2Norm());
            var squaredRadius = 0.5 + random.NextDouble();
            var directions = RandomMatrix(random, n, 1 + trial % n).QR(QRMethod.Thin).Q;
            var attitude = euclidean.Subspace(directions);

            // A rounding error of the coordinates moves the round by about distance·ε. If the attitude is nearly
            // orthogonal to the centre, then the orthonormal basis of the blade contains a point that is farther away.
            var cosine = directions.TransposeThisAndMultiply(center / distance).L2Norm();
            var limit = 4e-14 * distance * (1 + 1 / Math.Max(cosine, 1 / distance));

            var a = canonical.DecodeOpnsRound(canonical.OpnsRound(center, attitude, squaredRadius));
            Assert.InRange((a.Center - center).L2Norm(), 0, limit);
            Assert.InRange(Math.Abs(a.SquaredRadius - squaredRadius), 0, limit * distance);

            var b = witt.DecodeOpnsRound(witt.OpnsRound(center, attitude, squaredRadius));
            Assert.InRange((b.Center - center).L2Norm(), 0, limit);
            Assert.InRange(Math.Abs(b.SquaredRadius - squaredRadius), 0, limit * distance);
        }
    }

    [Theory]
    [InlineData(1e-2)]
    [InlineData(1e-3)]
    public void ProjectionFixesSubspacesNearTheRadical(double angle)
    {
        var random = new Random(2);
        var space = CanonicalQuadraticSpace.FromSignature(3, 0, 2);

        for (var trial = 0; trial < 100; trial++)
        {
            // Two vectors at a small angle to the radical span(e₄, e₅)
            var basis = RandomMatrix(random, 5, 2);
            for (var i = 0; i < 3; i++)
                for (var j = 0; j < 2; j++)
                    basis[i, j] *= angle;

            var conditionNumber = basis.SubMatrix(0, 3, 0, 2).ConditionNumber() * basis.SubMatrix(3, 2, 0, 2).ConditionNumber();
            if (conditionNumber > 100) continue;

            var projection = space.Subspace(basis).GetProjectionMatrix();
            Assert.InRange(RelativeError(projection * basis, basis), 0, 1e-14 * conditionNumber / angle);
        }
    }

    [Theory]
    [InlineData(1e-9)]
    [InlineData(1e-3)]
    [InlineData(1.0)]
    [InlineData(Math.PI - 1e-3)]
    [InlineData(Math.PI - 1e-9)]
    public void RotationLogarithmKeepsTheAngle(double angle)
    {
        var random = new Random(3);
        for (var n = 4; n <= 7; n++)
            for (var trial = 0; trial < 20; trial++)
            {
                var frame = RandomRotation(random, n);
                var u = frame.Column(0);
                var v = frame.Column(1);
                var plane = u.OuterProduct(u) + v.OuterProduct(v);
                var generator = v.OuterProduct(u) - u.OuterProduct(v);
                var rotation = DenseMatrix.CreateIdentity(n) + Math.Sin(angle) * generator - 2 * Math.Pow(Math.Sin(angle / 2), 2) * plane;

                var logarithm = rotation.LogOfOrthogonal();

                // A rounding error ε of the rotation changes the logarithm by about ε.
                Assert.InRange((logarithm - angle * generator).FrobeniusNorm(), 0, 1e-14 * n);
                Assert.Equal(0.0, (logarithm + logarithm.Transpose()).FrobeniusNorm());
            }
    }

    [Fact]
    public void LogarithmOfReflectionThrows()
    {
        var reflection = DenseMatrix.CreateIdentity(4);
        reflection[2, 2] = -1;

        Assert.Throws<ArgumentException>(() => reflection.LogOfOrthogonal());
    }

    [Theory]
    [InlineData(1e-8)]
    [InlineData(1e-3)]
    [InlineData(1.0)]
    [InlineData(10.0)]
    public void BoostLogarithmKeepsTheRapidity(double rapidity)
    {
        var metric = DenseVector.OfArray([1.0, -1.0]);
        var boost = DenseMatrix.OfArray(new[,]
        {
            { Math.Cosh(rapidity), Math.Sinh(rapidity) },
            { Math.Sinh(rapidity), Math.Cosh(rapidity) }
        });

        var logarithm = boost.LogOfMetricOrthogonal(metric);

        Assert.InRange(Math.Abs(logarithm[1, 0] - rapidity) / rapidity, 0, 1e-14);
        Assert.InRange(Math.Abs(logarithm[0, 1] - rapidity) / rapidity, 0, 1e-14);
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void AlignBasesReturnsTheMap(bool orthonormal)
    {
        var random = new Random(4);
        for (var n = 2; n <= 6; n++)
            for (var k = 1; k <= n; k++)
            {
                var source = RandomMatrix(random, n, k);
                if (orthonormal) source = source.QR(QRMethod.Thin).Q;

                var target = RandomRotation(random, n) * source;
                var limit = 1e-14 * n * source.ConditionNumber();

                foreach (var (aligned, map) in new[]
                         {
                             EuclideanQuadraticSpace.Euclidean(n).AlignBases(source, target),
                             CanonicalQuadraticSpace.Euclidean(n).AlignBases(source, target)
                         })
                {
                    Assert.InRange(RelativeError(aligned, target), 0, limit);
                    Assert.InRange(RelativeError(map * source, target), 0, limit);
                    Assert.InRange(RelativeError(map.TransposeThisAndMultiply(map), DenseMatrix.CreateIdentity(n)), 0, 1e-14 * n);
                }
            }
    }

    [Fact]
    public void ReciprocalBasisOfNearlyDependentVectors()
    {
        var random = new Random(5);
        var basis = RandomMatrix(random, 6, 3);
        basis.SetColumn(2, basis.Column(0) + 1e-6 * basis.Column(2));

        var reciprocal = EuclideanQuadraticSpace.Euclidean(6).GetReciprocalFrame(basis);

        // The condition number is about 1e6, so a method that inverts the Gram matrix has an error of about 1e-4.
        Assert.InRange((reciprocal.TransposeThisAndMultiply(basis) - DenseMatrix.CreateIdentity(3)).FrobeniusNorm(), 0, 1e-8);
    }

    [Theory]
    [InlineData(0)]
    [InlineData(155)]
    [InlineData(300)]
    [InlineData(-170)]
    [InlineData(-290)]
    public void SafeSvdDecomposesHugeAndTinyMatrices(int exponent)
    {
        var random = new Random(6);
        for (var trial = 0; trial < 500; trial++)
        {
            var m = 2 + trial % 5;
            var n = 2 + trial / 5 % 5;
            var unit = RandomMatrix(random, m, n);
            var matrix = unit * Math.Pow(10, exponent);

            var svd = matrix.SafeSvd();
            Assert.InRange(RelativeError(svd.U * (svd.W / Math.Pow(10, exponent)) * svd.VT, unit), 0, 1e-14);
            Assert.Equal(Math.Min(m, n), svd.Rank);

            var values = matrix.SafeSvd(false);
            Assert.InRange((values.S - svd.S).AbsoluteMaximum() / svd.S[0], 0, 1e-14);
        }
    }

    [Fact]
    public void SafeSvdRejectsNonFiniteEntries()
    {
        var matrix = DenseMatrix.CreateIdentity(3);
        matrix[1, 2] = double.NaN;

        Assert.Throws<MathNet.Numerics.NonConvergenceException>(() => matrix.SafeSvd());
    }
}

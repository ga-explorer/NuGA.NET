using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Spaces;
using Xunit;

namespace NuGA.NET.Tests.QuadraticSpaceClasses;

/// <summary>
/// Number and accuracy of the reflections of a similitude that is built from an isometry matrix. The smallest number is
/// rank(A − I) for a non-degenerate metric (Scherk's theorem), two more if the span of the normals is totally isotropic,
/// and one more for each dimension of im(A − I) in the radical. The Python file test_reflection_count.py checks the same
/// cases.
/// </summary>
public class ReflectionCountTests
{
    private const double Epsilon = 2.220446049250313e-16;

    private static double NextGaussian(Random random)
        => Math.Sqrt(-2 * Math.Log(1 - random.NextDouble())) * Math.Cos(2 * Math.PI * random.NextDouble());

    private static Matrix<double> RandomMatrix(Random random, int n)
        => DenseMatrix.Create(n, n, (_, _) => NextGaussian(random));

    private static Matrix<double> Identity(int n) => DenseMatrix.CreateIdentity(n);

    private static Matrix<double> DiagonalMetric(int p, int q, int r = 0)
        => DenseMatrix.CreateDiagonal(p + q + r, p + q + r, i => i < p ? 1 : i < p + q ? -1 : 0);

    /// <summary>Metric of a Witt space: hyperbolic pairs, then the remaining positive directions.</summary>
    private static Matrix<double> WittMetric(int p, int q)
    {
        var metric = Identity(p + q);
        for (var i = 0; i < 2 * q; i += 2)
        {
            metric[i, i] = metric[i + 1, i + 1] = 0;
            metric[i, i + 1] = metric[i + 1, i] = 1;
        }

        return metric;
    }

    private static Matrix<double> Reflection(Vector<double> normal, Matrix<double> metric)
    {
        var covector = metric * normal;

        return Identity(normal.Count) - 2 / covector.DotProduct(normal) * normal.OuterProduct(covector);
    }

    private static Matrix<double> RandomReflectionProduct(Random random, Matrix<double> metric, int count)
    {
        var n = metric.RowCount;
        var product = Identity(n);
        while (count > 0)
        {
            Vector<double> normal = DenseVector.Create(n, _ => NextGaussian(random));
            var covector = metric * normal;
            if (Math.Abs(covector.DotProduct(normal)) < 0.25 * normal.L2Norm() * covector.L2Norm())
                continue;

            product *= Reflection(normal, metric);
            count--;
        }

        return product;
    }

    /// <summary>The factors have the expected number and reproduce the matrix up to its condition number.</summary>
    private static void Check(
        Matrix<double> isometry, int count, Matrix<double> rebuilt, int expectedCount, double limit = 200)
    {
        var norm = Math.Max(1, isometry.L2Norm());

        Assert.Equal(expectedCount, count);
        Assert.True((rebuilt - isometry).FrobeniusNorm() <= limit * Epsilon * isometry.RowCount * norm * norm);
    }

    private static void Check(
        CanonicalQuadraticSpace space, Matrix<double> isometry, int expectedCount, double limit = 200)
    {
        var similitude = space.SimilitudeFromIsometryMatrix(isometry, 1);
        Check(isometry, similitude.Count, similitude.GetIsometryMatrix(), expectedCount, limit);
    }

    [Theory]
    [InlineData(3, 0)]
    [InlineData(0, 4)]
    [InlineData(6, 0)]
    [InlineData(1, 1)]
    [InlineData(2, 1)]
    [InlineData(4, 1)]
    [InlineData(2, 2)]
    [InlineData(3, 3)]
    [InlineData(5, 2)]
    public void ProductsOfReflectionsAreRecoveredWithTheSameCount(int p, int q)
    {
        var random = new Random(11);
        var space = CanonicalQuadraticSpace.FromSignature(p, q, 0);
        var metric = DiagonalMetric(p, q);
        var n = space.Dimensions;

        for (var count = 0; count <= n; count++)
        for (var trial = 0; trial < 5; trial++)
            Check(space, RandomReflectionProduct(random, metric, count), count);

        // More than n reflections are reduced to at most n, with the same parity.
        foreach (var count in new[] { n + 1, n + 4 })
        {
            var isometry = RandomReflectionProduct(random, metric, count);
            Check(space, isometry, (count - n) % 2 == 0 ? n : n - 1, 2000);
        }
    }

    [Theory]
    [InlineData(2, 0, 1)]
    [InlineData(3, 0, 1)]
    [InlineData(1, 1, 1)]
    [InlineData(2, 1, 1)]
    [InlineData(2, 0, 2)]
    [InlineData(3, 1, 2)]
    public void DegenerateMetricsNeedAtMostNReflections(int p, int q, int r)
    {
        var random = new Random(12);
        var space = CanonicalQuadraticSpace.FromSignature(p, q, r);
        var metric = DiagonalMetric(p, q, r);

        for (var count = 0; count < space.Dimensions + 3; count++)
        for (var trial = 0; trial < 5; trial++)
        {
            var isometry = RandomReflectionProduct(random, metric, count);
            var actualCount = space.SimilitudeFromIsometryMatrix(isometry, 1).Count;

            Assert.InRange(actualCount, 0, Math.Min(space.Dimensions, count));
            Assert.Equal(count % 2, actualCount % 2);
            Check(space, isometry, actualCount, 2000);
        }
    }

    [Fact]
    public void EverySpaceClassGivesTheSmallestCount()
    {
        const int n = 5;
        var random = new Random(13);
        var frame = RandomMatrix(random, n) + 3 * Identity(n);
        var sylvesterMetric = frame.Transpose() * DiagonalMetric(3, 2) * frame;

        var grassmann = GrassmannSpace.Grassmann(n);
        var euclidean = EuclideanQuadraticSpace.Euclidean(n);
        var sylvester = SylvesterQuadraticSpace.Sylvester(sylvesterMetric);

        for (var count = 0; count <= n; count++)
        {
            var isometry = RandomReflectionProduct(random, Identity(n), count);
            var grassmannSimilitude = grassmann.SimilitudeFromIsometryMatrix(isometry, 1);
            Check(isometry, grassmannSimilitude.Count, grassmannSimilitude.GetIsometryMatrix(), count);
            var euclideanSimilitude = euclidean.SimilitudeFromIsometryMatrix(isometry, 1);
            Check(isometry, euclideanSimilitude.Count, euclideanSimilitude.GetIsometryMatrix(), count);

            foreach (var (p, q) in new[] { (3, 2), (4, 1) })
            {
                isometry = RandomReflectionProduct(random, WittMetric(p, q), count);
                var wittSimilitude = WittQuadraticSpace.Witt(p, q).SimilitudeFromIsometryMatrix(isometry, 1);
                Check(isometry, wittSimilitude.Count, wittSimilitude.GetIsometryMatrix(), count, 2000);
            }

            isometry = RandomReflectionProduct(random, sylvesterMetric, count);
            var sylvesterSimilitude = sylvester.SimilitudeFromIsometryMatrix(isometry, 1);
            Check(isometry, sylvesterSimilitude.Count, sylvesterSimilitude.GetIsometryMatrix(), count, 2000);
        }
    }

    [Theory]
    [InlineData(1.0)]
    [InlineData(1e-4)]
    [InlineData(1e-8)]
    [InlineData(1e-12)]
    public void MotorsOfProjectiveGeometricAlgebra(double angle)
    {
        var space = CanonicalQuadraticSpace.FromSignature(3, 0, 1);

        var translation = Identity(4);
        translation.SetRow(3, [0.5, -2.0, 1.0, 1.0]);
        Check(space, translation, 2);

        // A translation in the plane of the rotation only moves the axis. A translation along the axis gives a screw.
        var turn = Identity(4);
        turn[0, 0] = turn[1, 1] = Math.Cos(angle);
        turn[1, 0] = Math.Sin(angle);
        turn[0, 1] = -turn[1, 0];
        turn[3, 0] = 0.3;
        turn[3, 1] = -1;
        Check(space, turn, 2);

        turn[3, 2] = 2;
        Check(space, turn, 4);
    }

    [Theory]
    [InlineData(1e-8)]
    [InlineData(1.0)]
    [InlineData(10.0)]
    public void BoostsKeepTheirAccuracy(double rapidity)
    {
        var random = new Random(14);
        var space = CanonicalQuadraticSpace.FromSignature(4, 1, 0);
        var boost = Identity(5);
        boost[0, 0] = boost[4, 4] = Math.Cosh(rapidity);
        boost[0, 4] = boost[4, 0] = Math.Sinh(rapidity);
        Check(space, boost, 2);

        for (var trial = 0; trial < 10; trial++)
        {
            var rotation = Identity(5);
            rotation.SetSubMatrix(0, 0, RandomMatrix(random, 4).QR().Q);
            var isometry = boost * rotation;
            var count = space.SimilitudeFromIsometryMatrix(isometry, 1).Count;

            Assert.InRange(count, 0, 5);
            Check(space, isometry, count);
        }
    }

    [Fact]
    public void TwoMoreReflectionsForAnIsotropicImage()
    {
        // exp(u ∧ v) with orthogonal null vectors u and v: rank(A − I) = 2, but every vector of the image is null.
        var space = CanonicalQuadraticSpace.FromSignature(2, 2, 0);
        Vector<double> u = DenseVector.OfArray([1, 0, 1, 0]);
        Vector<double> v = DenseVector.OfArray([0, 1, 0, 1]);
        var generator = (u.OuterProduct(v) - v.OuterProduct(u)) * DiagonalMetric(2, 2);

        Check(space, Identity(4) + 0.7 * generator, 4);
    }

    [Fact]
    public void NullTranslationInThreeDimensionsNeedsFourReflections()
    {
        // The only isometries that need more than n reflections.
        var translation = Identity(3);
        translation[2, 0] = translation[2, 1] = 1;

        Check(CanonicalQuadraticSpace.FromSignature(1, 1, 1), translation, 4);
    }

    [Theory]
    [InlineData(30)]
    [InlineData(100)]
    public void LargeOrthogonalMatrices(int n)
    {
        var isometry = RandomMatrix(new Random(15), n).QR().Q;
        var isImproper = isometry.Determinant() < 0;
        var similitude = EuclideanQuadraticSpace.Euclidean(n).SimilitudeFromIsometryMatrix(isometry, 1);

        Check(isometry, similitude.Count, similitude.GetIsometryMatrix(), isImproper == (n % 2 == 1) ? n : n - 1, 1);
    }

    [Fact]
    public void MatricesWithoutAFactorisationAreRejected()
    {
        var degenerate = CanonicalQuadraticSpace.FromSignature(2, 0, 1);
        Assert.ThrowsAny<Exception>(
            (Action)(() => degenerate.SimilitudeFromIsometryMatrix(DenseMatrix.OfDiagonalArray([1, 1, 2]), 1)));

        // The rounding errors of this matrix are larger than its small eigenvalue, so no factorisation can reproduce it.
        var space = CanonicalQuadraticSpace.FromSignature(2, 1, 0);
        var product = Reflection(DenseVector.OfArray([1.0, 0.0, 1 - 1e-9]), DiagonalMetric(2, 1)) *
                      Reflection(DenseVector.OfArray([0.6, 0.8, 1 - 1e-9]), DiagonalMetric(2, 1));
        Assert.ThrowsAny<Exception>((Action)(() => space.SimilitudeFromIsometryMatrix(product, 1)));
    }
}

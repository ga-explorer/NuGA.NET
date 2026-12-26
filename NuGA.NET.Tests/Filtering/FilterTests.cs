using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using Xunit;
using static NuGA.NET.Tests.Filtering.FilterTesting;

namespace NuGA.NET.Tests.Filtering;

using CanonicalSimilitudeTangent = SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>;
using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>Helpers of the filter tests.</summary>
internal static class FilterTesting
{
    public static readonly PGaGeometricSpace Pga = PGaGeometricSpace.Create(3);
    public static readonly CanonicalCGaGeometricSpace Cga = CanonicalCGaGeometricSpace.Create(3);
    public static readonly WittCGaGeometricSpace Witt = WittCGaGeometricSpace.Create(3);

    public static RealVector V(params double[] x) => DenseVector.OfArray(x);

    public static double Normal(this Random random) => MathNet.Numerics.Distributions.Normal.Sample(random, 0, 1);

    public static RealVector Vector(this Random random, int n, double scale = 1) => DenseVector.Create(n, _ => scale * random.Normal());

    public static RealMatrix Matrix(this Random random, int n, int m) => DenseMatrix.Create(n, m, (_, _) => random.Normal());

    public static void Near(RealMatrix expected, RealMatrix actual, double tolerance)
        => Assert.True((expected - actual).L2Norm() <= tolerance, $"error {(expected - actual).L2Norm():E2}\n{expected}\n{actual}");

    public static void Near(RealVector expected, RealVector actual, double tolerance)
        => Assert.True((expected - actual).L2Norm() <= tolerance, $"error {(expected - actual).L2Norm():E2}\n{expected}\n{actual}");

    /// <summary>The coordinates, the derivatives and the rates of a state space, against differences.</summary>
    public static void CheckStates<TValue, TTangent>(StateSpace<TValue, TTangent> s, TValue x, Random random, bool hasFixedBases = true)
    {
        var (n, h) = (s.Dimension, 1e-6);
        x = s.Check(x);
        var d = random.Vector(n, 0.3);
        var y = s.Move(x, d);
        Near(d, s.Difference(x, y), 1e-12);
        RealVector Unit(int i, double size) => new DenseVector(n) { [i] = size };

        var move = DenseMatrix.OfColumns(Enumerable.Range(0, n).Select(i =>
            (s.Difference(y, s.Move(x, d + Unit(i, h))) - s.Difference(y, s.Move(x, d - Unit(i, h)))) / (2 * h)));
        Near(move, s.GetMoveDerivative(x, d), 1e-7);

        var start = DenseMatrix.OfColumns(Enumerable.Range(0, n).Select(i =>
            (s.Difference(s.Move(x, Unit(i, h)), y) - s.Difference(s.Move(x, Unit(i, -h)), y)) / (2 * h)));
        var actual = s.GetStartDerivative(x, d);
        // The bases of a subspace are not parallel along a geodesic, so only the length of the change can be compared.
        if (hasFixedBases) Near(start, actual, 1e-7);

        var rates = random.Matrix(n, 4);
        Near(rates, s.ReadRates(s.WithRates(x, rates)).Rates, 1e-12);
    }
}

/// <summary>The linear filter, the covariances and the state spaces.</summary>
public class FilterTests
{
    private static RealMatrix Dense(double[,] a) => DenseMatrix.OfArray(a);

    // ------------------------------------------------------------------------------------------------ linear filter

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void LinearFilterAndSmootherMatchTheLeastSquaresSolution(bool isUnknown)
    {
        var random = new Random(3);
        const int n = 3, steps = 6;
        var (f, h) = (DenseMatrix.CreateIdentity(n) + 0.1 * random.Matrix(n, n), random.Matrix(2, n));
        var filter = new LinearKalmanFilter(V(1, 2, 3), isUnknown ? Covariance.UnknownIn(n) : Covariance.FromVariance(n, 4));
        var rows = new List<RealVector>();
        var values = new List<double>();

        void AddRows(RealMatrix block, int k, RealVector target, double deviation, RealMatrix? previous = null)
        {
            for (var i = 0; i < block.RowCount; i++)
            {
                var row = new DenseVector(n * steps);
                for (var j = 0; j < n; j++)
                {
                    row[k * n + j] = block[i, j] / deviation;
                    if (previous is not null) row[(k - 1) * n + j] = -previous[i, j] / deviation;
                }

                rows.Add(row);
                values.Add(target[i] / deviation);
            }
        }

        if (!isUnknown) AddRows(DenseMatrix.CreateIdentity(n), 0, V(1, 2, 3), 2);
        for (var k = 0; k < steps; k++)
        {
            var z = random.Vector(2);
            filter.Update(z, h, Covariance.FromVariance(2, 0.09));
            AddRows(h, k, z, 0.3);
            if (k == steps - 1) break;

            var c = random.Vector(n);
            filter.Predict(f, Covariance.FromVariance(n, 0.25), c);
            AddRows(DenseMatrix.CreateIdentity(n), k + 1, c, 0.5, f);
        }

        var a = DenseMatrix.OfRowVectors(rows);
        var covariance = a.TransposeThisAndMultiply(a).Inverse();
        var solution = covariance * a.TransposeThisAndMultiply(DenseVector.OfEnumerable(values));
        var path = filter.Smooth();
        for (var k = 0; k < steps; k++)
        {
            Near(solution.SubVector(k * n, n), path[k].Mean, 1e-11);
            Near(covariance.SubMatrix(k * n, n, k * n, n), path[k].Covariance.Matrix, 1e-11);
        }

        Near(path[^1].Mean, filter.Mean, 1e-14);
    }

    [Fact]
    public void UpdateIsAProjectionOnTheMeasurementBlade()
    {
        var random = new Random(4);
        var a = random.Matrix(4, 4);
        var filter = new LinearKalmanFilter(V(1, 1, 1, 1), Covariance.FromMatrix(a.TransposeAndMultiply(a)));
        var (h, z, r) = (random.Matrix(2, 4), random.Vector(2), Covariance.FromDeviations(0.3, 0.1));
        var blade = filter.AsBlade(z, h, r);
        var s = h * filter.Covariance.Matrix * h.Transpose() + r.Matrix;
        Assert.Equal(Math.Sqrt(s.Determinant()), Math.Abs(blade.MeasurementBlade.Weight), 1e-12);

        var result = filter.Update(z, h, r);
        Near(filter.Mean, blade.Estimate, 1e-13);
        Near(filter.Covariance.Matrix, blade.Covariance.Matrix, 1e-13);
        Assert.Equal(result.LogLikelihood, blade.LogLikelihood, 1e-12);
        Assert.Equal(result.NormalizedInnovationSquared, blade.DataVector.DotProduct(blade.DataVector), 1e-12);
        Assert.Equal(-0.5 * (blade.Innovation * s.Inverse() * blade.Innovation + Math.Log(s.Determinant()) + 2 * Math.Log(2 * Math.PI)),
            result.LogLikelihood, 1e-12);
    }

    [Fact]
    public void ExactMissingAndContradictoryMeasurements()
    {
        var filter = new LinearKalmanFilter(V(0, 0), Covariance.FromVariance(2, 1));
        var one = DenseMatrix.CreateIdentity(2);

        filter.Update(V(double.NaN, 3), one, Covariance.FromDeviations(1, 0));
        Near(V(0, 3), filter.Mean, 1e-15);
        Near(Dense(new double[,] { { 1, 0 }, { 0, 0 } }), filter.Covariance.Matrix, 1e-15);

        // The same exact measurement again says nothing new, and another one contradicts it.
        Assert.Equal(0, filter.Update(V(3), Dense(new double[,] { { 0, 1 } }), Covariance.Zero(1)).DegreesOfFreedom);
        Assert.Throws<InvalidOperationException>(() => filter.Update(V(3.1), Dense(new double[,] { { 0, 1 } }), Covariance.Zero(1)));

        var outlier = filter.Update(V(100, 3), one, Covariance.FromVariance(2, 0.01), gate: 0.999);
        Assert.False(outlier.IsAccepted);
        Near(V(0, 3), filter.Mean, 1e-15);
    }

    [Fact]
    public void UnknownDirectionsBecomeKnownOneByOne()
    {
        var filter = new LinearKalmanFilter(V(0, 0, 0), Covariance.UnknownIn(3));
        filter.Update(V(2), Dense(new double[,] { { 1, 1, 0 } }), Covariance.FromVariance(1, 0.04));
        Assert.Equal(2, filter.Covariance.Unknown.ColumnCount);
        Assert.Equal([double.PositiveInfinity, double.PositiveInfinity, double.PositiveInfinity], filter.Covariance.Deviations);
        filter.Update(V(0), Dense(new double[,] { { 1, -1, 0 } }), Covariance.FromVariance(1, 0.04));
        Near(V(1, 1), filter.Mean.SubVector(0, 2), 1e-14);
        Assert.Equal(double.PositiveInfinity, filter.Covariance.Deviations[2]);
        Assert.Equal(0.1 * Math.Sqrt(2), filter.Covariance.Deviations[0], 1e-14);
    }

    [Fact]
    public void CovarianceRejectsMatricesThatAreNotCovariances()
    {
        Assert.Throws<ArgumentException>(() => Covariance.FromMatrix(Dense(new double[,] { { 1, 2 }, { 2, 1 } })));
        Assert.Throws<ArgumentException>(() => Covariance.FromMatrix(Dense(new double[,] { { 1, 0.5 }, { 0, 1 } })));
        var p = Dense(new[,] { { 4e-12, 1e-3 }, { 1e-3, 1e6 } });
        Near(p, Covariance.FromMatrix(p).Matrix, 1e-9);
        Assert.Equal(double.PositiveInfinity, Covariance.FromDeviations(1, 0).NormalizedSquare(V(1, 1)));
        Assert.Equal(4, Covariance.FromDeviations(1, 0).NormalizedSquare(V(2, 0)), 1e-14);
    }

    // ------------------------------------------------------------------------------------------------- state spaces

    [Fact]
    public void ChangesOfVersors()
    {
        var random = new Random(5);
        foreach (var side in new[] { ErrorSide.Body, ErrorSide.World })
        {
            foreach (var group in new[] { TransformationGroup.Translation, TransformationGroup.Rotation, TransformationGroup.Rigid })
            {
                var p = MotorStates.Create(Pga, group, side);
                CheckStates(p, p.Exp(random.Vector(p.Dimension, 0.7)), random);
                var c = MotorStates.Create(Cga, group, side);
                CheckStates(c, c.Exp(random.Vector(c.Dimension, 0.7)), random);
            }

            var s = MotorStates.Create(Witt, TransformationGroup.Similarity, side);
            CheckStates(s, s.Exp(random.Vector(7, 0.7)), random);
            var o = VersorStates.Create(CanonicalQuadraticSpace.FromSignature(2, 1, 1), side: side);
            CheckStates(o, o.Exp(random.Vector(6, 0.3)), random);
        }
    }

    [Fact]
    public void ChangesOfSubspaces()
    {
        var random = new Random(6);
        var euclidean = EuclideanQuadraticSpace.Euclidean(5);
        var m = random.Matrix(5, 5);
        var dense = SylvesterQuadraticSpace.Sylvester(m.TransposeAndMultiply(m) + DenseMatrix.CreateIdentity(5));

        void Check<TSpace, TSub, TBiv, TSim>(QuadraticSpace<TSpace, TSub, TBiv, TSim> space)
            where TSpace : QuadraticSpace<TSpace, TSub, TBiv, TSim>
            where TSub : QuadraticSubspace<TSpace, TSub, TBiv, TSim>
            where TBiv : QuadraticBivector<TSpace, TSub, TBiv, TSim>
            where TSim : QuadraticSimilitude<TSpace, TSub, TBiv, TSim>
        {
            var x = space.Subspace(random.Matrix(5, 2), 1.5);
            var s = SubspaceStates.Create(space, 2);
            CheckStates(s, x, random, false);

            // The derivative of the squared length does not depend on the bases.
            var d = random.Vector(6, 0.3);
            var y = s.Move(x, d);
            const double h = 1e-6;
            var expected = DenseVector.Create(6, i =>
            {
                var e = new DenseVector(6) { [i] = h };
                var (a, b) = (s.Difference(s.Move(x, e), y), s.Difference(s.Move(x, -e), y));

                return (a.DotProduct(a) - b.DotProduct(b)) / (2 * h);
            });
            Near(expected, 2 * d * s.GetStartDerivative(x, d), 1e-7);

            var c = random.Matrix(5, 5) * 0.1;
            var motion = SubspaceStates.CreateWithVelocity(space, 2);
            CheckStates(motion, (x, space.BivectorFromCoefficientsMatrix(c - c.Transpose())), random, false);
        }

        Check(euclidean);
        Check(dense);
        var product = new ProductStates<RealVector, VectorTangent<EuclideanSubspace,
            EuclideanBivector, EuclideanSimilitude>,
            CanonicalSimilitude, CanonicalSimilitudeTangent>(
            new VectorStates(2), MotorStates.Create(Pga));
        CheckStates(product, (V(1, 2), Pga.Translation(V(1, 2, 3))), random);
    }

    [Fact]
    public void ProductsAndInversesOfUncertainVersors()
    {
        var random = new Random(7);
        var s = MotorStates.Create(Cga, TransformationGroup.Similarity);
        var a = new Gaussian<CanonicalSimilitude, CanonicalSimilitudeTangent>(
            s, s.Exp(random.Vector(7, 0.6)), Covariance.FromVariance(7, 1e-4));
        var b = a.Moved(random.Vector(7, 0.5));

        var body = a.Compose(b);
        var world = a.WithSide(ErrorSide.World).Compose(b.WithSide(ErrorSide.World)).WithSide(ErrorSide.Body);
        Near(body.Covariance.Matrix, world.Covariance.Matrix, 1e-15);
        Near(a.Map(x => x.GetInverse(), s).Covariance.Matrix, a.Inverse().Covariance.Matrix, 1e-15);
        Near(a.MapUnscented(x => x.GetInverse(), s).Covariance.Matrix, a.Inverse().Covariance.Matrix, 1e-14);

        // The density has the same value on both sides of the conversion, up to the volume of the coordinates.
        var y = a.Sample(random);
        Assert.Equal(a.GetDistance(y), a.WithSide(ErrorSide.World).GetDistance(y), 1e-10);
        var fused = a.Fuse(a);
        Near(0.5 * a.Covariance.Matrix, fused.Covariance.Matrix, 1e-16);
    }

    /// <summary>
    /// Two pairs of equal sensors see the first two coordinates of an unknown start. The exact results come from a calculation with 60 digits.
    /// </summary>
    [Fact]
    public void PartOfAnUnknownStartThatNoSensorSeesYet()
    {
        var f = DenseMatrix.OfArray(new[,] { { 1, 0.1, 0 }, { 0, 1, 0.1 }, { 0, 0, 0.9 } });
        var h = DenseMatrix.OfArray(new double[,] { { 1, 0, 0 }, { 0, 1, 0 }, { 1, 0, 0 }, { 0, 1, 0 } });
        var filter = new LinearKalmanFilter(new DenseVector(3), Covariance.UnknownIn(3));
        foreach (var expected in new[] { [0.025, 0.025, double.PositiveInfinity], new[] { 0.020840266223, 0.025, 12.2466306156 } })
        {
            filter.Predict(f, Covariance.FromVariance(3, 0.1));
            filter.Update(new DenseVector(4), h, Covariance.FromVariance(4, 0.05));
            for (var i = 0; i < 3; i++)
            {
                var variance = Math.Pow(filter.Covariance.Deviations[i], 2);
                Assert.True(variance == expected[i] || Math.Abs(variance / expected[i] - 1) < 1e-10, $"{variance} {expected[i]}");
            }
        }
    }
}

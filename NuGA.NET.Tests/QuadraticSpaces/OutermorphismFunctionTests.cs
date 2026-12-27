using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using Xunit;
using static NuGA.NET.QuadraticSpaces.Outermorphisms.OutermorphismKinds;

namespace NuGA.NET.Tests.QuadraticSpaceClasses;

/// <summary>
/// Decompositions, functions, classification and generators of outermorphisms, and fits of maps to simulated measurements.
/// </summary>
public class OutermorphismFunctionTests
{
    private readonly Random _random = new(11);

    private Matrix<double> Draw(int m, int n) => DenseMatrix.Create(m, n, (_, _) => Normal());

    private Vector<double> Draw(int n) => DenseVector.Create(n, _ => Normal());

    private double Normal() => MathNet.Numerics.Distributions.Normal.Sample(_random, 0, 1);

    private static void Near(Matrix<double> a, Matrix<double> b, double tolerance = 1e-10)
        => Assert.True((a - b).FrobeniusNorm() <= tolerance * Math.Max(1e-300, Math.Max(a.FrobeniusNorm(), b.FrobeniusNorm())), $"{a}{b}");

    private static void Near(Vector<double> a, Vector<double> b, double tolerance = 1e-10) => Near(a.ToColumnMatrix(), b.ToColumnMatrix(), tolerance);

    private static void Near(double a, double b, double tolerance = 1e-10)
        => Assert.True(Math.Abs(a - b) <= tolerance * Math.Max(Math.Abs(a), Math.Abs(b)), $"{a} {b}");

    private SylvesterQuadraticSpace Definite(int n)
    {
        var a = Draw(n, n);
        var m = a.TransposeAndMultiply(a) + DenseMatrix.CreateIdentity(n);

        return SylvesterQuadraticSpace.Sylvester(0.5 * (m + m.Transpose()));
    }

    private static SylvesterQuadraticSpace Indefinite()
    {
        var q = DenseMatrix.Create(4, 4, (i, j) => Math.Cos(3 * i * j + i + j)).QR().Q;
        var m = q * DenseMatrix.OfDiagonalArray([0.5, -1.0, 1.5, 2.0]) * q.Transpose();

        return SylvesterQuadraticSpace.Sylvester(0.5 * (m + m.Transpose()));
    }

    private static OuterDerivation<TSpace> Random<TSpace>(TSpace space, Matrix<double> m) where TSpace : QuadraticSpaceBase
        => OuterDerivation.FromMatrix(space, 0.3 * m);

    // --------------------------------------------------------------------------------------------------- decompositions

    [Theory]
    [InlineData(4, 4)]
    [InlineData(4, 6)]
    [InlineData(6, 4)]
    public void SingularValuesPolarPartsAndPseudoinverse(int m, int n)
    {
        var (x, y) = (Definite(n), Definite(m));
        var f = Outermorphism.FromMatrix(x, y, Draw(m, n));
        var a = f.GetMatrix();
        var svd = f.SingularValueDecomposition();
        var k = Math.Min(m, n);
        var s = DenseMatrix.CreateDiagonal(k, k, i => svd.SingularValues[i]);
        Near(a * svd.InputVectors, svd.OutputVectors * s);
        Near(svd.InputVectors.Transpose() * x.GetMetricMatrix() * svd.InputVectors, DenseMatrix.CreateIdentity(k));
        Near(svd.OutputVectors.Transpose() * y.GetMetricMatrix() * svd.OutputVectors, DenseMatrix.CreateIdentity(k));
        Assert.Equal(f.Norm(), svd.SingularValues[0]);
        if (n > m) Assert.Equal(double.PositiveInfinity, f.ConditionNumber());
        else Near(f.ConditionNumber(), svd.SingularValues[0] / svd.SingularValues[k - 1]);

        // No other plane grows more than the one of the two largest stretches.
        Near(f.VolumeFactor(svd.InputSubspace(2)), svd.LargestGain(2));
        Assert.True(f.MapSubspace(svd.InputSubspace(2)).IsSameSpan(svd.OutputSubspace(2)));
        for (var i = 0; i < 30; i++) Assert.True(f.VolumeFactor(x.Subspace(Draw(n, 2), 1.0)) <= svd.LargestGain(2));

        var polar = f.PolarDecomposition();
        Near(polar.Isometry.GetMatrix() * polar.Stretch.GetMatrix(), a);
        Near(polar.OutputStretch().GetMatrix() * polar.Isometry.GetMatrix(), a);
        Assert.True(polar.Stretch.IsSelfAdjoint() && polar.OutputStretch().IsSelfAdjoint());
        Assert.Equal(m >= n, polar.Isometry.IsIsometry());

        foreach (var rank in new[] { 2, k })
        {
            var g = Outermorphism.FromMatrix(x, y, Draw(m, rank) * Draw(rank, n));
            var p = g.Pseudoinverse();
            Near(g.Compose(p).Compose(g).GetMatrix(), g.GetMatrix());
            Near(p.Compose(g).Compose(p).GetMatrix(), p.GetMatrix());
            Assert.True(g.Compose(p).ToOperator().IsOrthogonalProjection() && p.Compose(g).ToOperator().IsOrthogonalProjection());
        }

        var low = f.LowRankApproximation(2);
        Assert.Equal(2, low.Rank);
        Near(Outermorphism.FromMatrix(x, y, a - low.GetMatrix()).Norm(), svd.SingularValues[2]);
        Assert.Throws<ArgumentOutOfRangeException>(() => f.LowRankApproximation(k + 1));
    }

    [Fact]
    public void TheMetricHoldsTheWeightsOfMeasurements()
    {
        var (a, y) = (Draw(6, 2), Draw(6));
        var weights = DenseVector.Create(6, _ => 0.1 + _random.NextDouble());
        var w = DenseMatrix.OfDiagonalVector(weights);
        var f = Outermorphism.FromMatrix(EuclideanQuadraticSpace.Euclidean(2), SylvesterQuadraticSpace.Sylvester(w), a);
        Near(f.Pseudoinverse().MapVector(y), (a.Transpose() * w * a).Solve(a.Transpose() * w * y));
    }

    [Fact]
    public void APolarDecompositionThatDoesNotExist()
    {
        var x = CanonicalQuadraticSpace.Minkowski(2);
        var swap = Outermorphism.FromMatrix(x, DenseMatrix.OfArray(new double[,] { { 0, 1 }, { 1, 0 } }));
        Assert.Throws<InvalidOperationException>(() => swap.PolarDecomposition());
        Assert.Throws<InvalidOperationException>(() => Outermorphism.Identity(CanonicalQuadraticSpace.Galilean(3)).PolarDecomposition());
        Assert.Throws<InvalidOperationException>(() => swap.SingularValueDecomposition());
    }

    // --------------------------------------------------------------------------------- generators, classes, restrictions

    private void CheckOperators<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> family, Func<Outermorphism<TSpace>, TBivector> skew,
        Func<Outermorphism<TSpace>, TSimilitude?> similitude)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        var x = (TSpace)family;
        var (d, e) = (Random(x, Draw(4, 4)), Random(x, Draw(4, 4)));
        var (f, g) = (d.Exp(), e.Exp());

        Near(f.Log().GetMatrix(), d.GetMatrix());
        var half = f.FractionalPower(0.5);
        Near((half * half).GetMatrix(), f.GetMatrix());
        Near(f.Interpolate(g, 0).GetMatrix(), f.GetMatrix());
        Near(f.Interpolate(g, 1).GetMatrix(), g.GetMatrix());
        Near(f.Determinant(), Math.Exp(d.Trace()));
        Near((d + e).Commutator(d - 2 * e).GetMatrix(), (-3 * d.Commutator(e)).GetMatrix());

        var c = f.CharacteristicCoefficients();
        for (var k = 0; k <= 4; k++) Near(c[k], f.CompoundMatrix(k).Trace());
        Near((f.Adjugate() * f).GetMatrix(), f.Determinant() * DenseMatrix.CreateIdentity(4));
        var singular = Outermorphism.FromMatrix(x, Draw(4, 3) * Draw(3, 4)).Adjugate();
        Assert.Equal(1, singular.Rank);

        // The derivation is the rate of its flow.
        const double h = 1e-5;
        var (forward, back) = (d.Exp(h), d.Exp(-h));
        var one = DenseMatrix.CreateIdentity(6);
        Near(one + d.CompoundMatrix(2), one + (forward.CompoundMatrix(2) - back.CompoundMatrix(2)) / (2 * h), 1e-8);
        var random = Draw(4, 4);
        var bivector = family.BivectorFromCoefficientsMatrix(random - random.Transpose());
        var blade = family.Subspace(Draw(4, 2), 1.7);
        var algebra = d.Algebra;
        var exact = d.MapMultivector(algebra.FromBivector(bivector));
        Assert.True(Size(exact - algebra.FromBivector(d.MapBivector(bivector))) <= 1e-11 * Size(exact));
        var rate = d.MapMultivector(algebra.FromSubspace(blade));
        Assert.True(Size(rate - algebra.FromSubspaceRate(d.RateOf(blade).Derivative())) <= 1e-11 * Size(rate));
        var numeric = (forward.MapMultivector(algebra.FromSubspace(blade)) - back.MapMultivector(algebra.FromSubspace(blade))) * (0.5 / h);
        Assert.True(Size(rate - numeric) <= 1e-8 * Size(rate));

        if (x.IsDegenerate) return;

        // Symmetric part, bivector, rotation and the polar decomposition in any metric
        var b = skew(d.ToOutermorphism());
        Near(d.SymmetricPart().GetMatrix() + Outermorphism.FromBivector(b).GetMatrix(), d.GetMatrix());
        var flow = OuterDerivation.FromBivector(b);
        Assert.True(flow.GeneratesIsometries());
        var rotation = flow.Exp();
        Assert.Equal(
            Injective | Surjective | Invertible | Automorphism | OrientationPreserving | Similarity | Isometry | Similitude | OutermorphismKinds.Rotation
            | OutermorphismKinds.Normal, rotation.Classify());
        Near(similitude(Outermorphism.Scaling(x, 2.0) * rotation)!.GetSimilarityMatrix(), 2 * rotation.GetMatrix());
        var stretch = d.SymmetricPart().Exp();
        var polar = (rotation * stretch).PolarDecomposition();
        Near(polar.Isometry.GetMatrix(), rotation.GetMatrix());
        Near(polar.Stretch.GetMatrix(), stretch.GetMatrix());

        var normal = Draw(4);
        var reflection = Outermorphism.HyperplaneReflection(x, normal).Classify();
        const OutermorphismKinds expected = Isometry | Involution | SelfAdjoint | Similitude;
        Assert.Equal(expected, reflection & (expected | OutermorphismKinds.Rotation | OrientationPreserving | Projection));
        Assert.Equal(Projection | OrthogonalProjection | SelfAdjoint | OutermorphismKinds.Normal, Outermorphism.HyperplaneProjection(x, normal).Classify());

        // Restriction to a subspace
        var embedding = Outermorphism.SubspaceEmbedding(blade);
        Assert.True(embedding.IsIsometry());
        var small = embedding.InputSpace;
        var volume = blade.Magnitude();
        var difference = algebra.FromSubspace(blade)
                         - embedding.MapMultivector(embedding.InputAlgebra.FromSubspace(small.Pseudoscalar(volume)));
        Assert.True(Size(difference) <= 1e-10 * Math.Abs(blade.Weight), $"{difference}");
        Near(f.Restrict(blade).GetMatrix(), f.GetMatrix() * embedding.GetMatrix());
        Near(rotation.VolumeFactor(blade), 1.0);
        Near(stretch.VolumeFactor(), Math.Abs(stretch.Determinant()));
    }

    private static double Size(XGaFloat64Multivector x) => Math.Sqrt(x.IdScalarPairs.Sum(p => p.Value * p.Value));

    [Fact] public void EuclideanOperators() => CheckOperators(EuclideanQuadraticSpace.Euclidean(4), f => f.SkewBivector(), f => f.TryToSimilitude());

    [Fact] public void IndefiniteOperators() => CheckOperators(CanonicalQuadraticSpace.SemiEuclidean(2, 2), f => f.SkewBivector(), f => f.TryToSimilitude());

    [Fact] public void DegenerateOperators() => CheckOperators(CanonicalQuadraticSpace.Galilean(4), f => f.SkewBivector(), f => f.TryToSimilitude());

    [Fact] public void WittOperators() => CheckOperators(WittQuadraticSpace.Minkowski(4), f => f.SkewBivector(), f => f.TryToSimilitude());

    [Fact] public void SylvesterOperators() => CheckOperators(Indefinite(), f => f.SkewBivector(), f => f.TryToSimilitude());

    [Fact]
    public void ConversionToSimilitudes()
    {
        var q = Draw(3, 3).QR().Q;
        var f = Outermorphism.FromMatrix(EuclideanQuadraticSpace.Euclidean(3), CanonicalQuadraticSpace.Euclidean(3), 2 * q);
        Assert.True(f.IsAutomorphism() && f.IsSimilitude() && !f.IsIsometry());
        EuclideanSimilitude s = f.ToSimilitude();
        Near(s.ScalingFactor, 2.0);
        Near(s.GetSimilarityMatrix(), 2 * q);

        // The metric matrices differ, so this is an isometry but not a similitude of one space.
        var (x, y) = (CanonicalQuadraticSpace.Minkowski(4), WittQuadraticSpace.Minkowski(4));
        var change = Outermorphism.ChangeOfCoordinates(x, y);
        Assert.True(change.IsIsometry() && !change.IsAutomorphism() && !change.IsSimilitude());

        var shear = Outermorphism.FromMatrix(EuclideanQuadraticSpace.Euclidean(2), DenseMatrix.OfArray(new double[,] { { 1, 1 }, { 0, 1 } }));
        Assert.Null(shear.TryToSimilitude());
        Assert.Throws<InvalidOperationException>(() => shear.ToSimilitude());
        var m = 3 * q + 0.1 * Draw(3, 3);
        var near = Outermorphism.FromMatrix(EuclideanQuadraticSpace.Euclidean(3), m).NearestSimilitude().GetSimilarityMatrix();
        for (var i = 0; i < 40; i++)
        {
            var w = 1e-3 * Draw(3, 3);
            var step = Outermorphism.FromMatrix(EuclideanQuadraticSpace.Euclidean(3), w - w.Transpose() + 1e-3 * Normal() * DenseMatrix.CreateIdentity(3));
            var other = near * OuterDerivation.FromMatrix(step.Space, step.GetMatrix()).Exp().GetMatrix();
            Assert.True((m - near).FrobeniusNorm() <= (m - other).FrobeniusNorm());
        }
    }

    [Fact]
    public void LogarithmsOfHalfTurns()
    {
        var x = EuclideanQuadraticSpace.Euclidean(3);
        Outermorphism<EuclideanQuadraticSpace> Diagonal(params double[] d) => Outermorphism.FromMatrix(x, DenseMatrix.OfDiagonalArray(d));
        Near(Diagonal(-3, -3, 3).Log().Exp().GetMatrix(), Diagonal(-3, -3, 3).GetMatrix());
        Assert.Throws<InvalidOperationException>(() => Diagonal(-1, -2, 1).Log());
        Assert.Throws<InvalidOperationException>(() => Diagonal(-1, 1, 1).Log());
        Assert.Throws<InvalidOperationException>(() => Diagonal(1, 1, 0).Log());
        Assert.Equal((-1, 3 * Math.Log(1e200)), (Outermorphism.Scaling(x, -1e200).SignAndLogDeterminant().Sign, 3 * Math.Log(1e200)));
        Near(Outermorphism.Scaling(x, -1e200).SignAndLogDeterminant().LogAbs, 3 * Math.Log(1e200));
        Assert.Equal(double.NegativeInfinity, Outermorphism.Scaling(x, -1e200).Determinant());
    }

    [Fact]
    public void DirectSums()
    {
        var f = Outermorphism.FromMatrix(EuclideanQuadraticSpace.Euclidean(2), EuclideanQuadraticSpace.Euclidean(3), Draw(3, 2));
        var h = Outermorphism.DirectSum(f, f);
        Assert.Equal((6, 4), (h.OutputSpace.Dimensions, h.InputSpace.Dimensions));
        var p = Outermorphism.Identity(CanonicalQuadraticSpace.Minkowski(2), CanonicalQuadraticSpace.Minkowski(2));
        var z = CanonicalQuadraticSpace.Canonical([1.0, -1.0, 1.0, -1.0]);
        Assert.True(Outermorphism.DirectSum(z, z, p, p).IsIdentity());
        Assert.Throws<ArgumentException>(() => Outermorphism.DirectSum(z, CanonicalQuadraticSpace.Euclidean(4), p, p));
    }

    // ------------------------------------------------------------------------------------------------------------- fits

    private static readonly PGaGeometricSpace P3 = PGaGeometricSpace.Create(3);

    private static readonly PGaGeometricSpace P2 = PGaGeometricSpace.Create(2);

    private static readonly Matrix<double> Calibration = DenseMatrix.OfArray(new double[,] { { 800, 3, 320 }, { 0, 780, 240 }, { 0, 0, 1 } });

    private static readonly Matrix<double> Turn = DenseMatrix.OfArray(new[,]
        { { Math.Cos(0.4), 0, Math.Sin(0.4) }, { 0, 1, 0 }, { -Math.Sin(0.4), 0, Math.Cos(0.4) } });

    private static readonly Vector<double> Offset = DenseVector.OfArray([0.3, 0.1, 6]);

    private static (PGaProjectiveMap Map, double Size) Example(string name) => name switch
    {
        "camera" => (P3.PinholeCamera(Calibration, Turn, Offset), 1.5),
        "homography" => (P2.Homography(DenseMatrix.OfArray(new[,] { { 1.1, 0.1, 30 }, { -0.05, 0.9, 10 }, { 1e-3, -2e-3, 1 } })), 100),
        _ => (P3.AffineMap(DenseMatrix.OfArray(new[,] { { 1, 0.2, 0 }, { 0.1, -1.5, 0.3 }, { 0, 0.4, 0.8 } }), DenseVector.OfArray([1, 2, 3])), 2)
    };

    private (Vector<double>[] Source, Vector<double>[] Target) Simulate(string name, int count, double noise, int wrong = 0)
    {
        var (f, size) = Example(name);
        var x = Enumerable.Range(0, count).Select(_ => (Vector<double>)DenseVector.Create(f.GetMatrix().ColumnCount - 1, _ => size * (2 * _random.NextDouble() - 1))).ToArray();
        var y = x.Select((p, i) => f.MapPoint(p) + noise * Draw(f.GetMatrix().RowCount - 1)
                                                  + (i < wrong ? 60 * noise : 0) * DenseVector.Create(f.GetMatrix().RowCount - 1, _ => 2 * _random.NextDouble() - 1)).ToArray();

        return (x, y);
    }

    private static ProjectiveMapFit Fitter(string name, MapFitOptions? options = null)
    {
        var f = Example(name).Map;

        return new ProjectiveMapFit(f.InputSpace, f.OutputSpace, f.IsAffine, options);
    }

    private static Matrix<double> Unit(Matrix<double> a) => a / a.FrobeniusNorm();

    [Theory]
    [InlineData("camera")]
    [InlineData("homography")]
    [InlineData("affine")]
    public void FitsOfExactData(string name)
    {
        var f = Example(name).Map;
        var (x, y) = Simulate(name, 12, 0);
        var result = Fitter(name).Fit(x, y);
        Assert.True(result.IsConverged);
        Near(Unit(result.Matrix), Unit(f.GetMatrix()));
        if (name == "affine") return;

        // Two other points of each image line
        var (p, _) = Simulate(name, 24, 0);
        var lines = Enumerable.Range(0, 12).Select(i => (p[2 * i], p[2 * i + 1])).ToArray();
        var measured = lines.Select(l =>
        {
            var (a, b) = (f.MapPoint(l.Item1), f.MapPoint(l.Item2));
            return (a - 0.2 * (b - a), a + 0.7 * (b - a));
        }).ToArray();
        Near(Unit(Fitter(name).Fit([], [], lines, measured).Matrix), Unit(f.GetMatrix()), 1e-9);
    }

    [Theory]
    [InlineData("camera", false)]
    [InlineData("homography", false)]
    [InlineData("affine", false)]
    [InlineData("camera", true)]
    [InlineData("homography", true)]
    [InlineData("affine", true)]
    public void TheCovarianceOfAFitAgreesWithTheErrors(string name, bool isRobust)
    {
        var (f, size) = Example(name);
        double squares = 0, deviations = 0;
        const int runs = 40;
        for (var i = 0; i < runs; i++)
        {
            var (x, y) = Simulate(name, 40, 0.01, isRobust ? 12 : 0);
            var result = Fitter(name, isRobust ? new MapFitOptions(new StudentTLoss(), StartCount: 60) : null).Fit(x, y);
            var point = DenseVector.Create(x[0].Count, 0.3 * size);
            var error = result.Map.MapPoint(point) - f.MapPoint(point);
            squares += error * result.GetPointCovariance(point).Solve(error) / error.Count / runs;
            deviations += result.StandardDeviation / runs;
            if (isRobust) Assert.True(result.Weights.Take(12).Min() < 0.5);
        }

        // The mean is 1 if the covariance is right. With a loss it is an approximation.
        Assert.InRange(squares, 0.6, 1.7);
        Assert.InRange(deviations, 0.0065, 0.0135);
    }

    [Fact]
    public void DataThatDoNotDetermineTheMap()
    {
        var (x, y) = Simulate("homography", 4, 0.1);
        var result = Fitter("homography").Fit(x, y);
        Assert.True(result.Error <= 1e-9 && double.IsNaN(result.StandardDeviation));
        Assert.Throws<ArgumentException>(() => Fitter("homography").Fit(x[..3], y[..3]));
        var camera = Example("camera").Map;
        var flat = Simulate("camera", 12, 0).Source;
        foreach (var p in flat) p[2] = 1;
        Assert.Throws<ArgumentException>(() => Fitter("camera").Fit(flat, flat.Select(camera.MapPoint).ToArray()));
    }

    [Fact]
    public void LinearFitsAndPartsOfProjectiveMaps()
    {
        var (a, x) = (Draw(2, 3), Enumerable.Range(0, 9).Select(_ => Draw(3)).ToArray());
        var y = x.Select(v => a * v + 0.01 * Draw(2)).ToArray();
        var fit = OutermorphismFit.Fit(EuclideanQuadraticSpace.Euclidean(3), CanonicalQuadraticSpace.Euclidean(2), x, y);
        var (s, t) = (DenseMatrix.OfRowVectors(x), DenseMatrix.OfRowVectors(y));
        Near(fit.Matrix, (s.Transpose() * s).Solve(s.Transpose() * t).Transpose());
        Near(fit.Covariance, DenseMatrix.CreateIdentity(2).KroneckerProduct((s.Transpose() * s).Inverse()) * (fit.Error * fit.Error / 12));

        var parts = Example("camera").Map.GetCameraParameters();
        Near(parts.Calibration, Calibration);
        Near(parts.Rotation, Turn);
        Near(parts.Translation, Offset);
        var affine = Example("affine").Map;
        Assert.Null(affine.TryToMotor());
        Near(affine.GetLinearPart().GetMatrix(), affine.GetMatrix().SubMatrix(0, 3, 0, 3));
        var motor = P3.Translation(Offset).Compose(P3.EuclideanRotation(Turn));
        var map = P3.MotorMap(motor);
        Near(map.TryToMotor()!.GetSimilarityMatrix(), motor.GetSimilarityMatrix());
        var half = P3.AffineMap(null).Interpolate(map, 0.5);
        Assert.True(half.IsAffine);
        Near(half.Compose(half).GetMatrix(), map.GetMatrix());
    }
}

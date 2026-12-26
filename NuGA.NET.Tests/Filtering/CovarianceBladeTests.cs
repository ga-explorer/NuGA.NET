using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.SymmetryOperators.Filtering;
using NuGA.NET.SymmetryOperators.Symmetry;
using Xunit;
using static NuGA.NET.Tests.Filtering.FilterTesting;

namespace NuGA.NET.Tests.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

/// <summary>Covariances as blades, the steady state of a filter, and the filters for symmetric systems.</summary>
public class CovarianceBladeTests
{
    private static RealMatrix Eye(int n) => DenseMatrix.CreateIdentity(n);

    private static RealMatrix Diagonal(params double[] d) => DenseMatrix.CreateDiagonal(d.Length, d.Length, i => d[i]);

    private static RealMatrix Square(RealMatrix a) => a * a.Transpose();

    private static (RealMatrix F, RealMatrix G, RealMatrix H, RealMatrix R) MakeSystem(Random random, double radius = 1.1)
    {
        var f = random.Matrix(4, 4);

        return (f * (radius / f.Evd().EigenValues.Max(x => x.Magnitude)), random.Matrix(4, 2), random.Matrix(2, 4), 0.5 * random.Matrix(2, 2));
    }

    [Fact]
    public void BladesOfCovariances()
    {
        var random = new Random(1);
        var root = random.Matrix(4, 4);
        var blade = new Covariance(root).ToBlade();
        Near(Square(root), CovarianceBlades.FromBlade(blade).Matrix, 1e-11);
        // The principal angles to the blade of an exact state have the eigenvalues as tangents.
        var tangents = blade.GetPrincipalAngles(Covariance.Zero(4).ToBlade()).Select(Math.Tan).Order().ToArray();
        var values = Square(root).Evd().EigenValues.Select(x => x.Real).Order().ToArray();
        for (var i = 0; i < 4; i++) Assert.Equal(1, tangents[i] / values[i], 1e-8);

        var mixed = new Covariance(root.SubMatrix(0, 4, 0, 2), random.Matrix(4, 1));
        var back = CovarianceBlades.FromBlade(mixed.ToBlade());
        var across = mixed.Unknown.Svd().U.SubMatrix(0, 4, 1, 3).Transpose();
        Assert.Equal(1, back.Unknown.ColumnCount);
        Near(new DenseMatrix(3, 1), across * back.Unknown, 1e-13);
        Near(mixed.Map(across).Matrix, back.Map(across).Matrix, 1e-12);
    }

    [Theory]
    [InlineData("plain")]
    [InlineData("exact measurement")]
    [InlineData("singular matrix")]
    [InlineData("unknown start")]
    public void StepOfABladeIsTheStepOfTheFilter(string kind)
    {
        var random = new Random(2);
        var (f, g, h, r) = MakeSystem(random);
        if (kind == "exact measurement") r.Clear();
        if (kind == "singular matrix") f *= Diagonal(1, 1, 0, 0);
        var start = kind == "unknown start" ? Covariance.UnknownIn(4) : new Covariance(random.Matrix(4, 4));
        var step = new FilterStep(f, new Covariance(g), h, new Covariance(r));
        var filter = new LinearKalmanFilter(new DenseVector(4), start);
        var blade = start.ToBlade();
        for (var k = 1; k < 7; k++)
        {
            filter.Update(new DenseVector(2), h, new Covariance(r));
            filter.Predict(f, new Covariance(g));
            blade = step.Apply(blade);
            Assert.InRange(step.Apply(start.ToBlade(), k).GetGeodesicDistance(filter.Covariance.ToBlade()), 0, 1e-6);
            Assert.Equal(filter.Covariance.IsFinite, CovarianceBlades.FromBlade(blade).IsFinite);
            if (filter.Covariance.IsFinite) Near(filter.Covariance.Matrix, CovarianceBlades.FromBlade(blade).Matrix, 1e-9);
        }
    }

    [Fact]
    public void SteadyStateSolvesTheRiccatiEquation()
    {
        for (var seed = 0; seed < 60; seed++)
        {
            var random = new Random(seed);
            var (f, g, h, r) = MakeSystem(random, new[] { 0.5, 0.95, 1.1, 2 }[seed % 4]);
            var units = Diagonal([.. Enumerable.Range(0, 4).Select(_ => Math.Pow(10, 6 * random.NextDouble() - 3))]);
            var s = new FilterStep(units * f * units.Inverse(), new Covariance(units * g), h * units.Inverse(), new Covariance(r)).GetSteadyState();
            Assert.True(s.IsStable);
            var p = units.Inverse() * s.Prediction.Matrix * units.Inverse();
            var next = f * (p - p * h.Transpose() * (h * p * h.Transpose() + Square(r)).Inverse() * h * p) * f.Transpose() + Square(g);
            Near(p, next, 1e-9 * p.L2Norm());
        }
    }

    [Fact]
    public void SteadyStatesWithExactAndUnknownParts()
    {
        var one = Covariance.FromVariance(1, 1);
        var s = new FilterStep(DenseMatrix.OfArray(new double[,] { { 1, 1 }, { 0, 0 } }), Diagonal(0, 2), DenseMatrix.OfArray(new double[,] { { 1, 0 } })).GetSteadyState();
        Near(Diagonal(0, 2), s.Estimate.Matrix, 1e-14);
        Assert.True(s.IsStable);

        s = new FilterStep(Eye(2), Eye(2), DenseMatrix.OfArray(new double[,] { { 1, 0 } }), one).GetSteadyState();
        Assert.Equal([false, true], s.Prediction.Deviations.Select(double.IsInfinity));
        Assert.False(s.IsStable);

        // A position with a velocity that nothing shows, and a number that decays, in turned coordinates.
        var t = new Random(1).Matrix(4, 4).QR().Q;
        var f = DenseMatrix.OfArray(new[,] { { 0.9, 0, 0, 0 }, { 0.2, 1, 1, 0 }, { 0, 0, 1, 0 }, { 0, 0, 0, 0.5 } });
        s = new FilterStep(t * f * t.Transpose(), Eye(4), t.Transpose().SubMatrix(0, 1, 0, 4), one).GetSteadyState();
        Assert.Equal(2, s.Prediction.Unknown.ColumnCount);
        var unknown = t.Transpose() * s.Prediction.Unknown;
        Assert.InRange(unknown.Row(0).L2Norm() + unknown.Row(3).L2Norm(), 0, 1e-12);
        Assert.Equal(4d / 3, s.Prediction.Map(t.Transpose().SubMatrix(3, 1, 0, 4)).Matrix[0, 0], 1e-10);

        // Without measurements only a stable system has a limit.
        Assert.Equal(4d / 3, new FilterStep(Diagonal(0.5), Diagonal(1)).GetSteadyState().Prediction.Matrix[0, 0], 1e-13);
    }

    [Fact]
    public void NoStepMakesTheDistanceLarger()
    {
        var random = new Random(3);
        var (a, b, t) = (random.Matrix(4, 4), random.Matrix(4, 4), random.Matrix(4, 4));
        var d = CovarianceBlades.GetDistance(new Covariance(a), new Covariance(b));
        Assert.Equal(d, CovarianceBlades.GetDistance(new Covariance(t * a), new Covariance(t * b)), 1e-9);
        Assert.Equal(Math.Sqrt(2) * Math.Log(4), CovarianceBlades.GetDistance(Diagonal(1, 1), Diagonal(4, 0.25)), 1e-13);
        Assert.Equal(double.PositiveInfinity, CovarianceBlades.GetDistance(Eye(4), Covariance.UnknownIn(4)));
        Assert.Equal(double.PositiveInfinity, CovarianceBlades.GetDistance(Eye(2), Diagonal(1, 0)));

        var (f, g, h, r) = MakeSystem(random);
        var step = new FilterStep(f, new Covariance(g), h, new Covariance(r));
        var (x, y) = (new Covariance(a).ToBlade(), new Covariance(b).ToBlade());
        for (var k = 0; k < 6; k++)
        {
            (x, y) = (step.Apply(x), step.Apply(y));
            var next = CovarianceBlades.GetDistance(CovarianceBlades.FromBlade(x), CovarianceBlades.FromBlade(y));
            Assert.True(next <= d * (1 + 1e-9));
            d = next;
        }
    }

    [Fact]
    public void ObservabilityAndReachability()
    {
        var f = DenseMatrix.OfArray(new double[,] { { 1, 1, 0 }, { 0, 1, 0 }, { 0, 0, 1 } });
        var third = EuclideanQuadraticSpace.Euclidean(3).Subspace(Eye(3).SubMatrix(0, 3, 2, 1));
        var result = CovarianceBlades.GetObservability(f, Eye(3).SubMatrix(0, 1, 0, 3));
        Assert.False(result.IsComplete);
        Assert.Equal(0, result.Angles[0]);
        Assert.True(result.Angles[1] > 0.1);
        Assert.InRange(result.Missing!.GetGeodesicDistance(third), 0, 1e-7);
        Assert.True(CovarianceBlades.GetObservability(f, Eye(3)).IsComplete);

        var g = Eye(3).SubMatrix(0, 3, 1, 1);
        result = CovarianceBlades.GetReachability(f, g);
        Assert.InRange(result.Missing!.GetGeodesicDistance(third), 0, 1e-7);
        var filter = new LinearKalmanFilter(new DenseVector(3), Covariance.Zero(3));
        for (var k = 0; k < 3; k++) filter.Predict(f, Covariance.FromVariance(1, 1), noiseMatrix: g);
        var angles = filter.Covariance.ToBlade().GetPrincipalAngles(Covariance.Zero(3).ToBlade()).Order().ToArray();
        for (var i = 0; i < 3; i++) Assert.Equal(angles[i], result.Angles[i], 1e-7);
    }

    // ------------------------------------------------------------------------------------------- symmetric systems

    private static readonly FiniteMatrixGroup Ring = new("a ring of 9 channels with 3 states", [SymmetryGroups.TimeShiftMatrix(9).KroneckerProduct(Eye(3))]);

    [Fact]
    public void InvariantSubspaces()
    {
        foreach (var (group, sizes) in new (ISymmetryGroup, int[])[]
                 {
                     (Ring, [3, 6, 6, 6, 6]), (SymmetryGroups.SpecialOrthogonal(4), [1, 1, 1, 1]), (SymmetryGroups.TopsTorus(3), [2, 2, 2]),
                     (SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(3), [2, 2, 2]), (DualPolarizationSymmetry.SpecialUnitary(2), [8]),
                     (SymmetryGroups.Dihedral(5), [1, 1, 1, 1, 1])
                 })
        {
            var bases = SymmetricFiltering.GetInvariantSubspaces(group);
            Assert.Equal(sizes, bases.Select(b => b.ColumnCount).Order());
            var v = bases.Skip(1).Aggregate(bases[0], (a, b) => a.Append(b));
            Near(Eye(group.Dimension), v.Transpose() * v, 1e-12);
            var m = group.Average(new Random(1).Matrix(group.Dimension, group.Dimension));
            foreach (var b in bases) Near(m * b, b * (b.Transpose() * m * b), 1e-11);
        }
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void SmallFiltersGiveTheResultOfTheFullFilter(bool isUnknown)
    {
        var random = new Random(2);
        RealMatrix MakeRing(int rows, int columns)
        {
            var blocks = Enumerable.Range(0, 9).Select(j => j < 2 ? random.Matrix(rows, columns) : new DenseMatrix(rows, columns)).ToArray();

            return DenseMatrix.Create(9 * rows, 9 * columns, (i, j) => blocks[(j / columns - i / rows + 9) % 9][i % rows, j % columns]);
        }

        var f = MakeRing(3, 3);
        f *= 0.98 / f.Evd().EigenValues.Max(x => x.Magnitude);
        var (h, g) = (MakeRing(2, 3), 0.3 * MakeRing(3, 2));
        var (r, q) = (new Covariance(0.2 * Eye(18) + 0.05 * MakeRing(2, 2)), Covariance.FromVariance(18, 1));
        var start = isUnknown ? Covariance.UnknownIn(27) : new Covariance(MakeRing(3, 3));
        var (full, small) = (new LinearKalmanFilter(new DenseVector(27), start), new SymmetricKalmanFilter(Ring, new DenseVector(27), start));
        Assert.Equal(5, small.Filters.Count);
        for (var k = 0; k < 5; k++)
        {
            var z = random.Vector(18, 5);
            var (a, b) = (full.Update(z, h, r), small.Update(z, h, r));
            Assert.Equal(a.NormalizedInnovationSquared, b.NormalizedInnovationSquared, 1e-8 * Math.Max(1, a.NormalizedInnovationSquared));
            Assert.Equal(a.LogLikelihood, b.LogLikelihood, 1e-8 * Math.Abs(a.LogLikelihood));
            Assert.Equal(a.DegreesOfFreedom, b.DegreesOfFreedom);
            if (k == 3) Assert.False(small.Update(100 * z, h, r, gate: 0.99).IsAccepted);
            var c = DenseVector.Create(27, i => i);
            full.Predict(f, q, c, g);
            small.Predict(f, q, c, g);
        }

        Near(full.Mean, small.Mean, 1e-9 * full.Mean.L2Norm());
        Near(full.Covariance.Matrix, small.Covariance.Matrix, 1e-10);
        Assert.Equal(full.LogLikelihood, small.LogLikelihood, 1e-9 * Math.Abs(full.LogLikelihood));
        foreach (var (a, b) in full.Smooth().Zip(small.Smooth()))
        {
            Near(a.Mean, b.Mean, 1e-8 * Math.Max(1, a.Mean.L2Norm()));
            Near(a.Covariance.Matrix, b.Covariance.Matrix, 1e-8);
        }
    }

    [Fact]
    public void MoreMeasuredNumbersThanStates()
    {
        var h = Eye(2).Stack(Eye(2));
        var (full, small) = (new LinearKalmanFilter(V(1, 2), Covariance.FromVariance(2, 3)),
            new SymmetricKalmanFilter(SymmetryGroups.TopsTorus(1), V(1, 2), Covariance.FromVariance(2, 3)));
        var (z, r) = (V(1.1, 2, 0.7, 1), Covariance.FromVariance(4, 0.5));
        var (a, b) = (full.Update(z, h, r), small.Update(z, h, r));
        Assert.Equal(4, b.DegreesOfFreedom);
        Assert.Equal(a.LogLikelihood, b.LogLikelihood, 1e-12);
        Assert.Equal(a.NormalizedInnovationSquared, b.NormalizedInnovationSquared, 1e-12);
        Near(full.Mean, small.Mean, 1e-13);
    }

    [Fact]
    public void SystemsWithoutTheSymmetryAreRejected()
    {
        var p = Square(new Random(3).Matrix(27, 27));
        Assert.Throws<ArgumentException>(() => new SymmetricKalmanFilter(Ring, new DenseVector(27), p));
        var q = SymmetricFiltering.Average(p, Ring);
        Near(Ring.Average(p), q.Matrix, 1e-10);
        var f = new SymmetricKalmanFilter(Ring, new DenseVector(27), q);
        Assert.Throws<ArgumentException>(() => f.Predict(p));
        Assert.Throws<ArgumentException>(() => f.Predict(Eye(27), p));
        Assert.Throws<ArgumentException>(() => f.Update(new DenseVector(1), Eye(27).SubMatrix(0, 1, 0, 27), Covariance.FromVariance(1, 1)));
    }
}

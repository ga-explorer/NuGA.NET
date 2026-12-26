using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using Xunit;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

namespace NuGA.NET.Tests.Filtering;

/// <summary>The examples of the README files of the filters and of the fits with a prior estimate.</summary>
public class FilterExamples
{
    [Fact]
    public void PositionAndSpeed()
    {
        // A sensor measures the position. The speed changes too, because the two errors are correlated.
        var filter = new LinearKalmanFilter(
            DenseVector.OfArray([10, 1]),
            Covariance.FromMatrix(DenseMatrix.OfArray(new double[,] { { 4, 2 }, { 2, 3 } })));
        var h = DenseMatrix.OfArray(new double[,] { { 1, 0 } });
        var result = filter.Update(DenseVector.OfArray([12]), h, Covariance.FromVariance(1, 1));

        Assert.Equal(11.6, filter.Mean[0], 1e-12);
        Assert.Equal(1.8, filter.Mean[1], 1e-12);
        Assert.Equal(-2.1237, result.LogLikelihood, 1e-4);
    }

    [Fact]
    public void Poses()
    {
        // A body with an uncertain pose. The standard deviations are 1 for the position and 0.7 rad for the angles.
        var poses = MotorStates.Create(PGaGeometricSpace.Create(3));
        var start = poses.CreateGaussian(poses.Exp(new DenseVector(6)), poses.GetCovariance(1, 0.7));
        var filter = MotorFilter.Create(start, gate: 0.999);

        // Known points of the world, and where the body sees them. Its position is (1, 0, 0).
        RealVector[] marks = [DenseVector.OfArray([4, 0, 0]), DenseVector.OfArray([0, 5, 0]), DenseVector.OfArray([0, 0, 3])];
        RealVector[] seen = [DenseVector.OfArray([3, 0, 0]), DenseVector.OfArray([-1, 5, 0]), DenseVector.OfArray([-1, 0, 3])];
        filter.Update(filter.Measurements.Points(marks, seen, Covariance.FromVariance(3, 0.01)));

        // The body moves by 0.5 along its x axis. Then a wrong measurement comes.
        var velocity = new RigidVelocity(DenseVector.OfArray([0.5, 0, 0]), new DenseMatrix(3, 3));
        filter.PredictVelocity(velocity, 1, poses.GetCovariance(0.02, 0.02));
        var isUsed = filter.Update(filter.Measurements.Points([marks[0]], [DenseVector.OfArray([9, 0, 0])], Covariance.FromVariance(3, 0.01))).IsAccepted;

        var position = poses.Decode(filter.Mean).Translation;
        var deviations = filter.Covariance.Deviations;
        var path = filter.Smooth();

        Assert.False(isUsed);
        Assert.InRange((position - DenseVector.OfArray([1.5, 0, 0])).L2Norm(), 0, 0.02);
        Assert.All(deviations, d => Assert.InRange(d, 0.01, 0.12));
        Assert.Equal(2, path.Count);

        // The example of the fits.
        var pga = PGaGeometricSpace.Create(3);
        var fit = TransformationFit.Create(pga).WithPrior(start);
        var weights = Enumerable.Repeat(100d, 3).ToArray(); // 1 / variance
        var result = fit.FitPoints(seen, marks, weights);

        Assert.InRange((pga.DecodeMotion(result.Transformation).Translation - DenseVector.OfArray([1, 0, 0])).L2Norm(), 0, 0.02);
    }

    [Fact]
    public void WrongValuesAndUnknownNoise()
    {
        // Eight measured positions of a body at rest. The two sensors have errors of 0.1, and one value is wrong.
        double[,] values = { { 5.1, 4.9 }, { 5.0, 5.1 }, { 4.9, 5.0 }, { 5.1, 9.0 }, { 5.0, 4.9 }, { 4.9, 5.1 }, { 5.1, 5.0 }, { 5.0, 4.9 } };
        var both = DenseMatrix.OfArray(new double[,] { { 1 }, { 1 } });
        var seen = new List<IReadOnlyList<double>>();
        var known = new LinearKalmanFilter(new DenseVector(1), Covariance.UnknownIn(1));
        foreach (var row in DenseMatrix.OfArray(values).EnumerateRows())
        {
            // With the group size 1, each sensor has its own weight.
            var weights = known.Update(row, both, Covariance.FromVariance(2, 0.01), loss: new StudentTLoss(), groupSize: 1).Weights!;
            seen.Add(weights);
        }

        // If the noise is not known, an estimate takes its place. It learns from each measurement.
        var noise = new NoiseEstimate(DenseMatrix.CreateIdentity(2), NoiseStructure.Scale);
        LinearKalmanFilter Run()
        {
            var filter = new LinearKalmanFilter(new DenseVector(1), Covariance.UnknownIn(1));
            foreach (var row in DenseMatrix.OfArray(values).EnumerateRows()) filter.Update(row, both, noise, loss: new StudentTLoss(), groupSize: 1);

            return filter;
        }

        // For recorded data, this finds the noise with the largest likelihood.
        var fit = NoiseFit.Find(Run, [noise]);
        var deviation = Math.Sqrt(noise.Matrix[0, 0]);

        Assert.InRange(seen[3][1], 0, 0.01);
        Assert.InRange(seen[4][1], 0.5, 1.5);
        Assert.InRange(known.Mean[0], 4.97, 5.03);
        Assert.True(fit.IsConverged);
        Assert.InRange(fit.Filter.Mean[0], 4.97, 5.03);
        Assert.InRange(deviation, 0.05, 0.2);
    }

    [Fact]
    public void Analysis()
    {
        // A position and a velocity. The position is measured.
        var f = DenseMatrix.OfArray(new[,] { { 1, 0.1 }, { 0, 1 } });
        var h = DenseMatrix.OfArray(new double[,] { { 1, 0 } });
        var noise = new Covariance(DenseMatrix.OfArray(new[,] { { 0 }, { 0.05 } }));
        var step = new FilterStep(f, noise, h, Covariance.FromVariance(1, 0.01));
        var steady = step.GetSteadyState();

        // The same covariance after many steps from an unknown start.
        var later = CovarianceBlades.FromBlade(step.Apply(Covariance.UnknownIn(2).ToBlade(), 200));
        var distance = CovarianceBlades.GetDistance(steady.Prediction, later);

        // A measured velocity does not show the position.
        var hidden = CovarianceBlades.GetObservability(f, DenseMatrix.OfArray(new double[,] { { 0, 1 } })).Missing;

        Assert.InRange(distance, 0, 1e-8);
        Assert.Equal(1, Math.Abs(hidden!.GetBasisMatrix()[0, 0]), 1e-12);
    }
}

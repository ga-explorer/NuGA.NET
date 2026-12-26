using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;

namespace NuGA.NET.Tests.CrossLanguage;

// Robust updates and estimated noises.
public partial class ReferenceValueTests
{
    private static readonly (string Name, RobustLoss Loss)[] Losses = [("huber", new HuberLoss()), ("student", new StudentTLoss(3))];

    private void AddRobustFiltering()
    {
        AddRobustUpdates();
        AddNoiseEstimation();
    }

    private void AddRobustUpdates()
    {
        var (h, root, z) = (DrawMatrix(6, 3), DrawMatrix(3, 3), DrawMatrix(1, 6).Row(0));
        z[2] += 5;
        var r = Eye(3).KroneckerProduct(DenseMatrix.OfArray(new[,] { { 0.04, 0.01 }, { 0.01, 0.02 } }));
        var (points, noise, start) = (DrawMatrix(5, 3), DrawMatrix(5, 3) * 0.02, DrawMatrix(1, 6).Row(0) * 0.1);
        var seen = DenseMatrix.Create(5, 3, (i, j) => Math.Round(points[i, (j + 1) % 3] + noise[i, j] + (i == 3 ? 1.5 : 0), 4));
        var s = MotorStates.Create(PGaGeometricSpace.Create(3));
        var prior = s.CreateGaussian(s.Exp(start), Covariance.FromVariance(6, 1));
        var outputs = new List<(string, object)>();
        foreach (var (name, loss) in Losses)
        {
            double[] squares = [0.5, 20];
            outputs.Add(($"{name}_numbers", new[] { 1, 3, 4 }.SelectMany(m => squares.SelectMany(x => new[] { loss.GetWeight(x, m), loss.GetLogDensity(x, m) })
                .Append(loss.GetMeanShare(m))).ToArray()));
            foreach (var (kind, first) in new[] { ("known", new Covariance(root)), ("unknown", Covariance.UnknownIn(3)) })
            {
                var filter = new LinearKalmanFilter(new DenseVector(3), first);
                var result = filter.Update(z, h, r, loss: loss, groupSize: 2);
                outputs.AddRange(
                [
                    ($"{name}_{kind}_mean", filter.Mean), ($"{name}_{kind}_covariance", filter.Covariance.Matrix),
                    ($"{name}_{kind}_weights", result.Weights!.ToArray()), ($"{name}_{kind}_likelihood", result.LogLikelihood)
                ]);
            }

            var f = MotorFilter.Create(prior, loss: loss);
            var update = f.Update(f.Measurements.Points(RowsOf(points), RowsOf(seen), Covariance.FromVariance(3, 0.01)));
            f.PredictMotion(s.CreateGaussian(s.Exp(start), Covariance.FromVariance(6, 1e-3)));
            f.Update(f.Measurements.Points(RowsOf(points), RowsOf(seen), Covariance.FromVariance(3, 0.01)));
            var (motion, smooth) = (s.Decode(f.Mean), s.Decode(f.Smooth()[0].Mean));
            outputs.AddRange(
            [
                ($"{name}_rotation", motion.Rotation), ($"{name}_translation", motion.Translation), ($"{name}_pose_covariance", f.Covariance.Matrix),
                ($"{name}_pose_weights", update.Weights!.ToArray()), ($"{name}_pose_likelihood", f.LogLikelihood), ($"{name}_smooth", smooth.Translation)
            ]);
        }

        Add("filter-robust", [("h", h), ("root", root), ("z", z), ("r", r), ("points", points), ("seen", seen), ("start", start)], outputs.ToArray());
    }

    private void AddNoiseEstimation()
    {
        // A random walk, measured with errors.
        var (steps, errors, g) = (DrawMatrix(40, 2), DrawMatrix(40, 2), DrawMatrix(2, 2) * 0.3 + Eye(2));
        var z = new DenseMatrix(40, 2);
        for (var k = 0; k < 40; k++) z.SetRow(k, (k > 0 ? z.Row(k - 1) - errors.Row(k - 1) : new DenseVector(2)) + 0.5 * steps.Row(k) + errors.Row(k));
        (z[5, 1], z[20, 0]) = (9, -9); // wrong values
        var outputs = new List<(string, object)>();

        LinearKalmanFilter Run(NoiseEstimate q, NoiseEstimate r, RobustLoss? loss = null)
        {
            var f = new LinearKalmanFilter(new DenseVector(2), Covariance.UnknownIn(2));
            foreach (var row in z.EnumerateRows())
            {
                f.Predict(0.9 * Eye(2), q.Through(g));
                f.Update(row, Eye(2), r, loss: loss, groupSize: loss is null ? null : 1);
            }

            return f;
        }

        NoiseEstimate CreateProcess() => new(DenseMatrix.OfArray(new[,] { { 0.3, 0.1 }, { 0.1, 0.2 } }));
        NoiseEstimate CreateSensor() => new(0.5 * Eye(2), NoiseStructure.Diagonal);

        foreach (var (name, loss) in Losses.Prepend(("normal", null!)))
        {
            var (q, r) = (CreateProcess(), CreateSensor());
            (q.IsFixed, r.IsFixed) = (true, true);
            var learner = Run(q, r, loss).NoiseLearner!;
            outputs.Add(($"{name}_score", learner.GetScore(q).Concat(learner.GetScore(r)).ToArray()));
            (q, r) = (CreateProcess(), CreateSensor());
            var filter = Run(q, r, loss);
            outputs.AddRange([($"{name}_process", q.Matrix), ($"{name}_sensor", r.Matrix), ($"{name}_likelihood", filter.LogLikelihood)]);
        }

        var (process, sensor) = (CreateProcess(), CreateSensor());
        var fit = NoiseFit.Find(() => Run(process, sensor), [process, sensor]);
        outputs.AddRange(
        [
            ("fit_process", process.Matrix), ("fit_sensor", sensor.Matrix), ("fit_likelihood", fit.LogLikelihood),
            ("fit_deviations", process.VarianceDeviations.Concat(sensor.VarianceDeviations).ToArray())
        ]);

        // A turning body that sees known points, and forgets old measurements.
        var (points, seen) = (DrawMatrix(4, 3), DrawMatrix(24, 3) * 0.05);
        var s = MotorStates.Create(PGaGeometricSpace.Create(3));
        var velocity = new RigidVelocity(DenseVector.OfArray([0.1, 0, 0]), new DenseMatrix(3, 3));
        foreach (var (name, mode) in new[] { ("iterated", UpdateMode.Iterated), ("invariant", UpdateMode.Invariant), ("unscented", UpdateMode.Unscented) })
        {
            var q = new NoiseEstimate(0.01 * Eye(6), NoiseStructure.Scale);
            var r = new NoiseEstimate(0.01 * Eye(3), NoiseStructure.Diagonal, 2, 30);
            var f = MotorFilter.Create(s.CreateGaussian(s.Exp(new DenseVector(6)), Covariance.FromVariance(6, 0.1)), mode);
            for (var k = 0; k < 6; k++)
            {
                f.PredictVelocity(velocity, 1, q);
                f.Update(f.Measurements.Points(RowsOf(points), RowsOf(points + seen.SubMatrix(4 * k, 4, 0, 3)), r));
            }

            outputs.AddRange([($"{name}_process", q.Matrix[0, 0]), ($"{name}_sensor", r.Matrix.Diagonal()), ($"{name}_translation", s.Decode(f.Mean).Translation)]);
        }

        Add("noise-estimation", [("z", z), ("g", g), ("points", points), ("seen", seen)], outputs.ToArray());
    }
}

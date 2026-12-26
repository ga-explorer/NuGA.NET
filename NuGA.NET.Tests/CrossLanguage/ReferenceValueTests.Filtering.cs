using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.SymmetryOperators.Filtering;
using NuGA.NET.SymmetryOperators.Symmetry;

namespace NuGA.NET.Tests.CrossLanguage;

// The Kalman filters.
public partial class ReferenceValueTests
{
    private static Matrix<double> Eye(int n) => DenseMatrix.CreateIdentity(n);

    private static Vector<double> Joined(Vector<double> a, Vector<double> b) => DenseVector.OfEnumerable(a.Concat(b));

    // The coordinates of a subspace depend on its basis, and the eigenvalues of the covariance do not.
    private static double[] Spread(Covariance p) => p.Root.Svd(false).S.Select(s => s * s).Order().ToArray();

    private void AddFiltering()
    {
        AddLinearFilter();
        AddMotorFilter();
        AddInertialFilter();
        AddTrackingFilters();
    }

    private void AddLinearFilter()
    {
        const int n = 3;
        var (f, h, g, z, c) = (DrawMatrix(n, n) * 0.4 + Eye(n) * 0.5, DrawMatrix(2, n), DrawMatrix(n, 2), DrawMatrix(4, 2), DrawMatrix(1, n).Row(0));
        var (r, q) = (Covariance.FromDeviations(0.1, 0.3), new Covariance(g));
        var outputs = new List<(string, object)>();
        foreach (var (name, start) in new[] { ("known", Covariance.FromVariance(n, 2)), ("unknown", Covariance.UnknownIn(n)) })
        {
            var filter = new LinearKalmanFilter(new DenseVector(n), start);
            foreach (var row in z.EnumerateRows())
            {
                filter.Update(row, h, r);
                filter.Predict(f, q, c);
            }

            var first = filter.Smooth()[0];
            outputs.AddRange(
            [
                ($"{name}_mean", filter.Mean), ($"{name}_covariance", filter.Covariance.Matrix), ($"{name}_likelihood", filter.LogLikelihood),
                ($"{name}_first", first.Mean), ($"{name}_first_covariance", first.Covariance.Matrix)
            ]);
        }

        var steady = new FilterStep(f, q, h, r).GetSteadyState();
        var angles = CovarianceBlades.GetObservability(f, h.SubMatrix(0, 1, 0, n)).Angles.ToArray();
        outputs.AddRange(
        [
            ("steady", steady.Prediction.Matrix), ("gain", steady.Gain), ("angles", angles),
            ("distance", CovarianceBlades.GetDistance(steady.Prediction, steady.Estimate))
        ]);

        // A ring of three channels.
        Matrix<double> Ring(Matrix<double> a, Matrix<double> b)
        {
            var shift = SymmetryGroups.TimeShiftMatrix(3);

            return Eye(3).KroneckerProduct(a) + shift.KroneckerProduct(b);
        }

        var group = new FiniteMatrixGroup("ring", [SymmetryGroups.TimeShiftMatrix(3).KroneckerProduct(Eye(2))]);
        var small = new SymmetricKalmanFilter(group, new DenseVector(6), Covariance.FromVariance(6, 1));
        var (rf, rh) = (Ring(f.SubMatrix(0, 2, 0, 2), g.SubMatrix(0, 2, 0, 2) * 0.1), Ring(h.SubMatrix(0, 1, 0, 2), h.SubMatrix(1, 1, 0, 2)));
        for (var k = 0; k < 2; k++)
        {
            small.Update(DenseVector.Create(3, i => z[k, 0] + i * z[k, 1]), rh, Covariance.FromVariance(3, 0.1));
            small.Predict(rf, Covariance.FromVariance(6, 0.2));
        }

        outputs.AddRange([("ring_mean", small.Mean), ("ring_covariance", small.Covariance.Matrix), ("ring_likelihood", small.LogLikelihood)]);
        Add("filter-linear", [("f", f), ("h", h), ("g", g), ("z", z), ("c", c)], outputs.ToArray());
    }

    private void AddMotorFilter()
    {
        var (points, noise, start, root) = (DrawMatrix(5, 3), DrawMatrix(5, 3) * 0.02, DrawMatrix(1, 6).Row(0) * 0.3, DrawMatrix(6, 6) * 0.1);
        var seen = DenseMatrix.Create(5, 3, (i, j) => Math.Round(points[i, (j + 1) % 3] + noise[i, j], 4)); // turned by 120° about (1, 1, 1)
        var s = MotorStates.Create(PGaGeometricSpace.Create(3));
        var prior = s.CreateGaussian(s.Exp(start), new Covariance(root + 0.3 * Eye(6)));
        var outputs = new List<(string, object)>();
        foreach (var (name, mode) in new[] { ("iterated", UpdateMode.Iterated), ("single", UpdateMode.SingleStep), ("invariant", UpdateMode.Invariant), ("unscented", UpdateMode.Unscented) })
        {
            var f = MotorFilter.Create(prior, mode);
            f.PredictMotion(s.CreateGaussian(s.Exp(0.5 * start), Covariance.FromVariance(6, 1e-3)));
            var result = f.Update(f.Measurements.Points(RowsOf(points), RowsOf(seen), Covariance.FromVariance(3, 0.01)));
            var motion = s.Decode(f.Mean);
            outputs.AddRange(
            [
                ($"{name}_rotation", motion.Rotation), ($"{name}_translation", motion.Translation),
                ($"{name}_covariance", f.Covariance.Matrix), ($"{name}_likelihood", result.LogLikelihood)
            ]);
        }

        Add("filter-motor", [("points", points), ("seen", seen), ("start", start), ("root", root)], outputs.ToArray());
    }

    private void AddInertialFilter()
    {
        var (change, w, a, seen) = (DrawMatrix(1, 9).Row(0) * 0.3, DrawMatrix(4, 3), DrawMatrix(4, 3) * 5, DrawMatrix(4, 3));
        var s = new ExtendedPoseStates();
        var pose = s.CreateGaussian(s.Exp(change), s.GetCovariance(0.1, 0.2, 0.3));
        var f = new InertialFilter(pose, Gaussian.OfVector(DenseVector.Create(6, 0.01), Covariance.FromVariance(6, 1e-3)));
        var points = Eye(3).EnumerateRows().ToArray();
        for (var k = 0; k < 4; k++)
        {
            f.PredictInertial(w.Row(k), a.Row(k), 0.1, Covariance.FromVariance(6, 1e-3));
            f.Update(f.Measurements.Position(seen.Row(k) * 0.1, Covariance.FromVariance(3, 0.01)));
        }

        f.Update(f.Measurements.Directions(points, points, Covariance.FromVariance(3, 0.1)));
        f.AddLandmark(seen.Row(0), Covariance.FromVariance(3, 0.01));
        Add("filter-inertial", [("change", change), ("w", w), ("a", a), ("seen", seen)],
        [
            ("rotation", f.Rotation), ("velocity", f.Velocity), ("position", f.Position), ("biases", f.Biases), ("landmark", f.Landmarks[0]),
            ("covariance", f.Covariance.Matrix), ("likelihood", f.LogLikelihood)
        ]);
    }

    private void AddTrackingFilters()
    {
        var (basis, other, turn, circle, radii) = (DrawMatrix(4, 2), DrawMatrix(4, 2), DrawSkew(4, 0.1), DrawMatrix(6, 3), DrawMatrix(6, 3) * 0.05);
        var space = EuclideanQuadraticSpace.Euclidean(4);
        var s = SubspaceStates.CreateWithVelocity(space, 2);
        var x = s.Check((space.Subspace(basis, 1), space.BivectorFromCoefficientsMatrix(turn)));
        var f = SubspaceMotionFilter.Create(s.CreateGaussian(x, Covariance.FromDeviations(0.3, 0.3, 0.3, 0.3, 0.1, 0.1, 0.1, 0.1)));
        f.PredictMotion(1, 0.01);
        var measured = basis + 0.2 * other;
        var result = f.Update(f.Measurements.Subspace(space.Subspace(measured), Covariance.FromVariance(4, 0.01)));

        // Points near a circle with the centre (1, 1, 1) and the radius 2.
        var points = DenseMatrix.Create(6, 3, (i, j) =>
            Math.Round(1 + (j == 2 ? 0 : 2 * circle[i, j] / Math.Sqrt(circle[i, 0] * circle[i, 0] + circle[i, 1] * circle[i, 1])) + radii[i, j], 4));
        var c = new RoundStates(EuclideanQuadraticSpace.Euclidean(3), 2);
        var m = MotorStates.Create(PGaGeometricSpace.Create(3));
        var start = new Round(DenseVector.Create(3, 0.8), EuclideanQuadraticSpace.Euclidean(3).Subspace(Eye(3).SubMatrix(0, 3, 0, 2)), 2.2);
        var g = new RoundFilter(c.CreateGaussian(start, c.GetCovariance(0.3, 0.2, 0.1)));
        var update = g.Update(g.Measurements.Points(RowsOf(points), 0.01));
        g.PredictMotion(m.CreateGaussian(m.Exp(DenseVector.OfArray([0.3, 0, 0.1, 0, 0.2, 0.1])), Covariance.FromVariance(6, 0.01)));

        Add("filter-tracking", [("basis", basis), ("measured", measured), ("turn", turn), ("points", points)],
        [
            ("subspace", Projector(f.Mean.Subspace.GetBasisMatrix())), ("velocity", f.Mean.Velocity.CoefficientsMatrix), ("spread", Spread(f.Covariance)),
            ("likelihood", result.LogLikelihood), ("center", g.Mean.Center), ("radius", g.Mean.Radius),
            ("plane", Projector(g.Mean.Direction!.GetBasisMatrix())), ("round_spread", Spread(g.Covariance)), ("round_likelihood", update.LogLikelihood)
        ]);

        static Matrix<double> Projector(Matrix<double> q) => q * (q.Transpose() * q).Inverse() * q.Transpose();
    }
}

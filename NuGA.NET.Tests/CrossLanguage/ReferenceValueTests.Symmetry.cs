using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.SymmetryOperators.Filtering;
using NuGA.NET.SymmetryOperators.Passivity;
using NuGA.NET.SymmetryOperators.Polarization;
using NuGA.NET.SymmetryOperators.Symmetry;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.Tests.CrossLanguage;

// Filters with a symmetry, passivity and stability margins.
public partial class ReferenceValueTests
{
    private void AddSymmetricFiltering()
    {
        AddSymmetricSystem();
        AddPolyphaseTracker();
        AddFramesAndSpectra();
        AddPassivity();
        AddPoseSymmetry();
    }

    private void AddSymmetricSystem()
    {
        // Three phases with two states each. The group shifts the phases.
        var group = new FiniteMatrixGroup("ring", [SymmetryGroups.TimeShiftMatrix(3).KroneckerProduct(Eye(2))]);
        var phases = SymmetryGroups.CyclicChannelShift(3);
        var joint = new FiniteMatrixGroup("both", [SymmetryGroups.TimeShiftMatrix(3).KroneckerProduct(Eye(2)).DiagonalStack(SymmetryGroups.TimeShiftMatrix(3))]);
        var (a, h, q, samples) = (DrawMatrix(6, 6) * 0.2, DrawMatrix(3, 6), DrawMatrix(6, 6), DrawMatrix(9, 6));
        var f = group.Average(a);
        var both = DenseMatrix.Create(9, 9, (i, j) => i >= 6 && j < 6 ? h[i - 6, j] : 0);
        var symmetricH = joint.Average(both).SubMatrix(6, 3, 0, 6);
        var noise = SymmetricFiltering.Average(new Covariance(q), group);
        var modes = new ModeDecomposition(group);
        var steady = SymmetricFiltering.GetSteadyState(modes, f, noise, symmetricH, Covariance.FromVariance(3, 0.5));
        var loops = modes.GetBlocks(steady.ClosedLoop).Select(b => b.Evd().EigenValues.Max(z => z.Magnitude)).ToArray();
        var report = CovarianceSymmetry.GetAveragedFilterReport(group, phases, new FilterStep(f, new Covariance(q), symmetricH, Covariance.FromVariance(3, 0.5)));
        var test = CovarianceSymmetry.Test(samples, modes);
        Add("symmetric-system", [("a", a), ("h", h), ("q", q), ("samples", samples)],
        [
            ("prediction", steady.Prediction.Matrix), ("estimate", steady.Estimate.Matrix), ("gain", steady.Gain), ("loops", loops),
            ("shares", CovarianceSymmetry.GetShares(new Covariance(q), group)),
            ("circularity", CovarianceSymmetry.GetCircularityCoefficients(new Covariance(q))),
            ("sample_covariance", CovarianceSymmetry.Estimate(samples, group).Matrix), ("statistic", test.Statistic),
            ("total_variance", report.TotalVariance), ("loss", report.Loss)
        ]);
    }

    private void AddPolyphaseTracker()
    {
        var noise = DrawMatrix(12, 3) * 0.02;
        var x = DenseMatrix.Create(12, 3, (t, i) => Math.Round((i == 0 ? 0.4 : 1) * Math.Cos(2 * Math.PI * (50.5 * t / 1000 - i / 3.0)) + noise[t, i], 4));
        var outputs = new List<(string, object)>();
        foreach (var (name, deviation) in new[] { ("known", (double?)null), ("unknown", 1.0) })
        {
            var tracker = new PolyphaseTracker(new PolyphaseModel(1000, [50], Covariance.FromVariance(3, 1e-3), 0.5) { FrequencyDeviation = deviation, FrequencyNoise = deviation is null ? 0 : 0.1 });
            var last = tracker.Track(x)[^1];
            var smooth = tracker.Smooth()[3];
            outputs.AddRange(
            [
                ($"{name}_phasors", Vector<Complex>.Build.Dense(last.Phasors)), ($"{name}_covariance", last.Covariance.Matrix),
                ($"{name}_likelihood", tracker.LogLikelihood), ($"{name}_frequency", last.Frequencies), ($"{name}_smooth", smooth.Mean)
            ]);
        }

        Add("polyphase-tracker", [("x", x)], outputs.ToArray());
    }

    private void AddFramesAndSpectra()
    {
        var (f, q, z, c, root) = (DrawMatrix(2, 2) * 0.3, DrawMatrix(2, 2) * 0.2, DrawMatrix(5, 2), DrawMatrix(3, 2), DrawMatrix(6, 6) * 0.02);
        var turn = RotatingFrameFilter.GetFrameRotation(0.3);
        var step = new FilterStep(f, new Covariance(q), Eye(2), Covariance.FromVariance(2, 0.1));
        var filter = new RotatingFrameFilter(step, turn, turn, new DenseVector(2), Covariance.FromVariance(2, 1));
        foreach (var row in z.EnumerateRows())
        {
            filter.Predict(DenseVector.OfArray([0.1, 0]));
            filter.Update(row);
        }

        var (linear, mirror) = RotatingFrameFilter.GetMirrorParts(filter.FrameEstimate.Covariance);
        var response = new SteadyResponse(step);
        var spectrum = WienerFilter.GetStateSpaceSpectrum(f, new Covariance(q), 8);
        var wiener = WienerFilter.Create(spectrum, Enumerable.Repeat((0.1 * Eye(2)).ToComplex(), 8).ToArray());
        var phasor = Enumerable.Range(0, 3).Select(i => new Complex(c[i, 0], c[i, 1])).ToArray();
        var ellipse = new UncertainEllipse(phasor, new Covariance(root));
        Add("frames-and-spectra", [("f", f), ("q", q), ("z", z), ("c", c), ("root", root)],
        [
            ("mean", filter.Estimate.Mean), ("covariance", filter.Estimate.Covariance.Matrix), ("likelihood", filter.LogLikelihood),
            ("first", filter.Smooth()[1].Mean), ("linear", linear), ("mirror", mirror), ("filter", response.GetFilter(0.7)),
            ("prediction", response.GetPrediction(0.7)), ("smoother", response.GetSmoother(0.7)), ("wiener", wiener.Operator.ToMatrix()),
            ("wiener_error", wiener.ErrorCovariance), ("axes", new[] { ellipse.SemiMajor, ellipse.SemiMinor, ellipse.Phase }),
            ("axes_covariance", ellipse.AxesCovariance.Matrix), ("normal", ellipse.Normal), ("normal_covariance", ellipse.NormalCovariance.Matrix),
            ("angles", new[] { ellipse.PhaseDeviation, ellipse.DirectionDeviation, ellipse.TiltDeviations.Major, ellipse.TiltDeviations.Minor })
        ]);
    }

    private void AddPassivity()
    {
        var (a, b, c, d) = (DrawMatrix(4, 4), DrawMatrix(4, 2), DrawMatrix(2, 4), DrawMatrix(2, 2));
        var (continuous, discrete) = (a - 6 * Eye(4), a * 0.2);
        var outputs = new List<(string, object)>();
        foreach (var (name, m, isDiscrete) in new[] { ("continuous", continuous, false), ("discrete", discrete, true) })
        {
            var model = new StateSpaceModel(m, b, c, d + 8 * Eye(2), isDiscrete);
            var margin = new StabilityMargin(m, null, isDiscrete);
            outputs.AddRange(
            [
                ($"{name}_passivity", model.GetPassivity().Margin), ($"{name}_storage", model.GetStorage()),
                ($"{name}_margin", new[] { margin.Margin, margin.EigenvalueMargin })
            ]);
        }

        Add("passivity", [("a", a), ("b", b), ("c", c), ("d", d)], outputs.ToArray());
    }

    private void AddPoseSymmetry()
    {
        var (center, root) = (DrawMatrix(1, 3).Row(0), DrawMatrix(6, 6) * 0.1);
        var square = new[] { (1, 0), (0, 1), (-1, 0), (0, -1) }.Select(p => center + DenseVector.OfArray([p.Item1, p.Item2, 0])).ToArray();
        var symmetry = PoseSymmetry.Create(MotorStates.Create(PGaGeometricSpace.Create(3)), square);
        var start = Gaussian.OfVector(center, new Covariance(root.SubMatrix(0, 3, 0, 3)));
        static Vector<double> Turn(Vector<double> x) => DenseVector.OfArray([Math.Sin(x[0]) * x[1], x[2] * x[2] * x[2]]);

        var part = start.GetBestLinearPart(Turn, new VectorStates(2), 6);
        var filter = new KalmanFilter<Vector<double>, QuadraticSpaces.Calculus.VectorTangent<QuadraticSpaces.Subspaces.EuclideanSubspace,
            QuadraticSpaces.Bivectors.EuclideanBivector, QuadraticSpaces.Similitudes.EuclideanSimilitude>>(start, UpdateMode.Quadrature);
        filter.Update(StateMeasurement.OfNumbers(start.States, Turn, DenseVector.OfArray([0.5, 0.2]), Covariance.FromVariance(2, 0.1)));
        Add("pose-symmetry", [("center", center), ("root", root)],
        [
            ("order", (double)symmetry.Rotations.Count), ("average", symmetry.Average(new Covariance(root)).Matrix),
            ("defect", symmetry.GetDefect(new Covariance(root))), ("mean", part.Mean), ("gain", part.Gain), ("distortion", part.Distortion.Matrix),
            ("updated", filter.Mean), ("updated_covariance", filter.Covariance.Matrix), ("likelihood", filter.LogLikelihood)
        ]);
    }
}

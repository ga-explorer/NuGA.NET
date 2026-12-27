using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.Tests.CrossLanguage;

// Outermorphisms, projective maps and cameras.
public partial class ReferenceValueTests
{
    private void AddOutermorphisms()
    {
        AddMapsBetweenSpaces();
        AddOperators();
        AddProjectiveMaps();
        AddCameras();
        AddMapFunctions();
        AddGenerators();
        AddMapFits();
    }

    /// <summary>A blade as the skew matrix or the projector of its basis, times its weight, which does not depend on the basis.</summary>
    private static Matrix<double> BladeMatrix(QuadraticSubspaceBase blade)
    {
        var a = blade.GetBasisMatrix();
        if (a.ColumnCount != 2) return a * a.Transpose() * Math.Abs(blade.Weight);
        var (u, v) = (a.Column(0), a.Column(1));

        return blade.Weight * (u.OuterProduct(v) - v.OuterProduct(u));
    }

    private static Matrix<double> Projector(QuadraticSubspaceBase blade) => blade.GetBasisMatrix() * blade.GetBasisMatrix().Transpose();

    private void AddMapsBetweenSpaces()
    {
        var (input, output) = (CanonicalQuadraticSpace.FromSignature(3, 1, 0), EuclideanQuadraticSpace.Euclidean(3));
        var (a, plane, c, x, target) = (DrawMatrix(3, 4), DrawMatrix(4, 2), DrawSkew(4, 1), DrawMatrix(1, 4), DrawMatrix(3, 2));
        var f = Outermorphism.FromMatrix(input, output, a);
        Add("outermorphism-map",
            [("a", a), ("plane", plane), ("c", c), ("x", x), ("target", target)],
            [
                ("vector", f.MapVector(x.Row(0))), ("blade", BladeMatrix(f.MapSubspace(input.Subspace(plane, 1.5)))),
                ("bivector", f.MapBivector(input.BivectorFromCoefficientsMatrix(c)).CoefficientsMatrix), ("adjoint", f.Adjoint().GetMatrix()),
                ("compound", f.CompoundMatrix(2)), ("kernel", Projector(f.Kernel())), ("pull_back", Projector(f.PullBack(output.Subspace(target))))
            ]);
    }

    private void AddOperators()
    {
        var space = CanonicalQuadraticSpace.FromSignature(3, 1, 0);
        var (a, x, plane, c) = (DrawMatrix(4, 4), DrawMatrix(1, 4), DrawMatrix(4, 2), DrawSkew(4, 0.2));
        var f = Outermorphism.FromMatrix(space, a);
        var blade = space.Subspace(plane);
        var witt = WittQuadraticSpace.Witt(3, 1);
        Add("outermorphism-operator",
            [("a", a), ("x", x), ("plane", plane), ("c", c)],
            [
                ("determinant", f.Determinant()), ("inverse", f.Inverse().GetMatrix()), ("power", f.Power(3).GetMatrix()),
                ("normal", f.MapHyperplaneNormal(x.Row(0))), ("dual_blade", BladeMatrix(f.MapDualSubspace(blade))),
                ("hyperplane_reflection", Outermorphism.HyperplaneReflection(space, x.Row(0)).GetMatrix()),
                ("projection", Outermorphism.SubspaceProjection(blade).GetMatrix()), ("rejection", Outermorphism.SubspaceRejection(blade).GetMatrix()),
                ("reflection", Outermorphism.SubspaceReflection(blade).GetMatrix()),
                ("similitude", Outermorphism.FromSimilitude(space.SimilitudeFromBivector(space.BivectorFromCoefficientsMatrix(c), 2)).GetMatrix()),
                ("coordinates", Outermorphism.ChangeOfCoordinates(space, witt).GetMatrix())
            ]);
    }

    private static readonly Matrix<double> CameraMatrix = DenseMatrix.OfArray(new double[,] { { 800, 0, 320 }, { 0, 780, 240 }, { 0, 0, 1 } });

    private void AddProjectiveMaps()
    {
        var p = PGaGeometricSpace.Create(3);
        var (h, x, d) = (DenseMatrix.CreateIdentity(4) + 0.1 * DrawMatrix(4, 4), DrawMatrix(1, 3).Row(0), DrawMatrix(1, 3).Row(0));
        var translation = DenseVector.OfArray([0.1, -0.2, 7]);
        var (camera, g) = (p.PinholeCamera(CameraMatrix, null, translation), p.Homography(h));
        var line = camera.OutputSpace.DecodeHyperPlane(camera.MapFlat(p.Line(x, d)));
        var sign = Math.Sign(line.Normal[0]);
        var clarke = new ClarkeTransform(6).GetPlaneOutermorphism(1);
        Add("outermorphism-projective",
            [("h", h), ("x", x), ("d", d), ("calibration", CameraMatrix), ("translation", translation)],
            [
                ("homography", g.MapPoint(x)), ("image", camera.MapPoint(x)), ("depth", camera.Depth(x)), ("center", camera.GetCenter()),
                ("line_normal", line.Normal * sign), ("line_distance", line.OriginDistance * sign), ("clarke", clarke.GetMatrix())
            ]);
    }

    private void AddCameras()
    {
        var p = PGaGeometricSpace.Create(3);
        var s = MotorStates.Create(p);
        var camera = p.PinholeCamera(CameraMatrix, null, DenseVector.OfArray([0, 0, 7.0]));
        var (x, d, noise) = (DrawMatrix(8, 3), DrawMatrix(8, 3), DrawMatrix(24, 2) * 0.3);
        var truth = DenseVector.OfArray([0.2, -0.1, 0.15, 0.3, -0.2, 0.1]);
        var (r, t, _) = s.Decode(s.Exp(truth));
        Matrix<double> See(Matrix<double> points, int row)
        {
            var image = DenseMatrix.OfRowVectors(points.EnumerateRows().Select(v => camera.MapPoint(r.TransposeThisAndMultiply(v - t))));

            return (image + noise.SubMatrix(row, 8, 0, 2)).Map(v => Math.Round(v, 3));
        }

        var (points, starts, ends) = (See(x, 0), See(x, 8), See(x + d, 16));
        points[0, 0] += 150; // a wrong match
        var outputs = new List<(string, object)>();
        foreach (var (name, loss) in Losses.Select(l => (l.Name, (RobustLoss?)l.Loss)).Prepend(("normal", null)))
        {
            var f = MotorFilter.Create(s.CreateGaussian(s.Exp(new DenseVector(6)), Covariance.FromVariance(6, 0.1)), loss: loss);
            var pixels = Covariance.FromVariance(2, 0.36);
            var (first, _) = f.Measurements.CameraPoints(camera, RowsOf(x), RowsOf(points), pixels).Linearize(s, f.Mean);
            var (second, _) = f.Measurements.CameraLines(camera, RowsOf(x), RowsOf(d), RowsOf(starts), RowsOf(ends), pixels).Linearize(s, f.Mean);
            if (loss is null) outputs.AddRange([("points_residual", first), ("lines_residual", second.PointwiseAbs())]);
            f.Update(f.Measurements.CameraLines(camera, RowsOf(x), RowsOf(d), RowsOf(starts), RowsOf(ends), pixels));
            f.Update(f.Measurements.CameraPoints(camera, RowsOf(x), RowsOf(points), pixels));
            var motion = s.Decode(f.Mean);
            outputs.AddRange([($"{name}_rotation", motion.Rotation), ($"{name}_translation", motion.Translation), ($"{name}_covariance", f.Covariance.Matrix)]);
        }

        Add("outermorphism-cameras", [("x", x), ("d", d), ("points", points), ("starts", starts), ("ends", ends), ("calibration", CameraMatrix)], outputs.ToArray());
    }

    private Matrix<double> DrawMetric(int n)
    {
        var a = DrawMatrix(n, n);

        return a.TransposeAndMultiply(a) + DenseMatrix.CreateIdentity(n);
    }

    private void AddMapFunctions()
    {
        var (a, square, metricIn, metricOut, plane) = (DrawMatrix(3, 4), DrawMatrix(4, 4), DrawMetric(4), DrawMetric(3), DrawMatrix(4, 2));
        var (x, y) = (SylvesterQuadraticSpace.Sylvester(metricIn), SylvesterQuadraticSpace.Sylvester(metricOut));
        var (f, g) = (Outermorphism.FromMatrix(x, y, a), Outermorphism.FromMatrix(EuclideanQuadraticSpace.Euclidean(4), x, square));
        var h = Outermorphism.FromMatrix(EuclideanQuadraticSpace.Euclidean(4), square);
        var (svd, polar, blade) = (f.SingularValueDecomposition(), g.PolarDecomposition(), x.Subspace(plane));
        var restriction = f.Restrict(blade).GetMatrix();
        var turn = Outermorphism.FromBivector(h.SkewBivector()).GetMatrix();
        var rotation = OuterDerivation.FromMatrix(h.Space, turn).Exp();
        Add("outermorphism-functions",
            [("a", a), ("square", square), ("metric_in", metricIn), ("metric_out", metricOut), ("plane", plane)],
            [
                ("singular_values", svd.SingularValues), ("principal_plane", Projector(svd.InputSubspace(2))), ("largest_gain", svd.LargestGain(2)),
                ("isometry", polar.Isometry.GetMatrix()), ("stretch", polar.Stretch.GetMatrix()), ("output_stretch", polar.OutputStretch().GetMatrix()),
                ("pseudoinverse", f.Pseudoinverse().GetMatrix()), ("low_rank", f.LowRankApproximation(2).GetMatrix()),
                ("condition_number", g.ConditionNumber()), ("volume_factor", f.VolumeFactor(blade)), ("restriction", restriction * restriction.Transpose()),
                ("adjugate", h.Adjugate().GetMatrix()), ("characteristic", h.CharacteristicCoefficients()), ("trace", h.Trace()),
                ("symmetric", h.SymmetricPart().GetMatrix()), ("nearest_similitude", h.NearestSimilitude().GetSimilarityMatrix()),
                ("log_determinant", h.SignAndLogDeterminant().LogAbs),
                ("kinds", DenseVector.OfArray([(int)f.Classify(), (int)h.Classify(), (int)rotation.Classify(),
                    (int)Outermorphism.SubspaceProjection(blade).Classify(), (int)Outermorphism.HyperplaneReflection(h.Space, a.Row(0)).Classify(),
                    (int)Outermorphism.Scaling(h.Space, -2.0).Classify()]))
            ]);
    }

    private void AddGenerators()
    {
        var space = CanonicalQuadraticSpace.FromSignature(3, 1, 0);
        var (a, b, c, plane) = (0.3 * DrawMatrix(4, 4), 0.3 * DrawMatrix(4, 4), DrawSkew(4, 1), DrawMatrix(4, 2));
        var (d, e, blade) = (OuterDerivation.FromMatrix(space, a), OuterDerivation.FromMatrix(space, b), space.Subspace(plane));
        var (f, g) = (d.Exp(), e.Exp());
        var polar = f.PolarDecomposition();
        var (u, v) = (plane.Column(0), plane.Column(1));
        Add("outermorphism-generators",
            [("a", a), ("b", b), ("c", c), ("plane", plane)],
            [
                ("exponential", f.GetMatrix()), ("long_exponential", d.Exp(9).GetMatrix()), ("logarithm", f.Log().GetMatrix()),
                ("fractional_power", f.FractionalPower(0.3).GetMatrix()), ("interpolation", f.Interpolate(g, 0.25).GetMatrix()),
                ("commutator", d.Commutator(e).GetMatrix()), ("compound", d.CompoundMatrix(2)), ("symmetric", d.SymmetricPart().GetMatrix()),
                ("skew", d.SkewBivector().CoefficientsMatrix), ("flow", OuterDerivation.FromBivector(d.SkewBivector()).Exp().GetMatrix()),
                ("bivector", d.MapBivector(space.BivectorFromCoefficientsMatrix(c)).CoefficientsMatrix),
                ("isometry", polar.Isometry.GetMatrix()), ("stretch", polar.Stretch.GetMatrix())
            ]);
    }

    private void AddMapFits()
    {
        var p = PGaGeometricSpace.Create(3);
        var turn = OuterDerivation.FromMatrix(EuclideanQuadraticSpace.Euclidean(3), DrawSkew(3, 0.3)).Exp().GetMatrix();
        var translation = DenseVector.OfArray([0.1, -0.2, 7]);
        var camera = p.PinholeCamera(CameraMatrix, turn, translation);
        var (x, noise, starts, ends) = (DrawMatrix(20, 3), DrawMatrix(20, 2) * 0.5, DrawMatrix(8, 3), DrawMatrix(8, 3));
        Matrix<double> See(Matrix<double> points)
            => DenseMatrix.OfRowVectors(points.EnumerateRows().Select(camera.MapPoint)).Map(v => Math.Round(v, 3));
        var (image, first, last) = (See(x) + noise, See(starts), See(ends));
        var wrong = image.Clone();
        for (var i = 0; i < 3; i++) wrong[i, 0] += 60 + 20 * i;
        var third = DrawMatrix(3, 3) + 3 * DenseMatrix.CreateIdentity(3);
        var affine = (x * third.Transpose() + noise.Append(noise.SubMatrix(0, 20, 0, 1))).Map(v => Math.Round(v, 6));

        // The scale and the sign of a projective matrix are free.
        static Matrix<double> Unit(Matrix<double> m) => m / (m.FrobeniusNorm() * Math.Sign(m[m.RowCount - 1, m.ColumnCount - 1]));
        var outputs = new List<(string, object)>();
        void Append<TMap>(string name, MapFitResult<TMap> result) => outputs.AddRange(
        [
            ($"{name}_matrix", Unit(result.Matrix)), ($"{name}_sigma", result.StandardDeviation), ($"{name}_weights", result.Weights.ToArray()),
            ($"{name}_residuals", DenseMatrix.OfRowArrays(result.Residuals))
        ]);

        var plain = new ProjectiveMapFit(p, camera.OutputSpace);
        var linear = plain.Fit(RowsOf(x), RowsOf(image));
        Append("camera", linear);
        outputs.Add(("camera_covariance", linear.GetPointCovariance(DenseVector.OfArray([0.3, 0.2, -0.1]))));
        Append("lines", plain.Fit(RowsOf(x), RowsOf(image), [.. RowsOf(starts).Zip(RowsOf(ends))], [.. RowsOf(first).Zip(RowsOf(last))]));
        foreach (var (name, loss) in Losses.Select(l => (l.Name, l.Loss)))
            Append(name, new ProjectiveMapFit(p, camera.OutputSpace, false, new MapFitOptions(loss)).Fit(RowsOf(x), RowsOf(wrong)));
        Append("affine", new ProjectiveMapFit(p, p, true).Fit(RowsOf(x), RowsOf(affine)));
        Append("vectors", OutermorphismFit.Fit(EuclideanQuadraticSpace.Euclidean(3), EuclideanQuadraticSpace.Euclidean(3), RowsOf(x), RowsOf(affine)));
        var parts = linear.Map.GetCameraParameters();
        outputs.AddRange([("calibration", parts.Calibration), ("rotation", parts.Rotation), ("translation", parts.Translation)]);
        Add("outermorphism-fits",
            [("x", x), ("image", image), ("wrong", wrong), ("affine", affine), ("starts", starts), ("ends", ends), ("first", first), ("last", last)],
            outputs.ToArray());
    }
}

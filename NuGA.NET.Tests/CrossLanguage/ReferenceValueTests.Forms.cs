using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Forms;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;

namespace NuGA.NET.Tests.CrossLanguage;

// Equations, means, observers, time-dependent flows and covariances of maps, and bilinear forms.
public partial class ReferenceValueTests
{
    private void AddMapOperations()
    {
        var (a, square, metricIn, metricOut, y) = (DrawMatrix(5, 4), DrawMatrix(4, 4), DrawMetric(4), DrawMetric(5), DrawMatrix(5, 2));
        var (p, q, c, observer) = (0.2 * DrawMatrix(4, 4), 0.2 * DrawMatrix(4, 4), 0.2 * DrawMatrix(4, 4), DrawMatrix(1, 4));
        observer[0, 3] = 5.0;
        var (inner, outer) = (SylvesterQuadraticSpace.Sylvester(metricIn), SylvesterQuadraticSpace.Sylvester(metricOut));
        var lorentz = CanonicalQuadraticSpace.FromSignature(3, 1, 0);
        var (f, g) = (Outermorphism.FromMatrix(inner, outer, a), Outermorphism.FromMatrix(lorentz, square));
        var (x, z, w) = (OuterDerivation.FromMatrix(lorentz, p), OuterDerivation.FromMatrix(lorentz, q), OuterDerivation.FromMatrix(lorentz, c));
        Outermorphism<CanonicalQuadraticSpace> Turn(OuterDerivation<CanonicalQuadraticSpace> d) => OuterDerivation.FromBivector(d.SkewBivector()).Exp();
        var svd = f.SingularValueDecomposition();
        var moving = Turn(x).BoostAndRotation(observer.Row(0));
        double[] weights = [1, 2, 0.5], times = [0, 0.3, 0.5, 0.9, 1];
        Add("outermorphism-operations",
            [("a", a), ("square", square), ("metric_in", metricIn), ("metric_out", metricOut), ("y", y), ("p", p), ("q", q), ("c", c), ("observer", observer),
                ("weights", weights), ("times", times)],
            [
                ("solution", g.SolveMany(y.SubMatrix(0, 4, 0, 2))), ("least_squares", f.SolveLeastSquares(y)),
                ("smallest_gain", svd.SmallestGain(2)), ("condition", f.ConditionNumber(2)), ("distance", f.DistanceToIsometry()),
                ("volume_preserving", g.VolumePreservingPart().GetMatrix()), ("conjugate", x.Exp().ConjugateBy(g).GetMatrix()),
                ("order", (double)Outermorphism.FromMatrix(lorentz, DenseMatrix.Create(4, 4, (i, j) => (i + 1) % 4 == j ? 1 : 0)).ConjugateBy(g).GetOrder()!.Value),
                ("mean", Outermorphism.GetMean([x.Exp(), z.Exp(), w.Exp()], weights).GetMatrix()),
                ("mean_similitude", Outermorphism.GetMean([Turn(x), Outermorphism.Scaling(lorentz, 2) * Turn(z), Turn(w)], weights).GetMatrix()),
                ("boost", moving.Boost.GetMatrix()), ("rotation", moving.Rotation.GetMatrix()), ("rapidity", moving.Rapidity), ("velocity", moving.Velocity),
                ("boost_bivector", moving.Generator.SkewBivector().CoefficientsMatrix),
                ("magnus", OuterDerivation.MagnusExp(t => x + Math.Sin(3 * t) * z + t * t * w, 0.2, 1.5, 3).GetMatrix()),
                ("magnus_samples", OuterDerivation.MagnusExp(times, times.Select(t => x + Math.Sin(3 * t) * z + t * t * w).ToArray()).GetMatrix())
            ]);

        AddConing();
        AddSubspaceCovariance();
    }

    private void AddConing()
    {
        var (change, w, a) = (0.3 * DrawMatrix(1, 9).Row(0), DrawMatrix(4, 3), 5 * DrawMatrix(4, 3));
        var s = new ExtendedPoseStates();
        var f = new InertialFilter(s.CreateGaussian(s.Exp(change), s.GetCovariance(0.1, 0.2, 0.3)),
            Gaussian.OfVector(DenseVector.Create(6, 0.01), Covariance.FromVariance(6, 1e-3)), hasConingCorrection: true);
        for (var k = 0; k < 4; k++) f.PredictInertial(w.Row(k), a.Row(k), k == 1 ? 0.2 : 0.1, Covariance.FromVariance(6, 1e-3));
        Add("filter-coning", [("change", change), ("w", w), ("a", a)],
            [("rotation", f.Rotation), ("velocity", f.Velocity), ("position", f.Position), ("covariance", f.Covariance.Matrix)]);
    }

    private void AddSubspaceCovariance()
    {
        var (source, noise, a, metricIn, metricOut, plane) =
            (DrawMatrix(12, 4), 0.02 * DrawMatrix(12, 3), DrawMatrix(3, 4), DrawMetric(4), DrawMetric(3), DrawMatrix(4, 2));
        var near = a * plane;
        var others = (near.Append(near).Append(near) + 0.2 * DrawMatrix(3, 6)).Map(v => Math.Round(v, 6));
        var (x, y) = (SylvesterQuadraticSpace.Sylvester(metricIn), SylvesterQuadraticSpace.Sylvester(metricOut));
        var target = (source * a.Transpose() + noise).Map(v => Math.Round(v, 6));
        var fit = OutermorphismFit.Fit(x, y, RowsOf(source), RowsOf(target));
        var blade = x.Subspace(plane);
        // The coordinates depend on the bases of the blades. The distances to other planes do not.
        var (exact, uncertain) = (fit.GetSubspaceCovariance(blade), fit.GetSubspaceCovariance(blade, Covariance.FromVariance(4, 1e-4)));
        double[] Distances(Gaussian<SylvesterSubspace, SubspaceTangent<SylvesterSubspace, SylvesterBivector, SylvesterSimilitude>> g)
            => Enumerable.Range(0, 3).Select(k => Math.Sqrt(g.GetNormalizedErrorSquared(y.Subspace(others.SubMatrix(0, 3, 2 * k, 2))))).ToArray();
        Add("outermorphism-covariance",
            [("source", source), ("target", target), ("metric_in", metricIn), ("metric_out", metricOut), ("plane", plane), ("others", others)],
            [("image", Projector(exact.Mean)), ("exact", Distances(exact)), ("uncertain", Distances(uncertain))]);
    }

    private void AddForms()
    {
        var (metric, matrix, stiffness, mass, x, y, u, v, a, c) = (DrawMetric(4), DrawMatrix(4, 4), DrawMetric(4), DrawMetric(4), DrawMatrix(1, 4), DrawMatrix(1, 4),
            DrawMatrix(4, 2), DrawMatrix(4, 2), DrawMatrix(4, 3), DrawSkew(4, 1));
        var space = SylvesterQuadraticSpace.Sylvester(metric);
        var form = BilinearForm.FromMatrix(space, matrix);
        var symmetric = form.SymmetricPart();
        var axes = symmetric.GetPrincipalAxes();
        var modes = BilinearForm.FromMatrix(space, stiffness).GetPrincipalAxes(BilinearForm.FromMatrix(space, mass));
        var map = Outermorphism.FromMatrix(EuclideanQuadraticSpace.Euclidean(3), space, a);
        var degenerate = BilinearForm.FromMatrix(space, a * DenseMatrix.OfDiagonalArray([1, -2, 0]) * a.Transpose());
        var (p, q, r) = symmetric.Signature;
        var (p2, q2, r2) = degenerate.Signature;
        Add("bilinear-form",
            [("metric", metric), ("matrix", matrix), ("stiffness", stiffness), ("mass", mass), ("x", x), ("y", y), ("u", u), ("v", v), ("a", a), ("c", c)],
            [
                ("value", form.Evaluate(x.Row(0), y.Row(0))), ("quadratic", form.EvaluateQuadratic(x.Row(0))), ("many", form.EvaluateMany(u, v)),
                ("blades", form.EvaluateBlades(space.Subspace(u), space.Subspace(v, 2))), ("compound", form.CompoundMatrix(2)),
                ("pull_back", form.PullBack(map).GetMatrix()), ("operator", form.ToOperator().GetMatrix()), ("bivector", form.ToBivector().CoefficientsMatrix),
                ("from_bivector", BilinearForm.FromBivector(space.BivectorFromCoefficientsMatrix(c)).GetMatrix()),
                ("signatures", new double[] { p, q, r, p2, q2, r2, degenerate.Rank }), ("radical", Projector(degenerate.Radical())),
                ("complement", Projector(form.OrthogonalComplement(space.Subspace(u)))),
                ("principal_values", axes.Values.ToArray()), ("principal_plane", Projector(axes.Subspace(1, 2))),
                ("modes", modes.Values.ToArray()), ("softest_mode", Projector(modes.Subspace(0))),
                ("nearest_positive", form.NearestPositive().GetMatrix()), ("limited", form.NearestPositive(0.3, BilinearForm.FromMatrix(space, mass)).GetMatrix())
            ]);
    }
}

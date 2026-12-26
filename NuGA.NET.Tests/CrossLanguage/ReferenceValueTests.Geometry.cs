using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.Scalars;

namespace NuGA.NET.Tests.CrossLanguage;

// Rates in CGA and PGA, fits, geodesics, sensitivity and curved surfaces.
public partial class ReferenceValueTests
{
    private static Vector<double>[] RowsOf(Matrix<double> m) => m.EnumerateRows().ToArray();

    private void AddGeometryCalculus()
    {
        AddGeometry("canonical", CanonicalCGaGeometricSpace.Create(3));
        AddGeometry("witt", WittCGaGeometricSpace.Create(3));
        AddGeometry("pga", PGaGeometricSpace.Create(3));
        AddFits();
        AddFittedObjects();
        AddGeodesics();
        AddManifolds();
    }

    // The arguments are dynamic, because the three geometric spaces have the same methods but no common type.
    private void AddGeometry(string name, dynamic g)
    {
        var space = EuclideanQuadraticSpace.Euclidean(3);
        var calculus = space.GetCalculus();
        var (x, dx, d, dd) = (DrawMatrix(3, 1).Column(0), DrawMatrix(3, 1).Column(0), DrawMatrix(3, 1).Column(0), DrawMatrix(3, 1).Column(0));
        var (y, a) = (DrawMatrix(3, 1).Column(0), DrawMatrix(3, 2));
        var numbers = DrawMatrix(1, 4).Row(0);
        dynamic center = calculus.Variable(x).WithRates(dx), direction = calculus.Variable(d).WithRates(dd);
        dynamic s = Float64ScalarJet.FromRates(numbers[0], [numbers[1]]), t = Float64ScalarJet.FromRates(numbers[2], [numbers[3]]);
        dynamic plane = space.Subspace(a, 1);

        dynamic motor = g.ScrewMotion3D(center, direction, s, t);
        RigidVelocity velocity = g.GetVelocity(motor), body = g.GetVelocity(motor, 1, true);
        var outputs = new List<(string, object)>
        {
            ("linear", velocity.Linear), ("angular", velocity.Angular), ("body_linear", body.Linear), ("body_angular", body.Angular),
            ("pitch", velocity.Pitch), ("speed", velocity.AngularSpeed)
        };
        if (name == "pga")
        {
            var line = g.DecodeLine3D(g.Line(center, direction, s));
            var hyperPlane = g.DecodeHyperPlane(motor.MapSubspace(g.HyperPlane(direction, t)));
            outputs.AddRange(
            [
                ("point", (Vector<double>)g.DecodePoint(motor.MapSubspace(g.Point(y))).Derivative(1)),
                ("direction", (Vector<double>)line.Direction.Derivative(1)), ("moment", (Vector<double>)line.Moment.Derivative(1)),
                ("normal", (Vector<double>)hyperPlane.Normal.Derivative(1)), ("distance", (double)hyperPlane.OriginDistance.Derivative(1))
            ]);
        }
        else
        {
            var round = g.OpnsRound(center, plane, 2 + t * t, 1.5);
            var image = g.DecodeOpnsRound(g.LoxodromicTransformation(center, direction, s).MapSubspace(round));
            outputs.AddRange(
            [
                ("center", (Vector<double>)image.Center.Derivative(1)), ("squared_radius", (double)image.SquaredRadius.Derivative(1)),
                ("weight", (double)image.Weight.Derivative(1)),
                ("attitude", (Matrix<double>)image.Attitude.ToBivector().Derivative(1).CoefficientsMatrix),
                ("distance", (double)g.OpnsRoundDistanceToPoint(round, y + 5).Derivative(1))
            ]);
        }

        Add($"geometry-{name}", [("x", x), ("dx", dx), ("d", d), ("dd", dd), ("y", y), ("a", a), ("numbers", numbers)], outputs.ToArray());
    }

    private void AddFits()
    {
        var (source, normals, noise, turn, shift) =
            (DrawMatrix(12, 3), DrawMatrix(12, 3), DrawMatrix(12, 3) * 0.01, DrawSkew(3, 0.2), DrawMatrix(1, 3).Row(0));
        var rotation = EuclideanQuadraticSpace.Euclidean(3).BivectorFromCoefficientsMatrix(turn).Exp().GetSimilarityMatrix();
        var points = RowsOf(source);
        var target = points.Select((p, i) => rotation * p + shift + noise.Row(i)).ToArray();
        var (pga, cga) = (PGaGeometricSpace.Create(3), CanonicalCGaGeometricSpace.Create(3));
        var rigid = TransformationFit.Create(pga);
        var closed = rigid.FitPoints(points, target);
        var planes = rigid.FitPointsToPlanes(points, target, RowsOf(normals), start: closed.Transformation);
        var similar = TransformationFit.Create(cga, TransformationGroup.Similarity).FitPoints(points, target);
        var (first, second, third) =
            (pga.DecodeMotion(closed.Transformation), pga.DecodeMotion(planes.Transformation), cga.DecodeMotion(similar.Transformation));

        Add("fits", [("source", source), ("target", DenseMatrix.OfRowVectors(target)), ("normals", normals)],
        [
            ("rotation", first.Rotation), ("translation", first.Translation), ("error", closed.Error),
            ("planes_rotation", second.Rotation), ("planes_translation", second.Translation), ("planes_error", planes.Error),
            ("similar_rotation", third.Rotation), ("similar_translation", third.Translation), ("similar_scale", third.ScalingFactor)
        ]);
    }

    private void AddFittedObjects()
    {
        var (flat, ring, rates) = (DrawMatrix(9, 3), DrawMatrix(9, 3), DrawMatrix(9, 3));
        for (var i = 0; i < 9; i++) flat[i, 2] = Math.Round(0.05 * flat[i, 2] + 0.3 * flat[i, 0], 4);
        for (var i = 0; i < 9; i++)
        {
            var size = ring.Row(i).L2Norm();
            for (var j = 0; j < 3; j++) ring[i, j] = Math.Round((2 + 0.05 * rates[i, j]) * ring[i, j] / size + 1, 4);
        }

        var plane = FittedObjects.FitFlat(FittedObjects.WithRates(RowsOf(flat), RowsOf(rates)), 2);
        var sphere = FittedObjects.FitRound(FittedObjects.WithRates(RowsOf(ring), RowsOf(rates)));

        Add("fitted-objects", [("flat", flat), ("ring", ring), ("rates", rates)],
        [
            ("flat_center", plane.Center.Derivative()), ("flat_attitude", plane.Attitude.ToBivector().Derivative().CoefficientsMatrix),
            ("flat_error", plane.SquaredError.Derivative()), ("center", sphere.Center.Value), ("center_rate", sphere.Center.Derivative()),
            ("radius", sphere.Radius.Value), ("radius_rate", sphere.Radius.Derivative())
        ]);
    }

    private void AddGeodesics()
    {
        const int n = 5;
        var m = DrawMatrix(n, n) * 0.2;
        var metric = m * m.Transpose() + DenseMatrix.CreateIdentity(n);
        metric = metric.Map(v => Math.Round(v, 4));
        var space = SylvesterQuadraticSpace.Sylvester(metric);
        var calculus = space.GetCalculus();
        var (a, da, b, y) = (DrawMatrix(n, 2), DrawMatrix(n, 2), DrawMatrix(n, 2), DrawMatrix(n, n));
        var (u, v) = (DrawSkew(n, 0.15), DrawSkew(n, 0.15));
        var (start, target) = (space.Subspace(a, 1), space.Subspace(b, 1));
        var (first, second) = (space.BivectorFromCoefficientsMatrix(u), space.BivectorFromCoefficientsMatrix(v));
        var moving = SubspaceTangent<SylvesterSubspace, SylvesterBivector, SylvesterSimilitude>.FromVectors(
            Enumerable.Range(0, 2).Select(j => calculus.Variable(a.Column(j)).WithRates(da.Column(j))).ToArray());
        var other = moving.Constant(target);
        var direction = calculus.TangentBivector(start, first);

        Add("geodesics", [("metric", metric), ("a", a), ("da", da), ("b", b), ("y", y), ("u", u), ("v", v)],
        [
            ("logarithm", calculus.GeodesicLogarithm(start, target).CoefficientsMatrix),
            ("logarithm_rate", calculus.GeodesicLogarithm(moving, other).Derivative().CoefficientsMatrix),
            ("exponential", calculus.GeodesicExponential(start, direction).GetBivectorMatrix()),
            ("transport", calculus.ParallelTransport(start, direction, calculus.TangentBivector(start, second)).CoefficientsMatrix),
            ("curvature", calculus.SectionalCurvature(start, first, second)),
            ("distance_rate", moving.GetGeodesicDistance(other).Derivative()),
            ("exponential_adjoint", calculus.ExponentialAdjoint(first, y)),
            ("logarithm_adjoint", calculus.LogarithmAdjoint(first.Exp(), y - y.Transpose())),
            ("exponential_condition", calculus.ExponentialCondition(first)),
            ("logarithm_condition", calculus.LogarithmCondition(first.Exp()))
        ]);
    }

    // A quadric in a space with an indefinite metric, given by an equation, and a surface with a parametrisation.
    private void AddManifolds()
    {
        const int n = 4;
        var algebra = XGaFloat64Processor.Create(1, 0);
        var m = DrawMatrix(n, n);
        var form = (m + m.Transpose()) * 0.5;
        for (var i = 0; i < n; i++) form[i, i] += 4;
        var (xs, c) = (DrawMatrix(1, n).Row(0), DrawMatrix(1, 1 << n).Row(0));
        var (a, b) = (DrawMatrix(1, n).Row(0), DrawMatrix(1, n).Row(0));
        var x = algebra.Vector(xs.ToArray());
        var (va, vb) = (algebra.Vector(a.ToArray()), algebra.Vector(b.ToArray()));
        var constant = c.Select((s, id) => (XGaFloat64Multivector)algebra.KVectorTerm((Structures.IndexSets.IndexSet)id, s)).Aggregate((XGaFloat64Multivector)algebra.VectorZero, (s, t) => s + t);
        double[] C(XGaFloat64Multivector mv) => Enumerable.Range(0, 1 << n).Select(id => mv.GetBasisBladeScalar((Structures.IndexSets.IndexSet)id)).ToArray();

        var p = XGaFloat64VectorManifold.FromEquations(algebra, n, y =>
        {
            Float64ScalarJet total = y[0] * 0;
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                    total += form[i, j] * y[i] * y[j];
            return total;
        }).At(x);
        var q = XGaFloat64VectorManifold.FromParametrization(algebra, n, 2, u =>
            XGaFloat64MultivectorJet.FromScalar(algebra.VectorTerm(1), u[0].Cos() * (3 + u[1].Cos())) + XGaFloat64MultivectorJet.FromScalar(algebra.VectorTerm(2), u[0].Sin() * (3 + u[1].Cos()))
            + XGaFloat64MultivectorJet.FromScalar(algebra.VectorTerm(3), u[1].Sin()) + XGaFloat64MultivectorJet.FromScalar(algebra.VectorTerm(0), 0.3 * u[0] * u[1])).At(xs[0], xs[1]);
        XGaFloat64MultivectorJet Field(XGaFloat64MultivectorJet y) => y.Gp(constant).Gp(y);

        var outputs = new List<(string, object)>();
        foreach (var (name, g) in new[] { ("quadric", p), ("surface", q) })
            outputs.AddRange(
            [
                ($"{name}_blade", C(g.TangentBlade)), ($"{name}_shape", C(g.ShapeBivector(va))),
                ($"{name}_curvature", C(g.CurvatureBivector(va, vb))), ($"{name}_mean", C(g.MeanCurvatureVector())),
                ($"{name}_sectional", g.SectionalCurvature(va, vb)), ($"{name}_ricci", g.RicciCurvature(va, vb)),
                ($"{name}_scalar", g.ScalarCurvature()), ($"{name}_derivative", C(g.VectorDerivative(Field))),
                ($"{name}_divergence", C(g.Divergence(Field))), ($"{name}_curl", C(g.Curl(Field))),
                ($"{name}_laplacian", C(g.Laplacian(Field)))
            ]);
        outputs.Add(("quadric_normal", C(p.GetNormal())));
        Add("manifolds", [("form", form), ("x", xs), ("c", c), ("a", a), ("b", b)], outputs.ToArray());
    }
}

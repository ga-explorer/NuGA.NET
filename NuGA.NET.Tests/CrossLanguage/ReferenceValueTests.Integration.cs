using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Calculus.Integration;
using NuGA.NET.GeometricAlgebra.Forms;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;

namespace NuGA.NET.Tests.CrossLanguage;

using Jet = XGaFloat64MultivectorJet;

// Derivatives of derivatives, integrals, and differential forms.
public partial class ReferenceValueTests
{
    private const int FormDimension = 3;

    // The coefficients of a multivector in the order of the bit masks of the basis blades
    private static double[] Dense(XGaFloat64Multivector x)
        => Enumerable.Range(0, 1 << FormDimension)
            .Select(mask => x.Scalar(Enumerable.Range(0, FormDimension).Where(i => (mask >> i & 1) != 0).ToArray())).ToArray();

    private void AddIntegration()
    {
        const int n = FormDimension;
        var ga = XGaFloat64Processor.Create(1, 0); // the squares of the basis vectors are −1, 1, 1
        var (c, x, y, frame, corner) = (DrawMatrix(1, 1 << n), DrawMatrix(1, n), DrawMatrix(1, 2), DrawMatrix(n, n), DrawMatrix(1, n));
        var (points, density) = (DrawMatrix(5, n), DrawMatrix(1, n));
        var cValue = Enumerable.Range(0, 1 << n).Aggregate((XGaFloat64Multivector)ga.ScalarZero, (sum, mask) => sum.Add(
            Enumerable.Range(0, n).Where(i => (mask >> i & 1) != 0)
                .Aggregate((XGaFloat64Multivector)ga.Scalar(c[0, mask]), (b, i) => b.Op((XGaFloat64Multivector)ga.VectorTerm(i)))));
        var (position, apex) = (ga.Vector(x.Row(0).ToArray()), ga.Vector(corner.Row(0).ToArray()));
        var columns = frame.EnumerateColumns().Select(v => ga.Vector(v.ToArray())).ToArray();

        Jet Field(Jet p) => p.Gp(cValue).Gp(p) + Jet.FromScalar(cValue, p[0].Sin());

        Jet Bend(IReadOnlyList<Scalars.Float64ScalarJet> u) => u
            .Select((t, i) => Jet.FromScalar(columns[i], t + 0.3 * (t * u[(i + 1) % u.Count]).Sin())).Aggregate((a, b) => a + b) + apex;

        var outputs = new List<(string, object)>
        {
            ("curl_curl", Dense(XGaFloat64Calculus.Curl(p => XGaFloat64Calculus.Curl(Field, p, n), position, n))),
            ("square", Dense(XGaFloat64Calculus.VectorDerivative(p => XGaFloat64Calculus.VectorDerivative(Field, p, n), position, n))),
            ("divergence_gradient", XGaFloat64Calculus.Divergence(
                p => XGaFloat64Calculus.Gradient(q => q.Gp(q).Scalar() * q[1].Cos(), p, n), position, n).Scalar())
        };
        XGaFloat64IntegrationDomain Patch(int m, bool isSimplex = false)
            => XGaFloat64IntegrationDomain.FromParametrization(ga, n, Bend, Enumerable.Repeat((0d, 1d), m).ToArray(), isSimplex: isSimplex);

        for (var k = 0; k <= n; k++)
        {
            var grade = k;
            var w = new XGaFloat64DifferentialForm(ga, n, k, p => Field(p).GetKVectorPart(grade));
            outputs.Add(($"hodge_{k}", Dense(w.HodgeDual().At(position).Components)));
            outputs.Add(($"laplacian_{k}", Dense(w.Laplacian().At(position).Components)));
            outputs.Add(($"pull_back_{k}", k > 2
                ? 0d
                : Dense(w.PullBack(q => Bend([q[0], q[1]]), ga, 2).At(ga.Vector(y.Row(0).ToArray())).Components)));
            if (k > 0)
            {
                outputs.Add(($"codifferential_{k}", Dense(w.Codifferential().At(position).Components)));
                outputs.Add(($"integral_{k}", w.Integrate(Patch(k), 6)));
                outputs.Add(($"simplex_{k}", w.Integrate(Patch(k, true), 6)));
                outputs.Add(($"flat_{k}", w.Integrate(XGaFloat64IntegrationDomain.Simplex(n, [apex, .. columns.Take(k)]), 6)));
            }

            if (k == n) continue;
            var d = w.ExteriorDerivative();
            outputs.Add(($"derivative_{k}", Dense(d.At(position).Components)));
            outputs.Add(($"boundary_{k}", w.Integrate(Patch(k + 1).GetBoundary()!, 6)));
            outputs.Add(($"potential_{k}", Dense(d.GetPotential(apex, 8).At(position).Components)));
        }

        var mesh = XGaFloat64IntegrationDomain.Mesh(
            XGaFloat64Processor.Euclidean, points.ToRowArrays(), [[0, 1, 2], [0, 2, 3], [0, 3, 1], [1, 4, 2], [2, 4, 3], [3, 4, 1]]);
        var solid = mesh.GetCone(XGaFloat64Processor.Euclidean.Vector(x.Row(0).ToArray())).GetMoments(isSigned: true);
        var shell = mesh.GetMoments();
        var direction = XGaFloat64Processor.Euclidean.Vector(density.Row(0).ToArray());
        var weighted = mesh.GetMoments(p => 1 + Math.Pow(p.ESp(direction), 2), order: 4);
        outputs.AddRange([
            ("shell_mass", shell.Mass), ("shell_centroid", Dense(shell.Centroid)), ("shell_second", shell.GetSecondMoment()),
            ("solid_mass", solid.Mass), ("solid_centroid", Dense(solid.Centroid)), ("solid_inertia", solid.GetInertia(direction).GetMatrix()),
            ("weighted_mass", weighted.Mass), ("weighted_second", weighted.GetSecondMoment()),
            ("measure", Patch(2).GetMeasure(6)), ("directed_measure", Dense(Patch(2).GetDirectedMeasure(6))),
            ("adaptive", Patch(1).IntegrateAdaptive(p => Math.Sqrt(Math.Abs(p[0] - corner[0, 0]))).Value)
        ]);
        Add("integration-and-forms",
            [("c", c), ("x", x), ("y", y), ("frame", frame), ("corner", corner), ("points", points), ("density", density)], outputs.ToArray());
    }
}

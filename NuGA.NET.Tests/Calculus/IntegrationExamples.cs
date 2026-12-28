using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Calculus.Integration;
using NuGA.NET.GeometricAlgebra.Forms;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using Xunit;
using static System.Math;

namespace NuGA.NET.Tests.Calculus;

/// <summary>The examples of the guides and README files about integrals and forms.</summary>
public class IntegrationExamples
{
    [Fact]
    public void WorkFluxAreaAndInertia()
    {
        var ga = XGaFloat64Processor.Euclidean;

        // The work of the force (y, x, -9.81) along a part of a helix, and the potential of the force
        XGaFloat64Vector[] e = [ga.Vector(1, 0, 0), ga.Vector(0, 1, 0), ga.Vector(0, 0, 1)];
        var origin = ga.VectorZero;
        var force = XGaFloat64DifferentialForm.FromComponents(ga, 3, 1, ([0], x => x[1]), ([1], x => x[0]))
            - 9.81 * XGaFloat64DifferentialForm.Coordinate(ga, 3, 2);
        var helix = XGaFloat64IntegrationDomain.Curve(ga, 3, t => XGaFloat64MultivectorJet.FromScalar(e[0], t.Cos())
            + XGaFloat64MultivectorJet.FromScalar(e[1], t.Sin()) + XGaFloat64MultivectorJet.FromScalar(e[2], 0.1 * t), 0, PI / 4);
        var work = force.Integrate(helix);                                      // -0.27048 J
        var isClosed = force.IsClosed([e[0], ga.Vector(0, 1, 1)]);              // true, so the work depends only on the end points
        var potential = force.GetPotential();
        var end = ga.Vector(Sqrt(0.5), Sqrt(0.5), 0.025 * PI);
        var difference = potential.At(end).Evaluate() - potential.At(e[0]).Evaluate();       // -0.27048 J

        // Faraday's law for a ring of 10 cm, in a magnetic field along its axis that falls by 50π T/s
        var electric = XGaFloat64DifferentialForm.FromComponents(ga, 3, 1, ([0], x => x[1] * (-25 * PI)), ([1], x => x[0] * (25 * PI)));
        var disk = XGaFloat64IntegrationDomain.FromParametrization(ga, 3,
            u => XGaFloat64MultivectorJet.FromScalar(e[0], u[0] * u[1].Cos()) + XGaFloat64MultivectorJet.FromScalar(e[1], u[0] * u[1].Sin()),
            [(0, 0.1), (0, 2 * PI)], [false, true]);
        var voltage = electric.Integrate(disk.GetBoundary()!);                                // 4.9348 V along the ring
        var flux = electric.ExteriorDerivative().Integrate(disk);                          // 4.9348, the same through the disk

        // The area that a three-phase voltage sweeps in one period. A drop in phase 2 tilts its plane.
        var period = XGaFloat64IntegrationDomain.Curve(ga, 3,
            t => XGaFloat64MultivectorJet.FromScalar(e[0], 325 * t.Cos()) + XGaFloat64MultivectorJet.FromScalar(e[1], 260 * (t - 2 * PI / 3).Cos())
                + XGaFloat64MultivectorJet.FromScalar(e[2], 325 * (t + 2 * PI / 3).Cos()), 0, 2 * PI, true);
        var area = period.GetCone(origin).GetDirectedMeasure();                            // 229899 e01 - 287374 e02 + 229899 e12

        // Mass and inertia of a steel body from the triangles of its surface
        var surface = XGaFloat64IntegrationDomain.Mesh(ga,
            [[0, 0, 0], [0.3, 0, 0], [0, 0.3, 0], [0, 0, 0.3]], [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]);
        var body = surface.GetCone(origin).GetMoments(_ => 7850, isSigned: true);
        var mass = body.Mass;                                                   // 35.325 kg
        var row = body.GetInertia().GetMatrix().Row(0);                                   // 0.2384, 0.0397, 0.0397 kg m²

        Assert.Equal(-0.27048, work, 1e-5);
        Assert.Equal(work, difference, 1e-12);
        Assert.True(isClosed);
        Assert.Equal(PI * PI / 2, voltage, 1e-12);
        Assert.Equal(voltage, flux, 1e-12);
        Assert.Equal([229899, -287374, 229899], new[] { area[0, 1], area[0, 2], area[1, 2] }.Select(x => Round(x)));
        Assert.Equal(35.325, mass, 1e-10);
        Assert.Equal([0.2384, 0.0397, 0.0397], row.Select(x => Round(x, 4)));
    }
}

using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.SymmetryOperators.Filtering;
using NuGA.NET.SymmetryOperators.Passivity;
using NuGA.NET.SymmetryOperators.Polarization;
using NuGA.NET.SymmetryOperators.Symmetry;
using Xunit;

namespace NuGA.NET.Tests.Filtering;

/// <summary>The examples of the section on filters in the README file of the symmetry operators.</summary>
public class SymmetricFilterExamples
{
    [Fact]
    public void VoltageSag()
    {
        // Three phases at 50 Hz with the noise 0.05. Phase a falls to 40% at 0.1 s.
        var random = new Random(1);
        var noise = new MathNet.Numerics.Distributions.Normal(0, 0.05, random);
        var volts = DenseMatrix.Create(400, 3, (k, p) =>
            (p == 0 && k >= 200 ? 0.4 : 1) * Math.Cos(2 * Math.PI * (50 * k / 2000.0 - p / 3.0)) + noise.Sample());

        var tracker = new PolyphaseTracker(new PolyphaseModel(2000, [50], Covariance.FromVariance(3, 0.0025), 1));
        var live = tracker.Track(volts);
        var later = tracker.Smooth();
        var before = later[100].Amplitudes; // about 0, 0 and 1 for the zero, negative and positive sequence
        var after = later[300].Amplitudes; // about 0.2, 0.2 and 0.8
        var deviation = live[300].AmplitudeDeviations[2]; // about 0.045

        // The ellipse of the three voltages.
        var (phasors, covariance) = later[300].GetPhasePhasors();
        var ellipse = new UncertainEllipse(phasors, covariance);
        var size = (ellipse.SemiMajor, ellipse.SemiMinor);
        var tilt = ellipse.TiltDeviations.Minor;

        Assert.All(before.Zip([0, 0, 1.0]), x => Assert.InRange(Math.Abs(x.First - x.Second), 0, 0.1));
        Assert.All(after.Zip([0.2, 0.2, 0.8]), x => Assert.InRange(Math.Abs(x.First - x.Second), 0, 0.1));
        Assert.InRange(deviation, 0.04, 0.05);
        Assert.InRange(size.SemiMajor, 1.1, 1.35);
        Assert.InRange(size.SemiMinor, 0.7, 0.95);
        Assert.InRange(tilt, 0.02, 0.06);
    }

    [Fact]
    public void ModesAndMargins()
    {
        // The modes of any group. Here they are three planes of complex type.
        var windings = new ModeDecomposition(SymmetryGroups.DualThreePhase());
        var dimension = windings.Dimension; // 6 numbers for each symmetric matrix

        // The eigenvalues of this loop are at -1, but an unbalance of the size 0.05 makes it unstable.
        var margin = new StabilityMargin(DenseMatrix.OfArray(new double[,] { { -1, 20 }, { 0, -1 } }));
        var (safe, eigenvalues) = (margin.Margin, margin.EigenvalueMargin);

        // Three coupled lines with R = 0.1, seen as admittances.
        var one = DenseMatrix.CreateIdentity(3);
        var inverse = (0.7 * one + 0.3 * DenseMatrix.Create(3, 3, 1)).Inverse();
        var lines = new StateSpaceModel(-0.1 * inverse, inverse, one, new DenseMatrix(3, 3));
        var isPassive = lines.GetPassivity(new ModeDecomposition(SymmetryGroups.CyclicChannelShift(3))).IsPassive;

        Assert.Equal((3, 6), (windings.Modes.Count, dimension));
        Assert.Equal(0.0499, safe, 1e-4);
        Assert.Equal(1, eigenvalues, 1e-6);
        Assert.True(isPassive);
    }
}

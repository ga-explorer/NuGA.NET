using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators;
using NuGA.NET.SymmetryOperators.Nonlinear;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Passivity;
using NuGA.NET.SymmetryOperators.Polarization;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Symmetry;
using NuGA.NET.SymmetryOperators.TimeFrequency;
using NuGA.NET.SymmetryOperators.Transforms;
using Xunit;

namespace NuGA.NET.Tests.SymmetryOperators;

using ComplexMatrix = Matrix<Complex>;
using RealMatrix = Matrix<double>;

/// <summary>
/// Worked examples (P, 7 to 22) and communications examples (C) of the paper, version 6. The numbers are the ones of its Appendix B.
/// Examples 22.1, 22.2 and C.14 are in CausalPassivityTests, and Example C.12 is in PoseSymmetryAndQuadratureTests.
/// </summary>
public class PaperExampleTests
{
    private static readonly Complex Self = new(0.25, 0.85);

    private static readonly ComplexMatrix Line = ComplexMatrix.Build.Dense(3, 3,
        (i, j) => i == j ? Self : new Complex(0.05, Math.Abs(i - j) == 1 ? 0.40 : 0.35));

    private static void Near(Complex expected, Complex actual, double tolerance)
        => Assert.True((expected - actual).Magnitude <= tolerance, $"{expected} and {actual}");

    private static double Rho(RealMatrix a, ISymmetryGroup group) => EquivariantProjection.Rho(a, group);

    [Fact]
    public void ALine()
    {
        // P.2, 7.1, 8.1 and 19.1.
        var p = SymmetryGroups.CyclicChannelShift(3).Generators[0].ToComplex();
        Assert.Equal(0.1, (p * Line - Line * p).FrobeniusNorm(), 1e-14);
        var (real, cyclic, dihedral) = (LinearAlgebraKernels.Realify(Line), SymmetryGroups.CyclicPhaseShift(3), SymmetryGroups.DihedralPhaseShift(3));
        var average = cyclic.Average(real);
        var z = ComplexMatrix.Build.Dense(3, 3, (i, j) => new Complex(average[i, j], average[i + 3, j]));
        Near(Self, z[0, 0], 1e-15);
        Near(new Complex(0.05, 1.15 / 3), z[0, 1], 1e-15);
        var sequences = MultiCircuitSequenceNetwork.SequenceDomain(z, 3);
        Near(new Complex(0.35, 1.61667), sequences[0, 0], 1e-5);
        foreach (var k in new[] { 1, 2 }) Near(new Complex(0.20, 0.46667), sequences[k, k], 1e-5);
        var coupling = (MultiCircuitSequenceNetwork.SequenceDomain(Line, 3) - sequences).Enumerate().Select(x => x.Magnitude).Where(x => x > 1e-12).ToArray();
        Assert.Equal(new Complex(0.0144, 0.0083).Magnitude, coupling.Min(), 1e-4);
        Assert.Equal(new Complex(0.0289, 0.0167).Magnitude, coupling.Max(), 1e-4);
        Assert.Equal(0.0320, Rho(real, cyclic), 5e-5);
        Assert.Equal(Rho(real, cyclic), Rho(real, dihedral), 1e-12);
    }

    [Fact]
    public void AMachineAndARing()
    {
        // 14.1: an induction machine is balanced but not reciprocal.
        static Complex GetImpedance(double slip)
        {
            var (rotor, magnetic) = (new Complex(0.03 / slip, 0.1), new Complex(0, 3));

            return new Complex(0.02, 0.1) + rotor * magnetic / (rotor + magnetic);
        }

        var (positive, negative) = (GetImpedance(0.03), GetImpedance(1.97));
        Near(new Complex(0.8683, 0.4704), positive, 1e-4);
        Near(new Complex(0.0343, 0.1968), negative, 1e-4);
        var s = new SequenceTransform(3).Matrix;
        var machine = LinearAlgebraKernels.Realify(s * ComplexMatrix.Build.DiagonalOfDiagonalArray([new Complex(0.02, 0.1), negative, positive]) * s.ConjugateTranspose());
        Assert.True(Rho(machine, SymmetryGroups.CyclicPhaseShift(3)) < 1e-14 && Rho(machine, SymmetryGroups.DihedralPhaseShift(3)) > 0.4);
        // C.8: a ring with different couplings to the next and the previous element.
        var ring = new CirculantOperator([1, 0.3, 0, 0, 0, 0, 0, 0.1]);
        Assert.Equal(0.1414, Math.Abs(ring.Eigenvalues[1].Imaginary), 1e-4);
        Near(Complex.Conjugate(ring.Eigenvalues[7]), ring.Eigenvalues[1], 1e-14);
        Assert.Equal(1.2828, ring.Eigenvalues[1].Real, 1e-4);
        Assert.Equal(0.135, Rho(LinearAlgebraKernels.Realify(ring.Matrix), SymmetryGroups.DihedralPhaseShift(8)), 5e-4);
    }

    [Fact]
    public void ACircularArray()
    {
        // C.2 and C.13.
        var array = new CirculantOperator(Enumerable.Range(0, 8).Select(i =>
        {
            var distance = 1.2 * Math.Sin(Math.PI * i / 8);

            return i == 0 ? new Complex(73, 42.5) : Complex.FromPolarCoordinates(15 / distance, -2 * Math.PI * distance);
        }).ToArray());
        Complex[] expected = [new(55.18, 25.78), new(9.61, 54.75), new(56.35, 1.82), new(128.67, 54.02), new(139.58, 93.03)];
        for (var k = 0; k < 8; k++) Near(expected[Math.Min(k, 8 - k)], array.Eigenvalues[k], 8e-3);
        // The array is passive, and mode 1 has the smallest resistance. The constant model has a state without influence.
        var model = new StateSpaceModel(-RealMatrix.Build.DenseIdentity(1), RealMatrix.Build.Dense(1, 16), RealMatrix.Build.Dense(16, 1), LinearAlgebraKernels.Realify(array.Matrix));
        var report = model.GetPassivity(new ModeDecomposition(SymmetryGroups.DihedralPhaseShift(8)));
        Assert.True(report.IsPassive);
        Assert.Equal(9.61, report.Margin, 5e-3);
    }

    [Fact]
    public void HarmonicsOfARectifier()
    {
        // 9.1: the 5th harmonic has the negative and the 7th the positive sequence.
        var x = new double[32, 3];
        for (var t = 0; t < 32; t++)
            for (var i = 0; i < 3; i++)
            {
                var (a, b) = (2 * Math.PI * t / 32, 2 * Math.PI * i / 3);
                x[t, i] = Math.Cos(a - b) + 0.05 * Math.Cos(a + b) + 0.20 * Math.Cos(5 * a + b) + 0.14 * Math.Cos(7 * a - b);
            }

        var spectrum = JointDft.Forward(PeriodicVectorSignal.FromSamples(x));
        for (var k = 0; k < 3; k++)
            for (var m = 0; m < 16; m++)
                Assert.Equal((k, m) switch { (2, 1) => 1, (1, 1) => 0.05, (1, 5) => 0.2, (2, 7) => 0.14, _ => 0 }, 2 * spectrum[k, m].Magnitude / Math.Sqrt(96), 1e-14);
    }

    [Fact]
    public void MirrorCoupling()
    {
        // 11.1: 75 Hz in a frame with 50 Hz gives a line at 25 Hz. The bins are multiples of 25 Hz.
        var frame = RotatingFrameOperator.FromDqGains(32, 2, 1, 0.6);
        var y = UnitaryDft.Forward(frame.Apply(Enumerable.Range(0, 32).Select(t => Complex.FromPolarCoordinates(0.1, 2 * Math.PI * 3 * t / 32)).ToArray()));
        for (var m = 0; m < 32; m++) Assert.Equal(m switch { 3 => 0.08, 1 => 0.02, _ => 0 }, y[m].Magnitude / Math.Sqrt(32), 1e-14);
        Assert.Equal(0.2425, frame.PairRho(3), 5e-5);
        // C.5: a receiver whose Q branch has 5 % more gain and a phase error of 3°.
        var error = Complex.FromPolarCoordinates(1.05, -3 * Math.PI / 180);
        var (mu, nu) = (0.5 * (1 + error), 0.5 * (1 - Complex.Conjugate(error)));
        Near(new Complex(1.0243, -0.0275), mu, 5e-5);
        Near(new Complex(-0.0243, -0.0275), nu, 5e-5);
        var a = RealMatrix.Build.DenseOfArray(new[,] { { (mu + nu).Real, -(mu - nu).Imaginary }, { (mu + nu).Imaginary, (mu - nu).Real } });
        Assert.Equal(0.0358, ComplexStructureSplit.RhoJ(a, PhasorVector.J(1)), 5e-5);
        Assert.Equal(28.93, 20 * Math.Log10(mu.Magnitude / nu.Magnitude), 5e-3);
    }

    [Fact]
    public void Ellipses()
    {
        // 12.1: phase a sags to 0.5.
        var u = Vector<Complex>.Build.Dense([0.5, Complex.FromPolarCoordinates(1, -2 * Math.PI / 3), Complex.FromPolarCoordinates(1, 2 * Math.PI / 3)]);
        var v = new SequenceTransform(3).Analyze(u) / Math.Sqrt(3);
        for (var k = 0; k < 3; k++) Near(k == 2 ? 5.0 / 6 : -1.0 / 6, v[k], 1e-15);
        var ellipse = PolarizationDecomposition.Decompose(u - u.Sum() / 3);
        Assert.Equal(1.2247, ellipse.SemiMajor, 5e-5);
        Assert.Equal(0.8165, ellipse.SemiMinor, 5e-5);
        // C.6: an elliptic wave.
        var wave = PolarizationDecomposition.Decompose(Vector<Complex>.Build.Dense([1, new Complex(0, 0.5)]));
        Assert.Equal(1, wave.SemiMajor, 1e-15);
        Assert.Equal(0.5, wave.SemiMinor, 1e-15);
    }

    [Fact]
    public void RotationOfTheDft()
    {
        // 18.1 and C.9.
        var three = new DftCartanStructure(3);
        var angles = three.Logarithm.Evd(Symmetricity.Symmetric).EigenValues.Select(x => x.Real / Math.PI).Order().ToArray();
        for (var i = 0; i < 3; i++) Assert.Equal(new[] { -0.5, 0, 1 }[i], angles[i], 1e-14);
        var s = new DftCartanStructure(16);
        var (half, part) = (s.FractionalPower(0.5), s.FractionalPower(0.3));
        Assert.True((half * half - UnitaryDft.Matrix(16)).FrobeniusNorm() < 1e-13);
        Assert.True((part * part.ConjugateTranspose() - ComplexMatrix.Build.DenseIdentity(16)).FrobeniusNorm() < 1e-13);
        Assert.Equal([3, 4, 4, 5], DftCartanStructure.AllEigenvalues.Select(s.Multiplicity).Order());
    }

    [Fact]
    public void DualPolarization()
    {
        // C.10: the maps that commute with SU(2) are the quaternions, also (x, y) ↦ (−y*, x*).
        Assert.Equal((4, 2), (CommutantAnalysis.Dimension(DualPolarizationSymmetry.SpecialUnitary()), CommutantAnalysis.Dimension(DualPolarizationSymmetry.Unitary())));
        var antilinear = RealMatrix.Build.DenseOfArray(new double[,] { { 0, -1, 0, 0 }, { 1, 0, 0, 0 }, { 0, 0, 0, 1 }, { 0, 0, -1, 0 } });
        var turn = DualPolarizationSymmetry.OnModes(DualPolarizationSymmetry.RandomSu2(new Random(1)));
        Assert.True((turn * antilinear - antilinear * turn).FrobeniusNorm() < 1e-15);
        Assert.True(Rho(antilinear, DualPolarizationSymmetry.Unitary()) > 0.9);
    }

    [Fact]
    public void AnInstantaneousSag()
    {
        // 20.1: phase a drops to 0.4 from 0.1 s to 0.2 s.
        var x = RealMatrix.Build.Dense(3, 1500, (i, t) => (i == 0 && t is >= 500 and < 1000 ? 0.4 : 1) * Math.Cos(2 * Math.PI * (t / 100.0 - i / 3.0)));
        var v = InstantaneousPolarization.SymmetricalComponents(InstantaneousPolarization.AnalyticSignal(x)) / Math.Sqrt(3);
        foreach (var (t, small, large) in new[] { (250, 0.0004, 1.0), (750, 0.2, 0.8) })
        {
            var sizes = v.Column(t).Select(z => z.Magnitude).Order().ToArray();
            Assert.Equal(small, sizes[0], 2e-3);
            Assert.Equal(small, sizes[1], 2e-3);
            Assert.Equal(large, sizes[2], 2e-3);
        }
    }

    [Fact]
    public void ARotorConvolution()
    {
        // 21.1: superposition fails in the second tap.
        static RealMatrix Signal(params (int I, int T, double X)[] entries)
        {
            var result = RealMatrix.Build.Dense(3, 4);
            foreach (var (i, t, x) in entries) result[i, t] = x;

            return result;
        }

        var (one, three) = (Signal((0, 0, 1)), Signal((2, 0, 1)));
        var convolution = SteeredConvolution.MinimalRotor(Signal((0, 0, 1), (1, 1, 0.5)));
        Assert.True((convolution.Apply(one) + convolution.Apply(three) - Signal((0, 0, 1), (2, 0, 1), (1, 1, 1))).FrobeniusNorm() < 1e-15);
        Assert.True((convolution.Apply(one + three) - Signal((0, 0, 1), (2, 0, 1), (1, 1, Math.Sqrt(0.5)))).FrobeniusNorm() < 1e-15);
        Assert.True((convolution.LinearPart(one + three) - Signal((0, 0, 1), (2, 0, 1))).FrobeniusNorm() < 1e-15);
    }
}

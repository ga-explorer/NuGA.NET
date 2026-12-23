using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators;
using NuGA.NET.SymmetryOperators.Ladder;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Symmetry;
using Xunit;
using static NuGA.NET.Tests.SymmetryOperators.TestHelpers;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.Tests.SymmetryOperators;

/// <summary>
/// §19.2–19.3 of v5 (check V2): Theorem 12(c) on c circuits, Proposition 12.1 (double-circuit line) and Theorem 13
/// (quaternionic dual polarization).
/// </summary>
public class NonAbelianV5Tests
{
    [Theory]
    [InlineData(3, 1)]
    [InlineData(3, 2)]
    [InlineData(4, 2)]
    [InlineData(5, 2)]
    [InlineData(3, 3)]
    public void Thm12c_dihedral_with_J_on_c_circuits(int n, int c)
    {
        var expected = 2 * c * c * (n / 2 + 1);
        Assert.Equal(expected, CommutantAnalysis.Dimension(DihedralSymmetry.OnCircuits(n, c)));
        Assert.Equal(expected, CommutantAnalysis.SchurPrediction(DihedralSymmetry.DecompositionOnCircuits(n, c)));
    }

    [Fact]
    public void Prop12_1_double_circuit_symmetry_ladder_dimensions()
    {
        Assert.Equal(8, CommutantAnalysis.Dimension(DihedralSymmetry.OnCopies(3, 2)));   // D3 on ℝ³ ⊗ ℝ², real
        foreach (var rung in OperatorLadder.CircuitRungs(3, 2))
            Assert.Equal(rung.ClassDimension, CommutantAnalysis.Dimension(rung.Group));
        Assert.Equal(new[] { 8, 16, 24 }, OperatorLadder.CircuitRungs(3, 2).Select(r => r.ClassDimension));
    }

    [Fact]
    public void Prop12_1_sequence_networks_of_the_paper_example()
    {
        var (self, mutual) = MultiCircuitSequenceNetwork.PaperExample();
        var z = MultiCircuitSequenceNetwork.TransposedLine(3, self, mutual);
        Assert.True(MultiCircuitSequenceNetwork.OffSequenceCoupling(z, 3) < 1e-14);   // paper: 4.7e-16

        var nets = MultiCircuitSequenceNetwork.SequenceNetworks(z, 3);
        Assert.True((nets[1] - nets[2]).FrobeniusNorm() < 1e-14);                     // Z(+) = Z(−), paper 5.7e-17

        var (zero, others) = MultiCircuitSequenceNetwork.PredictedNetworks(3, self, mutual);
        Assert.True((nets[0] - zero).FrobeniusNorm() < 1e-14);
        Assert.True((nets[1] - others).FrobeniusNorm() < 1e-14);

        // The values printed in §19.2.
        void Near(Complex expected, Complex actual) => Assert.True((expected - actual).Magnitude < 1e-12);
        Near(new Complex(0.22, 1.46), nets[0][0, 0]);
        Near(new Complex(0.15, 0.82), nets[0][0, 1]);
        Near(new Complex(0.20, 1.38), nets[0][1, 1]);
        Near(new Complex(0.07, 0.47), nets[1][0, 0]);
        Near(new Complex(0.00, 0.01), nets[1][0, 1]);
        Near(new Complex(0.05, 0.45), nets[1][1, 1]);
        Assert.True(nets[0][0, 1].Magnitude / nets[1][0, 1].Magnitude > 50); // zero-sequence mutual ≈ 80× positive

        Assert.True((MultiCircuitSequenceNetwork.FromSequenceNetworks(nets) - z).FrobeniusNorm() < 1e-13);
    }

    [Fact]
    public void Prop12_1_transposed_line_lies_in_the_dihedral_class_and_untransposed_does_not()
    {
        var (self, mutual) = MultiCircuitSequenceNetwork.PaperExample();
        var z = LinearAlgebraKernels.Realify(MultiCircuitSequenceNetwork.TransposedLine(3, self, mutual));
        Assert.True(EquivariantProjection.Rho(z, DihedralSymmetry.OnCircuits(3, 2)) < 1e-14);
        Assert.True(EquivariantProjection.Rho(z, DihedralSymmetry.OnCircuits(3, 2, includeCircuitSwaps: true)) > 1e-3);

        // A rotating-machine style block (general circulant) keeps ℤ3 but breaks R: Z(+) ≠ Z(−).
        var circ = Matrix<Complex>.Build.Dense(3, 3, (i, j) => new[] { new Complex(1, 2), new Complex(0.3, 0.1), new Complex(-0.2, 0.4) }[LinearAlgebraKernels.Mod(j - i, 3)]);
        var zu = Matrix<Complex>.Build.DenseIdentity(2).KroneckerProduct(circ);
        var nets = MultiCircuitSequenceNetwork.SequenceNetworks(zu, 3);
        Assert.True(MultiCircuitSequenceNetwork.OffSequenceCoupling(zu, 3) < 1e-14);
        Assert.True((nets[1] - nets[2]).FrobeniusNorm() > 0.1);
        var zr = LinearAlgebraKernels.Realify(zu);
        Assert.True(EquivariantProjection.Rho(zr, DihedralSymmetry.OnCircuits(3, 2, includeReversal: false)) < 1e-14);
        Assert.True(EquivariantProjection.Rho(zr, DihedralSymmetry.OnCircuits(3, 2)) > 0.1);
    }

    [Fact]
    public void Thm13_commutant_dimensions()
    {
        Assert.Equal(8, DualPolarizationSymmetry.QuaternionGroup().Order);
        Assert.Equal(4, CommutantAnalysis.Dimension(DualPolarizationSymmetry.QuaternionGroup()));
        Assert.Equal(4, CommutantAnalysis.Dimension(DualPolarizationSymmetry.SpecialUnitary()));
        Assert.Equal(2, CommutantAnalysis.Dimension(DualPolarizationSymmetry.Unitary()));
        Assert.Equal(16, CommutantAnalysis.Dimension(DualPolarizationSymmetry.SpecialUnitary(2)));
        Assert.Equal(16, CommutantAnalysis.SchurPrediction(DualPolarizationSymmetry.Decomposition(2)));
        Assert.Equal(IrreducibleType.Quaternionic, CommutantAnalysis.ClassifyIrreducible(DualPolarizationSymmetry.SpecialUnitary()));
    }

    [Fact]
    public void Thm13a_quaternion_units_commute_with_SU2()
    {
        var id = Matrix<double>.Build.DenseIdentity(4);
        var (i, j, k) = (DualPolarizationSymmetry.UnitI, DualPolarizationSymmetry.UnitJ, DualPolarizationSymmetry.UnitK);
        Assert.Equal(0, MaxAbs(i * i + id));
        Assert.Equal(0, MaxAbs(j * j + id));
        Assert.Equal(0, MaxAbs(k * k + id));
        Assert.Equal(0, MaxAbs(i * j + j * i));
        Assert.Equal(0, MaxAbs(i * j * k + id)); // ijk = −1

        var rng = Rng(5);
        for (var s = 0; s < 3; s++)
        {
            var g = DualPolarizationSymmetry.OnModes(DualPolarizationSymmetry.RandomSu2(rng));
            foreach (var u in new[] { i, j, k })
                Assert.True(MaxAbs(u * g - g * u) < 1e-15);
        }

        // 𝐣 maps (Ex, Ey) to (−conj Ey, conj Ex).
        var e = new[] { new Complex(1, 2), new Complex(-0.5, 0.7) };
        var real = Vector<double>.Build.DenseOfArray([e[0].Real, e[1].Real, e[0].Imaginary, e[1].Imaginary]);
        var image = j * real;
        Assert.Equal(-Complex.Conjugate(e[1]), new Complex(image[0], image[2]));
        Assert.Equal(Complex.Conjugate(e[0]), new Complex(image[1], image[3]));

        // Projection onto ℍ returns the quaternion coefficients.
        var a = RandomMatrix(4, 4, rng);
        var p = DualPolarizationSymmetry.SpecialUnitary().Average(a);
        var (qa, qb, qc, qd) = DualPolarizationSymmetry.Quaternion(a);
        Assert.True(MaxAbs(p - DualPolarizationSymmetry.FromQuaternion(qa, qb, qc, qd)) < 1e-14);
    }

    [Theory]
    [InlineData(7)]
    [InlineData(9)]
    public void Thm13c_time_invariant_polarization_independent_operators_are_complex_scalar_filters(int period)
    {
        var gens = DualPolarizationSymmetry.PassbandGenerators(period).ToList();
        var shift = SymmetryGroups.TimeShift(period, 2).Generators[0];
        var all = gens.Append(shift).ToList();
        var constraint = all.Select(LinearAlgebraKernels.CommutationConstraint)
            .Aggregate((Matrix<double>?)null, (acc, c) => acc is null ? c.TransposeThisAndMultiply(c) : acc + c.TransposeThisAndMultiply(c))!;
        var basis = LinearAlgebraKernels.NullSpaceOfSymmetricPsd(constraint);
        Assert.Equal(DualPolarizationSymmetry.PredictedTimeInvariantClassDimension(period), basis.Count);

        var h = HilbertTransform.Matrix(period, 2);
        foreach (var v in basis)
        {
            var a = LinearAlgebraKernels.Unvectorize(v, 2 * period);
            Assert.True(MaxAbs(a * h - h * a) < 1e-10); // commutes with i = H: no 𝐣 or 𝐤 part
        }
    }
}

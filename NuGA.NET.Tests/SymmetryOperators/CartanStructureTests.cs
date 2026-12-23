using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators;
using NuGA.NET.SymmetryOperators.Transforms;
using Xunit;
using static NuGA.NET.Tests.SymmetryOperators.TestHelpers;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.Tests.SymmetryOperators;

/// <summary>Theorem 11 and Corollaries 11.1–11.2 (§18 of v5), the corrected spin-lift period of Theorem 7 (V1).</summary>
public class CartanStructureTests
{
    public static IEnumerable<object[]> Sizes() => Enumerable.Range(2, 15).Select(n => new object[] { n });

    private static Matrix<Complex> ExpOfJTimes(Matrix<double> k)
    {
        // exp(jK) for real symmetric K, through its real eigendecomposition.
        var evd = k.Evd(Symmetricity.Symmetric);
        var v = evd.EigenVectors.ToComplex();
        var d = Matrix<Complex>.Build.DenseOfDiagonalVector(
            Vector<Complex>.Build.Dense(k.RowCount, i => Complex.FromPolarCoordinates(1, evd.EigenValues[i].Real)));
        return v * d * v.ConjugateTranspose();
    }

    [Theory]
    [MemberData(nameof(Sizes))]
    public void Thm11a_Hartley_reversal_logarithm(int n)
    {
        var c = new DftCartanStructure(n);
        var id = Matrix<double>.Build.DenseIdentity(n);
        var f = c.Dft;
        var h = c.Hartley;
        var r = c.Reversal;

        Assert.True(MaxAbs(h * h - id) < 1e-12);
        Assert.True(MaxAbs(r * r - id) < 1e-12);
        Assert.True(MaxAbs(h * r - r * h) < 1e-12);
        Assert.True((f * f - r.ToComplex()).FrobeniusNorm() < 1e-12);
        var f3 = f * f * f;
        var hFromF = 0.5 * (new Complex(1, 1) * f + new Complex(1, -1) * f3);
        Assert.True((hFromF - h.ToComplex()).FrobeniusNorm() < 1e-12);

        Assert.True(MaxAbs(c.Logarithm - c.Logarithm.Transpose()) < 1e-14);
        Assert.True((ExpOfJTimes(c.Logarithm) - f).FrobeniusNorm() < 1e-11);            // paper: 3.3e-15
        Assert.True((ExpOfJTimes(c.AlternativeLogarithm) - f).FrobeniusNorm() < 1e-11); // paper: 4.0e-15
    }

    [Theory]
    [MemberData(nameof(Sizes))]
    public void Thm11b_real_projectors_and_their_traces(int n)
    {
        var c = new DftCartanStructure(n);
        var sum = Matrix<double>.Build.Dense(n, n);
        foreach (var lambda in DftCartanStructure.AllEigenvalues)
        {
            var p = c.Projector(lambda);
            Assert.True(MaxAbs(p * p - p) < 1e-12);
            Assert.True(MaxAbs(p - p.Transpose()) < 1e-12);
            var fp = c.Dft * p.ToComplex();
            Assert.True((fp - DftCartanStructure.Value(lambda) * p.ToComplex()).FrobeniusNorm() < 1e-12);
            sum += p;
        }

        Assert.True(MaxAbs(sum - Matrix<double>.Build.DenseIdentity(n)) < 1e-12);
        Assert.Equal(DftEigenvalueMultiplicities.Predicted(n), c.Multiplicities);
    }

    [Theory]
    [InlineData(3)]
    [InlineData(5)]
    [InlineData(8)]
    public void Thm11c_generator_and_fractional_path(int n)
    {
        var c = new DftCartanStructure(n);
        var q = new RealifiedDftRotor(n).Matrix;
        var b = c.Generator;
        Assert.True(MaxAbs(b + b.Transpose()) < 1e-14);

        // B_N = π B₋₁ + (π/2)(Bⱼ − B₋ⱼ)
        var fromBlades = Math.PI * c.Eigenblade(DftEigenvalue.MinusOne) +
                         Math.PI / 2 * (c.Eigenblade(DftEigenvalue.J) - c.Eigenblade(DftEigenvalue.MinusJ));
        Assert.True(MaxAbs(b - fromBlades) < 1e-12);

        Assert.True(MaxAbs(NuGA.NET.Matrices.MatrixFunctions.RealSchurMatrixFunctions.ExpOfSkewSymmetric(b) - q) < 1e-10);
        Assert.True(MaxAbs(c.RealFractionalPath(1) - q) < 1e-12);
        Assert.True(MaxAbs(c.RealFractionalPath(0) - Matrix<double>.Build.DenseIdentity(2 * n)) < 1e-12);
        var half = c.RealFractionalPath(0.5);
        Assert.True(MaxAbs(half * half - q) < 1e-12);
        var a = c.FractionalPower(0.3, alternativeBranch: true);
        Assert.True((a * c.FractionalPower(0.7, alternativeBranch: true) - c.Dft).FrobeniusNorm() < 1e-12);
    }

    [Fact]
    public void Thm11_three_phase_eigenvectors_of_reference_4()
    {
        var c = new DftCartanStructure(3);
        var rm = Math.Sqrt(3) - 1;
        var rp = Math.Sqrt(3) + 1;
        var cases = new (DftEigenvalue Lambda, double[] V)[]
        {
            (DftEigenvalue.One, [1, rm / 2, rm / 2]),
            (DftEigenvalue.MinusOne, [1, -rp / 2, -rp / 2]),
            (DftEigenvalue.MinusJ, [0, 1, -1]),
        };
        foreach (var (lambda, values) in cases)
        {
            var v = Vector<double>.Build.DenseOfArray(values);
            Assert.True((c.Projector(lambda) * v - v).L2Norm() < 1e-14); // paper: 3.5e-16
        }

        Assert.Equal(0, c.Multiplicity(DftEigenvalue.J));
    }

    [Theory]
    [InlineData(2, 8)]
    [InlineData(3, 10)]
    [InlineData(4, 22)]
    [InlineData(5, 28)]
    [InlineData(6, 40)]
    [InlineData(7, 50)]
    [InlineData(8, 70)]
    public void Cor11_1_commutant_dimension(int n, int expected)
    {
        var c = new DftCartanStructure(n);
        Assert.Equal(expected, c.PredictedCommutantDimension);
        var q = new RealifiedDftRotor(n).Matrix;
        var constraint = LinearAlgebraKernels.CommutationConstraint(q);
        var numeric = LinearAlgebraKernels.NullSpaceOfSymmetricPsd(constraint.TransposeThisAndMultiply(constraint)).Count;
        Assert.Equal(expected, numeric);
    }

    [Theory]
    [InlineData(2, 4)]
    [InlineData(3, 8)]
    [InlineData(4, 8)]
    [InlineData(5, 4)]
    [InlineData(6, 4)]
    public void Cor11_2_spin_lift_period_and_scalar_part(int n, int period)
    {
        var c = new DftCartanStructure(n);
        Assert.Equal(period, c.SpinLiftPeriod);
        Assert.Equal(period, DftCartanStructure.PredictedSpinLiftPeriod(n));
        Assert.Equal(period, new RealifiedDftRotor(n).SpinLiftPeriod);
        Assert.Equal(0.0, c.SpinLiftScalarPart, 14);

        var lift = new SpinLift(c.Generator);
        Assert.True(lift.VectorActionError() < 1e-10);    // paper: 8.3e-16
        Assert.True(lift.ScalarPart.Magnitude < 1e-12);   // paper: 1.6e-16
        Assert.Equal(period, lift.Period());

        // Theorem 11(d): the closed product equals the spin lift up to the global sign.
        var closed = SpinLift.ClosedProduct(c, lift.Gammas);
        var err = Math.Min((closed - lift.Spinor).FrobeniusNorm(), (closed + lift.Spinor).FrobeniusNorm());
        Assert.True(err < 1e-10); // paper: 9.2e-16
    }

    [Fact]
    public void SpinLift_gammas_generate_a_Clifford_algebra()
    {
        var g = SpinLift.JordanWignerGammas(3);
        var id = Matrix<Complex>.Build.DenseIdentity(8);
        for (var a = 0; a < 6; a++)
        for (var b = 0; b < 6; b++)
        {
            var anti = g[a] * g[b] + g[b] * g[a];
            var expected = a == b ? 2 * id : Matrix<Complex>.Build.Dense(8, 8);
            Assert.True((anti - expected).FrobeniusNorm() < 1e-14);
        }
    }
}

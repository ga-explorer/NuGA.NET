using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Nonlinear;
using Xunit;
using static NuGA.NET.Tests.SymmetryOperators.TestHelpers;

namespace NuGA.NET.Tests.SymmetryOperators;

/// <summary>Theorems 16–18 and Proposition 18.1 (§21 of v5, check V4): steered (rotor) convolutions.</summary>
public class SteeredConvolutionTests
{
    private static double Rel(Matrix<double> a, Matrix<double> b) => (a - b).FrobeniusNorm() / b.FrobeniusNorm();

    private static Matrix<double> AlongE1(Matrix<double> h)
    {
        var a = Matrix<double>.Build.Dense(h.RowCount, h.ColumnCount);
        a.SetRow(0, h.Row(0));
        return a;
    }

    [Fact]
    public void Thm16_structure_of_the_rotor_convolution()
    {
        var rng = Rng(3);
        const int n = 3, T = 32;
        var h = RandomMatrix(n, T, rng);
        var x1 = RandomMatrix(n, T, rng);
        var x2 = RandomMatrix(n, T, rng);
        var op = SteeredConvolution.MinimalRotor(h);
        var y1 = op.Apply(x1);

        Assert.True(Rel(op.LinearPart(x1) + op.NonlinearPart(x1), y1) < 1e-13);          // (b), paper 3.6e-16
        Assert.True(Rel(op.Apply(2.5 * x1), 2.5 * y1) < 1e-13);                           // (a) positive homogeneity
        Assert.True(Rel(op.Apply(-x1), -y1) > 0.1);                                       // (a) not odd, paper 1.24
        var shifted = Matrix<double>.Build.Dense(n, T, (i, t) => x1[i, (t - 5 + T) % T]);
        var yShifted = Matrix<double>.Build.Dense(n, T, (i, t) => y1[i, (t - 5 + T) % T]);
        Assert.True(Rel(op.Apply(shifted), yShifted) < 1e-13);                            // (a) time invariance

        Assert.True(Rel(op.Apply(x1) + op.Apply(x2), op.Apply(x1 + x2)) > 0.1);           // (c) general h, paper 0.63
        var along = op.WithKernel(AlongE1(h));
        Assert.True(Rel(along.Apply(x1) + along.Apply(x2), along.Apply(x1 + x2)) < 1e-13); // (c) h ∥ e₁

        var g = SteeringFields.PlaneRotation(n, 1, 2, 0.9);                               // fixes e₁
        Assert.True(Rel(op.Apply(g * x1), g * y1) > 0.1);                                 // (d) general h, paper 0.83
        Assert.True(Rel(along.Apply(g * x1), g * along.Apply(x1)) < 1e-13);               // (d) h ∥ e₁
        Assert.True(Rel(op.Apply(g * x1), g * op.WithKernel(g.Transpose() * h).Apply(x1)) < 1e-13); // T_h[gx] = g T_{g⁻¹h}[x]
        var gr = SteeringFields.RandomRotation(n, rng);
        Assert.True(Rel(op.Apply(gr * x1), gr * y1) > 0.1);                               // random rotation, paper 1.08

        var u = Vector<double>.Build.Dense(n, _ => Gaussian(rng));
        u /= u.L2Norm();
        var conj = SteeringFields.MinimalRotor(g * u) - g * SteeringFields.MinimalRotor(u) * g.Transpose();
        Assert.True(MaxAbs(conj) < 1e-14);                                                // paper 2.2e-16
    }

    [Theory]
    [InlineData(2, true)]
    [InlineData(3, false)]
    [InlineData(4, false)]
    [InlineData(8, false)]
    public void Thm17_minimal_rotor_is_additive_only_for_N_2(int n, bool additive)
    {
        var rng = Rng(30 + n);
        const int T = 16;
        var op = SteeredConvolution.MinimalRotor(RandomMatrix(n, T, rng));
        var a = RandomMatrix(n, T, rng);
        var b = RandomMatrix(n, T, rng);
        var err = Rel(op.Apply(a) + op.Apply(b), op.Apply(a + b));
        if (additive) Assert.True(err < 1e-13); else Assert.True(err > 0.1);  // paper: 2.7e-16, 0.50, 0.43, 0.55
    }

    [Theory]
    [InlineData(2)]
    [InlineData(4)]
    [InlineData(8)]
    public void Thm17_algebra_steering_is_linear_in_dimensions_2_4_8(int n)
    {
        Assert.True(SteeringFields.LinearSteeringExists(n));
        Assert.False(SteeringFields.LinearSteeringExists(3));
        var rng = Rng(40 + n);
        var u = Vector<double>.Build.Dense(n, _ => Gaussian(rng));
        u /= u.L2Norm();
        var lu = SteeringFields.LeftMultiplication(u);
        Assert.True(MaxAbs(lu.TransposeThisAndMultiply(lu) - Matrix<double>.Build.DenseIdentity(n)) < 1e-14);
        Assert.True(Math.Abs(lu.Determinant() - 1) < 1e-13);
        Assert.True((lu.Column(0) - u).L2Norm() < 1e-15);

        const int T = 16;
        var op = SteeredConvolution.Algebra(RandomMatrix(n, T, rng));
        var a = RandomMatrix(n, T, rng);
        var b = RandomMatrix(n, T, rng);
        Assert.True(Rel(op.Apply(a) + op.Apply(b), op.Apply(a + b)) < 1e-13);           // paper: 2.1e-16, 3.3e-16
    }

    [Fact]
    public void Thm18_Haar_average_converges_to_the_linear_part()
    {
        var rng = Rng(7);
        const int n = 3, T = 16;
        var op = SteeredConvolution.MinimalRotor(RandomMatrix(n, T, rng));
        var x = RandomMatrix(n, T, rng);
        var target = op.LinearPart(x);
        var errSmall = Rel(op.HaarAverage(x, 100, Rng(8)), target);
        var errLarge = Rel(op.HaarAverage(x, 1600, Rng(9)), target);
        Assert.True(errLarge < errSmall);           // M^{-1/2}: about 4× smaller
        Assert.True(errLarge < 0.1);                // paper: 0.035 at M = 1600

        // The stabilizer factor fixes e₁.
        var u = Vector<double>.Build.Dense(n, _ => Gaussian(rng));
        u /= u.L2Norm();
        for (var i = 0; i < 20; i++)
        {
            var k = SteeringFields.StabilizerFactor(SteeringFields.MinimalRotor, SteeringFields.RandomRotation(n, rng), u);
            Assert.True(Math.Abs(k[0, 0] - 1) < 1e-12 && Math.Abs(k[1, 0]) < 1e-12 && Math.Abs(k[2, 0]) < 1e-12);
        }
    }

    [Fact]
    public void Prop18_1_Wiener_kernel_of_the_minimal_rotor()
    {
        var rng = Rng(10);
        const int n = 3;
        var v = Vector<double>.Build.Dense(n, _ => Gaussian(rng));
        var kernel = Matrix<double>.Build.DenseOfColumnVectors(v);   // T = 1: memoryless map f(x) = |x| Φ_min(x̂) v
        var predicted = SteeredConvolution.MinimalRotor(kernel).WienerKernel()[0];

        const int samples = 100_000;
        var estimate = Matrix<double>.Build.Dense(n, n);
        for (var s = 0; s < samples; s++)
        {
            var x = Vector<double>.Build.Dense(n, _ => Gaussian(rng));
            var r = x.L2Norm();
            var f = r * (SteeringFields.MinimalRotor(x / r) * v);
            estimate += f.OuterProduct(x);
        }

        estimate /= samples;
        Assert.True(MaxAbs(estimate - predicted) < 0.03 * Math.Max(1, v.L2Norm())); // paper: 0.008 with 2e5 samples
    }
}

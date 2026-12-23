using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.QuadraticSpaces.Signals;
using NuGA.NET.SymmetryOperators.Transforms;
using Xunit;
using static NuGA.NET.Tests.SymmetryOperators.TestHelpers;

namespace NuGA.NET.Tests.SymmetryOperators;

/// <summary>Theorems 7 and 8, and the Dalal counterexample: checks T7, T8 and D1 of Appendix A.</summary>
public class TransformTests
{
    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    [InlineData(6)]
    [InlineData(7)]
    [InlineData(8)]
    [InlineData(9)]
    public void T7_realified_DFT_rotor(int n)
    {
        var rotor = new RealifiedDftRotor(n);
        var q = rotor.Matrix;
        var identity = Matrix<double>.Build.DenseIdentity(2 * n);

        Assert.True(MaxAbs(q.TransposeThisAndMultiply(q) - identity) < 1e-14);
        Assert.Equal(1.0, q.Determinant(), 12);
        Assert.True(MaxAbs(q * q * q * q - identity) < 1e-13); // paper: 1.2e-15
        Assert.Equal(DftEigenvalueMultiplicities.Predicted(n), rotor.EigenvalueMultiplicities());
        Assert.True(rotor.EigenvalueMultiplicities().MinusOne >= 1); // ⇒ rotor scalar part vanishes
    }

    [Theory]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void T7_fractional_path_joins_phase_and_sequence_frames(int n)
    {
        var rotor = new RealifiedDftRotor(n);
        var identity = Matrix<double>.Build.DenseIdentity(2 * n);

        Assert.True(MaxAbs(rotor.FractionalPath(0) - identity) < 1e-12);
        Assert.True(MaxAbs(rotor.FractionalPath(1) - rotor.Matrix) < 1e-9);
        Assert.True(MaxAbs(rotor.FractionalPath(0.3) * rotor.FractionalPath(0.5) - rotor.FractionalPath(0.8)) < 1e-9);
    }

    [Fact]
    public void T8_sparse_realization_formulas_orthogonality_entries_and_sparsity()
    {
        var rng = Rng(80);
        for (var n = 3; n <= 12; n++)
        {
            var sparse = new SparseSequenceRealization(n);
            var seq = new SequenceTransform(n);

            for (var trial = 0; trial < 20; trial++)
            {
                var u = RandomComplexVector(n, rng);
                Assert.True(RelativeError(sparse.Analyze(u), seq.Analyze(u)) < 1e-13); // paper: 1.1e-14
            }

            var t = sparse.TransferMatrix;
            Assert.True(MaxAbs(t.TransposeThisAndMultiply(t) - Matrix<double>.Build.DenseIdentity(2 * n)) < 1e-14);

            var allowed = new[] { 0.0, 1.0, 1 / Math.Sqrt(2) };
            Assert.All(t.Enumerate(), v => Assert.Contains(allowed, a => Math.Abs(Math.Abs(v) - a) < 1e-15));
            for (var r = 0; r < 2 * n; r++) Assert.True(t.Row(r).Count(v => v != 0) <= 2);

            // One N transfer into k and one P transfer into n − k for every pair, weight 1/√2.
            foreach (var pt in sparse.PlaneTransfers())
            {
                Assert.Equal(1 / Math.Sqrt(2), pt.Weight, 14);
                Assert.Equal(pt.Sequence == pt.Pair ? PlaneTransferKind.Reversing : PlaneTransferKind.Preserving, pt.Kind);
            }
        }

        // n = 3: 10 nonzeros — one unit transfer and four transfers of weight 1/√2.
        Assert.Equal(10, new SparseSequenceRealization(3).TransferMatrix.Enumerate().Count(v => v != 0));
    }

    [Fact]
    public void Clarke_matrix_is_orthogonal_and_is_the_classical_alpha_beta_zero_for_n3()
    {
        for (var n = 3; n <= 12; n++)
        {
            var c = new ClarkeTransform(n).Matrix;
            Assert.True(MaxAbs(c * c.Transpose() - Matrix<double>.Build.DenseIdentity(n)) < 1e-14);
        }

        // Power-invariant Clarke: α = √(2/3)(a − b/2 − c/2), β = √(2/3)(√3/2)(b − c), 0 = (a + b + c)/√3.
        var c3 = new ClarkeTransform(3).Matrix;
        Assert.Equal(Math.Sqrt(2.0 / 3), c3[1, 0], 14);
        Assert.Equal(-Math.Sqrt(2.0 / 3) / 2, c3[1, 1], 14);
        Assert.Equal(Math.Sqrt(2.0 / 3) * Math.Sqrt(3) / 2, c3[2, 1], 14);
    }

    [Fact]
    public void D1_Dalal_rotor_convolution_is_not_additive_unless_h_is_along_e1()
    {
        const int n = 3, length = 16;
        var rng = Rng(1);
        var general = new List<double>();
        double worstAligned = 0;

        for (var trial = 0; trial < 20; trial++)
        {
            var x1 = RandomFlat(length * n, rng);
            var x2 = RandomFlat(length * n, rng);
            var h = RandomFlat(8 * n, rng);
            var hAligned = new double[8 * n];
            for (var s = 0; s < 8; s++) hAligned[s * n] = h[s * n];

            general.Add(AdditivityError(x1, x2, h, n));
            worstAligned = Math.Max(worstAligned, AdditivityError(x1, x2, hAligned, n));
        }

        Assert.True(Median(general) > 0.05, $"general h: {Median(general)}"); // paper: 0.34
        Assert.True(worstAligned < 1e-13, $"aligned h: {worstAligned}");      // paper: 3.9e-16
    }

    private static double[] RandomFlat(int count, Random rng) => Enumerable.Range(0, count).Select(_ => Gaussian(rng)).ToArray();

    private static double AdditivityError(double[] x1, double[] x2, double[] h, int n)
    {
        double[] Conv(double[] x) => VectorSignals.VVConvolve(x, h, n, method: ConvolutionMethod.Direct).Y;

        var sum = x1.Zip(x2, (a, b) => a + b).ToArray();
        var ySum = Conv(sum);
        var y1 = Conv(x1);
        var y2 = Conv(x2);

        double num = 0, den = 0;
        for (var i = 0; i < ySum.Length; i++)
        {
            num += Math.Pow(ySum[i] - y1[i] - y2[i], 2);
            den += ySum[i] * ySum[i];
        }

        return Math.Sqrt(num / den);
    }
}

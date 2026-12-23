using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Signals;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.Tests.SymmetryOperators;

/// <summary>Shared helpers: seeded random data and error measures (Appendix A uses fixed seeds throughout).</summary>
internal static class TestHelpers
{
    public static Random Rng(int seed = 20261220) => new(seed);

    public static double Gaussian(Random rng) => PeriodicVectorSignal.NextGaussian(rng);

    public static Matrix<double> RandomMatrix(int rows, int cols, Random rng) =>
        Matrix<double>.Build.Dense(rows, cols, (_, _) => Gaussian(rng));

    public static Vector<Complex> RandomComplexVector(int n, Random rng) =>
        Vector<Complex>.Build.Dense(n, _ => new Complex(Gaussian(rng), Gaussian(rng)));

    public static double RelativeError(Vector<Complex> actual, Vector<Complex> expected) =>
        (actual - expected).L2Norm() / Math.Max(expected.L2Norm(), 1e-300);

    public static double MaxAbs(Matrix<double> m) => m.Enumerate().Max(Math.Abs);

    public static double Median(IEnumerable<double> values)
    {
        var sorted = values.OrderBy(v => v).ToArray();
        return sorted.Length % 2 == 1
            ? sorted[sorted.Length / 2]
            : 0.5 * (sorted[sorted.Length / 2 - 1] + sorted[sorted.Length / 2]);
    }
}

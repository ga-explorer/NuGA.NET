using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Nonlinear;
using NuGA.NET.SymmetryOperators.Signals;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §21 (v5) — nonlinear and input-adaptive operators: Dalal's rotor convolution as a steered convolution
/// (Theorem 16), the Hurwitz restriction on linear steering (Theorem 17), its best rotation-equivariant
/// approximation (Theorem 18) and its best linear approximation (Proposition 18.1).
///
/// Library types used: <see cref="SteeredConvolution"/> and <see cref="SteeringFields"/> (minimal rotor,
/// Cayley–Dickson left multiplication, Haar rotations, stabilizer factor).
///
/// What to take away: T_h is the scalar filter h₁ (Dalal's own class, Cor. 1.1) plus a nonlinear part; the Haar
/// projection removes exactly the nonlinear part; linear steering exists only for N = 1, 2, 4, 8.
/// </summary>
public static class S21_SteeredConvolution
{
    public static void Run()
    {
        Fmt.Chapter("21", "Steered (rotor) convolutions (Theorems 16-18, Proposition 18.1)");
        const int n = 3, T = 32;
        var rng = new Random(21);
        var h = Fmt.RandomMatrix(rng, n, T);
        var x1 = Fmt.RandomMatrix(rng, n, T);
        var x2 = Fmt.RandomMatrix(rng, n, T);
        var op = SteeredConvolution.MinimalRotor(h);
        var along = op.WithKernel(AlongE1(h));
        var y1 = op.Apply(x1);

        Fmt.Section("Theorem 16: structure of the minimal-rotor convolution (N = 3, T = 32)");
        Fmt.Check("(b) T_h x - (h1 * x + T_hperp x)", Rel(op.LinearPart(x1) + op.NonlinearPart(x1), y1));
        Fmt.Check("(a) T_h(2.5 x) - 2.5 T_h x   (positively homogeneous)", Rel(op.Apply(2.5 * x1), 2.5 * y1));
        Fmt.Value("(a) T_h(-x) + T_h x   (not odd)", Fmt.F(Rel(op.Apply(-x1), -y1), 3));
        Fmt.Check("(a) time invariance (shift by 5)", Rel(op.Apply(Shift(x1, 5)), Shift(y1, 5)));
        Fmt.Value("(c) additivity error, general h", Fmt.F(Rel(op.Apply(x1) + op.Apply(x2), op.Apply(x1 + x2)), 3));
        Fmt.Check("(c) additivity error, h along e1", Rel(along.Apply(x1) + along.Apply(x2), along.Apply(x1 + x2)));
        var g = SteeringFields.PlaneRotation(n, 1, 2, 0.9);
        Fmt.Value("(d) equivariance error, rotation about e1, general h", Fmt.F(Rel(op.Apply(g * x1), g * y1), 3));
        Fmt.Check("(d) equivariance error, rotation about e1, h along e1", Rel(along.Apply(g * x1), g * along.Apply(x1)));
        Fmt.Check("(d) T_h[g x] - g T_(g^-1 h)[x]", Rel(op.Apply(g * x1), g * op.WithKernel(g.Transpose() * h).Apply(x1)));
        var gr = SteeringFields.RandomRotation(n, rng);
        Fmt.Value("(d) equivariance error, random rotation", Fmt.F(Rel(op.Apply(gr * x1), gr * y1), 3));

        Fmt.Section("Theorem 17: linear steering only in dimensions 1, 2, 4, 8 (Hurwitz)");
        Console.WriteLine($"    {"N",3} {"minimal rotor additivity",26} {"algebra steering additivity",29} {"L_u in SO(N), L_u 1 = u",25}");
        foreach (var nn in new[] { 2, 3, 4, 8 })
        {
            var r2 = new Random(170 + nn);
            var hh = Fmt.RandomMatrix(r2, nn, 16);
            var a = Fmt.RandomMatrix(r2, nn, 16);
            var b = Fmt.RandomMatrix(r2, nn, 16);
            var min = SteeredConvolution.MinimalRotor(hh);
            var rMin = Rel(min.Apply(a) + min.Apply(b), min.Apply(a + b));
            var alg = "-";
            var orth = "-";
            if (SteeringFields.LinearSteeringExists(nn))
            {
                var c = SteeredConvolution.Algebra(hh);
                alg = Fmt.E(Rel(c.Apply(a) + c.Apply(b), c.Apply(a + b)));
                var u = Vector<double>.Build.Dense(nn, _ => PeriodicVectorSignal.NextGaussian(r2));
                u /= u.L2Norm();
                var lu = SteeringFields.LeftMultiplication(u);
                orth = Fmt.E(Math.Max((lu.TransposeThisAndMultiply(lu) - Matrix<double>.Build.DenseIdentity(nn)).FrobeniusNorm(),
                    Math.Max(Math.Abs(lu.Determinant() - 1), (lu.Column(0) - u).L2Norm())));
            }

            Console.WriteLine($"    {nn,3} {(rMin < 1e-10 ? Fmt.E(rMin) : Fmt.F(rMin, 3)),26} {alg,29} {orth,25}");
        }

        Fmt.Section("Theorem 18: the Haar average converges to h1 * x at the rate M^(-1/2) (N = 3, T = 16)");
        var hs = Fmt.RandomMatrix(rng, n, 16);
        var xs = Fmt.RandomMatrix(rng, n, 16);
        var small = SteeredConvolution.MinimalRotor(hs);
        foreach (var m in new[] { 100, 400, 1600 })
            Fmt.Value($"M = {m}: relative error of the Haar average vs h1 * x", Fmt.F(Rel(small.HaarAverage(xs, m, new Random(m)), small.LinearPart(xs)), 4));
        var uu = Vector<double>.Build.Dense(n, _ => PeriodicVectorSignal.NextGaussian(rng));
        uu /= uu.L2Norm();
        var fix = Enumerable.Range(0, 200).Max(_ =>
        {
            var k = SteeringFields.StabilizerFactor(SteeringFields.MinimalRotor, SteeringFields.RandomRotation(n, rng), uu);
            return Math.Abs(k[0, 0] - 1) + Math.Abs(k[1, 0]) + Math.Abs(k[2, 0]);
        });
        Fmt.Check("stabilizer factor k = Phi(u)^-1 g^-1 Phi(g u) fixes e1 (200 Haar draws)", fix);

        Fmt.Section("Proposition 18.1: Wiener kernel of the memoryless map f(x) = |x| Phi_min(x/|x|) v");
        var v = Vector<double>.Build.Dense(n, _ => PeriodicVectorSignal.NextGaussian(rng));
        var predicted = SteeredConvolution.MinimalRotor(Matrix<double>.Build.DenseOfColumnVectors(v)).WienerKernel()[0];
        const int samples = 200_000;
        var estimate = Matrix<double>.Build.Dense(n, n);
        for (var s = 0; s < samples; s++)
        {
            var xx = Vector<double>.Build.Dense(n, _ => PeriodicVectorSignal.NextGaussian(rng));
            var r = xx.L2Norm();
            estimate += (r * (SteeringFields.MinimalRotor(xx / r) * v)).OuterProduct(xx);
        }

        estimate /= samples;
        Fmt.Line("L = v1 I + vperp e1^T/(N - 1) - e1 vperp^T:");
        Fmt.Matrix(predicted);
        Fmt.Value("max |E[f(x) x^T] - L|   (Monte Carlo, 2e5 samples)", Fmt.F((estimate - predicted).Enumerate().Max(Math.Abs), 4));
        Fmt.Line("L is linear but not rotation-equivariant; the Haar projection keeps only v1 I.");
    }

    private static Matrix<double> AlongE1(Matrix<double> h)
    {
        var a = Matrix<double>.Build.Dense(h.RowCount, h.ColumnCount);
        a.SetRow(0, h.Row(0));
        return a;
    }

    private static Matrix<double> Shift(Matrix<double> x, int s) =>
        Matrix<double>.Build.Dense(x.RowCount, x.ColumnCount, (i, t) => x[i, LinearAlgebraKernels.Mod(t - s, x.ColumnCount)]);

    private static double Rel(Matrix<double> a, Matrix<double> b) => (a - b).FrobeniusNorm() / b.FrobeniusNorm();
}

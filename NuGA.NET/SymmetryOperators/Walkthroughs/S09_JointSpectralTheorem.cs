using Complex = System.Numerics.Complex;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Symmetry;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Walkthroughs;

/// <summary>
/// Walkthrough §9 — Theorem 3 (joint spectral theorem), with Theorem 9(a)(b) (Parseval, real-signal pairing).
///
/// Add time symmetry to channel symmetry. With Γ = ℤₙ (balanced phases) and plain time shifts on ℤ_T (periodic
/// signals), the operator class is "convolutions that are circulant across channels and across time", and the
/// transform that diagonalises all of them is the 2-D DFT over ℤₙ × ℤ_T. The transfer object is a surface
/// H(k, m) on the (sequence k, harmonic m) grid.
///
/// Library types used: <see cref="PeriodicVectorSignal"/>, <see cref="ConvolutionOperator"/>
/// (FromCirculantKernel, Apply, TransferMatrices, TransferSurface, ToMatrix), <see cref="SymmetryGroups.ChannelAndTime"/>,
/// <see cref="JointDft"/>, <see cref="SequenceTransform"/> and <see cref="SpectralInvariants"/>.
///
/// ASP reading: signal model = (𝒜(ℤₙ × ℤ_T), real n-channel T-periodic signals, 2-D DFT);
/// frequency response = H(k, m).
/// </summary>
public static class S09_JointSpectralTheorem
{
    public static void Run()
    {
        Fmt.Chapter("9", "Time symmetry: the joint spectral theorem and the 2-D DFT (Theorem 3)");

        const int n = 3, t = 12;
        var rng = new Random(9);
        var kernel = new double[n, t];                                     // c[d, s]: a random balanced LTI system
        for (var d = 0; d < n; d++)
        for (var s = 0; s < t; s++) kernel[d, s] = PeriodicVectorSignal.NextGaussian(rng);
        var op = ConvolutionOperator.FromCirculantKernel(kernel);
        var x = PeriodicVectorSignal.Random(t, n, rng);                   // a random real 3-phase periodic signal
        var y = op.Apply(x);

        Fmt.Section("The operator is in the class A(Z_3 x Z_12)");
        var g = SymmetryGroups.ChannelAndTime(SymmetryGroups.CyclicChannelShift(n), t);
        var a = op.ToMatrix();
        Fmt.Line($"G = {g.Name}, acting on the {a.RowCount}-dimensional signal space");
        Fmt.Check("rho_G(A) = ||A - P_G(A)|| / ||A||", EquivariantProjection.Rho(a, g));
        Fmt.Line($"OperatorClass.Contains(A) = {new OperatorClass(g).Contains(a)}");

        Fmt.Section("Convolution theorem: Y(k, m) = H(k, m) X(k, m)");
        var X = JointDft.Forward(x);
        var Y = JointDft.Forward(y);
        var H = op.TransferSurface();
        double err = 0;
        for (var k = 0; k < n; k++)
        for (var m = 0; m < t; m++) err = Math.Max(err, (Y[k, m] - H[k, m] * X[k, m]).Magnitude);
        Fmt.Check("max |Y - H X| over the 3 x 12 grid", err);
        Fmt.Check("max |JointDft.Inverse(H X) - y|", JointDft.Inverse(Multiply(H, X)).MaxAbsDifference(y));

        Fmt.Section("Transfer object = one equivariant matrix per frequency, diagonalised by the sequence transform");
        const int harmonic = 1;
        var hm = op.TransferMatrices()[harmonic];                          // Ĥ(m), a 3 x 3 complex circulant
        var seq = new SequenceTransform(n);
        var d3 = seq.Matrix.ConjugateTranspose() * hm * seq.Matrix;
        double off = 0, diag = 0;
        for (var i = 0; i < n; i++)
        for (var j = 0; j < n; j++)
            if (i == j) diag = Math.Max(diag, (d3[i, i] - H[i, harmonic]).Magnitude);
            else off = Math.Max(off, d3[i, j].Magnitude);
        Fmt.Check($"off-diagonal of S^H H^(m) S at m = {harmonic}", off);
        Fmt.Check($"diagonal of S^H H^(m) S  vs  H(k, {harmonic})", diag);
        var hNeg = op.TransferMatrices()[t - harmonic];
        Fmt.Check("|| H^(-m) - conj H^(m) ||   (real kernel)", (hNeg - hm.Conjugate()).FrobeniusNorm());

        Fmt.Section("The transfer surface |H(k, m)| (rows: sequence k, columns: harmonic m)");
        for (var k = 0; k < n; k++)
            Console.WriteLine($"      k={k}  " + string.Join(" ", Enumerable.Range(0, t).Select(m => Fmt.F(H[k, m].Magnitude, 2).PadLeft(5))));

        Fmt.Section("Invariants (Theorem 9 a, b)");
        Fmt.Line($"energy in time {Fmt.F(x.Energy, 6)}  =  energy over (k, m) {Fmt.F(JointDft.Energy(X), 6)}   (unitary 2-D DFT)");
        Fmt.Check("SpectralInvariants.ParsevalDefect", SpectralInvariants.ParsevalDefect(x));
        Fmt.Check("SpectralInvariants.RealPairingDefect  |X(-k,-m) - conj X(k,m)|", SpectralInvariants.RealPairingDefect(X));
        Fmt.Line("=> negative sequence and negative frequency are one conjugation seen from two sides.");
    }

    private static Complex[,] Multiply(Complex[,] a, Complex[,] b)
    {
        var r = new Complex[a.GetLength(0), a.GetLength(1)];
        for (var i = 0; i < a.GetLength(0); i++)
        for (var j = 0; j < a.GetLength(1); j++) r[i, j] = a[i, j] * b[i, j];
        return r;
    }
}

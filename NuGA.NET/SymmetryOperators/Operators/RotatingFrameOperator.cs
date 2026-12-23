using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Symmetry;

namespace NuGA.NET.SymmetryOperators.Operators;

/// <summary>
/// A rotating-frame (synchronous-frame, "dq") operator on a complex periodic signal z : ℤ_T → ℂ, where
/// z = x_α + j x_β is the space vector of a zero-sequence-free three-phase signal.
/// <para>
/// <b>Theorem 5 (rotating-frame operators), §11.</b> A real-linear operator L commutes with every twisted shift
/// (T_s^{ω₀} z)(t) = e^{jω₀s} z(t − s) iff, in the rotating frame z_dq = e^{−jω₀t} z, it is a time-invariant
/// widely linear operator z_dq ↦ a ∗ z_dq + b ∗ conj(z_dq). In the stationary frame its frequency response is
/// Y(ω) = A(ω − ω₀) X(ω) + B(ω − ω₀) conj X(2ω₀ − ω):
/// each input frequency couples only to itself and to its mirror 2ω₀ − ω. The a-term is the complex-linear part, the
/// b-term the conjugate part; Theorem 2 applied pair by pair gives ρ_J = |B| / √(|A|² + |B|²) for each mirror pair.
/// </para>
/// <para>
/// This places the conjugate part A₋ of Montoya–Eid exactly: it is the operator layer of linear periodically
/// time-varying (LPTV) systems whose harmonic transfer function has a single mirror sideband. Such operators commute
/// with twisted shifts but <i>not</i> with plain shifts (Theorem 4(c): A₋ ≠ 0 ⇒ not time-invariant).
/// </para>
/// <para>
/// <b>Theorem 20 (passivity of rotating-frame operators), §22 of v5.</b> L is passive iff every augmented block
/// M(ν) = [[A(ν), B(ν)], [conj B(−ν), conj A(−ν)]] has positive semidefinite Hermitian part
/// (<see cref="AugmentedBlock"/>, <see cref="IsPassive"/>). Only the even (dissipative) part of the mirror coupling is
/// constrained, |½(B(ν) + B(−ν))|² ≤ Re A(ν) · Re A(−ν); the odd part is lossless. Memoryless maps: see
/// <see cref="Passivity.MemorylessPassivity"/>.
/// </para>
/// <para>
/// Discretization: ω₀ = 2π m₀ / T (bin m₀), a and b are complex kernels of length T (circular convolution), and
/// bin arithmetic is modulo T, so the mirror of bin m is 2m₀ − m (mod T).
/// </para>
/// </summary>
public sealed class RotatingFrameOperator
{
    /// <summary>Create from complex rotating-frame kernels a and b (length T each) and the frame bin m₀.</summary>
    public RotatingFrameOperator(int baseBin, IReadOnlyList<Complex> a, IReadOnlyList<Complex> b)
    {
        if (a.Count != b.Count) throw new ArgumentException("Kernels a and b must have the same length.");
        Period = a.Count;
        BaseBin = LinearAlgebraKernels.Mod(baseBin, Period);
        A = a.ToArray();
        B = b.ToArray();
    }

    /// <summary>
    /// Memoryless dq gains: a d-axis gain and a q-axis gain applied in the rotating frame. With g = (d + q)/2 and
    /// δ = (d − q)/2, y_dq = g z_dq + δ conj(z_dq) (the real axis gets d, the imaginary axis gets q). The example of
    /// [4] uses d = 1.0, q = 0.6, i.e. g = 0.8, δ = 0.2, and ρ = 0.2/√(0.8² + 0.2²) = 0.242536.
    /// </summary>
    public static RotatingFrameOperator FromDqGains(int period, int baseBin, double dGain, double qGain)
    {
        var a = new Complex[period];
        var b = new Complex[period];
        a[0] = (dGain + qGain) / 2;
        b[0] = (dGain - qGain) / 2;
        return new RotatingFrameOperator(baseBin, a, b);
    }

    /// <summary>The period T.</summary>
    public int Period { get; }

    /// <summary>The frame bin m₀ (ω₀ = 2π m₀ / T).</summary>
    public int BaseBin { get; }

    /// <summary>The complex-linear rotating-frame kernel a.</summary>
    public Complex[] A { get; }

    /// <summary>The conjugate rotating-frame kernel b.</summary>
    public Complex[] B { get; }

    /// <summary>
    /// Apply: z_dq = e^{−jω₀t} z, y_dq = a ∗ z_dq + b ∗ conj(z_dq), y = e^{jω₀t} y_dq.
    /// </summary>
    public Complex[] Apply(IReadOnlyList<Complex> z)
    {
        var omega0 = 2 * Math.PI * BaseBin / Period;
        var zdq = new Complex[Period];
        for (var t = 0; t < Period; t++) zdq[t] = Complex.FromPolarCoordinates(1, -omega0 * t) * z[t];

        var y = new Complex[Period];
        for (var t = 0; t < Period; t++)
        {
            var sum = Complex.Zero;
            for (var s = 0; s < Period; s++)
            {
                var src = zdq[LinearAlgebraKernels.Mod(t - s, Period)];
                sum += A[s] * src + B[s] * Complex.Conjugate(src);
            }

            y[t] = Complex.FromPolarCoordinates(1, omega0 * t) * sum;
        }

        return y;
    }

    /// <summary>
    /// The operator as a real 2T × 2T matrix on (Re z, Im z) — built column by column from its action on the
    /// standard basis, so that commutation with twisted / plain shifts and ρ_J can be checked as matrix identities.
    /// </summary>
    public Matrix<double> ToRealMatrix()
    {
        var m = Matrix<double>.Build.Dense(2 * Period, 2 * Period);
        for (var col = 0; col < 2 * Period; col++)
        {
            var z = new Complex[Period];
            if (col < Period) z[col] = Complex.One;
            else z[col - Period] = Complex.ImaginaryOne;

            var y = Apply(z);
            for (var t = 0; t < Period; t++)
            {
                m[t, col] = y[t].Real;
                m[t + Period, col] = y[t].Imaginary;
            }
        }

        return m;
    }

    /// <summary>The mirror bin 2m₀ − m (mod T) of bin m.</summary>
    public int MirrorBin(int m) => LinearAlgebraKernels.Mod(2 * BaseBin - m, Period);

    /// <summary>Â(m) = Σ_t a(t) e^{−j2πmt/T}.</summary>
    public Complex DirectKernelSpectrum(int m) => KernelSpectrum(A, m);

    /// <summary>B̂(m) = Σ_t b(t) e^{−j2πmt/T}.</summary>
    public Complex MirrorKernelSpectrum(int m) => KernelSpectrum(B, m);

    /// <summary>
    /// The two gains seen by an input at bin m: output at m with gain Â(m − m₀), and output at the mirror bin
    /// 2m₀ − m with gain B̂(m₀ − m) applied to conj X(m).
    /// </summary>
    public (Complex Direct, Complex Mirror) FrequencyResponse(int m) =>
        (DirectKernelSpectrum(m - BaseBin), MirrorKernelSpectrum(BaseBin - m));

    /// <summary>ρ_J of the mirror pair through bin m: |B| / √(|A|² + |B|²).</summary>
    public double PairRho(int m)
    {
        var (direct, mirror) = FrequencyResponse(m);
        var denominator = Math.Sqrt(direct.Magnitude * direct.Magnitude + mirror.Magnitude * mirror.Magnitude);
        return denominator == 0 ? 0 : mirror.Magnitude / denominator;
    }

    /// <summary>
    /// Build the operator from its rotating-frame multipliers A(ν) = â(ν) and B(ν) = b̂(ν) (unscaled DFTs of the
    /// kernels), so y_dq = F⁻¹[A · F z_dq] + F⁻¹[B · F conj z_dq].
    /// </summary>
    public static RotatingFrameOperator FromMultipliers(int baseBin, IReadOnlyList<Complex> a, IReadOnlyList<Complex> b)
    {
        var scale = 1 / Math.Sqrt(a.Count);
        var ka = Transforms.UnitaryDft.Inverse(a).Select(v => v * scale).ToArray();
        var kb = Transforms.UnitaryDft.Inverse(b).Select(v => v * scale).ToArray();
        return new RotatingFrameOperator(baseBin, ka, kb);
    }

    /// <summary>
    /// Theorem 20 (v5): the augmented block of the mirror pair (ν, −ν) in the rotating frame,
    /// M(ν) = [[A(ν), B(ν)], [conj B(−ν), conj A(−ν)]] (in the stationary frame the pair is (ω, 2ω₀ − ω)).
    /// </summary>
    public Matrix<Complex> AugmentedBlock(int nu) =>
        Matrix<Complex>.Build.DenseOfArray(new[,]
        {
            { DirectKernelSpectrum(nu), MirrorKernelSpectrum(nu) },
            { Complex.Conjugate(MirrorKernelSpectrum(-nu)), Complex.Conjugate(DirectKernelSpectrum(-nu)) },
        });

    /// <summary>
    /// Theorem 20: min over ν of λ_min(½(M(ν) + M(ν)ᴴ)). L is passive iff this is ≥ 0; the frame change is an isometry,
    /// so the value equals λ_min of the symmetric part of <see cref="ToRealMatrix"/>.
    /// </summary>
    public double MinAugmentedHermitianEigenvalue()
    {
        var min = double.PositiveInfinity;
        for (var nu = 0; nu < Period; nu++)
        {
            var m = AugmentedBlock(nu);
            var h = 0.5 * (m + m.ConjugateTranspose());
            min = Math.Min(min, h.Evd(Symmetricity.Hermitian).EigenValues.Min(z => z.Real));
        }

        return min;
    }

    /// <summary>Theorem 20: passivity, ⟨x, Lx⟩ ≥ 0 for every x, tested pair by pair.</summary>
    public bool IsPassive(double tolerance = 1e-12) => MinAugmentedHermitianEigenvalue() >= -tolerance;

    /// <summary>The realified twisted shift T_s^{ω₀} on ℝ^{2T}.</summary>
    public Matrix<double> TwistedShift(int s) =>
        LinearAlgebraKernels.Realify(SymmetryGroups.TwistedShiftComplexMatrix(Period, BaseBin, s));

    private Complex KernelSpectrum(Complex[] kernel, int m)
    {
        var sum = Complex.Zero;
        for (var t = 0; t < Period; t++)
            sum += kernel[t] * Complex.FromPolarCoordinates(1, -2 * Math.PI * ((long)LinearAlgebraKernels.Mod(m, Period) * t % Period) / Period);
        return sum;
    }
}

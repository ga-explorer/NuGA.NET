using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Polarization;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.TimeFrequency;

/// <summary>
/// Theorem 15 (instantaneous polarization), §20 of v5. Let x: ℤ_T → ℝᴺ be real with no DC component and
/// z = x + jHx its channel-wise analytic signal. Apply Theorem 6 to z(t) at every instant.
/// <para>
/// (a) z(t) = α(t)e₊(t) + β(t)e₋(t) with ‖z(t)‖² = |α(t)|² + |β(t)|². The instantaneous ellipse has plane
/// span{Re z(t), Im z(t)} and semi-axes (|α| ± |β|)/√2.
/// </para>
/// <para>
/// (b) Bedrosian condition. If x(t) = Re(u(t)e^{jω_c t}) with an envelope u whose spectrum lies in (−ω_c, ∞), for
/// example bandwidth below ω_c, then z(t) = u(t)e^{jω_c t} exactly, and the instantaneous plane, semi-axes and
/// sense are the envelope's: Lilly's modulated-ellipse model, with the condition under which it is exact.
/// </para>
/// <para>
/// (c) Symmetry-fixed version. The instantaneous symmetrical components qₖ(t) = sₖᴴ z(t) (Lyon) are linear in x,
/// satisfy Σₖ|qₖ(t)|² = ‖z(t)‖² at every t, reduce to Fortescue's phasors times e^{jωt} in steady state, and are
/// circular for 2k ≢ 0 (mod n). They need no band condition (Theorem 14).
/// </para>
/// <para>
/// (d) Limit. Two components the analysis does not separate, e.g. counter-rotating circles at ω₁ and ω₂ in one
/// plane, are reported as one ellipse with constant semi-axes (|α| ± |β|)/√2 whose major axis precesses at
/// (ω₁ − ω₂)/2.
/// </para>
/// <para>
/// Layout: signals are N × T matrices (row = channel). The analytic map uses the FFT mask h(0) = 1, h(m) = 2 for
/// 0 &lt; m &lt; T/2, h(T/2) = 1 for even T, 0 otherwise (numpy/scipy convention), so Re z = x.
/// </para>
/// </summary>
public static class InstantaneousPolarization
{
    /// <summary>The analytic signal of one scalar periodic signal, z = x + jHx (plus the DC and Nyquist terms of x).</summary>
    public static Complex[] AnalyticSignal(Complex[] x)
    {
        var t = x.Length;
        var spectrum = UnitaryDft.Forward(x);
        for (var m = 0; m < t; m++)
        {
            double h;
            if (m == 0 || 2 * m == t) h = 1;
            else if (2 * m < t) h = 2;
            else h = 0;
            spectrum[m] *= h;
        }

        return UnitaryDft.Inverse(spectrum);
    }

    /// <summary>The channel-wise analytic signal of an N × T real signal.</summary>
    public static Matrix<Complex> AnalyticSignal(Matrix<double> x)
    {
        var rows = Enumerable.Range(0, x.RowCount)
            .Select(i => AnalyticSignal(x.Row(i).Select(v => new Complex(v, 0)).ToArray())).ToArray();
        return Matrix<Complex>.Build.DenseOfRowArrays(rows);
    }

    /// <summary>Theorem 15(a): Theorem 6 applied to z(t).</summary>
    public static PolarizationResult At(Matrix<Complex> z, int t) => PolarizationDecomposition.Decompose(z.Column(t));

    /// <summary>
    /// The exact semi-axes of the ellipse Re(w e^{jφ}), φ ∈ [0, 2π): the singular values of the N × 2 matrix
    /// [Re w, Im w]. Theorem 6(c) says they equal (|α| ± |β|)/√2.
    /// </summary>
    public static (double Major, double Minor) SemiAxes(Vector<Complex> w)
    {
        var (aa, bb, ab) = Gram(w);
        var mean = 0.5 * (aa + bb);
        var radius = Math.Sqrt(0.25 * (aa - bb) * (aa - bb) + ab * ab);
        var major = Math.Sqrt(mean + radius);
        if (major == 0) return (0, 0);

        // Major·Minor is the area ‖a ∧ b‖. Computed as ‖a‖·‖b − proj_a b‖ (a the longer part), it keeps the relative
        // accuracy of the minor axis for nearly linear polarization, where mean − radius cancels.
        var a = w.Map(x => x.Real);
        var b = w.Map(x => x.Imaginary);
        if (bb > aa) (a, b) = (b, a);
        var aNorm = a.L2Norm();
        var u = a / aNorm;
        var rejection = b - u.DotProduct(b) * u;

        return (major, aNorm * rejection.L2Norm() / major);
    }

    /// <summary>
    /// The unit major-axis direction of the ellipse Re(w e^{jφ}) (defined up to sign): the leading left singular vector
    /// of [Re w, Im w].
    /// </summary>
    public static Vector<double> MajorAxis(Vector<Complex> w)
    {
        var n = w.Count;
        var a = Vector<double>.Build.Dense(n, i => w[i].Real);
        var b = Vector<double>.Build.Dense(n, i => w[i].Imaginary);
        var (aa, bb, ab) = Gram(w);
        // Leading eigenvector (c, s) of [[aa, ab], [ab, bb]]; the major axis is c·a + s·b.
        var angle = 0.5 * Math.Atan2(2 * ab, aa - bb);
        var axis = Math.Cos(angle) * a + Math.Sin(angle) * b;
        var norm = axis.L2Norm();
        return norm > 0 ? axis / norm : axis;
    }

    /// <summary>Theorem 15(c): the instantaneous symmetrical components q(t) = Sₙᴴ z(t), an n × T matrix.</summary>
    public static Matrix<Complex> SymmetricalComponents(Matrix<Complex> z) =>
        new SequenceTransform(z.RowCount).Matrix.ConjugateTranspose() * z;

    /// <summary>
    /// The number of turns the major axis makes over the record, measured in an oriented plane (p, q): the angle of the
    /// projected major axis is unwrapped (as an axis, i.e. modulo π) every <paramref name="step"/> samples and fitted by
    /// a line. Theorem 15(d) predicts (m₁ − m₂)/2 turns for two counter-rotating circles at bins m₁ and m₂.
    /// </summary>
    public static double MajorAxisTurns(Matrix<Complex> z, Vector<double> p, Vector<double> q, int step = 4)
    {
        var times = new List<double>();
        var doubled = new List<double>();
        double? previous = null;
        var offset = 0.0;
        for (var t = 0; t < z.ColumnCount; t += step)
        {
            var axis = MajorAxis(z.Column(t));
            var raw = 2 * Math.Atan2(q.DotProduct(axis), p.DotProduct(axis));
            if (previous is { } prev)
            {
                var d = raw + offset - prev;
                while (d > Math.PI) { offset -= 2 * Math.PI; d -= 2 * Math.PI; }
                while (d < -Math.PI) { offset += 2 * Math.PI; d += 2 * Math.PI; }
            }

            var value = raw + offset;
            previous = value;
            times.Add(t);
            doubled.Add(value);
        }

        // Least-squares slope of the axis angle (doubled / 2) against time, converted to turns per record.
        var meanT = times.Average();
        var meanA = doubled.Average();
        var num = times.Zip(doubled, (t, a) => (t - meanT) * (a - meanA)).Sum();
        var den = times.Sum(t => (t - meanT) * (t - meanT));
        return num / den / 2 * z.ColumnCount / (2 * Math.PI);
    }

    private static (double Aa, double Bb, double Ab) Gram(Vector<Complex> w)
    {
        double aa = 0, bb = 0, ab = 0;
        foreach (var c in w)
        {
            aa += c.Real * c.Real;
            bb += c.Imaginary * c.Imaginary;
            ab += c.Real * c.Imaginary;
        }

        return (aa, bb, ab);
    }
}

using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;

namespace NuGA.NET.SymmetryOperators.Transforms;

/// <summary>
/// The generalized Clarke components of a phasor vector: Z = Cₙ u (§13, before Theorem 8).
/// </summary>
/// <param name="Zero">Z₀ (zero-sequence coordinate).</param>
/// <param name="Cosine">Z_{c,k} for k = 1..⌊(n−1)/2⌋, stored at index k − 1.</param>
/// <param name="Sine">Z_{s,k} for k = 1..⌊(n−1)/2⌋, stored at index k − 1.</param>
/// <param name="Alternating">Z_alt for even n, otherwise null.</param>
public sealed record ClarkeComponents(Complex Zero, Complex[] Cosine, Complex[] Sine, Complex? Alternating);

/// <summary>
/// The real orthonormal Fourier (generalized Clarke) matrix Cₙ of §13, with rows
/// 1/√n; √(2/n)·cos(2πki/n), √(2/n)·sin(2πki/n) for k = 1..⌊(n−1)/2⌋; and, for even n, (−1)ⁱ/√n.
/// <para>
/// <b>Role in the theory.</b> Cₙ is the <i>real</i> form of the Fourier transform of ℤₙ: it decomposes the real
/// channel space ℝⁿ into the real isotypic pieces of Theorem 1 (zero sequence, alternating sequence, and one
/// rotation plane per conjugate pair k, n−k). For n = 3 it is the orthonormal (power-invariant) Clarke/αβ0 matrix.
/// It is constant, so the analysis of Theorem 8 needs no run-time trigonometry.
/// </para>
/// <para>
/// Row order used here: [Z₀, Z_{c,1}, Z_{s,1}, Z_{c,2}, Z_{s,2}, …, Z_alt].
/// </para>
/// </summary>
public sealed class ClarkeTransform
{
    /// <summary>Build Cₙ for n ≥ 3.</summary>
    public ClarkeTransform(int n)
    {
        if (n < 3) throw new ArgumentOutOfRangeException(nameof(n), "Theorem 8 is stated for n ≥ 3.");
        Phases = n;
        PairCount = (n - 1) / 2;

        var c = Matrix<double>.Build.Dense(n, n);
        for (var i = 0; i < n; i++)
        {
            c[0, i] = 1 / Math.Sqrt(n);
            for (var k = 1; k <= PairCount; k++)
            {
                var angle = 2 * Math.PI * (k * i % n) / n;
                c[2 * k - 1, i] = Math.Sqrt(2.0 / n) * Math.Cos(angle);
                c[2 * k, i] = Math.Sqrt(2.0 / n) * Math.Sin(angle);
            }

            if (n % 2 == 0) c[n - 1, i] = (i % 2 == 0 ? 1 : -1) / Math.Sqrt(n);
        }

        Matrix = c;
    }

    /// <summary>The number of phases n.</summary>
    public int Phases { get; }

    /// <summary>The number of conjugate sequence pairs ⌊(n−1)/2⌋ (= number of rotation planes).</summary>
    public int PairCount { get; }

    /// <summary>The real orthogonal matrix Cₙ.</summary>
    public Matrix<double> Matrix { get; }

    /// <summary>Z = Cₙ u, with Cₙ applied to the complex phasor vector entrywise (real matrix, complex data).</summary>
    public ClarkeComponents Analyze(Vector<Complex> u)
    {
        var z = Matrix.ToComplex() * u;
        var cos = new Complex[PairCount];
        var sin = new Complex[PairCount];
        for (var k = 1; k <= PairCount; k++)
        {
            cos[k - 1] = z[2 * k - 1];
            sin[k - 1] = z[2 * k];
        }

        return new ClarkeComponents(z[0], cos, sin, Phases % 2 == 0 ? z[Phases - 1] : null);
    }

    /// <summary>The Clarke components as one vector in the row order of <see cref="Matrix"/>.</summary>
    public Vector<Complex> AnalyzeToVector(Vector<Complex> u) => Matrix.ToComplex() * u;
}

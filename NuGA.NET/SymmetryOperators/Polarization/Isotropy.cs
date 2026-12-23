using MathNet.Numerics.LinearAlgebra;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.SymmetryOperators.Polarization;

/// <summary>
/// Isotropic vectors: the algebraic fingerprint of circular motion.
/// <para>
/// <b>Theorem 6(d).</b> For w ∈ ℂᴺ, the curve Re(w e^{jωt}) traces a circle iff w·w = 0, where w·w = Σ wᵢ² is the
/// <i>bilinear</i> (not Hermitian) square. (Write w = a + jb: w·w = ‖a‖² − ‖b‖² + 2j a·b, which vanishes iff a and b
/// are orthogonal and of equal length — exactly the condition for a cos θ − b sin θ to be a circle.)
/// </para>
/// <para>
/// <b>Theorem 10 (isotropy of symmetrical components).</b> For sₖ = (α^{ik})ᵢ/√n, sₖ·sₖ = (1/n) Σᵢ α^{2ik}
/// = 1 if 2k ≡ 0 (mod n) and 0 otherwise. So every sequence component except zero and (even n) alternating is a
/// circle of radius |q|/√2: symmetrical components <i>are</i> Dalal's bivector exponentials, in planes fixed by the
/// symmetry. The pair k, n−k rotate in opposite senses in the same plane.
/// </para>
/// </summary>
public static class Isotropy
{
    /// <summary>The bilinear square w·w = Σ wᵢ².</summary>
    public static Complex BilinearSquare(Vector<Complex> w) => LinearAlgebraKernels.BilinearDot(w, w);

    /// <summary>True when |w·w| ≤ tol·‖w‖² (the trajectory of w is a circle).</summary>
    public static bool IsIsotropic(Vector<Complex> w, double tolerance = 1e-12)
    {
        var norm2 = w.L2Norm() * w.L2Norm();
        return BilinearSquare(w).Magnitude <= tolerance * Math.Max(norm2, double.Epsilon);
    }

    /// <summary>sₖ·sₖ = (1/n) Σᵢ α^{2ik}, computed by summation.</summary>
    public static Complex SequenceSelfProduct(int n, int k)
    {
        var sum = Complex.Zero;
        for (var i = 0; i < n; i++)
            sum += Complex.FromPolarCoordinates(1, 2 * Math.PI * (2L * i * k % n) / n);
        return sum / n;
    }

    /// <summary>Theorem 10's prediction: 1 if 2k ≡ 0 (mod n), else 0.</summary>
    public static int PredictedSequenceSelfProduct(int n, int k) => LinearAlgebraKernels.Mod(2 * k, n) == 0 ? 1 : 0;

    /// <summary>
    /// Sample the trajectory Re(w e^{jθ}) at <paramref name="samples"/> equally spaced angles and return the spread
    /// (max − min) of its distance to the origin: zero for a circle (used to illustrate Theorems 6 and 10).
    /// </summary>
    public static double RadiusSpread(Vector<Complex> w, int samples = 721)
    {
        double min = double.MaxValue, max = 0;
        for (var s = 0; s < samples; s++)
        {
            var e = Complex.FromPolarCoordinates(1, 2 * Math.PI * s / samples);
            var r = Math.Sqrt(w.Sum(z => Math.Pow((z * e).Real, 2)));
            min = Math.Min(min, r);
            max = Math.Max(max, r);
        }

        return max - min;
    }
}

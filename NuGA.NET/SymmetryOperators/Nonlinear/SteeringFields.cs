using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Signals;

namespace NuGA.NET.SymmetryOperators.Nonlinear;

/// <summary>
/// Steering fields Φ: S^{N−1} → SO(N) with Φ(u)e₁ = u (§21 of v5), the input-adaptive rotations of a steered (rotor)
/// convolution, and the helpers Theorems 16–18 need.
/// <para>
/// <see cref="MinimalRotor"/> is Dalal's choice (eq. (4.29f) of [2] with the polar form (4.16f)): the rotation in the
/// plane e₁ ∧ u through the angle from e₁ to u. <see cref="LeftMultiplication"/> is the algebra steering of
/// Theorem 17: left multiplication by u in ℂ (N = 2), ℍ (N = 4) or the octonions 𝕆 (N = 8), built by the
/// Cayley–Dickson construction with e₁ = 1.
/// </para>
/// </summary>
public static class SteeringFields
{
    /// <summary>
    /// Φ_min(u): the minimal rotation taking e₁ to the unit vector u, I + (c − 1)(e₁e₁ᵀ + nnᵀ) + s(ne₁ᵀ − e₁nᵀ) with
    /// c = u₁, s n = u − c e₁. At u = −e₁ (a null set where Φ_min is undefined) the half-turn in the e₁ ∧ e₂ plane is
    /// returned.
    /// </summary>
    public static Matrix<double> MinimalRotor(Vector<double> u)
    {
        var n = u.Count;
        var e1 = Vector<double>.Build.Dense(n);
        e1[0] = 1;
        var c = u[0];
        var w = u - c * e1;
        var s = w.L2Norm();
        if (s < 1e-15)
        {
            if (c > 0) return Matrix<double>.Build.DenseIdentity(n);
            var half = Matrix<double>.Build.DenseIdentity(n);
            half[0, 0] = -1;
            half[1, 1] = -1;
            return half;
        }

        var nv = w / s;
        return Matrix<double>.Build.DenseIdentity(n)
               + (c - 1) * (e1.OuterProduct(e1) + nv.OuterProduct(nv))
               + s * (nv.OuterProduct(e1) - e1.OuterProduct(nv));
    }

    /// <summary>The Cayley–Dickson product of two vectors of length 2^k (k ≤ 3: ℝ, ℂ, ℍ, 𝕆), with e₁ = 1.</summary>
    public static double[] CayleyDicksonProduct(IReadOnlyList<double> a, IReadOnlyList<double> b)
    {
        var n = a.Count;
        if (n == 1) return [a[0] * b[0]];
        if (n % 2 != 0 || b.Count != n) throw new ArgumentException("Lengths must be equal powers of two.");
        var m = n / 2;
        var a1 = a.Take(m).ToArray();
        var a2 = a.Skip(m).ToArray();
        var b1 = b.Take(m).ToArray();
        var b2 = b.Skip(m).ToArray();
        // (a1, a2)(b1, b2) = (a1 b1 − conj(b2) a2, b2 a1 + a2 conj(b1))
        var first = Subtract(CayleyDicksonProduct(a1, b1), CayleyDicksonProduct(Conjugate(b2), a2));
        var second = Add(CayleyDicksonProduct(b2, a1), CayleyDicksonProduct(a2, Conjugate(b1)));
        return first.Concat(second).ToArray();
    }

    /// <summary>
    /// L_u, left multiplication by u in the Cayley–Dickson algebra of dimension N ∈ {1, 2, 4, 8}. For a unit u it lies
    /// in SO(N) and L_u e₁ = u, so it is a steering field; by Theorem 17 the steered convolution it defines is linear.
    /// </summary>
    public static Matrix<double> LeftMultiplication(Vector<double> u)
    {
        var n = u.Count;
        if (n is not (1 or 2 or 4 or 8)) throw new ArgumentException("Normed division algebras exist only for N = 1, 2, 4, 8 (Hurwitz).");
        var columns = Enumerable.Range(0, n).Select(i =>
        {
            var e = new double[n];
            e[i] = 1;
            return Vector<double>.Build.DenseOfArray(CayleyDicksonProduct(u.ToArray(), e));
        });
        return Matrix<double>.Build.DenseOfColumnVectors(columns);
    }

    /// <summary>Theorem 17: a linear steering (a bilinear composition |μ(x, v)| = |x||v|) exists iff N ∈ {1, 2, 4, 8}.</summary>
    public static bool LinearSteeringExists(int n) => n is 1 or 2 or 4 or 8;

    /// <summary>A Haar-random rotation in SO(N): QR of a Gaussian matrix with the sign of R's diagonal fixed, then det fixed.</summary>
    public static Matrix<double> RandomRotation(int n, Random rng)
    {
        var a = Matrix<double>.Build.Dense(n, n, (_, _) => PeriodicVectorSignal.NextGaussian(rng));
        var qr = a.QR();
        var q = qr.Q.Clone();
        for (var j = 0; j < n; j++)
            if (qr.R[j, j] < 0) q.SetColumn(j, -q.Column(j));
        if (q.Determinant() < 0) q.SetColumn(0, -q.Column(0));
        return q;
    }

    /// <summary>
    /// The rotation by <paramref name="angle"/> in the plane of coordinates (i, j), which fixes e₁ when i, j ≥ 1: an
    /// element of the stabilizer of e₁ used in Theorem 16(d).
    /// </summary>
    public static Matrix<double> PlaneRotation(int n, int i, int j, double angle)
    {
        var g = Matrix<double>.Build.DenseIdentity(n);
        g[i, i] = Math.Cos(angle);
        g[j, j] = Math.Cos(angle);
        g[i, j] = -Math.Sin(angle);
        g[j, i] = Math.Sin(angle);
        return g;
    }

    /// <summary>
    /// The stabilizer factor k(g, u) = Φ(u)⁻¹ g⁻¹ Φ(gu) of the proof of Theorem 18: it fixes e₁, and for Haar g it is
    /// Haar on Stab(e₁) ≅ SO(N − 1).
    /// </summary>
    public static Matrix<double> StabilizerFactor(Func<Vector<double>, Matrix<double>> steering, Matrix<double> g, Vector<double> u) =>
        steering(u).TransposeThisAndMultiply(g.TransposeThisAndMultiply(steering(g * u)));

    private static double[] Conjugate(double[] a)
    {
        var c = a.Select(v => -v).ToArray();
        c[0] = a[0];
        return c;
    }

    private static double[] Add(double[] a, double[] b) => a.Zip(b, (x, y) => x + y).ToArray();

    private static double[] Subtract(double[] a, double[] b) => a.Zip(b, (x, y) => x - y).ToArray();
}

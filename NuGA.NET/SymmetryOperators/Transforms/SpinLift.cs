using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.Matrices.MatrixFunctions;

namespace NuGA.NET.SymmetryOperators.Transforms;

/// <summary>
/// A matrix model of the spin lift of a rotation in SO(2m), used to check Theorem 11(d) and Corollary 11.2 (§18 of
/// v5) numerically, as Appendix B (V1) of the paper does.
/// <para>
/// The Clifford algebra Cl(2m, 0) is represented on ℂ^(2^m) by the Jordan–Wigner generators
/// γ₂ₖ = Z^{⊗k} ⊗ X ⊗ I^{⊗(m−k−1)}, γ₂ₖ₊₁ = Z^{⊗k} ⊗ Y ⊗ I^{⊗(m−k−1)}, which satisfy γₐγ_b + γ_bγₐ = 2δₐ_b.
/// For a skew generator B with Q = exp(B), the spinor S = exp(σ), σ = ¼ Σ B_ab γₐγ_b, satisfies
/// S γ_b S⁻¹ = Σₐ Q_ab γₐ: conjugation by S reproduces the vector action. S is determined up to the global sign
/// of Spin(2m) → SO(2m). For a single plane rotation by θ from v toward Jv this gives
/// S = cos(θ/2) − sin(θ/2) γ(v)γ(Jv), the convention of Theorem 11(d).
/// </para>
/// </summary>
public sealed class SpinLift
{
    /// <summary>Build the spin lift of exp(B) for a 2m×2m real skew-symmetric B.</summary>
    public SpinLift(Matrix<double> skewGenerator)
    {
        var dim = skewGenerator.RowCount;
        if (dim % 2 != 0 || skewGenerator.ColumnCount != dim)
            throw new ArgumentException("The generator must be a square matrix of even size.", nameof(skewGenerator));
        Generator = skewGenerator;
        Gammas = JordanWignerGammas(dim / 2);
        var sigma = Matrix<Complex>.Build.Dense(Gammas[0].RowCount, Gammas[0].RowCount);
        for (var a = 0; a < dim; a++)
        for (var b = 0; b < dim; b++)
            if (a != b && skewGenerator[a, b] != 0)
                sigma += (0.25 * skewGenerator[a, b]) * (Gammas[a] * Gammas[b]);
        Spinor = sigma.ExpViaPade().Result;
        Rotation = skewGenerator.ExpOfSkewSymmetric();
    }

    /// <summary>The skew generator B.</summary>
    public Matrix<double> Generator { get; }

    /// <summary>The rotation Q = exp(B).</summary>
    public Matrix<double> Rotation { get; }

    /// <summary>The 2m Clifford generators as 2^m × 2^m complex matrices.</summary>
    public IReadOnlyList<Matrix<Complex>> Gammas { get; }

    /// <summary>The spinor S = exp(¼ Σ B_ab γₐγ_b).</summary>
    public Matrix<Complex> Spinor { get; }

    /// <summary>The image γ(v) = Σ vₐ γₐ of a vector.</summary>
    public Matrix<Complex> Embed(Vector<double> v)
    {
        var result = Matrix<Complex>.Build.Dense(Gammas[0].RowCount, Gammas[0].RowCount);
        for (var a = 0; a < v.Count; a++)
            if (v[a] != 0) result += v[a] * Gammas[a];
        return result;
    }

    /// <summary>max_b ‖S γ_b S⁻¹ − Σₐ Q_ab γₐ‖_F: how well conjugation by S reproduces Q.</summary>
    public double VectorActionError()
    {
        var inverse = Spinor.Inverse();
        var worst = 0.0;
        for (var b = 0; b < Gammas.Count; b++)
        {
            var image = Embed(Rotation.Column(b));
            worst = Math.Max(worst, (Spinor * Gammas[b] * inverse - image).FrobeniusNorm());
        }

        return worst;
    }

    /// <summary>The scalar part ⟨S⟩₀ = tr S / 2^m (only the identity has nonzero trace among Clifford monomials).</summary>
    public Complex ScalarPart => Spinor.Trace() / Spinor.RowCount;

    /// <summary>The smallest p ≤ <paramref name="maxPeriod"/> with Sᵖ = I, or 0 if there is none.</summary>
    public int Period(int maxPeriod = 16, double tolerance = 1e-9)
    {
        var id = Matrix<Complex>.Build.DenseIdentity(Spinor.RowCount);
        var power = id;
        for (var p = 1; p <= maxPeriod; p++)
        {
            power = power * Spinor;
            if ((power - id).FrobeniusNorm() < tolerance) return p;
        }

        return 0;
    }

    /// <summary>
    /// The closed product of Theorem 11(d), S_N = I₋₁ · Π_{i∈j}(1 − bᵢ)/√2 · Π_{i∈−j}(1 + bᵢ)/√2 with
    /// bᵢ = γ(vᵢ)γ(Jvᵢ) for a real orthonormal eigenbasis (vᵢ) and I₋₁ = Π_{i∈−1}(−bᵢ). It equals the spin lift of
    /// Q_N up to sign. All factors commute (the planes are orthogonal), so the order does not matter.
    /// </summary>
    public static Matrix<Complex> ClosedProduct(DftCartanStructure cartan, IReadOnlyList<Matrix<Complex>> gammas)
    {
        var n = cartan.Size;
        var size = gammas[0].RowCount;
        var id = Matrix<Complex>.Build.DenseIdentity(size);
        var product = id;
        var s = 1 / Math.Sqrt(2);
        foreach (var lambda in DftCartanStructure.AllEigenvalues)
        {
            var basis = cartan.RealEigenbasis(lambda);
            for (var c = 0; c < basis.ColumnCount; c++)
            {
                var v = Vector<double>.Build.Dense(2 * n);
                var jv = Vector<double>.Build.Dense(2 * n);
                for (var i = 0; i < n; i++)
                {
                    v[i] = basis[i, c];
                    jv[n + i] = basis[i, c];
                }

                var blade = Embed(gammas, v) * Embed(gammas, jv);
                product *= lambda switch
                {
                    DftEigenvalue.One => id,
                    DftEigenvalue.MinusOne => -blade,
                    DftEigenvalue.J => s * (id - blade),
                    _ => s * (id + blade),
                };
            }
        }

        return product;
    }

    /// <summary>Jordan–Wigner generators of Cl(2m, 0) on ℂ^(2^m).</summary>
    public static IReadOnlyList<Matrix<Complex>> JordanWignerGammas(int m)
    {
        var i2 = Matrix<Complex>.Build.DenseIdentity(2);
        var x = Matrix<Complex>.Build.DenseOfArray(new Complex[,] { { 0, 1 }, { 1, 0 } });
        var y = Matrix<Complex>.Build.DenseOfArray(new Complex[,] { { 0, -Complex.ImaginaryOne }, { Complex.ImaginaryOne, 0 } });
        var z = Matrix<Complex>.Build.DenseOfArray(new Complex[,] { { 1, 0 }, { 0, -1 } });
        var gammas = new List<Matrix<Complex>>(2 * m);
        for (var k = 0; k < m; k++)
        {
            foreach (var p in new[] { x, y })
            {
                var g = Matrix<Complex>.Build.DenseIdentity(1);
                for (var q = 0; q < m; q++)
                    g = g.KroneckerProduct(q < k ? z : q == k ? p : i2);
                gammas.Add(g);
            }
        }

        return gammas;
    }

    private static Matrix<Complex> Embed(IReadOnlyList<Matrix<Complex>> gammas, Vector<double> v)
    {
        var result = Matrix<Complex>.Build.Dense(gammas[0].RowCount, gammas[0].RowCount);
        for (var a = 0; a < v.Count; a++)
            if (Math.Abs(v[a]) > 0) result += v[a] * gammas[a];
        return result;
    }
}

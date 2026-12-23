using MathNet.Numerics.LinearAlgebra;

namespace NuGA.NET.SymmetryOperators.Nonlinear;

/// <summary>
/// The steered (rotor) convolution of §21 of v5, (T_h x)(t) = Σ_τ |x(τ)| Φ(x̂(τ)) h(t − τ), x̂ = x/|x|, on periodic
/// signals x: ℤ_T → ℝᴺ (terms with x(τ) = 0 are omitted). Dalal's rotor convolution is the case Φ = Φ_min. It sits off
/// the linear ladder (last row of Table 4).
/// <para>
/// Theorem 16 (structure). With h₁ = ⟨e₁, h⟩ and h⊥ = h − h₁e₁: (a) T_h is time-invariant and positively homogeneous,
/// T_h(cx) = cT_h x for c &gt; 0, but in general not odd; (b) for any steering field, T_h x = h₁ ∗ x + T_{h⊥} x exactly,
/// the first term being the scalar filter class of Corollary 1.1; (c) for Φ_min and N ≥ 3, T_h is additive iff h⊥ ≡ 0
/// (for N = 2 it is complex convolution, linear for every h); (d) for g fixing e₁, Φ_min(gu) = gΦ_min(u)g⁻¹, hence
/// T_h[gx] = g T_{g⁻¹h}[x], so T_h commutes with g iff g fixes every value h(t).
/// </para>
/// <para>
/// Theorem 17: T_h is linear for every h iff the steering is a bilinear composition, which exists only for N = 1, 2,
/// 4, 8 (Hurwitz); left multiplication in ℂ, ℍ, 𝕆 gives one (<see cref="SteeringFields.LeftMultiplication"/>).
/// </para>
/// <para>
/// Theorem 18: for an SO(N)-invariant input law, the Haar average 𝒫(T)[x] = ∫ g⁻¹T[gx] dg is the L²-orthogonal
/// projection onto SO(N)-equivariant operators, and 𝒫(T_h) = h₁ ∗ x for N ≥ 3. The residual T_{h⊥} is exactly the
/// nonlinear part.
/// </para>
/// <para>
/// Proposition 18.1: for white isotropic Gaussian input and Φ_min, the best linear (Wiener) approximation is the
/// matrix convolution with kernel L(t) = h₁(t)I + h⊥(t)e₁ᵀ/(N − 1) − e₁h⊥(t)ᵀ (<see cref="WienerKernel"/>).
/// </para>
/// <para>Layout: signals and kernels are N × T matrices (row = channel, column = time).</para>
/// </summary>
public sealed class SteeredConvolution
{
    /// <summary>Create T_h for a kernel h (N × T) and a steering field Φ.</summary>
    public SteeredConvolution(Matrix<double> kernel, Func<Vector<double>, Matrix<double>> steering)
    {
        Kernel = kernel;
        Steering = steering;
    }

    /// <summary>T_h with Dalal's minimal-rotor steering Φ_min.</summary>
    public static SteeredConvolution MinimalRotor(Matrix<double> kernel) => new(kernel, SteeringFields.MinimalRotor);

    /// <summary>T_h with left-multiplication steering in ℂ, ℍ or 𝕆 (N = 2, 4, 8): the algebra-valued convolution x ⋆ h.</summary>
    public static SteeredConvolution Algebra(Matrix<double> kernel) => new(kernel, SteeringFields.LeftMultiplication);

    /// <summary>The kernel h, N × T.</summary>
    public Matrix<double> Kernel { get; }

    /// <summary>The steering field Φ.</summary>
    public Func<Vector<double>, Matrix<double>> Steering { get; }

    /// <summary>N.</summary>
    public int Channels => Kernel.RowCount;

    /// <summary>T.</summary>
    public int Period => Kernel.ColumnCount;

    /// <summary>h₁ = ⟨e₁, h⟩, the scalar kernel of the linear part.</summary>
    public Vector<double> AlignedKernel => Kernel.Row(0);

    /// <summary>h⊥ = h − h₁e₁.</summary>
    public Matrix<double> PerpendicularKernel
    {
        get
        {
            var p = Kernel.Clone();
            p.ClearRow(0);
            return p;
        }
    }

    /// <summary>The same steering with another kernel.</summary>
    public SteeredConvolution WithKernel(Matrix<double> kernel) => new(kernel, Steering);

    /// <summary>(T_h x)(t) = Σ_τ |x(τ)| Φ(x̂(τ)) h(t − τ), periodic in t.</summary>
    public Matrix<double> Apply(Matrix<double> x)
    {
        Check(x);
        var y = Matrix<double>.Build.Dense(Channels, Period);
        for (var tau = 0; tau < Period; tau++)
        {
            var v = x.Column(tau);
            var r = v.L2Norm();
            if (r == 0) continue;
            var steer = r * Steering(v / r);
            var hRotated = steer * Kernel;    // columns: Φ h(s) for s = 0..T−1
            for (var t = 0; t < Period; t++)
            {
                var s = LinearAlgebraKernels.Mod(t - tau, Period);
                for (var i = 0; i < Channels; i++) y[i, t] += hRotated[i, s];
            }
        }

        return y;
    }

    /// <summary>The linear part h₁ ∗ x: the scalar filter h₁ on every channel (Theorem 16(b), Theorem 18).</summary>
    public Matrix<double> LinearPart(Matrix<double> x)
    {
        Check(x);
        var h1 = AlignedKernel;
        return Matrix<double>.Build.Dense(Channels, Period, (i, t) =>
        {
            var sum = 0.0;
            for (var tau = 0; tau < Period; tau++) sum += h1[LinearAlgebraKernels.Mod(t - tau, Period)] * x[i, tau];
            return sum;
        });
    }

    /// <summary>T_{h⊥} x, the nonlinear part (Theorem 16(b)).</summary>
    public Matrix<double> NonlinearPart(Matrix<double> x) => WithKernel(PerpendicularKernel).Apply(x);

    /// <summary>
    /// Monte Carlo Haar average (1/M) Σ gᵢ⁻¹ T_h[gᵢ x] over M Haar-random rotations. By Theorem 18 it converges to
    /// h₁ ∗ x at the rate M^{−1/2}.
    /// </summary>
    public Matrix<double> HaarAverage(Matrix<double> x, int samples, Random rng)
    {
        var acc = Matrix<double>.Build.Dense(Channels, Period);
        for (var m = 0; m < samples; m++)
        {
            var g = SteeringFields.RandomRotation(Channels, rng);
            acc += g.TransposeThisAndMultiply(Apply(g * x));
        }

        return acc / samples;
    }

    /// <summary>
    /// Proposition 18.1: the Wiener kernel L(t) = h₁(t)I + h⊥(t)e₁ᵀ/(N − 1) − e₁h⊥(t)ᵀ of Φ_min for white isotropic
    /// Gaussian input, one N × N matrix per lag t.
    /// </summary>
    public IReadOnlyList<Matrix<double>> WienerKernel()
    {
        var n = Channels;
        var e1 = Vector<double>.Build.Dense(n);
        e1[0] = 1;
        return Enumerable.Range(0, Period).Select(t =>
        {
            var hp = Kernel.Column(t);
            var h1 = hp[0];
            hp[0] = 0;
            return h1 * Matrix<double>.Build.DenseIdentity(n) + hp.OuterProduct(e1) / (n - 1) - e1.OuterProduct(hp);
        }).ToList();
    }

    private void Check(Matrix<double> x)
    {
        if (x.RowCount != Channels || x.ColumnCount != Period)
            throw new ArgumentException($"Expected an {Channels} × {Period} signal.", nameof(x));
    }
}

using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;

namespace NuGA.NET.SymmetryOperators.Signals;

/// <summary>
/// A phasor vector z ∈ ℂⁿ at one frequency, and the realification ℂⁿ ≅ ℝ²ⁿ used throughout the paper.
/// <para>
/// <b>Paper reference.</b> §2 ("Method") keeps two signal spaces apart: the <i>phasor space</i> ℂⁿ ≅ ℝ²ⁿ at one
/// frequency, carrying the quarter-turn J (multiplication by j), and the <i>time-signal space</i>
/// (<see cref="PeriodicVectorSignal"/>). §6 fixes the embedding: J acts on each phase plane (μ_k, μ_{k+n}).
/// Here that is the layout μ = (Re z₀, …, Re z_{n−1}, Im z₀, …, Im z_{n−1}), so the k-th phase plane is spanned by
/// coordinates k and k + n.
/// </para>
/// <para>
/// <b>Why realify?</b> The Axiom of §6 speaks about <i>real</i>-linear operators. A real-linear map of ℂⁿ need not
/// be complex-linear: it splits as A = A₊ + A₋ into a complex-linear part (commutes with J) and a conjugate-linear
/// part (anticommutes with J). That split is invisible if one only uses complex matrices, which is why the
/// operator algebra of this library works on ℝ²ⁿ.
/// </para>
/// </summary>
public sealed class PhasorVector
{
    /// <summary>Wrap (by copy) the complex entries.</summary>
    public PhasorVector(IEnumerable<Complex> values) => Values = values.ToArray();

    /// <summary>The complex entries z₀, …, z_{n−1}.</summary>
    public Complex[] Values { get; }

    /// <summary>The number of phases n.</summary>
    public int Count => Values.Length;

    /// <summary>The embedding μ = (Re z, Im z) ∈ ℝ²ⁿ of §6.</summary>
    public double[] ToRealified() => Values.Select(z => z.Real).Concat(Values.Select(z => z.Imaginary)).ToArray();

    /// <summary>The inverse of <see cref="ToRealified"/>.</summary>
    public static PhasorVector FromRealified(double[] mu)
    {
        if (mu.Length % 2 != 0) throw new ArgumentException("Realified vector must have even length.");
        var n = mu.Length / 2;
        return new PhasorVector(Enumerable.Range(0, n).Select(k => new Complex(mu[k], mu[k + n])));
    }

    /// <summary>As a MathNet complex vector.</summary>
    public Vector<Complex> ToVector() => Vector<Complex>.Build.DenseOfArray(Values);

    /// <summary>
    /// The quarter-turn J on ℝ²ⁿ: multiplication by j, i.e. (Re z, Im z) ↦ (−Im z, Re z), so J² = −I.
    /// It rotates every phase plane (μ_k, μ_{k+n}) by +90°. A time shift by τ at angular frequency ω is exp(Jωτ)
    /// (§10), which is why J is "the" complex structure of the phasor space.
    /// </summary>
    public static Matrix<double> J(int n)
    {
        var j = Matrix<double>.Build.Dense(2 * n, 2 * n);
        for (var k = 0; k < n; k++)
        {
            j[k, k + n] = -1;
            j[k + n, k] = 1;
        }

        return j;
    }

    /// <summary>
    /// The phasor conjugation K: (Re z, Im z) ↦ (Re z, −Im z). It anticommutes with J (KJ = −JK). Cor. 1.3 adds it
    /// as the last rung of the cyclic ladder.
    /// </summary>
    public static Matrix<double> K(int n)
    {
        var k = Matrix<double>.Build.DenseIdentity(2 * n);
        for (var i = n; i < 2 * n; i++) k[i, i] = -1;
        return k;
    }

    /// <summary>
    /// The cyclic phase shift P on ℂⁿ, (P u)_i = u_{i−1}: phase a → b → c → … The group ⟨P⟩ ≅ ℤₙ is the channel
    /// symmetry of balanced polyphase systems (Table 2, draft [1] and Montoya–Eid [4]).
    /// </summary>
    public static Matrix<double> CyclicShift(int n)
    {
        var p = Matrix<double>.Build.Dense(n, n);
        for (var i = 0; i < n; i++) p[(i + 1) % n, i] = 1;
        return p;
    }

    /// <summary>
    /// The cyclic phase shift realified on ℝ²ⁿ: the same permutation applied to the real and imaginary parts,
    /// diag(P, P). It commutes with J (it is complex-linear) but J is <i>not</i> in the group it generates.
    /// </summary>
    public static Matrix<double> RealifiedCyclicShift(int n)
    {
        var p = CyclicShift(n);
        var result = Matrix<double>.Build.Dense(2 * n, 2 * n);
        result.SetSubMatrix(0, 0, p);
        result.SetSubMatrix(n, n, p);
        return result;
    }

    /// <summary>A phasor vector with independent standard complex normal entries.</summary>
    public static PhasorVector Random(int n, Random rng) =>
        new(Enumerable.Range(0, n).Select(_ =>
            new Complex(PeriodicVectorSignal.NextGaussian(rng), PeriodicVectorSignal.NextGaussian(rng))));
}

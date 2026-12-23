using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Transforms;

namespace NuGA.NET.SymmetryOperators.Operators;

/// <summary>
/// A balanced (circulant) phase-domain operator Z on ℂⁿ: Z_{ij} = c_{(i−j) mod n}. It commutes with the cyclic phase
/// shift, i.e. it is a member of 𝒜(ℤₙ × U(1)_J) — the draft's class of balanced circuits (Cor. 1.3).
/// <para>
/// <b>Spectrum.</b> Z sₖ = λₖ sₖ with λₖ = Σ_l c_l α^{−lk}: the balanced sets are its eigenvectors and the sequence
/// gains λₖ are its "frequency response" (one complex gain per sequence).
/// </para>
/// <para>
/// <b>Proposition 3.1 (correct sequence-domain procedure).</b> With q = Sₙᴴu,
/// Zu = Sₙ diag(λ) q = Σₖ λₖ qₖ sₖ. Either scale the sequence phasors and resynthesize
/// (<see cref="ApplyViaSequences"/>), or filter the physical balanced sets qₖsₖ and add them
/// (<see cref="ApplyViaBalancedSets"/>). The draft instead weights the balanced sets by the <i>phase</i> phasors uₖ
/// and passes them through Z; that returns a diagonal rescaling Λu of the phase phasors, not the circuit output
/// (<see cref="DraftRoute"/>, kept here only to demonstrate the error of §3.1).
/// </para>
/// <para>
/// <b>Theorem 9(d) (reciprocity).</b> If Z = Zᵀ then λₖ = λ_{n−k}: equal positive- and negative-sequence gains are a
/// consequence of reciprocity, not passivity. A balanced but non-reciprocal device (a rotating machine) has
/// λₖ ≠ λ_{n−k}.
/// </para>
/// </summary>
public sealed class CirculantOperator
{
    private readonly SequenceTransform _sequences;

    /// <summary>Create the circulant with first column c.</summary>
    public CirculantOperator(IReadOnlyList<Complex> firstColumn)
    {
        var n = firstColumn.Count;
        FirstColumn = firstColumn.ToArray();
        _sequences = new SequenceTransform(n);
        Matrix = Matrix<Complex>.Build.Dense(n, n, (i, j) => FirstColumn[LinearAlgebraKernels.Mod(i - j, n)]);

        Eigenvalues = new Complex[n];
        for (var k = 0; k < n; k++)
        for (var l = 0; l < n; l++)
            Eigenvalues[k] += FirstColumn[l] * Complex.FromPolarCoordinates(1, -2 * Math.PI * (l * k % n) / n);
    }

    /// <summary>The first column c.</summary>
    public Complex[] FirstColumn { get; }

    /// <summary>The n × n complex matrix Z.</summary>
    public Matrix<Complex> Matrix { get; }

    /// <summary>The sequence gains λₖ (Z sₖ = λₖ sₖ).</summary>
    public Complex[] Eigenvalues { get; }

    /// <summary>The number of phases n.</summary>
    public int Phases => FirstColumn.Length;

    /// <summary>Phase-domain application Zu (the reference "circuit output").</summary>
    public Vector<Complex> Apply(Vector<Complex> u) => Matrix * u;

    /// <summary>Prop. 3.1, first form: u ↦ Sₙ diag(λ) Sₙᴴ u.</summary>
    public Vector<Complex> ApplyViaSequences(Vector<Complex> u)
    {
        var q = _sequences.Analyze(u);
        for (var k = 0; k < Phases; k++) q[k] *= Eigenvalues[k];
        return _sequences.Synthesize(q);
    }

    /// <summary>Prop. 3.1, second form: Σₖ Z(qₖ sₖ) — filter the physical balanced sets and add; no inverse transform.</summary>
    public Vector<Complex> ApplyViaBalancedSets(Vector<Complex> u)
    {
        var q = _sequences.Analyze(u);
        var y = Vector<Complex>.Build.Dense(Phases);
        for (var k = 0; k < Phases; k++) y += Matrix * (q[k] * _sequences.BalancedSet(k));
        return y;
    }

    /// <summary>
    /// The draft's (incorrect) route of §3.1: weight the balanced sets by the phase phasors uₖ, pass them through Z,
    /// and apply Sₙᴴ: Sₙᴴ Σₖ Z(uₖ sₖ) = Λu. Kept as a counterexample (check C2).
    /// </summary>
    public Vector<Complex> DraftRoute(Vector<Complex> u)
    {
        var sum = Vector<Complex>.Build.Dense(Phases);
        for (var k = 0; k < Phases; k++) sum += Matrix * (u[k] * _sequences.BalancedSet(k));
        return _sequences.Matrix.ConjugateTransposeThisAndMultiply(sum);
    }

    /// <summary>Z = Zᵀ (c_l = c_{−l}): the device is reciprocal.</summary>
    public bool IsReciprocal(double tolerance = 1e-12) =>
        (Matrix - Matrix.Transpose()).FrobeniusNorm() <= tolerance * Math.Max(1, Matrix.FrobeniusNorm());

    /// <summary>max_k |λₖ − λ_{n−k}| — zero for a reciprocal device (Theorem 9(d)).</summary>
    public double ReciprocityGap()
    {
        var gap = 0d;
        for (var k = 1; k < Phases; k++)
            gap = Math.Max(gap, (Eigenvalues[k] - Eigenvalues[Phases - k]).Magnitude);
        return gap;
    }

    /// <summary>A random circulant with standard complex normal first column (optionally reciprocal).</summary>
    public static CirculantOperator Random(int n, Random rng, bool reciprocal = false)
    {
        var c = new Complex[n];
        for (var l = 0; l < n; l++)
            c[l] = new Complex(Signals.PeriodicVectorSignal.NextGaussian(rng), Signals.PeriodicVectorSignal.NextGaussian(rng));

        if (reciprocal)
            for (var l = 1; l < n; l++) c[n - l] = c[l];

        return new CirculantOperator(c);
    }
}

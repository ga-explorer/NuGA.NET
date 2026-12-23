using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;

namespace NuGA.NET.SymmetryOperators.Transforms;

/// <summary>Phase-order conventions for naming sequence sets (§3.2).</summary>
public enum PhaseOrder
{
    /// <summary>abc order: phase b lags phase a by 360°/n.</summary>
    Abc,

    /// <summary>acb order: phase b leads phase a by 360°/n.</summary>
    Acb,
}

/// <summary>Physical name of a balanced set sₖ (§3.2).</summary>
public enum SequenceLabel
{
    /// <summary>k = 0: all phases equal (common mode).</summary>
    Zero,

    /// <summary>Rotates in the direction of the phase order.</summary>
    Positive,

    /// <summary>Rotates against the phase order.</summary>
    Negative,

    /// <summary>k = n/2 (even n): adjacent phases opposite.</summary>
    Alternating,

    /// <summary>Any other k (higher-order sequences for n ≥ 5).</summary>
    Higher,
}

/// <summary>
/// The symmetrical-components (sequence) transform Sₙ of the draft [1] and Fortescue [7]:
/// columns sₖ = (α^{ik})ᵢ / √n, i, k = 0..n−1, α = e^{j2π/n}; analysis q = Sₙᴴ u, synthesis u = Sₙ q.
/// <para>
/// <b>Role in the theory.</b> Sₙ is the Fourier transform of the channel group ℤₙ (cyclic phase shift): it maps the
/// phasor space onto the n one-dimensional characters of ℤₙ, so it diagonalizes every circulant (balanced) operator.
/// In the ladder of Table 4 it is the transform of the rung ℤₙ × U(1)_J. Bin k of q carries the balanced set sₖ
/// (§3.2: "this report uses q = Sₙᴴu with Sₙ in the draft's positive-exponent form").
/// </para>
/// <para>
/// <b>Correction of §3.1.</b> S₃u is Fortescue's <i>analysis</i> (S₃ = √3·A_F with A_F the Fortescue matrix), not a
/// synthesis. See <see cref="FortescueAnalysisMatrix"/> and <see cref="Operators.CirculantOperator"/> for the
/// correct sequence-domain circuit procedure (Prop. 3.1).
/// </para>
/// </summary>
public sealed class SequenceTransform
{
    /// <summary>Build Sₙ for n ≥ 2 phases.</summary>
    public SequenceTransform(int n)
    {
        if (n < 2) throw new ArgumentOutOfRangeException(nameof(n));
        Phases = n;
        var scale = 1 / Math.Sqrt(n);
        Matrix = Matrix<Complex>.Build.Dense(n, n, (i, k) => Complex.FromPolarCoordinates(scale, Angle(n, i * k)));
    }

    /// <summary>The number of phases n.</summary>
    public int Phases { get; }

    /// <summary>The unitary matrix Sₙ, (Sₙ)_{ik} = α^{ik}/√n.</summary>
    public Matrix<Complex> Matrix { get; }

    /// <summary>The balanced set sₖ (column k of Sₙ).</summary>
    public Vector<Complex> BalancedSet(int k) => Matrix.Column(LinearAlgebraKernels.Mod(k, Phases));

    /// <summary>Analysis: the sequence phasors q = Sₙᴴ u.</summary>
    public Vector<Complex> Analyze(Vector<Complex> u) => Matrix.ConjugateTransposeThisAndMultiply(u);

    /// <summary>Synthesis: u = Sₙ q = Σₖ qₖ sₖ.</summary>
    public Vector<Complex> Synthesize(Vector<Complex> q) => Matrix * q;

    /// <summary>
    /// The sequence component qₖ sₖ of u: the orthogonal projection of u onto the k-th isotypic piece of ℤₙ
    /// (Step 2 of the unified framework, §16).
    /// </summary>
    public Vector<Complex> Component(Vector<Complex> u, int k)
    {
        var s = BalancedSet(k);
        return LinearAlgebraKernels.HermitianInner(s, u) * s;
    }

    /// <summary>
    /// Fortescue's classical analysis matrix A_F, (A_F)_{ik} = α^{ik}/3 for n = 3 (generally α^{ik}/n), so that
    /// Sₙ = √n · A_F. Row k of A_F u is the classical k-th sequence component (§3.1, check C1).
    /// </summary>
    public Matrix<Complex> FortescueAnalysisMatrix() => Matrix / Math.Sqrt(Phases);

    /// <summary>
    /// The physical label of the balanced set sₖ under a phase order (§3.2). In sₖ = (α^{ik}) the phase of channel
    /// i = 1 relative to channel 0 is +2πk/n. In abc order the positive sequence has phase b <i>lagging</i>, i.e.
    /// angle −2π/n, so it is k = n − 1; k = 1 ((1, α, α²) for n = 3) is <i>negative</i> sequence. This fixes the
    /// mislabel of report v3.
    /// </summary>
    public static SequenceLabel Label(int n, int k, PhaseOrder order = PhaseOrder.Abc)
    {
        k = LinearAlgebraKernels.Mod(k, n);
        if (k == 0) return SequenceLabel.Zero;
        if (n % 2 == 0 && k == n / 2) return SequenceLabel.Alternating;

        var lagging = order == PhaseOrder.Abc;
        if (k == n - 1) return lagging ? SequenceLabel.Positive : SequenceLabel.Negative;
        if (k == 1) return lagging ? SequenceLabel.Negative : SequenceLabel.Positive;
        return SequenceLabel.Higher;
    }

    /// <summary>The bin index k that carries the physical positive sequence in the given phase order.</summary>
    public static int PositiveSequenceBin(int n, PhaseOrder order = PhaseOrder.Abc) => order == PhaseOrder.Abc ? n - 1 : 1;

    private static double Angle(int n, int ik) => 2 * Math.PI * (ik % n) / n;
}

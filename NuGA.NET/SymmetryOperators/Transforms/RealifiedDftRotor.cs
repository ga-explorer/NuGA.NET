using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;

namespace NuGA.NET.SymmetryOperators.Transforms;

/// <summary>Eigenvalue multiplicities of the unitary DFT F_N (McClellan–Parks [10]).</summary>
/// <param name="One">Multiplicity of 1: ⌊N/4⌋ + 1.</param>
/// <param name="MinusOne">Multiplicity of −1: ⌊(N+2)/4⌋.</param>
/// <param name="MinusJ">Multiplicity of −j: ⌊(N+1)/4⌋.</param>
/// <param name="J">Multiplicity of +j: ⌊(N−1)/4⌋.</param>
public sealed record DftEigenvalueMultiplicities(int One, int MinusOne, int MinusJ, int J)
{
    /// <summary>The McClellan–Parks prediction for size N.</summary>
    public static DftEigenvalueMultiplicities Predicted(int n) =>
        new(n / 4 + 1, (n + 2) / 4, (n + 1) / 4, (n - 1) / 4);
}

/// <summary>
/// Theorem 7 (realified DFT rotor; corrected in v5), §13. For every N ≥ 2 the realification Q_N of the unitary
/// N-point DFT lies in SO(2N), satisfies Q_N⁴ = I, and has rotation angles 0, π/2, π only, with eigenvalue
/// multiplicities ⌊N/4⌋+1, ⌊(N+2)/4⌋, ⌊(N+1)/4⌋, ⌊(N−1)/4⌋ for 1, −1, −j, j.
/// <para>
/// Since −1 is always an eigenvalue, the rotor's scalar part vanishes for every N (the direct-sum rotor
/// reconstruction of [4, 12] degenerates). The spin lift S_N satisfies S_N⁴ = (−1)^{mⱼ + m₋ⱼ}: it has period 8 when
/// N ≡ 0 or 3 (mod 4) and period 4 when N ≡ 1 or 2 (mod 4) (Corollary 11.2). v4 stated period 8 for every N; v5
/// corrects this. The vector action Q_N always has period 4.
/// </para>
/// <para>
/// The fractional path R(t) = exp(tB_N) interpolates between the phase frame (t = 0) and the sequence frame
/// (t = 1), realizing a discrete fractional Fourier transform. Since v5 the generator is the closed form
/// B_N = [[0, −K_N], [K_N, 0]] of Theorem 11, with K_N = (π/4)(I + R − 2H) built from the Hartley and reversal
/// matrices (<see cref="DftCartanStructure"/>), so no matrix logarithm or eigenvector is needed.
/// </para>
/// <para>
/// Theorem 9(e) uses the same fact: the cross-channel transform is a fixed rotor of order four that does not depend
/// on the input, so every operator of the class stays exactly linear.
/// </para>
/// </summary>
public sealed class RealifiedDftRotor
{
    private DftCartanStructure? _cartan;

    /// <summary>Build Q_N for N ≥ 2.</summary>
    public RealifiedDftRotor(int n)
    {
        if (n < 2) throw new ArgumentOutOfRangeException(nameof(n));
        Size = n;
        ComplexMatrix = UnitaryDft.Matrix(n);
        Matrix = LinearAlgebraKernels.Realify(ComplexMatrix);
    }

    /// <summary>N.</summary>
    public int Size { get; }

    /// <summary>The unitary DFT F_N, F_{mt} = e^{−j2πmt/N}/√N.</summary>
    public Matrix<Complex> ComplexMatrix { get; }

    /// <summary>Q_N = realification of F_N, an element of SO(2N).</summary>
    public Matrix<double> Matrix { get; }

    /// <summary>
    /// The multiplicities of the eigenvalues 1, −1, −j, j of F_N, computed numerically as N − rank(F − λI)
    /// (F is unitary, hence diagonalizable, so geometric = algebraic multiplicity).
    /// </summary>
    public DftEigenvalueMultiplicities EigenvalueMultiplicities()
    {
        int Mult(Complex lambda)
        {
            var shifted = ComplexMatrix - lambda * Matrix<Complex>.Build.DenseIdentity(Size);
            return Size - LinearAlgebraKernels.Rank(shifted, 1e-9);
        }

        return new DftEigenvalueMultiplicities(
            Mult(Complex.One), Mult(-Complex.One), Mult(-Complex.ImaginaryOne), Mult(Complex.ImaginaryOne));
    }

    /// <summary>The Cartan structure of F_N (Theorem 11): Hartley–reversal logarithm, real projectors, blades.</summary>
    public DftCartanStructure Cartan => _cartan ??= new DftCartanStructure(Size);

    /// <summary>
    /// The skew-symmetric generator B_N = [[0, −K_N], [K_N, 0]] with exp(B_N) = Q_N, in the closed form of
    /// Theorem 11(c). (Before v5 this was computed as a real-Schur logarithm of Q_N.)
    /// </summary>
    public Matrix<double> Generator => Cartan.Generator;

    /// <summary>
    /// The fractional path R(t) = exp(tB_N): R(0) = I (phase frame), R(1) = Q_N (sequence frame). Evaluated in closed
    /// form as the realification of Fᵗ = Σ e^{jtθ_λ} P_λ (Theorem 11(e)).
    /// </summary>
    public Matrix<double> FractionalPath(double t) => Cartan.RealFractionalPath(t);

    /// <summary>The period of the spin lift S_N in Spin(2N): 8 or 4 (Corollary 11.2, corrected in v5).</summary>
    public int SpinLiftPeriod => Cartan.SpinLiftPeriod;
}

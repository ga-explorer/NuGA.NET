using Complex = System.Numerics.Complex;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.Matrices.MatrixFunctions;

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
/// Theorem 7 (realified DFT rotor), §13. For every N ≥ 2 the realification Q_N of the unitary N-point DFT lies in
/// SO(2N), satisfies Q_N⁴ = I, and has rotation angles 0, π/2, π only, with eigenvalue multiplicities
/// ⌊N/4⌋+1, ⌊(N+2)/4⌋, ⌊(N+1)/4⌋, ⌊(N−1)/4⌋ for 1, −1, −j, j.
/// <para>
/// Since −1 is always an eigenvalue, the rotor's scalar part vanishes for every N (the direct-sum rotor
/// reconstruction of [4, 12] degenerates). The fractional path R(t) = exp(tB), B = log Q_N, interpolates between the
/// phase frame (t = 0) and the sequence frame (t = 1), realizing a discrete fractional Fourier transform.
/// </para>
/// <para>
/// Theorem 9(e) uses the same fact: the cross-channel transform is a fixed rotor of order four that does not depend
/// on the input, so every operator of the class stays exactly linear.
/// </para>
/// </summary>
public sealed class RealifiedDftRotor
{
    private Matrix<double>? _generator;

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

    /// <summary>
    /// A skew-symmetric generator B with exp(B) = Q_N (computed with the existing real-Schur logarithm
    /// <see cref="RealSchurMatrixFunctions.LogOfOrthogonal(Matrix{double}, double)"/>). The −1 eigenvalues of Q_N
    /// come in pairs (each eigenvalue of F_N appears together with its conjugate), so a real logarithm exists.
    /// </summary>
    public Matrix<double> Generator => _generator ??= Matrix.LogOfOrthogonal(1e-9);

    /// <summary>The fractional path R(t) = exp(tB): R(0) = I (phase frame), R(1) = Q_N (sequence frame).</summary>
    public Matrix<double> FractionalPath(double t) => (t * Generator).ExpOfSkewSymmetric();
}

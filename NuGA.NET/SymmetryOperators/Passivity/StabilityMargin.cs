using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Symmetry;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.SymmetryOperators.Passivity;

using ComplexMatrix = Matrix<Complex>;
using RealMatrix = Matrix<double>;

/// <summary>The stability of one mode.</summary>
/// <param name="Mode">The mode, or null for a test without a symmetry.</param>
/// <param name="Margin">
/// The size of the smallest complex perturbation of the block that moves an eigenvalue to the boundary of the stability region. Zero if the
/// block is not stable.
/// </param>
/// <param name="Frequency">The frequency at which it does, in radians for each unit of time or for each step.</param>
/// <param name="EigenvalueMargin">
/// The distance of the eigenvalues from the boundary, which is the margin of a normal block (Theorem 21). It is negative if the block
/// is not stable.
/// </param>
public sealed record ModeMargin(Mode? Mode, double Margin, double Frequency, double EigenvalueMargin);

/// <summary>The unbalance margin of any state matrix, computed for each mode of its symmetry.</summary>
/// <remarks>
/// x′ = (A + Δ)·x is stable for every perturbation with ‖Δ‖₂ &lt; <see cref="Margin"/>, balanced or not. A complex Δ of this size exists
/// that makes it unstable. For real perturbations the true margin can be larger. If A is normal, the result is the one of
/// <see cref="BalancedStability"/>. If not, the distance of the eigenvalues from the boundary is too large.
/// </remarks>
public sealed class StabilityMargin
{
    private readonly ComplexMatrix _matrix;
    private readonly bool _isDiscrete;

    /// <summary>The margin of a state matrix.</summary>
    /// <param name="matrix">The matrix A.</param>
    /// <param name="modes">The modes of a group that commutes with A, or null to treat the matrix as one block.</param>
    /// <param name="isDiscrete">True if x′ is the next state, false if it is the derivative.</param>
    /// <param name="tolerance">The largest relative deviation from the symmetry.</param>
    public StabilityMargin(RealMatrix matrix, ModeDecomposition? modes = null, bool isDiscrete = false, double tolerance = 1e-9)
    {
        if (modes is not null && modes.GetDefect(matrix) > tolerance) throw new ArgumentException("The matrix does not commute with the group.");

        (_matrix, _isDiscrete) = (matrix.ToComplex(), isDiscrete);
        Modes = modes is null ? [Test(null, _matrix)] : modes.Modes.Select(m => Test(m, m.GetBlock(matrix))).ToArray();
    }

    private ModeMargin Test(Mode? mode, ComplexMatrix a)
    {
        var (n, one) = (a.RowCount, ComplexMatrix.Build.DenseIdentity(a.RowCount));
        var poles = a.Evd().EigenValues.ToArray();
        double GetDistance(Complex p) => _isDiscrete ? 1 - p.Magnitude : -p.Real;
        var worst = poles.MinBy(GetDistance);
        var distance = GetDistance(worst);
        if (distance <= 0) return new(mode, 0, _isDiscrete ? worst.Phase : worst.Imaginary, distance);

        double GetSize(Complex z) => (z * one - a).Svd(false).S[^1].Real;

        var (margin, frequency) = _isDiscrete
            ? FrequencySearch.Minimize(GetSize, (level, start) => FrequencySearch.GetPencilValues(
                    Join(one, null, level * one, a.ConjugateTranspose()), Join(a, level * one, null, one), start),
                Enumerable.Range(0, 2 * n + 3).Select(i => 2 * Math.PI * i / (2 * n + 3)).Concat(poles.Select(p => p.Phase)))
            : FrequencySearch.MinimizeOnAxis(w => GetSize(new Complex(0, w)),
                level => Join(a, level * one, -level * one, -a.ConjugateTranspose()).Evd().EigenValues.Select(z => z.Imaginary),
                poles.Select(p => p.Imaginary).Append(0));

        return new(mode, margin, frequency, distance);

        ComplexMatrix Join(ComplexMatrix? p, ComplexMatrix? q, ComplexMatrix? r, ComplexMatrix? s)
        {
            var zero = ComplexMatrix.Build.Dense(n, n);

            return ComplexMatrix.Build.DenseOfMatrixArray(new[,] { { p ?? zero, q ?? zero }, { r ?? zero, s ?? zero } });
        }
    }

    /// <summary>The result for each mode.</summary>
    public IReadOnlyList<ModeMargin> Modes { get; }

    /// <summary>The mode with the smallest margin.</summary>
    public ModeMargin Worst => Modes.MinBy(m => m.Margin)!;

    /// <summary>The size of the smallest complex perturbation that makes the system unstable.</summary>
    public double Margin => Worst.Margin;

    /// <summary>The distance of the eigenvalues from the boundary.</summary>
    public double EigenvalueMargin => Modes.Min(m => m.EigenvalueMargin);

    /// <summary>True if the system without a perturbation is stable.</summary>
    public bool IsStable => Margin > 0;

    /// <summary>True if the perturbation is smaller than the margin.</summary>
    public bool Certifies(RealMatrix perturbation) => perturbation.L2Norm() < Margin;

    /// <summary>A complex matrix Δ with ‖Δ‖₂ = <see cref="Margin"/> for which A + Δ has an eigenvalue on the boundary.</summary>
    public ComplexMatrix GetSmallestPerturbation()
    {
        var (n, w) = (_matrix.RowCount, Worst.Frequency);
        var z = _isDiscrete ? Complex.FromPolarCoordinates(1, w) : new Complex(0, w);
        var svd = (z * ComplexMatrix.Build.DenseIdentity(n) - _matrix).Svd();

        return svd.S[n - 1] * svd.U.Column(n - 1).ToColumnMatrix() * svd.VT.Row(n - 1).ToRowMatrix();
    }
}

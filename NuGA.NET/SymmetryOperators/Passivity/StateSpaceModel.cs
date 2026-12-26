using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Symmetry;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.SymmetryOperators.Passivity;

using ComplexMatrix = Matrix<Complex>;
using RealMatrix = Matrix<double>;

/// <summary>The passivity of one mode.</summary>
/// <param name="Mode">The mode of the ports, or null for a test without a symmetry.</param>
/// <param name="Margin">
/// The smallest eigenvalue of the Hermitian part of the transfer block over all frequencies, or −∞ if a pole forbids passivity.
/// </param>
/// <param name="Frequency">Where the smallest value is: radians for each unit of time, or for each step of a discrete model.</param>
/// <param name="IsPassive">True if the mode never gives back more energy than it got.</param>
public sealed record ModePassivity(Mode? Mode, double Margin, double Frequency, bool IsPassive);

/// <summary>The result of <see cref="StateSpaceModel.GetPassivity"/>.</summary>
/// <param name="Modes">The result for each mode.</param>
public sealed record CausalPassivity(IReadOnlyList<ModePassivity> Modes)
{
    /// <summary>True if the device never gives back more energy than it got.</summary>
    public bool IsPassive => Modes.All(m => m.IsPassive);

    /// <summary>The mode with the smallest margin.</summary>
    public ModePassivity Worst => Modes.MinBy(m => m.Margin)!;

    /// <summary>The resistance that can be taken away from every port without losing passivity.</summary>
    public double Margin => Worst.Margin;
}

/// <summary>The system x′ = A·x + B·u, y = C·x + D·u. For a discrete model, x′ is the next state.</summary>
/// <remarks>
/// Theorem 19 tests the passivity of a transfer function on the frequency axis. A causal device also needs all poles inside the
/// stability region. This class tests both, without a frequency grid.
/// </remarks>
public sealed class StateSpaceModel
{
    /// <summary>A model from its matrices.</summary>
    public StateSpaceModel(RealMatrix a, RealMatrix b, RealMatrix c, RealMatrix d, bool isDiscrete = false)
    {
        var n = a.RowCount;
        if (a.ColumnCount != n || b.RowCount != n || c.ColumnCount != n || d.RowCount != c.RowCount || d.ColumnCount != b.ColumnCount)
            throw new ArgumentException("The matrices do not fit together.");

        (A, B, C, D, IsDiscrete) = (a, b, c, d, isDiscrete);
    }

    /// <summary>The matrix A.</summary>
    public RealMatrix A { get; }

    /// <summary>The matrix B.</summary>
    public RealMatrix B { get; }

    /// <summary>The matrix C.</summary>
    public RealMatrix C { get; }

    /// <summary>The matrix D.</summary>
    public RealMatrix D { get; }

    /// <summary>True if x′ is the next state, false if it is the derivative.</summary>
    public bool IsDiscrete { get; }

    /// <summary>The transfer matrix at a frequency, in radians for each unit of time or for each step.</summary>
    public ComplexMatrix GetResponse(double frequency) => double.IsInfinity(frequency)
        ? D.ToComplex()
        : TransferModel.Of(this).GetTransfer(IsDiscrete ? Complex.FromPolarCoordinates(1, frequency) : new Complex(0, frequency));

    private (StateSpaceModel Model, double Rate) Transform(double? rate = null)
    {
        if (IsDiscrete) return (this, 0);

        var (n, one) = (A.RowCount, RealMatrix.Build.DenseIdentity(A.RowCount));
        if (rate is null)
        {
            var speeds = A.Evd().EigenValues.Select(z => z.Magnitude).ToArray();
            speeds = speeds.Where(x => x > 1e-9 * speeds.Max()).ToArray();
            rate = speeds.Length > 0 ? Math.Exp(speeds.Average(Math.Log)) : 1;
            // An unstable pole can be equal to the rate.
            while ((rate.Value * one - A).ConditionNumber() is var c && !(c <= 1e8 * Math.Max(1, A.L2Norm() / rate.Value))) rate *= 1.1;
        }

        var (r, root) = (rate.Value, Math.Sqrt(2 * rate.Value));
        var inverse = (r * one - A).Inverse();

        return (new(inverse * (r * one + A), root * inverse * B, root * C * inverse, D + C * inverse * B, true), r);
    }

    /// <summary>The discrete model with s = rate·(z − 1)/(z + 1).</summary>
    /// <remarks>
    /// This bilinear transform keeps passivity, the margin and the storage function. For steps of the time T, the rate is 2/T.
    /// </remarks>
    public StateSpaceModel Discretize(double rate)
        => IsDiscrete ? throw new InvalidOperationException("The model is discrete already.") : Transform(rate).Model;

    /// <summary>Tests if the model is passive, with one small test for each mode of a symmetry of the ports.</summary>
    /// <remarks>
    /// The model is passive if and only if its transfer matrix is positive real. That includes lossless parts, whose poles are on the
    /// boundary of the stability region: these poles must be simple, and their residues must be positive semidefinite. They have no
    /// influence on the margin.
    /// </remarks>
    /// <param name="modes">The modes of a group that acts on the ports, or null. The transfer matrix must commute with the group.</param>
    /// <param name="tolerance">The tolerance, relative to the size of the transfer matrix.</param>
    public CausalPassivity GetPassivity(ModeDecomposition? modes = null, double tolerance = 1e-9)
    {
        if (D.RowCount != D.ColumnCount) throw new InvalidOperationException("A passive model needs as many outputs as inputs.");

        var (model, rate) = Transform();
        var transfer = TransferModel.Of(model);
        if (modes is not null)
            foreach (var z in new Complex[] { new(1.3, 0.4), new(-0.7, 1.1), new(0.2, -1.6) })
            {
                var h = transfer.GetTransfer(z);
                var size = h.Enumerate().Max(x => x.Magnitude);
                foreach (var part in new[] { h.Real(), h.Imaginary() })
                    if ((part - modes.GetOperator(modes.GetBlocks(part))).Enumerate().Any(x => Math.Abs(x) > 1e-8 * size))
                        throw new ArgumentException("The transfer matrix does not commute with the group.");
            }

        return new((modes?.Modes ?? [null!]).Select(mode =>
        {
            var u = mode?.Analysis[0];
            var (margin, angle, size) = (u is null ? transfer : transfer.Restrict(u / u.Row(0).L2Norm())).Reduce().GetMargin();
            var frequency = IsDiscrete ? angle : Math.Abs(angle) > Math.PI - 1e-12 ? double.PositiveInfinity : rate * Math.Tan(0.5 * angle);

            return new ModePassivity(mode, margin, frequency, margin >= -tolerance * size);
        }).ToArray());
    }

    /// <summary>
    /// The smallest matrix X for which ½·xᵀ·X·x is a storage function: it never grows by more than the supplied uᵀ·y.
    /// </summary>
    /// <remarks>The Riccati equation is the one of a Kalman filter for the transposed system.</remarks>
    /// <exception cref="InvalidOperationException">The model is not strictly passive and stable.</exception>
    public RealMatrix GetStorage()
    {
        var model = Transform().Model;
        var (f, b, c) = (model.A, model.B, model.C);
        if (!(GetPassivity(null, 0).Margin > 0) || f.Evd().EigenValues.Any(z => z.Magnitude >= 1 - TransferModel.Boundary))
            throw new InvalidOperationException("The model is not strictly passive and stable.");

        // X = Fᵀ·X·(1 + G·X)⁻¹·F + X₀, where each round doubles the number of steps.
        var (one, back) = (RealMatrix.Build.DenseIdentity(f.RowCount), (model.D + model.D.Transpose()).Inverse());
        f -= b * back * c;
        var (g, x) = (-(b * back * b.Transpose()), c.Transpose() * back * c);
        for (var i = 0; i < 60; i++)
        {
            var inverse = (one + g * x).Inverse();
            var left = inverse * f;
            var more = f.Transpose() * x * left;
            g += f * inverse * g * f.Transpose();
            (f, x, g) = (f * left, x + 0.5 * (more + more.Transpose()), 0.5 * (g + g.Transpose()));
            if (more.Enumerate().Max(Math.Abs) <= 1e-17 * x.Enumerate().Max(Math.Abs)) break;
        }

        return x;
    }
}

/// <summary>A discrete model with complex matrices, such as the block of a mode.</summary>
internal sealed record TransferModel(ComplexMatrix A, ComplexMatrix B, ComplexMatrix C, ComplexMatrix D)
{
    /// <summary>Poles that are closer to the unit circle than this belong to it.</summary>
    public const double Boundary = 1e-9;

    public static TransferModel Of(StateSpaceModel m) => new(m.A.ToComplex(), m.B.ToComplex(), m.C.ToComplex(), m.D.ToComplex());

    private static ComplexMatrix Identity(int n) => ComplexMatrix.Build.DenseIdentity(n);

    public ComplexMatrix GetTransfer(Complex z) => D + C * (z * Identity(A.RowCount) - A).Solve(B);

    /// <summary>The model of the coordinates U·u and U·y.</summary>
    public TransferModel Restrict(ComplexMatrix u) => new(A, B * u.ConjugateTranspose(), u * C, u * D * u.ConjugateTranspose());

    /// <summary>
    /// The model without the states that the input does not reach or the output does not show. If no state is left, it keeps one that
    /// has no influence.
    /// </summary>
    public TransferModel Reduce()
    {
        var none = new TransferModel(ComplexMatrix.Build.Dense(1, 1), ComplexMatrix.Build.Dense(1, D.ColumnCount), ComplexMatrix.Build.Dense(D.RowCount, 1), D);
        if (GetReachable(A, B) is not { } v) return none;

        var (a, b, c) = (v.ConjugateTranspose() * A * v, v.ConjugateTranspose() * B, C * v);

        return GetReachable(a.ConjugateTranspose(), c.ConjugateTranspose()) is { } w
            ? new(w.ConjugateTranspose() * a * w, w.ConjugateTranspose() * b, c * w, D)
            : none;
    }

    /// <summary>An orthonormal basis of the smallest subspace that contains the columns of B and that A maps to itself, or null.</summary>
    private static ComplexMatrix? GetReachable(ComplexMatrix a, ComplexMatrix b)
    {
        var (sizeA, sizeB) = (a.L2Norm(), b.L2Norm());
        if (sizeB == 0) return null;

        ComplexMatrix? basis = null;
        var next = b / sizeB;
        while (true)
        {
            for (var i = 0; i < 2 && basis is not null; i++) next -= basis * (basis.ConjugateTranspose() * next);
            var svd = next.Svd();
            var rank = svd.S.Count(s => s.Real > 1e-11);
            if (rank == 0) return basis;

            var u = svd.U.SubMatrix(0, a.RowCount, 0, rank);
            basis = basis is null ? u : basis.Append(u);
            if (basis.ColumnCount >= a.RowCount || sizeA == 0) return basis;

            next = a * u / sizeA;
        }
    }

    /// <summary>The margin, its angle and the size of the transfer matrix, for a model without hidden states.</summary>
    public (double Margin, double Angle, double Size) GetMargin()
    {
        var (a, b, c, d, n, m) = (A, B, C, D, A.RowCount, D.RowCount);
        var one = Identity(n);
        var poles = a.Evd().EigenValues.ToArray();
        var worst = poles.MaxBy(p => p.Magnitude);
        var size = Math.Max(d.L2Norm() + b.L2Norm() * c.L2Norm(), 1e-300);
        if (worst.Magnitude > 1 + Boundary) return (double.NegativeInfinity, worst.Phase, size);

        // A lossless part K·(z + λ)/(z − λ) with K = Kᴴ ≥ 0 has no influence on the Hermitian part.
        var edge = poles.Where(p => p.Magnitude >= 1 - Boundary).ToList();
        while (edge.Count > 0)
        {
            var near = edge.Where(p => (p - edge[0]).Magnitude < 1e-6).ToArray();
            edge.RemoveAll(near.Contains);
            var pole = near.Aggregate((p, q) => p + q);
            pole /= pole.Magnitude;
            var svd = (a - pole * one).Svd();
            var k = near.Length;
            var (right, left) = (svd.VT.SubMatrix(n - k, k, 0, n).ConjugateTranspose(), svd.U.SubMatrix(0, n, n - k, k));
            var link = left.ConjugateTranspose() * right;
            // A pole that is not simple has fewer eigenvectors.
            if (svd.S[n - k].Real > 1e-6 || link.Svd(false).S[^1].Real < 1e-7) return (double.NegativeInfinity, pole.Phase, size);

            var projection = right * link.Solve(left.ConjugateTranspose());
            var residue = 0.5 * Complex.Conjugate(pole) * (c * projection * b);
            if ((residue - residue.ConjugateTranspose()).Enumerate().Any(x => x.Magnitude > 1e-7 * size) || GetLowest(residue) < -1e-7 * size)
                return (double.NegativeInfinity, pole.Phase, size);

            (b, d, a) = (b - projection * b, d - residue, a - pole * projection);
        }

        var rest = new TransferModel(a, b, c, d);
        var e = ComplexMatrix.Build.Dense(2 * n + m, 2 * n + m);
        e.SetSubMatrix(0, 0, one);
        e.SetSubMatrix(n, n, a.ConjugateTranspose());
        e.SetSubMatrix(n, 2 * n, c.ConjugateTranspose());
        var count = 2 * n * m + 3;
        var angles = Enumerable.Range(0, count).Select(i => 2 * Math.PI * i / count)
            .Concat(a.Evd().EigenValues.Where(p => p != Complex.Zero).Select(p => p.Phase));
        var (margin, angle) = FrequencySearch.Minimize(z => GetLowest(rest.GetTransfer(z)), (level, start) =>
        {
            var f = ComplexMatrix.Build.Dense(2 * n + m, 2 * n + m);
            f.SetSubMatrix(0, 0, a);
            f.SetSubMatrix(0, 2 * n, b);
            f.SetSubMatrix(n, n, one);
            f.SetSubMatrix(2 * n, 0, -c);
            f.SetSubMatrix(2 * n, n, -b.ConjugateTranspose());
            f.SetSubMatrix(2 * n, 2 * n, 2 * level * Identity(m) - d - d.ConjugateTranspose());

            return FrequencySearch.GetPencilValues(e, f, start);
        }, angles);

        return (margin, angle, size);
    }

    /// <summary>The smallest eigenvalue of the Hermitian part.</summary>
    private static double GetLowest(ComplexMatrix h) => (0.5 * (h + h.ConjugateTranspose())).Evd(Symmetricity.Hermitian).EigenValues.Min(x => x.Real);
}

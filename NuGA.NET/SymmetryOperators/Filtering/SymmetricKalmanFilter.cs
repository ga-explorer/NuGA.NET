using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.SymmetryOperators.Symmetry;
using static NuGA.NET.QuadraticSpaces.Filtering.FilterMatrices;

namespace NuGA.NET.SymmetryOperators.Filtering;

using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;
using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>Subspaces and covariances with a symmetry.</summary>
public static class SymmetricFiltering
{
    /// <summary>The mean of g·P·gᵀ over a group, the nearest covariance that has the symmetry.</summary>
    public static Covariance Average(Covariance covariance, ISymmetryGroup group) => Covariance.FromMatrix(group.Average(covariance.Matrix));

    /// <summary>A noise with a symmetry that a filter estimates. All covariances that commute with the group are possible.</summary>
    /// <param name="start">The first guess, a positive definite matrix that commutes with the group.</param>
    /// <param name="group">The group.</param>
    /// <param name="confidence">The number of samples that the guess is worth.</param>
    /// <param name="memory">The number of measurements after which old ones are forgotten, or null if the noise is constant.</param>
    public static NoiseEstimate CreateNoiseEstimate(RealMatrix start, ISymmetryGroup group, double confidence = 1, double? memory = null)
    {
        if ((group.Average(start) - start).Enumerate().Any(x => !(Math.Abs(x) <= 1e-9 * start.L2Norm())))
            throw new ArgumentException("The start does not have the symmetry of the group.");

        var full = NoiseEstimate.CreateFullBasis(start.RowCount);
        var averages = full.Select(group.Average).ToArray();
        var projection = DenseMatrix.Create(full.Length, full.Length, (i, j) => averages[i].PointwiseMultiply(full[j]).Enumerate().Sum());
        var evd = (0.5 * (projection + projection.Transpose())).Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Symmetric);
        var basis = Enumerable.Range(0, full.Length).Where(k => evd.EigenValues[k].Real > 0.5)
            .Select(k => full.Select((b, i) => evd.EigenVectors[i, k] * b).Aggregate((a, b) => a + b)).ToArray();

        return new NoiseEstimate(start, basis, confidence, memory);
    }

    internal static void CheckKnown(Covariance? noise)
    {
        if (noise?.Sources.Count > 0) throw new ArgumentException("This filter needs known noises. LinearKalmanFilter can estimate them.");
    }

    /// <summary>
    /// Orthonormal bases of subspaces that every matrix commuting with the group maps to themselves. Together they span the space,
    /// and they are as small as possible.
    /// </summary>
    public static IReadOnlyList<RealMatrix> GetInvariantSubspaces(ISymmetryGroup group)
        => new ModeDecomposition(group).Modes.SelectMany(m => m.RealBases).ToArray();

    /// <summary>
    /// The result of <see cref="FilterStep.GetSteadyState"/> for a system with a symmetry, with one small problem for each mode.
    /// </summary>
    /// <param name="modes">The modes of the symmetry of the state.</param>
    /// <param name="matrix">The matrix F.</param>
    /// <param name="noise">The covariance of w.</param>
    /// <param name="measurementMatrix">The matrix H.</param>
    /// <param name="measurementNoise">The covariance of v. It must not have exact directions.</param>
    /// <param name="tolerance">The relative size of an error of the symmetry that is allowed.</param>
    /// <exception cref="ArgumentException">The matrices do not have the symmetry.</exception>
    public static SymmetricSteadyState GetSteadyState(
        ModeDecomposition modes, RealMatrix matrix, Covariance noise, RealMatrix measurementMatrix, Covariance measurementNoise,
        double tolerance = 1e-9)
    {
        var system = new ModeFilterBank(modes, tolerance);
        system.SetStep(matrix, noise);
        system.SetMeasurement(measurementMatrix, measurementNoise);
        var parts = system.Filters.Select(f => f.GetSteadyState()).ToArray();
        var gain = parts.Select(p => p.Gain).Aggregate((a, b) => a + b);

        return new SymmetricSteadyState(ModeFilterBank.Join(parts.Select(p => p.Prediction)), ModeFilterBank.Join(parts.Select(p => p.Estimate)), gain,
            matrix * (Identity(matrix.RowCount) - gain * measurementMatrix), parts.All(p => p.State.IsStable), parts.Select(p => p.State).ToArray());
    }
}

/// <summary>The steady state of the filter of one mode. The matrices are the ones of <see cref="Mode.GetBlock(RealMatrix)"/>.</summary>
/// <param name="Mode">The mode.</param>
/// <param name="Prediction">The covariance before a measurement, or null if some direction stays unknown.</param>
/// <param name="Estimate">The covariance after a measurement, or null if some direction stays unknown.</param>
/// <param name="ClosedLoop">The block of F·(1 − K·H).</param>
/// <param name="IsStable">True if the filter of this mode forgets its start.</param>
public sealed record ModeSteadyState(Mode Mode, ComplexMatrix? Prediction, ComplexMatrix? Estimate, ComplexMatrix ClosedLoop, bool IsStable);

/// <summary>The steady state of a filter with a symmetry. The covariances, K·H and the closed loop belong to the operator class.</summary>
/// <param name="Prediction">The covariance before a measurement.</param>
/// <param name="Estimate">The covariance after a measurement.</param>
/// <param name="Gain">The matrix K with x̂ + K·(z − H·x̂) as the estimate.</param>
/// <param name="ClosedLoop">The matrix F·(1 − K·H) of the prediction error.</param>
/// <param name="IsStable">True if the filter forgets its start.</param>
/// <param name="Modes">The part of each mode.</param>
public sealed record SymmetricSteadyState(
    Covariance Prediction, Covariance Estimate, RealMatrix Gain, RealMatrix ClosedLoop, bool IsStable, IReadOnlyList<ModeSteadyState> Modes);

/// <summary>The filters of all modes, with the matrices of the system in their coordinates.</summary>
internal sealed class ModeFilterBank(ModeDecomposition modes, double tolerance)
{
    private RealMatrix? _rest;
    private double _volume;

    public ModeDecomposition Modes { get; } = modes;

    public ModeFilter[] Filters { get; } = modes.Modes.Select(ModeFilter.Create).ToArray();

    public void Start(RealVector mean, Covariance covariance, bool keepsHistory)
    {
        foreach (var f in Filters) f.Start(mean, covariance, keepsHistory);
        Check(covariance, Join(Filters.Select(f => f.GetCovariance())), "start");
    }

    public void SetStep(RealMatrix matrix, Covariance noise)
    {
        var n = Modes.Group.Dimension;
        if (matrix.RowCount != n || matrix.ColumnCount != n || noise.Dimension != n)
            throw new ArgumentException("The matrices need the dimension of the state.");

        var blocks = GetBlocks(matrix, "The matrix F");
        Check(noise, Join(Filters.Select((f, i) => f.SetStep(blocks[i], noise))), "noise");
    }

    public void SetMeasurement(RealMatrix matrix, Covariance noise)
    {
        if (matrix.ColumnCount != Modes.Group.Dimension || noise.Dimension != matrix.RowCount)
            throw new ArgumentException("The sizes of the measurement, its matrix and its noise do not agree.");

        // Independent numbers with variance 1. The parts that belong to different repetitions are orthogonal.
        var w = noise.GetWhitening();
        var (white, m) = (w * matrix, matrix.RowCount);
        GetBlocks(white.TransposeThisAndMultiply(white), "Hᵀ·R⁻¹·H");
        var limit = 1e-10 * white.SafeSvd().S.Max();
        var used = Beside([.. Filters.Select(f => f.SetMeasurement(white, w, limit))]);
        var count = used.ColumnCount;
        _rest = count == m ? null : count == 0 ? w : used.SafeSvd().U.SubMatrix(0, m, count, m - count).TransposeThisAndMultiply(w);
        _volume = w.SafeSvd().S.Sum(Math.Log);
    }

    /// <summary>The independent numbers of the innovation and the logarithm of their density.</summary>
    public (List<double> Numbers, double LogLikelihood) Update(RealVector measured)
    {
        var numbers = new List<double>();
        var likelihood = _volume + Filters.Sum(f => f.Update(measured, numbers));
        if (_rest is null) return (numbers, likelihood);

        // The part of the measurement that says nothing about the state.
        var y = _rest * measured;
        numbers.AddRange(y);

        return (numbers, likelihood - 0.5 * (y.DotProduct(y) + y.Count * Math.Log(2 * Math.PI)));
    }

    public static Covariance Join(IEnumerable<Covariance> parts)
    {
        var list = parts.ToArray();

        return new Covariance(Beside([.. list.Select(p => p.Root)]), Beside([.. list.Select(p => p.Unknown)]));
    }

    private void Check(Covariance p, Covariance symmetric, string name)
    {
        var full = Square(p.Root);
        if ((full - Square(symmetric.Root)).Enumerate().Max(Math.Abs) > tolerance * full.Enumerate().Max(Math.Abs)
            || symmetric.Unknown.ColumnCount != p.Unknown.ColumnCount)
            throw new ArgumentException($"The covariance of the {name} does not have the symmetry. See {nameof(SymmetricFiltering)}.{nameof(SymmetricFiltering.Average)}.");

        static RealMatrix Square(RealMatrix a) => a.ColumnCount == 0 ? new DenseMatrix(a.RowCount, a.RowCount) : a.TransposeAndMultiply(a);
    }

    private IReadOnlyList<ComplexMatrix> GetBlocks(RealMatrix matrix, string name)
    {
        var blocks = Modes.GetBlocks(matrix);
        if ((matrix - Modes.GetOperator(blocks)).Enumerate().Max(Math.Abs) > tolerance * matrix.Enumerate().Max(Math.Abs))
            throw new ArgumentException($"{name} does not commute with the group.");

        return blocks;
    }
}

/// <summary>
/// The filter of <see cref="LinearKalmanFilter"/> for a system with a symmetry, as one small filter for each mode.
/// </summary>
/// <remarks>
/// The group acts on the state by orthogonal matrices. The start, F and the process noise must commute with it, and so must
/// Hᵀ·R⁻¹·H for each measurement. An exception is thrown if they do not. The result is the one of the full filter. The matrices are
/// checked and split once. As long as the next step has the same matrices, only the small filters have to work. A mode that the space
/// contains several times in the same way has several estimates, but only one covariance and gain.
/// </remarks>
public sealed class SymmetricKalmanFilter
{
    private readonly ModeFilterBank _bank;
    private (RealMatrix F, Covariance? Noise, RealMatrix? NoiseMatrix)? _step;
    private (RealMatrix H, Covariance Noise)? _measurement;

    /// <summary>A filter with a first estimate.</summary>
    /// <param name="group">The symmetry of the state.</param>
    /// <param name="mean">The estimate.</param>
    /// <param name="covariance">Its covariance.</param>
    /// <param name="keepsHistory">False if the smoother is not needed.</param>
    /// <param name="tolerance">The relative size of an error of the symmetry that is allowed.</param>
    public SymmetricKalmanFilter(ISymmetryGroup group, RealVector mean, Covariance covariance, bool keepsHistory = true, double tolerance = 1e-9)
        : this(new ModeDecomposition(group), mean, covariance, keepsHistory, tolerance)
    {
    }

    /// <inheritdoc cref="SymmetricKalmanFilter(ISymmetryGroup, RealVector, Covariance, bool, double)" />
    /// <param name="modes">The modes of the symmetry of the state.</param>
    /// <param name="mean">The estimate.</param>
    /// <param name="covariance">Its covariance.</param>
    /// <param name="keepsHistory">False if the smoother is not needed.</param>
    /// <param name="tolerance">The relative size of an error of the symmetry that is allowed.</param>
    public SymmetricKalmanFilter(ModeDecomposition modes, RealVector mean, Covariance covariance, bool keepsHistory = true, double tolerance = 1e-9)
    {
        if (mean.Count != modes.Group.Dimension || covariance.Dimension != mean.Count)
            throw new ArgumentException("The state needs the dimension of the space of the group.");

        _bank = new ModeFilterBank(modes, tolerance);
        _bank.Start(mean, covariance, keepsHistory);
        Bases = modes.Modes.SelectMany(m => m.RealBases).ToArray();
    }

    /// <summary>The symmetry of the state.</summary>
    public ISymmetryGroup Group => Modes.Group;

    /// <summary>The modes of the symmetry.</summary>
    public ModeDecomposition Modes => _bank.Modes;

    /// <summary>The basis of the state of each filter in <see cref="Filters"/>.</summary>
    public IReadOnlyList<RealMatrix> Bases { get; }

    /// <summary>
    /// Copies of the small filters in real coordinates, one for each repetition of each mode. They have no history.
    /// </summary>
    public IReadOnlyList<LinearKalmanFilter> Filters => _bank.Filters.SelectMany(f => f.GetFilters()).ToArray();

    /// <summary>The covariance of the coordinates of each mode.</summary>
    /// <exception cref="InvalidOperationException">A direction is unknown.</exception>
    public IReadOnlyList<ComplexMatrix> GetModeCovariances() => _bank.Filters.Select(f => f.GetBlock()).ToArray();

    /// <summary>The estimate of the state.</summary>
    public RealVector Mean => _bank.Filters.Select(f => f.GetMean()).Aggregate((a, b) => a + b);

    /// <summary>The covariance of the estimate.</summary>
    public Covariance Covariance => ModeFilterBank.Join(_bank.Filters.Select(f => f.GetCovariance()));

    /// <summary>The sum of the logarithms of the densities of all measurements.</summary>
    public double LogLikelihood { get; private set; }

    /// <summary>Checks and splits the matrices of a system before they are used.</summary>
    internal void Prepare(RealMatrix matrix, Covariance noise, RealMatrix measurementMatrix, Covariance measurementNoise)
    {
        _bank.SetStep(matrix, noise);
        _step = (matrix.Clone(), noise, null);
        _bank.SetMeasurement(measurementMatrix, measurementNoise);
        _measurement = (measurementMatrix.Clone(), measurementNoise);
    }

    internal void AddLogLikelihood(double value) => LogLikelihood += value;

    /// <summary>One step in time, x′ = F·x + c + w.</summary>
    /// <param name="matrix">The matrix F.</param>
    /// <param name="noise">The covariance of w, or null for zero.</param>
    /// <param name="offset">The vector c, or null for zero.</param>
    /// <param name="noiseMatrix">A matrix G, if the noise is G·w.</param>
    public void Predict(RealMatrix matrix, Covariance? noise = null, RealVector? offset = null, RealMatrix? noiseMatrix = null)
    {
        SymmetricFiltering.CheckKnown(noise);
        if (_step is not { } step || !IsSame(step.F, matrix) || !IsSame(step.Noise, noise) || !IsSame(step.NoiseMatrix, noiseMatrix))
        {
            _step = null;
            var q = noise ?? Covariance.Zero(noiseMatrix?.ColumnCount ?? Group.Dimension);
            _bank.SetStep(matrix, noiseMatrix is null ? q : q.Map(noiseMatrix));
            _step = (matrix.Clone(), noise, noiseMatrix?.Clone());
        }

        var c = offset ?? new DenseVector(Group.Dimension);
        foreach (var f in _bank.Filters) f.Predict(c);
    }

    private static bool IsSame(RealMatrix? a, RealMatrix? b) => ReferenceEquals(a, b) || a is not null && b is not null && a.Equals(b);

    private static bool IsSame(Covariance? a, Covariance? b)
        => ReferenceEquals(a, b) || a is not null && b is not null && IsEqual(a.Root, b.Root) && IsEqual(a.Unknown, b.Unknown);

    private static bool IsEqual(RealMatrix a, RealMatrix b) => a.ColumnCount == b.ColumnCount && (a.ColumnCount == 0 || a.Equals(b));

    /// <summary>The measurement z = H·x + c + v. The noise must not have exact directions, and no value can be missing.</summary>
    /// <param name="measured">The values z.</param>
    /// <param name="matrix">The matrix H.</param>
    /// <param name="noise">The covariance of v.</param>
    /// <param name="offset">The vector c, or null for zero.</param>
    /// <param name="gate">The probability of the outlier test, such as 0.999, or null for no test.</param>
    public UpdateResult Update(RealVector measured, RealMatrix matrix, Covariance noise, RealVector? offset = null, double? gate = null)
    {
        SymmetricFiltering.CheckKnown(noise);
        if (measured.Any(double.IsNaN)) throw new ArgumentException("A missing value breaks the symmetry.");
        if (matrix.RowCount != measured.Count) throw new ArgumentException("The sizes of the measurement, its matrix and its noise do not agree.");

        var z = offset is null ? measured : measured - offset;
        if (_measurement is not { } last || !IsSame(last.H, matrix) || !IsSame(last.Noise, noise))
        {
            _measurement = null;
            _bank.SetMeasurement(matrix, noise);
            _measurement = (matrix.Clone(), noise);
        }

        var innovation = z - matrix * Mean;
        var (numbers, likelihood) = _bank.Update(z);
        var result = new UpdateResult(innovation, DenseVector.OfEnumerable(numbers), likelihood);
        if (result.IsOutlier(gate))
        {
            foreach (var f in _bank.Filters) f.Undo();

            return result with { IsAccepted = false };
        }

        LogLikelihood += likelihood;

        return result;
    }

    /// <summary>The estimates at the start and after each step in time, given all measurements up to now.</summary>
    public IReadOnlyList<LinearEstimate> Smooth()
    {
        var parts = _bank.Filters.Select(f => f.Smooth()).ToArray();

        return Enumerable.Range(0, parts[0].Count)
            .Select(k => new LinearEstimate(parts.Select(p => p[k].Mean).Aggregate((a, b) => a + b), ModeFilterBank.Join(parts.Select(p => p[k].Covariance))))
            .ToArray();
    }
}

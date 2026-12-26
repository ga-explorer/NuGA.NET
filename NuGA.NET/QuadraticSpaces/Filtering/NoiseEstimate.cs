using MathNet.Numerics.LinearAlgebra.Double;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>What can change in a <see cref="NoiseEstimate"/>.</summary>
public enum NoiseStructure
{
    /// <summary>The whole matrix.</summary>
    Full,

    /// <summary>The variance of each coordinate. The start is a diagonal matrix.</summary>
    Diagonal,

    /// <summary>One factor for the whole matrix.</summary>
    Scale
}

/// <summary>A noise covariance that a filter estimates. It takes the place of the covariance in the methods of the filters.</summary>
/// <remarks>
/// The errors of n similar objects in one measurement, such as n markers, can share one estimate for a single object. For a noise with a
/// symmetry, see <see cref="SymmetryOperators.Filtering.SymmetricFiltering.CreateNoiseEstimate"/>.
/// </remarks>
public sealed class NoiseEstimate
{
    /// <summary>An estimate that begins with a first guess.</summary>
    /// <param name="start">The guess, a positive definite matrix.</param>
    /// <param name="structure">What can change.</param>
    /// <param name="confidence">The number of samples that the guess is worth.</param>
    /// <param name="memory">
    /// The number of measurements after which old ones are forgotten, for noise that changes slowly. If it is null, the noise is constant
    /// and all measurements count.
    /// </param>
    public NoiseEstimate(RealMatrix start, NoiseStructure structure = NoiseStructure.Full, double confidence = 1, double? memory = null)
        : this(start, CreateBasis(structure, start), confidence, memory)
    {
    }

    /// <summary>The estimate of one variance.</summary>
    /// <inheritdoc cref="NoiseEstimate(RealMatrix, NoiseStructure, double, double?)"/>
    public NoiseEstimate(double start, double confidence = 1, double? memory = null)
        : this(DenseMatrix.Create(1, 1, start), NoiseStructure.Full, confidence, memory)
    {
    }

    internal NoiseEstimate(RealMatrix start, RealMatrix[] basis, double confidence, double? memory)
    {
        if (!(confidence > 0)) throw new ArgumentOutOfRangeException(nameof(confidence), "The confidence must be positive.");
        if (memory is { } m && !(m >= 2)) throw new ArgumentOutOfRangeException(nameof(memory), "The memory must have at least two measurements.");

        (Root, Basis, Memory) = (GetRoot(start), basis, memory);
        Information = 0.5 * confidence * DenseMatrix.CreateIdentity(basis.Length);
    }

    /// <summary>The symmetric root keeps every structure.</summary>
    private static RealMatrix GetRoot(RealMatrix matrix)
    {
        var n = matrix.RowCount;
        if (n == 0 || matrix.ColumnCount != n || !matrix.Enumerate().All(double.IsFinite)) throw Invalid();

        var evd = (0.5 * (matrix + matrix.Transpose())).Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Symmetric);
        var values = evd.EigenValues.Select(x => x.Real).ToArray();
        if (!(values.Min() > 1e-14 * values.Max())) throw Invalid();

        return DenseMatrix.Create(n, n, (i, j) => evd.EigenVectors[i, j] * Math.Sqrt(values[j])).TransposeAndMultiply(evd.EigenVectors);

        static ArgumentException Invalid() => new("The noise must have a positive definite covariance.");
    }

    /// <summary>
    /// An orthonormal basis of the symmetric matrices X with which the covariance C·(1 + X)·C keeps its structure.
    /// </summary>
    private static RealMatrix[] CreateBasis(NoiseStructure structure, RealMatrix start)
    {
        var n = start.RowCount;
        if (structure == NoiseStructure.Scale) return [DenseMatrix.CreateDiagonal(n, n, 1 / Math.Sqrt(n))];
        if (structure == NoiseStructure.Full) return CreateFullBasis(n);
        if (start.EnumerateIndexed().Any(x => x.Item1 != x.Item2 && x.Item3 != 0))
            throw new ArgumentException("The start of a diagonal noise must be a diagonal matrix.");

        return Enumerable.Range(0, n).Select(i => (RealMatrix)new DenseMatrix(n, n) { [i, i] = 1 }).ToArray();
    }

    internal static RealMatrix[] CreateFullBasis(int n) => Enumerable.Range(0, n).SelectMany(i => Enumerable.Range(0, i + 1).Select(j =>
    {
        var m = new DenseMatrix(n, n);
        m[i, j] = m[j, i] = i == j ? 1 : Math.Sqrt(0.5);

        return (RealMatrix)m;
    })).ToArray();

    /// <summary>The number of measurements after which old ones are forgotten, or null.</summary>
    public double? Memory { get; }

    /// <summary>True to use the present value without changing it.</summary>
    public bool IsFixed { get; set; }

    /// <summary>Fisher's information about the relative changes of the covariance, in the coordinates of the structure.</summary>
    public RealMatrix Information { get; internal set; }

    /// <summary>The number of coordinates of the noise.</summary>
    public int Dimension => Root.RowCount;

    /// <summary>The number of independent changes that the structure allows.</summary>
    public int ParameterCount => Basis.Length;

    /// <summary>The present estimate.</summary>
    public RealMatrix Matrix => Root.TransposeAndMultiply(Root);

    /// <summary>The standard deviation of the error of each variance on the diagonal of <see cref="Matrix"/>.</summary>
    public double[] VarianceDeviations
    {
        get
        {
            var directions = GetDirections();
            var inverse = Information.Inverse();

            return Enumerable.Range(0, Dimension).Select(i =>
            {
                var row = DenseVector.Create(ParameterCount, a => directions[a][i, i]);

                return Math.Sqrt(Math.Max(row.DotProduct(inverse * row), 0));
            }).ToArray();
        }
    }

    /// <summary>
    /// The covariance of G·w for a noise w with this covariance, for example the noise of an acceleration that changes a velocity and a
    /// position. The filters read the present value of this estimate when they use it.
    /// </summary>
    public Covariance Through(RealMatrix matrix) => ToCovariance().Map(matrix);

    /// <summary>The covariance of a noise. The filters read the present value of the estimate when they use it.</summary>
    public Covariance ToCovariance() => Covariance.OfEstimate(this);

    /// <inheritdoc cref="ToCovariance"/>
    public static implicit operator Covariance(NoiseEstimate estimate) => estimate.ToCovariance();

    internal RealMatrix Root { get; set; }

    internal RealMatrix[] Basis { get; }

    /// <summary>The changes of the covariance for the coordinates of the structure.</summary>
    internal RealMatrix[] GetDirections() => Basis.Select(b => Root * b * Root).ToArray();

    internal RealMatrix Combine(RealVector step) => step.Zip(Basis, (s, b) => s * b).Aggregate((a, b) => a + b);

    /// <summary>
    /// Changes the covariance to C·(1 + X)·C, and returns the matrix of the new directions in terms of the old ones.
    /// </summary>
    internal RealMatrix Move(RealVector step)
    {
        var old = Root;
        Root = GetRoot(old * (DenseMatrix.CreateIdentity(Dimension) + Combine(step)) * old);
        var turn = old.Solve(Root);
        var turned = Basis.Select(b => turn * b.TransposeAndMultiply(turn)).ToArray();

        return DenseMatrix.Create(Basis.Length, Basis.Length, (a, b) => turned[a].PointwiseMultiply(Basis[b]).Enumerate().Sum());
    }

    /// <inheritdoc />
    public override string ToString() => $"NoiseEstimate(deviations = [{string.Join(", ", Matrix.Diagonal().Select(x => Math.Sqrt(x).ToString("g4")))}])";
}

/// <summary>A part M·Σ·Mᵀ of a covariance with an estimated noise Σ.</summary>
internal readonly record struct NoiseSource(NoiseEstimate Estimate, RealMatrix Matrix);

/// <summary>A filter that knows the likelihood of its measurements and its derivatives by the estimated noises.</summary>
public interface ILikelihoodFilter
{
    /// <summary>The sum of the logarithms of the densities of all measurements.</summary>
    double LogLikelihood { get; }

    /// <summary>What the measurements say about the noises that are a <see cref="NoiseEstimate"/>, or null if there are none.</summary>
    NoiseLearner? NoiseLearner { get; }
}

/// <summary>The derivatives of a filter by the noise estimates that it uses, and what they say about the noise.</summary>
public sealed class NoiseLearner
{
    /// <summary>
    /// The step after k measurements is this number divided by k times the one of a single measurement. With 1, a bad start would have an
    /// influence for a very long time. With 2, the final standard deviation is 15 % larger than the smallest possible one.
    /// </summary>
    private const double Gain = 2;

    private readonly List<NoiseEstimate> _estimates = [];
    private RealVector[] _means = [];
    private RealMatrix[] _covariances = [];
    private RealMatrix? _information;
    private RealVector? _score;
    private RealMatrix? _fisher;
    private int _dimension;

    internal NoiseLearner(int dimension) => _dimension = dimension;

    /// <summary>The noises in the order of their first use.</summary>
    public IReadOnlyList<NoiseEstimate> Estimates => _estimates;

    /// <summary>The number of measurements that changed the estimates.</summary>
    public int Count { get; private set; }

    /// <summary>
    /// The derivative of the logarithm of the likelihood by the relative changes of a noise, if the noise is fixed.
    /// </summary>
    public RealVector GetScore(NoiseEstimate estimate) => _score!.SubVector(GetStart(estimate), estimate.ParameterCount);

    /// <summary>The information of the measurements about two noises, if both are fixed.</summary>
    public RealMatrix GetInformation(NoiseEstimate first, NoiseEstimate second)
        => _fisher!.SubMatrix(GetStart(first), first.ParameterCount, GetStart(second), second.ParameterCount);

    private int GetStart(NoiseEstimate estimate)
    {
        var start = 0;
        foreach (var e in _estimates)
        {
            if (ReferenceEquals(e, estimate)) return start;

            start += e.ParameterCount;
        }

        throw new ArgumentException("The filter does not use this estimate.");
    }

    /// <summary>The present learner, or a new one when the first noise appears that a filter has to estimate.</summary>
    internal static NoiseLearner? For(NoiseLearner? learner, Covariance noise, int dimension)
        => learner ?? (noise.Sources.Count > 0 ? new NoiseLearner(dimension) : null);

    /// <summary>The derivatives of a noise covariance by all parameters.</summary>
    private RealMatrix[] GetChanges(Covariance noise)
    {
        foreach (var (e, _) in noise.Sources)
        {
            if (_estimates.Any(x => ReferenceEquals(x, e))) continue;

            _estimates.Add(e);
            var k = e.ParameterCount;
            _means = [.. _means, .. Enumerable.Range(0, k).Select(_ => new DenseVector(_dimension))];
            _covariances = [.. _covariances, .. Enumerable.Range(0, k).Select(_ => new DenseMatrix(_dimension, _dimension))];
            _score = _score is null ? new DenseVector(k) : DenseVector.OfEnumerable(_score.Concat(new double[k]));
            _information = _information?.DiagonalStack(e.Information) ?? e.Information;
            _fisher = _fisher?.DiagonalStack(new DenseMatrix(k, k)) ?? new DenseMatrix(k, k);
        }

        var n = noise.Dimension;
        var result = new RealMatrix[_means.Length];
        foreach (var (e, m) in noise.Sources)
        {
            var (start, directions) = (GetStart(e), e.GetDirections());
            for (var a = 0; a < directions.Length; a++)
            {
                var change = m * directions[a].TransposeAndMultiply(m);
                result[start + a] = result[start + a] is { } other ? other + change : change;
            }
        }

        for (var a = 0; a < result.Length; a++) result[a] ??= new DenseMatrix(n, n);

        return result;
    }

    // ------------------------------------------------------------------------------------------------- steps of the filter

    /// <summary>The state gets other coordinates, and its dependence on the noise is forgotten.</summary>
    internal void Restart(int dimension)
    {
        _dimension = dimension;
        for (var a = 0; a < _means.Length; a++) (_means[a], _covariances[a]) = (new DenseVector(dimension), new DenseMatrix(dimension, dimension));
    }

    /// <summary>A linear change of the coordinates of the state.</summary>
    internal void Map(RealMatrix matrix)
    {
        _dimension = matrix.RowCount;
        for (var a = 0; a < _means.Length; a++)
            (_means[a], _covariances[a]) = (matrix * _means[a], matrix * _covariances[a].TransposeAndMultiply(matrix));
    }

    internal void Predict(RealMatrix matrix, Covariance noise)
    {
        var added = GetChanges(noise);
        Map(matrix);
        for (var a = 0; a < added.Length; a++) _covariances[a] += added[a];
    }

    /// <summary>A measurement.</summary>
    /// <param name="conditioning">What the filter did with it.</param>
    /// <param name="h">The derivative H.</param>
    /// <param name="noise">The noise that was used.</param>
    /// <param name="innovation">The innovation.</param>
    /// <param name="solution">The solution of a robust update, or null.</param>
    internal void Update(Conditioning conditioning, RealMatrix h, Covariance noise, RealVector innovation, RobustSolution? solution)
    {
        var added = GetChanges(noise);
        var (count, m) = (added.Length, h.RowCount);
        if (count == 0 || m == 0) return;

        var k = conditioning.GetGain();
        var rest = DenseMatrix.CreateIdentity(_dimension) - k * h;
        var (score, fisher) = (new DenseVector(count), new DenseMatrix(count, count));
        if (conditioning.Rank == 0)
        {
            for (var a = 0; a < count; a++)
            {
                _means[a] -= k * (h * _means[a]);
                _covariances[a] = rest * _covariances[a].TransposeAndMultiply(rest) + k * added[a].TransposeAndMultiply(k);
            }

            return;
        }

        var w = conditioning.GetWhiteningMatrix();
        var y = w * innovation;
        RealMatrix? ofNoise = null;
        if (solution is not null)
        {
            // Correct errors with weights below 1 would look too small.
            var part = new DenseVector(m);
            foreach (var r in solution.Units.Rows)
                foreach (var i in r) part[i] = solution.Loss.GetMeanShare(r.Length) - 1;
            if (part.Any(x => x != 0)) ofNoise = w * DenseMatrix.OfDiagonalVector(part) * noise.Matrix.TransposeAndMultiply(w);
        }

        var (whitened, moved) = (new RealMatrix[count], new RealVector[count]);
        for (var a = 0; a < count; a++)
        {
            var spread = h * _covariances[a].TransposeAndMultiply(h) + added[a];
            var shift = -h * _means[a];
            (whitened[a], moved[a]) = (w * spread.TransposeAndMultiply(w), w * shift);
            var trace = whitened[a].Trace();
            if (ofNoise is not null) trace += (w * added[a].TransposeAndMultiply(w)).PointwiseMultiply(ofNoise.Transpose()).Enumerate().Sum();
            score[a] = 0.5 * (y * whitened[a] * y - trace) - moved[a].DotProduct(y);
            // The state after the measurement.
            _means[a] += (_covariances[a].TransposeAndMultiply(h) - k * spread) * w.TransposeThisAndMultiply(y) + k * shift;
            _covariances[a] = rest * _covariances[a].TransposeAndMultiply(rest) + k * added[a].TransposeAndMultiply(k);
        }

        for (var a = 0; a < count; a++)
            for (var b = 0; b <= a; b++)
                fisher[a, b] = fisher[b, a] = 0.5 * whitened[a].PointwiseMultiply(whitened[b]).Enumerate().Sum() + moved[a].DotProduct(moved[b]);
        Learn(score, fisher);
    }

    private void Learn(RealVector score, RealMatrix fisher)
    {
        (_score, _fisher) = (_score! + score, _fisher! + fisher);
        var free = _estimates.SelectMany(e => Enumerable.Repeat(!e.IsFixed, e.ParameterCount)).ToArray();
        if (!free.Any(x => x) || fisher.Enumerate().All(x => x == 0)) return;

        Count++;
        // The first information comes from a bad noise, so its influence decays.
        var first = 1 - (Gain - 1) / Math.Max(Count, 2 * Gain);
        var keep = _estimates.SelectMany(e => Enumerable.Repeat(Math.Sqrt(e.Memory is { } m ? Math.Min(first, 1 - 1 / m) : first), e.ParameterCount)).ToArray();
        _information = DenseMatrix.Create(keep.Length, keep.Length, (i, j) => keep[i] * _information![i, j] * keep[j] + fisher[i, j]);
        var rows = Enumerable.Range(0, free.Length).Where(i => free[i]).ToArray();
        var part = DenseMatrix.Create(rows.Length, rows.Length, (i, j) => _information[rows[i], rows[j]])
            .Solve(DenseVector.Create(rows.Length, i => score[rows[i]]));
        var step = new DenseVector(free.Length);
        for (var i = 0; i < rows.Length; i++) step[rows[i]] = part[i];
        Move(step);
    }

    /// <summary>Changes all estimates. One step at most doubles or halves each variance.</summary>
    private void Move(RealVector step)
    {
        var spread = _information!.Inverse();
        var start = 0;
        foreach (var e in _estimates)
        {
            var k = e.ParameterCount;
            if (!e.IsFixed)
            {
                var part = step.SubVector(start, k);
                var (low, high) = GetRange(e.Combine(part));
                var turn = e.Move(part / Math.Max(1, Math.Max(high, -2 * low)));
                e.Information = spread.SubMatrix(start, k, start, k).Inverse();
                var (means, covariances) = (_means[start..(start + k)], _covariances[start..(start + k)]);
                for (var a = 0; a < k; a++)
                {
                    RealVector mean = new DenseVector(_dimension);
                    RealMatrix covariance = new DenseMatrix(_dimension, _dimension);
                    for (var b = 0; b < k; b++)
                    {
                        mean += turn[a, b] * means[b];
                        covariance += turn[a, b] * covariances[b];
                    }

                    (_means[start + a], _covariances[start + a]) = (mean, covariance);
                }
            }

            start += k;
        }
    }

    /// <summary>The smallest and the largest eigenvalue of a symmetric matrix.</summary>
    internal static (double Low, double High) GetRange(RealMatrix a)
    {
        var values = a.Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Symmetric).EigenValues.Select(x => x.Real).ToArray();

        return (values.Min(), values.Max());
    }
}

/// <summary>The result of <see cref="NoiseFit.Find{TFilter}"/>.</summary>
/// <param name="LogLikelihood">The largest logarithm of the likelihood.</param>
/// <param name="Filter">The filter with the final noise after all measurements, for example for its smoother.</param>
/// <param name="Iterations">The number of steps.</param>
/// <param name="IsConverged">False if the likelihood could still grow.</param>
public sealed record NoiseFit<TFilter>(double LogLikelihood, TFilter Filter, int Iterations, bool IsConverged);

/// <summary>Finds the noise of a filter from recorded data.</summary>
public static class NoiseFit
{
    /// <summary>Finds the noise with the largest likelihood for recorded data.</summary>
    /// <remarks>
    /// The estimates hold the result at the end. Their information is then the one of the data, and
    /// <see cref="NoiseEstimate.VarianceDeviations"/> tells how well the data determine each variance. For a linear filter, the
    /// derivatives are exact. For a nonlinear one, they leave out the change of the linearisation, so the result can differ from the largest
    /// likelihood by a small part of its standard deviation.
    /// </remarks>
    /// <param name="run">Makes a filter that uses the estimates, gives it all the data, and returns it.</param>
    /// <param name="estimates">The unknown noises.</param>
    /// <param name="maxIterations">The largest number of steps.</param>
    /// <param name="tolerance">The size of the last step in standard deviations.</param>
    public static NoiseFit<TFilter> Find<TFilter>(
        Func<TFilter> run, IReadOnlyList<NoiseEstimate> estimates, int maxIterations = 50, double tolerance = 1e-6) where TFilter : ILikelihoodFilter
    {
        var before = estimates.Select(e => e.IsFixed).ToArray();
        try
        {
            foreach (var e in estimates) e.IsFixed = true;
            var now = run();
            var starts = new int[estimates.Count];
            for (var i = 1; i < starts.Length; i++) starts[i] = starts[i - 1] + estimates[i - 1].ParameterCount;
            var total = estimates.Sum(e => e.ParameterCount);
            RealVector Part(RealVector x, int i) => x.SubVector(starts[i], estimates[i].ParameterCount);
            var (iterations, isConverged) = (0, false);
            RealMatrix fisher;
            while (true)
            {
                var learner = now.NoiseLearner;
                if (learner is null || estimates.Any(e => !learner.Estimates.Any(x => ReferenceEquals(x, e))))
                    throw new ArgumentException("The filter does not use all of the estimates.");

                fisher = new DenseMatrix(total, total);
                var score = DenseVector.OfEnumerable(estimates.SelectMany(learner.GetScore));
                for (var i = 0; i < starts.Length; i++)
                    for (var j = 0; j < starts.Length; j++)
                        fisher.SetSubMatrix(starts[i], starts[j], learner.GetInformation(estimates[i], estimates[j]));
                // Directions that the data say almost nothing about get a small extra information.
                fisher += 1e-9 * Math.Max(fisher.Trace(), 1e-300) * DenseMatrix.CreateIdentity(total);
                var step = fisher.Solve(score);
                var expected = step.DotProduct(score);
                if (!(expected > tolerance * tolerance))
                {
                    isConverged = true;
                    break;
                }

                if (iterations == maxIterations) break;

                var size = 1d;
                for (var i = 0; i < starts.Length; i++)
                {
                    var (low, high) = NoiseLearner.GetRange(estimates[i].Combine(Part(step, i)));
                    size = Math.Max(size, Math.Max(high / 3, -low / 0.75));
                }

                var (roots, isFound, trial) = (estimates.Select(e => e.Root).ToArray(), false, now);
                for (var factor = 1 / size; factor > 1e-4 / size; factor *= 0.5)
                {
                    for (var i = 0; i < starts.Length; i++)
                    {
                        estimates[i].Root = roots[i];
                        estimates[i].Move(factor * Part(step, i));
                    }

                    trial = run();
                    isFound = trial.LogLikelihood >= now.LogLikelihood - 1e-12 * Math.Abs(now.LogLikelihood);
                    if (isFound) break;
                }

                if (!isFound)
                {
                    for (var i = 0; i < starts.Length; i++) estimates[i].Root = roots[i];
                    isConverged = expected < 1e-4;
                    break;
                }

                var gain = trial.LogLikelihood - now.LogLikelihood;
                now = trial;
                iterations++;
                // If a variance goes to zero, the steps do not become small, but the likelihood reaches its limit.
                if (gain > 1e-9 * Math.Max(1, Math.Abs(now.LogLikelihood))) continue;

                isConverged = true;
                break;
            }

            // The information of each estimate, given that the others are uncertain too.
            var inverse = fisher.Inverse();
            for (var i = 0; i < starts.Length; i++)
                estimates[i].Information = inverse.SubMatrix(starts[i], estimates[i].ParameterCount, starts[i], estimates[i].ParameterCount).Inverse();

            return new NoiseFit<TFilter>(now.LogLikelihood, now, iterations, isConverged);
        }
        finally
        {
            for (var i = 0; i < before.Length; i++) estimates[i].IsFixed = before[i];
        }
    }
}

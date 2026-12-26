using System.Numerics;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.SymmetryOperators.Symmetry;

namespace NuGA.NET.SymmetryOperators.Filtering;

using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<Complex>;
using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// The filter of one mode of a group. All repetitions of the mode share one covariance and one gain, and each has its own mean.
/// </summary>
internal abstract class ModeFilter
{
    public static ModeFilter Create(Mode mode) => mode.Type == IrreducibleType.Real ? new ModeFilter<double>(mode) : new ModeFilter<Complex>(mode);

    /// <summary>The logarithm of the density of the measurements, for each repetition.</summary>
    public abstract double[] LogLikelihoods { get; }

    /// <summary>The mean and the covariance for a new start.</summary>
    public abstract void Start(RealVector mean, Covariance covariance, bool keepsHistory);

    /// <summary>Uses these matrices in the next steps in time. The result is the part of the noise in the whole space.</summary>
    public abstract Covariance SetStep(ComplexMatrix block, Covariance noise);

    /// <summary>
    /// Uses this matrix in the next updates. It gives numbers whose noise is independent and has the variance 1. The result is a basis
    /// of the measured numbers that belong to this mode.
    /// </summary>
    public abstract RealMatrix SetMeasurement(RealMatrix matrix, RealMatrix whitening, double limit);

    public abstract void Predict(RealVector offset);

    /// <summary>Adds the independent numbers of the innovation to a list, and returns the logarithm of their density.</summary>
    public abstract double Update(RealVector measured, List<double> numbers);

    /// <summary>Takes the last update back.</summary>
    public abstract void Undo();

    /// <summary>The part of the state in this mode.</summary>
    public abstract RealVector GetMean();

    /// <summary>The part of the covariance in this mode.</summary>
    public abstract Covariance GetCovariance();

    /// <summary>The estimates of all steps, given all measurements.</summary>
    public abstract IReadOnlyList<LinearEstimate> Smooth();

    /// <summary>The filters of the repetitions in the coordinates of <see cref="Mode.RealBases"/>, without a history.</summary>
    public abstract IEnumerable<LinearKalmanFilter> GetFilters();

    /// <summary>The covariance of the coordinates.</summary>
    public abstract ComplexMatrix GetBlock();

    /// <summary>The steady state for the matrices of the last calls, with its part of the gain in the whole space.</summary>
    public abstract (Covariance Prediction, Covariance Estimate, RealMatrix Gain, ModeSteadyState State) GetSteadyState();
}

/// <summary>The filter of one mode with real or complex numbers.</summary>
/// <remarks>
/// A complex covariance P = S·Sᴴ says that the real and the imaginary part have the covariance [[Re P, −Im P], [Im P, Re P]]. A
/// complex coordinate stands for two real numbers of the variance P.
/// </remarks>
internal sealed class ModeFilter<T>(Mode mode) : ModeFilter where T : struct, INumberBase<T>
{
    private readonly T[][,] _analysis = mode.Analysis.Select(u => Dense.Create<T>(u)).ToArray();
    private readonly double _parts = typeof(T) == typeof(double) ? 1 : 2;
    private List<Step>? _history;
    private Estimate _estimate = null!;
    private Estimate _last = null!;
    private double[] _logLikelihoods = new double[mode.Repetitions];
    private double[] _lastLogLikelihoods = [];
    private T[,] _matrix = null!;
    private Root<T> _noise = null!;
    private T[,] _measurement = null!;
    private T[][,] _turns = [];

    private sealed record Estimate(T[,] Mean, Root<T> Covariance);

    private sealed record Step(Estimate Estimate, T[,] Matrix, T[,] Offset, Root<T> Noise);

    public override double[] LogLikelihoods => _logLikelihoods;

    public override void Start(RealVector mean, Covariance covariance, bool keepsHistory)
    {
        _estimate = new Estimate(GetCoordinates(mean), Split(covariance));
        _history = keepsHistory ? [] : null;
    }

    private T[,] GetCoordinates(RealVector vector)
    {
        var result = new T[mode.Size, _analysis.Length];
        for (var k = 0; k < _analysis.Length; k++)
            for (var i = 0; i < mode.Size; i++)
            {
                var sum = T.Zero;
                for (var d = 0; d < vector.Count; d++) sum += ScalarMath.Scale(_analysis[k][i, d], vector[d]);
                result[i, k] = sum;
            }

        return result;
    }

    private Root<T> Split(Covariance p)
    {
        var scale = 1 / Math.Sqrt(_parts * _analysis.Length);
        T[,] Collect(RealMatrix columns)
        {
            var c = Dense.Create<T>(columns);

            return Dense.Scale(Dense.Beside([.. _analysis.Select(u => Dense.Multiply(u, c))]), scale);
        }

        // The length of the unknown directions keeps the constant of the likelihood.
        var size = FilterMatrices.RowNorms(p.Unknown).DefaultIfEmpty(0).Max();

        return new Root<T>(Dense.Compress(Collect(p.Root)), Dense.Reduce(Collect(p.Unknown), 1e-10 * size * scale));
    }

    private Covariance Join(Root<T> p)
    {
        RealMatrix Collect(T[,] c) => FilterMatrices.Beside([.. _analysis.Select(u => Dense.GetColumns(Dense.MultiplyAdjoint(u, c)))]);

        return new Covariance(Collect(p.Matrix), Collect(p.Unknown));
    }

    public override Covariance SetStep(ComplexMatrix block, Covariance noise)
    {
        (_matrix, _noise) = (Dense.Create<T>(block), Split(noise));

        return Join(_noise);
    }

    public override RealMatrix SetMeasurement(RealMatrix matrix, RealMatrix whitening, double limit)
    {
        var (h, w, m) = (Dense.Create<T>(matrix), Dense.Create<T>(whitening), matrix.RowCount);
        var seen = _analysis.Select(u => Dense.Multiply(h, Dense.Adjoint(u))).ToArray();
        // The matrix of the first repetition is A·R with orthonormal columns A. The others have the same R.
        var (_, r) = FilterMatrices.Reflect((T[,])seen[0].Clone(), true, out var order);
        var rank = Dense.GetRank(r, limit);
        var scale = Math.Sqrt(_parts);
        _measurement = new T[rank, mode.Size];
        for (var i = 0; i < rank; i++)
            for (var j = i; j < mode.Size; j++)
                _measurement[i, order[j]] = ScalarMath.Scale(r[i, j], 1 / scale);

        var axes = seen.Select(s =>
        {
            var a = new T[m, rank];
            for (var j = 0; j < rank; j++)
                for (var i = 0; i < m; i++)
                {
                    var sum = s[i, order[j]];
                    for (var l = 0; l < j; l++) sum -= a[i, l] * r[l, j];
                    a[i, j] = sum / r[j, j];
                }

            return Dense.Scale(a, scale);
        }).ToArray();
        _turns = axes.Select(a => Dense.MultiplyAdjoint(a, w)).ToArray();

        return FilterMatrices.Beside([.. axes.Select(Dense.GetColumns)]);
    }

    public override void Predict(RealVector offset)
    {
        var c = GetCoordinates(offset);
        _history?.Add(new Step(_estimate, _matrix, c, _noise));
        _estimate = new Estimate(Dense.Add(Dense.Multiply(_matrix, _estimate.Mean), c), _estimate.Covariance.Map(_matrix, _noise));
    }

    public override double Update(RealVector measured, List<double> numbers)
    {
        (_last, _lastLogLikelihoods) = (_estimate, _logLikelihoods);
        var rank = _measurement.GetLength(0);
        if (rank == 0) return 0;

        var c = new ModeConditioning<T>(_estimate.Covariance, _measurement, Dense.Identity<T>(rank));
        var e = Dense.Multiply(_measurement, _estimate.Mean);
        for (var k = 0; k < _turns.Length; k++)
            for (var i = 0; i < rank; i++)
            {
                var sum = -e[i, k];
                for (var j = 0; j < measured.Count; j++) sum += ScalarMath.Scale(_turns[k][i, j], measured[j]);
                e[i, k] = sum;
            }

        var y = c.Whiten(e);
        var constant = -_parts * (0.5 * rank * Math.Log(2 * Math.PI) + c.LogVolume);
        var densities = new double[_turns.Length];
        for (var k = 0; k < densities.Length; k++)
        {
            var sum = 0d;
            for (var i = 0; i < y.GetLength(0); i++)
            {
                sum += ScalarMath.Square(y[i, k]);
                numbers.Add(ScalarMath.Real(y[i, k]));
                if (_parts == 2) numbers.Add(((Complex)(object)y[i, k]).Imaginary);
            }

            densities[k] = constant - 0.5 * sum;
        }

        _estimate = new Estimate(Dense.Add(_estimate.Mean, c.Shift(e, y)), c.Posterior);
        _logLikelihoods = _logLikelihoods.Zip(densities, (a, b) => a + b).ToArray();

        return densities.Sum();
    }

    public override void Undo() => (_estimate, _logLikelihoods) = (_last, _lastLogLikelihoods);

    public override RealVector GetMean() => GetVector(_estimate.Mean);

    private DenseVector GetVector(T[,] coordinates)
    {
        var result = new DenseVector(_analysis[0].GetLength(1));
        for (var k = 0; k < _analysis.Length; k++)
            for (var i = 0; i < mode.Size; i++)
                for (var d = 0; d < result.Count; d++)
                    result[d] += ScalarMath.Real(ScalarMath.Conjugate(_analysis[k][i, d]) * coordinates[i, k]);

        return result;
    }

    public override Covariance GetCovariance() => Join(_estimate.Covariance);

    public override IReadOnlyList<LinearEstimate> Smooth()
    {
        if (_history is null) throw new InvalidOperationException("The filter was made without a history.");

        var result = new List<Estimate> { _estimate };
        foreach (var step in Enumerable.Reverse(_history))
        {
            // The next state acts as an exact measurement of this state with the noise of the step.
            var (next, before) = (result[^1], step.Estimate);
            var c = new ModeConditioning<T>(before.Covariance, step.Matrix, step.Noise.Matrix);
            var gain = c.GetGain();
            var error = Dense.Add(next.Mean, Dense.Scale(Dense.Add(Dense.Multiply(step.Matrix, before.Mean), step.Offset), -1));
            result.Add(new Estimate(Dense.Add(before.Mean, Dense.Multiply(gain, error)), next.Covariance.Map(gain, c.Posterior)));
        }

        result.Reverse();

        return result.Select(e => new LinearEstimate(GetVector(e.Mean), Join(e.Covariance))).ToArray();
    }

    public override IEnumerable<LinearKalmanFilter> GetFilters()
    {
        var p = new Covariance(Dense.Realify(_estimate.Covariance.Matrix), Dense.Realify(_estimate.Covariance.Unknown));

        return _analysis.Select((_, k) =>
        {
            var mean = Dense.Create<Complex>(_estimate.Mean);
            var real = DenseVector.Create(p.Dimension, i => i < mode.Size ? mean[i, k].Real : mean[i - mode.Size, k].Imaginary);
            var filter = new LinearKalmanFilter(real, p, false);
            filter.Restore(real, p, _logLikelihoods[k]);

            return filter;
        });
    }

    public override ComplexMatrix GetBlock() => _estimate.Covariance.Unknown.GetLength(1) == 0
        ? GetSquare(_estimate.Covariance)
        : throw new InvalidOperationException("The covariance has directions about which nothing is known.");

    private static ComplexMatrix GetSquare(Root<T> p)
        => ComplexMatrix.Build.DenseOfArray(Dense.Create<Complex>(Dense.Multiply(p.Matrix, Dense.Adjoint(p.Matrix))));

    public override (Covariance Prediction, Covariance Estimate, RealMatrix Gain, ModeSteadyState State) GetSteadyState()
    {
        var rank = _measurement.GetLength(0);
        var h = rank == 0 ? null : Dense.Realify(_measurement);
        var steady = new FilterStep(Dense.Realify(_matrix), new Covariance(Dense.Realify(_noise.Matrix)), h,
            h is null ? null : Covariance.FromVariance(h.RowCount, 1)).GetSteadyState();
        var (prediction, estimate) = (GetRoot(steady.Prediction), GetRoot(steady.Estimate));
        var gain = GetPart(steady.Gain, mode.Size, rank);
        RealMatrix total = new DenseMatrix(_analysis[0].GetLength(1), _turns[0].GetLength(1));
        if (rank > 0)
            for (var k = 0; k < _turns.Length; k++)
                total += Dense.GetReal(Dense.MultiplyAdjoint(_analysis[k], Dense.Multiply(gain, _turns[k])));

        var loop = ComplexMatrix.Build.DenseOfArray(Dense.Create<Complex>(GetPart(steady.ClosedLoop, mode.Size, mode.Size)));

        return (Join(prediction), Join(estimate), total, new ModeSteadyState(mode,
            steady.Prediction.IsFinite ? GetSquare(prediction) : null, steady.Estimate.IsFinite ? GetSquare(estimate) : null, loop, steady.IsStable));
    }

    /// <summary>The complex matrix p + qi from its real form [[p, −q], [q, p]].</summary>
    private T[,] GetPart(RealMatrix a, int rows, int columns)
    {
        var result = new T[rows, columns];
        for (var i = 0; i < rows; i++)
            for (var j = 0; j < columns; j++)
                result[i, j] = ScalarMath.Create<T>(_parts == 1 ? a[i, j]
                    : 0.5 * new Complex(a[i, j] + a[rows + i, columns + j], a[rows + i, j] - a[i, columns + j]));

        return result;
    }

    /// <summary>The covariance from its real form. The columns come in pairs with the same products, so that each counts one half.</summary>
    private Root<T> GetRoot(Covariance p)
    {
        T[,] Collect(RealMatrix a)
        {
            var result = new T[mode.Size, a.ColumnCount];
            for (var i = 0; i < mode.Size; i++)
                for (var j = 0; j < a.ColumnCount; j++)
                    result[i, j] = ScalarMath.Create<T>(_parts == 1 ? a[i, j] : new Complex(a[i, j], a[mode.Size + i, j]) / Math.Sqrt(2));

            return result;
        }

        return new Root<T>(Dense.Compress(Collect(p.Root)), Dense.Reduce(Collect(p.Unknown), 1e-10));
    }
}

/// <summary>A covariance S·Sᴴ and unknown directions, with real or complex numbers.</summary>
internal sealed record Root<T>(T[,] Matrix, T[,] Unknown) where T : struct, INumberBase<T>
{
    /// <summary>The covariance of F·x + w.</summary>
    public Root<T> Map(T[,] f, Root<T> noise)
    {
        var root = Dense.Compress(Dense.Beside(Dense.Multiply(f, Matrix), noise.Matrix));
        if (Unknown.GetLength(1) == 0) return new Root<T>(root, noise.Unknown);

        // The directions that F removes, or that become dependent, leave the list.
        var unknown = Dense.Beside(Dense.Multiply(f, Unknown), noise.Unknown);

        return new Root<T>(root, Dense.Reduce(unknown, 1e-13 * (Dense.GetNorm(f) * Dense.GetNorm(Unknown) + Dense.GetNorm(noise.Unknown))));
    }
}

/// <summary>
/// The measurement z = H·x + v in the coordinates of a mode. It has the same steps as the conditioning of the full filter.
/// </summary>
internal sealed class ModeConditioning<T> where T : struct, INumberBase<T>
{
    private readonly double[] _scale;
    private readonly T[,]? _first; // the part of the shift that determines unknown directions
    private readonly T[,]? _rest; // the combinations of the measurements without unknown directions, or null for all
    private readonly T[,] _triangle;
    private readonly int[] _order;
    private readonly int _rank;
    private readonly T[,] _along;

    public ModeConditioning(Root<T> prior, T[,] h, T[,] noise)
    {
        var (n, m) = (h.GetLength(1), h.GetLength(0));
        var (seen, absolute) = (Dense.Multiply(h, prior.Matrix), Dense.GetRowNorms(prior.Matrix));
        var (b, absoluteUnknown) = (Dense.Multiply(h, prior.Unknown), Dense.GetRowNorms(prior.Unknown));
        var (noiseSize, unknownNorm) = (Dense.GetRowNorms(noise), Dense.GetRowNorms(b));
        var a = Dense.Beside(seen, noise);
        var s = Dense.Beside(prior.Matrix, new T[n, noise.GetLength(1)]);
        var unknown = prior.Unknown;
        _scale = new double[m];
        var hasUnknown = false;
        for (var i = 0; i < m; i++)
        {
            // Rows of size 1. The size is the one before any cancellation, so a small remainder counts as zero.
            var (size, unknownSize) = (noiseSize[i], 0d);
            for (var j = 0; j < n; j++)
            {
                size += ScalarMath.Abs(h[i, j]) * absolute[j];
                unknownSize += ScalarMath.Abs(h[i, j]) * absoluteUnknown[j];
            }

            var isSeen = unknownNorm[i] > 1e-12 * unknownSize;
            hasUnknown |= isSeen;
            _scale[i] = isSeen ? unknownSize : size > 0 ? size : 1;
            for (var j = 0; j < a.GetLength(1); j++) a[i, j] = ScalarMath.Scale(a[i, j], 1 / _scale[i]);
            for (var j = 0; j < b.GetLength(1); j++) b[i, j] = isSeen ? ScalarMath.Scale(b[i, j], 1 / _scale[i]) : T.Zero;
        }

        if (hasUnknown)
        {
            // B = Q₁·L·Zᴴ, with a triangular matrix L. The inverse Z·L⁻¹·Q₁ᴴ gives the shortest combination of the directions.
            var (q, r) = FilterMatrices.Reflect(b, true, out var order);
            var (rank, count) = (Dense.GetRank(r!, 1e-12), unknown.GetLength(1));
            var wide = new T[count, rank];
            for (var i = 0; i < rank; i++)
                for (var j = i; j < count; j++)
                    wide[order[j], i] = ScalarMath.Conjugate(r[i, j]);
            var (z, lower) = FilterMatrices.Reflect(wide, true, out var places);
            var lead = Dense.Adjoint(Dense.GetColumnRange(q!, 0, rank));
            var turned = new T[rank, m];
            for (var i = 0; i < rank; i++)
                for (var j = 0; j < m; j++)
                    turned[i, j] = lead[places[i], j];
            var directions = Dense.Multiply(unknown, z!);
            _first = Dense.Multiply(Dense.GetColumnRange(directions, 0, rank), Dense.SolveAdjoint(lower, rank, turned));
            _rest = Dense.Adjoint(Dense.GetColumnRange(q!, rank, m - rank));
            s = Dense.Add(s, Dense.Scale(Dense.Multiply(_first, a), -1));
            a = Dense.Multiply(_rest, a);
            unknown = Dense.GetColumnRange(directions, rank, count - rank);
            for (var i = 0; i < rank; i++) LogVolume += Math.Log(ScalarMath.Abs(lower[i, i]));
        }

        var k = a.GetLength(1);
        (var turn, _triangle) = FilterMatrices.Reflect(Dense.Adjoint(a), true, out _order);
        _rank = Dense.GetRank(_triangle, 1e-14 * Math.Max(k, m));
        var all = Dense.Multiply(s, turn!);
        _along = Dense.GetColumnRange(all, 0, _rank);
        Posterior = new Root<T>(Dense.Compress(Dense.GetColumnRange(all, _rank, k - _rank)), unknown);
        for (var i = 0; i < _rank; i++) LogVolume += Math.Log(ScalarMath.Abs(_triangle[i, i]));
        LogVolume += _scale.Sum(Math.Log);
    }

    public Root<T> Posterior { get; }

    /// <summary>The logarithm of the volume of the innovation. It holds if the noise has no exact directions.</summary>
    public double LogVolume { get; }

    /// <summary>The innovations in units of their standard deviations, as columns.</summary>
    public T[,] Whiten(T[,] innovations)
    {
        var e = Dense.ScaleRows(innovations, _scale);
        if (_rest is not null) e = Dense.Multiply(_rest, e);
        var y = new T[_rank, e.GetLength(1)];
        for (var i = 0; i < _rank; i++)
            for (var j = 0; j < y.GetLength(1); j++)
                y[i, j] = e[_order[i], j];

        return Dense.SolveAdjoint(_triangle, _rank, y);
    }

    /// <summary>The changes of the estimates.</summary>
    public T[,] Shift(T[,] innovations, T[,] whitened)
    {
        var d = Dense.Multiply(_along, whitened);

        return _first is null ? d : Dense.Add(d, Dense.Multiply(_first, Dense.ScaleRows(innovations, _scale)));
    }

    /// <summary>The matrix K with shift = K·innovation.</summary>
    public T[,] GetGain()
    {
        var one = Dense.Identity<T>(_scale.Length);

        return Shift(one, Whiten(one));
    }
}

/// <summary>Products of small matrices of real or complex numbers.</summary>
internal static class Dense
{
    public static T[,] Create<T>(ComplexMatrix a) where T : struct
    {
        var result = new T[a.RowCount, a.ColumnCount];
        for (var i = 0; i < a.RowCount; i++)
            for (var j = 0; j < a.ColumnCount; j++)
                result[i, j] = ScalarMath.Create<T>(a[i, j]);

        return result;
    }

    public static T[,] Create<T>(RealMatrix a) where T : struct
    {
        var result = new T[a.RowCount, a.ColumnCount];
        for (var i = 0; i < a.RowCount; i++)
            for (var j = 0; j < a.ColumnCount; j++)
                result[i, j] = ScalarMath.Create<T>(a[i, j]);

        return result;
    }

    public static TResult[,] Create<TResult>(Array a) where TResult : struct
    {
        if (a is TResult[,] same) return same;

        var real = (double[,])a;
        var result = new TResult[real.GetLength(0), real.GetLength(1)];
        for (var i = 0; i < real.GetLength(0); i++)
            for (var j = 0; j < real.GetLength(1); j++)
                result[i, j] = ScalarMath.Create<TResult>(real[i, j]);

        return result;
    }

    public static T[,] Identity<T>(int n) where T : struct, INumberBase<T>
    {
        var result = new T[n, n];
        for (var i = 0; i < n; i++) result[i, i] = T.One;

        return result;
    }

    public static T[,] Multiply<T>(T[,] a, T[,] b) where T : struct, INumberBase<T>
    {
        var (n, m, k) = (a.GetLength(0), b.GetLength(1), b.GetLength(0));
        var result = new T[n, m];
        for (var i = 0; i < n; i++)
            for (var l = 0; l < k; l++)
            {
                var x = a[i, l];
                if (T.IsZero(x)) continue;
                for (var j = 0; j < m; j++) result[i, j] += x * b[l, j];
            }

        return result;
    }

    /// <summary>The product Aᴴ·B.</summary>
    public static T[,] MultiplyAdjoint<T>(T[,] a, T[,] b) where T : struct, INumberBase<T> => Multiply(Adjoint(a), b);

    public static T[,] Adjoint<T>(T[,] a) where T : struct
    {
        var result = new T[a.GetLength(1), a.GetLength(0)];
        for (var i = 0; i < a.GetLength(0); i++)
            for (var j = 0; j < a.GetLength(1); j++)
                result[j, i] = ScalarMath.Conjugate(a[i, j]);

        return result;
    }

    public static T[,] Add<T>(T[,] a, T[,] b) where T : struct, INumberBase<T>
    {
        var result = new T[a.GetLength(0), a.GetLength(1)];
        for (var i = 0; i < a.GetLength(0); i++)
            for (var j = 0; j < a.GetLength(1); j++)
                result[i, j] = a[i, j] + b[i, j];

        return result;
    }

    public static T[,] Scale<T>(T[,] a, double factor) where T : struct
    {
        var result = new T[a.GetLength(0), a.GetLength(1)];
        for (var i = 0; i < a.GetLength(0); i++)
            for (var j = 0; j < a.GetLength(1); j++)
                result[i, j] = ScalarMath.Scale(a[i, j], factor);

        return result;
    }

    /// <summary>The rows divided by numbers.</summary>
    public static T[,] ScaleRows<T>(T[,] a, double[] divisors) where T : struct
    {
        var result = new T[a.GetLength(0), a.GetLength(1)];
        for (var i = 0; i < a.GetLength(0); i++)
            for (var j = 0; j < a.GetLength(1); j++)
                result[i, j] = ScalarMath.Scale(a[i, j], 1 / divisors[i]);

        return result;
    }

    public static T[,] Beside<T>(params T[][,] parts) where T : struct
    {
        var result = new T[parts[0].GetLength(0), parts.Sum(p => p.GetLength(1))];
        var start = 0;
        foreach (var p in parts)
        {
            for (var i = 0; i < p.GetLength(0); i++)
                for (var j = 0; j < p.GetLength(1); j++)
                    result[i, start + j] = p[i, j];
            start += p.GetLength(1);
        }

        return result;
    }

    public static T[,] GetColumnRange<T>(T[,] a, int start, int count) where T : struct
    {
        var result = new T[a.GetLength(0), count];
        for (var i = 0; i < a.GetLength(0); i++)
            for (var j = 0; j < count; j++)
                result[i, j] = a[i, start + j];

        return result;
    }

    public static double[] GetRowNorms<T>(T[,] a) where T : struct
    {
        var result = new double[a.GetLength(0)];
        for (var i = 0; i < result.Length; i++)
        {
            for (var j = 0; j < a.GetLength(1); j++) result[i] += ScalarMath.Square(a[i, j]);
            result[i] = Math.Sqrt(result[i]);
        }

        return result;
    }

    public static double GetNorm<T>(T[,] a) where T : struct => Math.Sqrt(GetRowNorms(a).Sum(x => x * x));

    /// <summary>The rank from the diagonal of a triangular matrix with pivots.</summary>
    public static int GetRank<T>(T[,] r, double limit) where T : struct
    {
        var rank = 0;
        while (rank < Math.Min(r.GetLength(0), r.GetLength(1)) && ScalarMath.Abs(r[rank, rank]) > limit) rank++;

        return rank;
    }

    /// <summary>A lower triangular matrix with the same product S·Sᴴ, at most n columns and a positive diagonal.</summary>
    public static T[,] Compress<T>(T[,] root) where T : struct, INumberBase<T>
    {
        var (n, k) = (root.GetLength(0), Math.Min(root.GetLength(0), root.GetLength(1)));
        var (_, r) = FilterMatrices.Reflect(Adjoint(root), false, out _);
        var result = new T[n, k];
        for (var j = 0; j < k; j++)
        {
            var size = ScalarMath.Abs(r[j, j]);
            var turn = size > 0 ? ScalarMath.Scale(r[j, j], 1 / size) : T.One;
            for (var i = j; i < n; i++) result[i, j] = ScalarMath.Conjugate(r[j, i]) * turn;
        }

        return result;
    }

    /// <summary>Independent columns with the same product S·Sᴴ.</summary>
    public static T[,] Reduce<T>(T[,] columns, double limit) where T : struct, INumberBase<T>
    {
        if (columns.GetLength(1) == 0) return columns;

        var (_, r) = FilterMatrices.Reflect(Adjoint(columns), true, out var order);
        var result = new T[columns.GetLength(0), GetRank(r, limit)];
        for (var j = 0; j < result.GetLength(1); j++)
            for (var i = j; i < result.GetLength(0); i++)
                result[order[i], j] = ScalarMath.Conjugate(r[j, i]);

        return result;
    }

    /// <summary>The solution of Rᴴ·X = B with the first rows and columns of an upper triangular matrix R.</summary>
    public static T[,] SolveAdjoint<T>(T[,] r, int size, T[,] b) where T : struct, INumberBase<T>
    {
        var x = (T[,])b.Clone();
        for (var i = 0; i < size; i++)
            for (var c = 0; c < b.GetLength(1); c++)
            {
                var sum = x[i, c];
                for (var j = 0; j < i; j++) sum -= ScalarMath.Conjugate(r[j, i]) * x[j, c];
                x[i, c] = sum / ScalarMath.Conjugate(r[i, i]);
            }

        return x;
    }

    /// <summary>The real columns that span the values Re(A·z) of all vectors z.</summary>
    public static RealMatrix GetColumns<T>(T[,] a) where T : struct
    {
        var (n, m) = (a.GetLength(0), a.GetLength(1));
        if (a is double[,] real) return DenseMatrix.OfArray(real);

        var c = (Complex[,])(object)a;

        return DenseMatrix.Create(n, 2 * m, (i, j) => j < m ? c[i, j].Real : -c[i, j - m].Imaginary);
    }

    /// <summary>The real form [[Re A, −Im A], [Im A, Re A]].</summary>
    public static RealMatrix Realify<T>(T[,] a) where T : struct
    {
        var (n, m) = (a.GetLength(0), a.GetLength(1));
        if (a is double[,] real) return DenseMatrix.OfArray(real);

        var c = (Complex[,])(object)a;

        return DenseMatrix.Create(2 * n, 2 * m, (i, j) => (i < n) == (j < m) ? c[i % n, j % m].Real : i < n ? -c[i, j - m].Imaginary : c[i - n, j].Imaginary);
    }

    public static RealMatrix GetReal<T>(T[,] a) where T : struct => DenseMatrix.Create(a.GetLength(0), a.GetLength(1), (i, j) => ScalarMath.Real(a[i, j]));
}

using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace NuGA.NET.QuadraticSpaces.Estimation;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>A fitted linear or projective map and its uncertainty.</summary>
/// <param name="Map">The map.</param>
/// <param name="Matrix">
/// The matrix of the map. The one of a homography or a camera has the norm 1, and the depths of the points are positive.
/// </param>
/// <param name="Covariance">
/// The covariance of the numbers of the matrix, row by row. It is singular if the matrix has fixed numbers or a fixed norm. It holds NaN
/// if the data have no redundancy and no standard deviation was given.
/// </param>
/// <param name="Residuals">The differences between the image of each source point and its target, one row for each point.</param>
/// <param name="LineResiduals">
/// The distances of the two measured points of each line from the image of the source line, one row for each line.
/// </param>
/// <param name="Weights">
/// The weights of the robust loss, first for the points and then for the lines. A wrong measurement has a weight near 0.
/// </param>
/// <param name="StandardDeviation">
/// The standard deviation of a measured number with the weight 1: the given one, or the one that the residuals show.
/// </param>
/// <param name="IsConverged">True if the method reached a minimum.</param>
/// <param name="Iterations">The number of steps.</param>
public sealed record MapFitResult<TMap>(
    TMap Map, RealMatrix Matrix, RealMatrix Covariance, double[][] Residuals, double[][] LineResiduals, double[] Weights,
    double StandardDeviation, bool IsConverged, int Iterations)
{
    /// <summary>The root of the sum of the squared residuals, without weights.</summary>
    public double Error => Math.Sqrt(Residuals.Concat(LineResiduals).Sum(r => r.Sum(x => x * x)));

    /// <summary>The covariance of the image of an exact point, because of the uncertainty of the map.</summary>
    public RealMatrix GetPointCovariance(RealVector point)
    {
        ArgumentNullException.ThrowIfNull(point);
        var (m, n) = (Matrix.RowCount, Matrix.ColumnCount);
        var j = Map is PGaProjectiveMap
            ? ProjectiveFitData.PointRow(Matrix, DenseVector.Create(n, i => i < n - 1 ? point[i] : 1.0)).Rates
            : DenseMatrix.Create(m, m * n, (i, k) => k / n == i ? point[k % n] : 0.0);

        return j * Covariance * j.Transpose();
    }
}

/// <summary>The settings of the fits of linear and projective maps.</summary>
/// <param name="Loss">
/// A loss that limits the influence of wrong measurements, or null for errors with a normal distribution. The fit then starts from small
/// sets of the data and takes the best one.
/// </param>
/// <param name="StandardDeviation">
/// The standard deviation of a measured number with the weight 1, or null to estimate it from the residuals.
/// </param>
/// <param name="StartCount">The number of small sets of the data for a fit with a loss.</param>
/// <param name="MaxIterations">The largest number of steps.</param>
/// <param name="Tolerance">The method stops when the Jacobian can explain only this fraction of the residuals.</param>
public sealed record MapFitOptions(
    RobustLoss? Loss = null, double? StandardDeviation = null, int StartCount = 200, int MaxIterations = 100, double Tolerance = 1e-10);

/// <summary>Least-squares fits of linear maps.</summary>
public static class OutermorphismFit
{
    /// <summary>The linear map that takes vectors to other ones with the smallest errors.</summary>
    /// <remarks>The errors are differences of coordinates in the output space.</remarks>
    /// <param name="inputSpace">The input space.</param>
    /// <param name="outputSpace">The output space.</param>
    /// <param name="source">The vectors of the input space.</param>
    /// <param name="target">The measured image of each vector.</param>
    /// <param name="weights">The inverse variance of the numbers of each target, relative to the others, or null for equal ones.</param>
    /// <param name="options">The settings.</param>
    /// <exception cref="ArgumentException">The data do not determine the map.</exception>
    public static MapFitResult<Outermorphism<TInSpace, TOutSpace>> Fit<TInSpace, TOutSpace>(
        TInSpace inputSpace, TOutSpace outputSpace, IReadOnlyList<RealVector> source, IReadOnlyList<RealVector> target,
        IReadOnlyList<double>? weights = null, MapFitOptions? options = null)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
    {
        var (n, q) = (inputSpace.Dimensions, outputSpace.Dimensions);
        var data = new ProjectiveFitData(source, target, [], [], weights, null, n, q, isCentered: false);
        var s = ProjectiveFitSolver.Solve(data, new LinearFamily(q + 1, n + 1, hasTranslation: false), options ?? new MapFitOptions());
        var keep = Enumerable.Range(0, q * n).Select(i => i / n * (n + 1) + i % n).ToArray();
        var map = Outermorphism.FromMatrix(inputSpace, outputSpace, s.Matrix.SubMatrix(0, q, 0, n));

        return new MapFitResult<Outermorphism<TInSpace, TOutSpace>>(
            map, map.GetMatrix(), DenseMatrix.Create(keep.Length, keep.Length, (i, j) => s.Covariance[keep[i], keep[j]]), s.Residuals,
            s.LineResiduals, s.Weights, s.Deviation, s.IsConverged, s.Iterations);
    }
}

/// <summary>Least-squares fits of affine maps, homographies and cameras.</summary>
/// <remarks>
/// The map is a homography if both spaces have the same dimension, and a camera if the output space has one dimension less. An affine map
/// can connect any two spaces. The errors are distances in the output space. Without a loss, all errors have a normal distribution.
/// </remarks>
/// <param name="inputSpace">The space of the source points.</param>
/// <param name="outputSpace">The space of the targets.</param>
/// <param name="isAffine">True for an affine map.</param>
/// <param name="options">The settings.</param>
public sealed class ProjectiveMapFit(PGaGeometricSpace inputSpace, PGaGeometricSpace outputSpace, bool isAffine = false, MapFitOptions? options = null)
{
    /// <summary>The settings.</summary>
    public MapFitOptions Options { get; } = options ?? new MapFitOptions();

    /// <summary>The map that takes points to measured points.</summary>
    /// <param name="source">The known points.</param>
    /// <param name="target">The measured image of each point.</param>
    /// <param name="weights">The inverse variance of the numbers of each target, relative to the others, or null for equal ones.</param>
    /// <exception cref="ArgumentException">The data do not determine the map.</exception>
    public MapFitResult<PGaProjectiveMap> Fit(
        IReadOnlyList<RealVector> source, IReadOnlyList<RealVector> target, IReadOnlyList<double>? weights = null)
        => Fit(source, target, [], [], weights);

    /// <summary>The map that fits points and lines together.</summary>
    /// <remarks>
    /// Lines need a plane as the output space. Two points give each line. The measured points of a line need not be the images of the
    /// given ones.
    /// </remarks>
    /// <param name="source">The known points.</param>
    /// <param name="target">The measured image of each point.</param>
    /// <param name="sourceLines">Two points of each known line.</param>
    /// <param name="targetLines">Two measured points of the image of each line.</param>
    /// <param name="weights">The weights of the points, or null for equal ones.</param>
    /// <param name="lineWeights">The weights of the lines, or null for equal ones.</param>
    /// <exception cref="ArgumentException">The data do not determine the map.</exception>
    public MapFitResult<PGaProjectiveMap> Fit(
        IReadOnlyList<RealVector> source, IReadOnlyList<RealVector> target, IReadOnlyList<(RealVector Start, RealVector End)> sourceLines,
        IReadOnlyList<(RealVector Start, RealVector End)> targetLines, IReadOnlyList<double>? weights = null, IReadOnlyList<double>? lineWeights = null)
    {
        var (n, q) = (inputSpace.EuclideanSpaceBase.Dimensions, outputSpace.EuclideanSpaceBase.Dimensions);
        if (sourceLines.Count > 0 && q != 2) throw new ArgumentException("Lines need a plane as the output space.", nameof(sourceLines));
        var data = new ProjectiveFitData(source, target, sourceLines, targetLines, weights, lineWeights, n, q, isCentered: true);
        var s = ProjectiveFitSolver.Solve(data, isAffine ? new LinearFamily(q + 1, n + 1, hasTranslation: true) : new ProjectiveFamily(q + 1, n + 1), Options);

        return new MapFitResult<PGaProjectiveMap>(
            new PGaProjectiveMap(inputSpace, outputSpace, s.Matrix), s.Matrix, s.Covariance, s.Residuals, s.LineResiduals, s.Weights, s.Deviation,
            s.IsConverged, s.Iterations);
    }
}

/// <summary>Points and lines in coordinates in which their centre is 0 and their size is about 1.</summary>
internal sealed class ProjectiveFitData
{
    private readonly RealVector[] _x;
    private readonly RealVector[] _u;
    private readonly (RealVector, RealVector)[] _lines;
    private readonly (RealVector, RealVector)[] _ends;

    public ProjectiveFitData(
        IReadOnlyList<RealVector> source, IReadOnlyList<RealVector> target, IReadOnlyList<(RealVector, RealVector)> lines,
        IReadOnlyList<(RealVector, RealVector)> targetLines, IReadOnlyList<double>? weights, IReadOnlyList<double>? lineWeights, int n, int q, bool isCentered)
    {
        if (source.Count != target.Count || lines.Count != targetLines.Count || source.Count + lines.Count == 0)
            throw new ArgumentException("Every source needs one target.");
        var sources = source.Concat(lines.SelectMany(l => new[] { l.Item1, l.Item2 })).ToArray();
        var targets = target.Concat(targetLines.SelectMany(l => new[] { l.Item1, l.Item2 })).ToArray();
        if (sources.Any(x => x.Count != n) || targets.Any(x => x.Count != q))
            throw new ArgumentException($"The source must have rows of {n} numbers and the target rows of {q} numbers.");

        ToSource = Normalization(sources, n, isCentered);
        ToTarget = Normalization(targets, q, isCentered);
        _x = source.Select(x => ToSource * Homogeneous(x)).ToArray();
        _u = target.Select(x => (ToTarget * Homogeneous(x)).SubVector(0, q)).ToArray();
        _lines = lines.Select(l => (ToSource * Homogeneous(l.Item1), ToSource * Homogeneous(l.Item2))).ToArray();
        _ends = targetLines.Select(l => (ToTarget * Homogeneous(l.Item1), ToTarget * Homogeneous(l.Item2))).ToArray();
        Weights = [.. CheckedWeights(weights, source.Count), .. CheckedWeights(lineWeights, lines.Count)];
        Sizes = [.. Enumerable.Repeat(q, source.Count), .. Enumerable.Repeat(2, lines.Count)];
        (Rows, Columns) = (q + 1, n + 1);
    }

    public RealMatrix ToSource { get; }
    public RealMatrix ToTarget { get; }
    public double Scale => ToTarget[0, 0];
    public double[] Weights { get; }
    public int[] Sizes { get; }
    public int Count => Sizes.Sum();
    public int PointCount => _x.Length;
    public int Rows { get; }
    public int Columns { get; }
    public IEnumerable<RealVector> SourcePoints => _x.Concat(_lines.SelectMany(l => new[] { l.Item1, l.Item2 }));

    private static double[] CheckedWeights(IReadOnlyList<double>? weights, int count)
    {
        var w = weights?.ToArray() ?? Enumerable.Repeat(1.0, count).ToArray();

        return w.Length == count && w.All(x => x > 0 && double.IsFinite(x))
            ? w
            : throw new ArgumentException("Expected one positive weight for each object.", nameof(weights));
    }

    private static RealVector Homogeneous(RealVector x) => DenseVector.Create(x.Count + 1, i => i < x.Count ? x[i] : 1.0);

    private static RealMatrix Normalization(RealVector[] x, int n, bool isCentered)
    {
        var center = isCentered ? x.Aggregate((a, b) => a + b) / x.Length : new DenseVector(n);
        var size = Math.Sqrt(x.Sum(v => (v - center) * (v - center)) / x.Length / n);
        if (!(size > 0) || !double.IsFinite(size))
            throw new ArgumentException("The data must be finite, and they must not all be the same point.");

        return DenseMatrix.Create(n + 1, n + 1, (i, j) => i == n ? j == n ? 1.0 : 0.0 : j == n ? -center[i] / size : i == j ? 1 / size : 0.0);
    }

    /// <summary>For each object the rows of the linear equations R·vec(A) = 0, divided by their standard deviations.</summary>
    public RealMatrix[] Equations()
    {
        var q = Rows - 1;

        return _x.Select((x, k) => (RealMatrix)DenseMatrix.Create(q, Rows * Columns, (i, c) =>
                Math.Sqrt(Weights[k]) * (c / Columns == i ? -x[c % Columns] : c / Columns == q ? _u[k][i] * x[c % Columns] : 0.0)))
            .Concat(_lines.Select((l, k) =>
            {
                var line = Cross(_ends[k].Item1, _ends[k].Item2);
                var size = Math.Sqrt(line[0] * line[0] + line[1] * line[1]);
                if (!(size > 0)) throw new ArgumentException("The two measured points of a line must be different.");

                return (RealMatrix)DenseMatrix.Create(2, Rows * Columns, (i, c) =>
                    Math.Sqrt(Weights[_x.Length + k]) / size * line[c / Columns] * (i == 0 ? l.Item1 : l.Item2)[c % Columns]);
            })).ToArray();
    }

    private static RealVector Cross(RealVector a, RealVector b)
        => DenseVector.OfArray([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]);

    /// <summary>The image of a homogeneous point and its derivatives by the numbers of the matrix.</summary>
    public static (RealVector Image, RealMatrix Rates) PointRow(RealMatrix a, RealVector x)
    {
        var h = a * x;
        var (q, n) = (h.Count - 1, x.Count);
        var u = h.SubVector(0, q) / h[q];

        // The change of the image is the change of h without its last number minus u times the one of the depth, divided by the depth.
        return (u, DenseMatrix.Create(q, (q + 1) * n, (i, c) => (c / n == i ? 1.0 : c / n == q ? -u[i] : 0.0) * x[c % n] / h[q]));
    }

    /// <summary>The distances of two measured points from the image of the line x ∧ y, and their derivatives.</summary>
    private static (RealVector, RealMatrix) LineRow(RealMatrix a, RealVector x, RealVector y, (RealVector, RealVector) ends)
    {
        var (p, q) = (a * x, a * y);
        var line = Cross(p, q);
        var size = Math.Sqrt(line[0] * line[0] + line[1] * line[1]);
        var distances = DenseVector.Create(2, e => (e == 0 ? ends.Item1 : ends.Item2) * line / size);
        var rates = new DenseMatrix(2, a.RowCount * a.ColumnCount);
        var unit = DenseVector.OfArray([line[0] / size, line[1] / size, 0.0]);
        for (var e = 0; e < 2; e++)
        {
            var d = ((e == 0 ? ends.Item1 : ends.Item2) - distances[e] * unit) / size;
            var (byP, byQ) = (Cross(q, d), Cross(d, p));
            for (var c = 0; c < rates.ColumnCount; c++)
                rates[e, c] = byP[c / x.Count] * x[c % x.Count] + byQ[c / x.Count] * y[c % x.Count];
        }

        return (distances, rates);
    }

    /// <summary>The residuals and their derivatives in standard deviations, for each object.</summary>
    public (RealVector Residual, RealMatrix Rates)[] Residuals(RealMatrix a)
        => _x.Select((x, k) =>
            {
                var (u, j) = PointRow(a, x);
                var root = Math.Sqrt(Weights[k]);

                return (root * (u - _u[k]), root * j);
            })
            .Concat(_lines.Select((l, k) =>
            {
                var (d, j) = LineRow(a, l.Item1, l.Item2, _ends[k]);
                var root = Math.Sqrt(Weights[_x.Length + k]);

                return (root * d, root * j);
            })).ToArray();
}

/// <summary>A set of matrices that a fit can choose from.</summary>
internal abstract class MatrixFamily(int rows, int columns)
{
    protected int Rows => rows;
    protected int Columns => columns;

    /// <summary>The number of unknown numbers.</summary>
    public abstract int Count { get; }

    /// <summary>The steps from a matrix, as the columns of a matrix with one row for each number.</summary>
    public abstract RealMatrix Basis(RealMatrix a);

    /// <summary>The solution of linear equations in the numbers of the matrix, or null if there is not exactly one.</summary>
    public abstract RealMatrix? Solve(RealMatrix equations);

    public abstract RealMatrix Normalize(RealMatrix a);

    protected RealMatrix FromRows(RealVector numbers) => DenseMatrix.Create(rows, columns, (i, j) => numbers[i * columns + j]);

    public RealMatrix Move(RealMatrix a, RealVector step) => Normalize(a + FromRows(Basis(a) * step));
}

/// <summary>Matrices [[L, t], [0, 1]], where t is 0 for a linear map.</summary>
internal sealed class LinearFamily(int rows, int columns, bool hasTranslation) : MatrixFamily(rows, columns)
{
    private int StepColumns => hasTranslation ? Columns : Columns - 1;

    public override int Count => (Rows - 1) * StepColumns;

    public override RealMatrix Basis(RealMatrix a)
        => DenseMatrix.Create(Rows * Columns, Count, (i, j) => i == j / StepColumns * Columns + j % StepColumns ? 1.0 : 0.0);

    public override RealMatrix? Solve(RealMatrix equations)
    {
        var a = equations * Basis(equations);
        if (a.RowCount < Count) return null;
        var (projected, s, v) = LeastSquares.Decompose(a, -equations.Column(Rows * Columns - 1));
        if (!(s[Count - 1] > 1e-12 * s[0])) return null;
        var result = FromRows(Basis(equations) * (v * projected.PointwiseDivide(s)));
        result[Rows - 1, Columns - 1] = 1.0;

        return result;
    }

    public override RealMatrix Normalize(RealMatrix a) => a;
}

/// <summary>Matrices of norm 1.</summary>
internal sealed class ProjectiveFamily(int rows, int columns) : MatrixFamily(rows, columns)
{
    public override int Count => Rows * Columns - 1;

    /// <summary>An orthonormal basis of the steps that keep the norm: the columns of a reflection.</summary>
    public override RealMatrix Basis(RealMatrix a)
    {
        var w = DenseVector.OfArray(a.ToRowMajorArray());
        var p = w.AbsoluteMaximumIndex();
        w[p] += w[p] < 0 ? -1.0 : 1.0;
        var factor = 2.0 / (w * w);

        return DenseMatrix.Create(w.Count, Count, (i, j) => j < p ? Entry(i, j) : Entry(i, j + 1));

        double Entry(int i, int j) => (i == j ? 1.0 : 0.0) - factor * w[i] * w[j];
    }

    public override RealMatrix? Solve(RealMatrix equations)
    {
        // Zero rows make the matrix square, so that the last singular vector exists.
        var missing = Count + 1 - equations.RowCount;
        var svd = (missing > 0 ? equations.Stack(new DenseMatrix(missing, Count + 1)) : equations.QR(MathNet.Numerics.LinearAlgebra.Factorization.QRMethod.Thin).R).SafeSvd();

        return svd.S[Count - 1] > 1e-12 * svd.S[0] ? FromRows(svd.VT.Row(Count)) : null;
    }

    public override RealMatrix Normalize(RealMatrix a) => a / a.FrobeniusNorm();
}

/// <summary>The method behind the fits of linear and projective maps.</summary>
internal static class ProjectiveFitSolver
{
    private const double GoldenRatio = 0.6180339887498949;

    private const string Undetermined = "The data do not determine the map, for example because the points lie in a plane or on a line.";

    internal sealed record Solution(
        RealMatrix Matrix, RealMatrix Covariance, double[][] Residuals, double[][] LineResiduals, double[] Weights, double Deviation, bool IsConverged,
        int Iterations);

    /// <summary>Residuals whose sum of squares is the loss, and their derivatives.</summary>
    private static (RealVector, RealMatrix?) Robust(RealVector r, RealMatrix? rates, double deviation, RobustLoss? loss)
    {
        r /= deviation;
        rates = rates is null ? null : rates / deviation;
        if (loss is null) return (r, rates);
        var (s, m) = (r * r, r.Count);
        var weight = loss.GetWeight(s, m);
        if (s < 1e-14)
        {
            var root = Math.Sqrt(weight);

            return (root * r, rates is null ? null : root * rates);
        }

        var cost = loss.GetCost(s, m);
        var k = Math.Sqrt(cost / s);

        // The derivative of k by s is (w·s − ρ)/(2·k·s²).
        return (k * r, rates is null ? null : k * rates + r.OuterProduct((weight * s - cost) / (k * s * s) * (r * rates)));
    }

    private static double Median(IEnumerable<double> values)
    {
        var x = values.Order().ToArray();

        return x.Length % 2 == 1 ? x[x.Length / 2] : 0.5 * (x[x.Length / 2 - 1] + x[x.Length / 2]);
    }

    private static RealMatrix Stack(IEnumerable<RealMatrix> blocks) => DenseMatrix.OfRowVectors(blocks.SelectMany(b => b.EnumerateRows()));

    public static Solution Solve(ProjectiveFitData data, MatrixFamily family, MapFitOptions options)
    {
        if (options.StandardDeviation is { } given && !(given > 0)) throw new ArgumentException("The standard deviation must be positive.", nameof(options));
        var loss = options.Loss;
        var deviation = options.StandardDeviation * data.Scale;
        if (data.Count < family.Count)
            throw new ArgumentException($"The map has {family.Count} unknown numbers, but the data have only {data.Count}.");
        var equations = data.Equations();
        var units = data.Sizes.Select(m => Math.Sqrt(Consistency.GetChiSquaredQuantile(0.5, m))).ToArray();
        var redundancy = data.Count - family.Count;

        // The standard deviation that explains the median of the errors, which up to half of the data cannot spoil.
        double MedianDeviation((RealVector Residual, RealMatrix)[] r)
            => Math.Max(Median(r.Select((x, i) => x.Residual.L2Norm() / units[i])) * Math.Sqrt(data.Count / (double)Math.Max(redundancy, 1)), 1e-12);

        double Quality(RealMatrix matrix)
        {
            var r = data.Residuals(matrix);
            if (!r.All(x => x.Residual.All(double.IsFinite))) return double.PositiveInfinity;

            return deviation is not { } d ? MedianDeviation(r) : r.Sum(x => loss!.GetCost(x.Residual * x.Residual / (d * d), x.Residual.Count));
        }

        var a = family.Solve(Stack(equations));
        if (loss is not null)
        {
            // Small sets of objects, of which some have no wrong measurement. The numbers are the same in every language.
            var best = a is null ? double.PositiveInfinity : Quality(a);
            double k = 0;
            for (var start = 0; start < options.StartCount; start++)
            {
                var chosen = new List<int>();
                for (var numbers = 0; numbers < family.Count;)
                {
                    k++;
                    var i = (int)(equations.Length * (k * k * GoldenRatio % 1.0));
                    if (chosen.Contains(i)) continue;
                    chosen.Add(i);
                    numbers += data.Sizes[i];
                }

                if (family.Solve(Stack(chosen.Select(i => equations[i]))) is not { } candidate) continue;
                var quality = Quality(candidate);
                if (a is not null && !(quality < best)) continue;
                (a, best) = (candidate, quality);
            }
        }

        if (a is null) throw new ArgumentException(Undetermined);

        LeastSquaresResult<RealMatrix> Minimize(RealMatrix start, double sigma) => LeastSquares.Minimize(
            (x, withRates) =>
            {
                var basis = withRates ? family.Basis(x) : null;
                var parts = data.Residuals(x).Select(p => Robust(p.Residual, basis is null ? null : p.Rates * basis, sigma, loss)).ToArray();

                return (DenseVector.OfEnumerable(parts.SelectMany(p => p.Item1)), withRates ? Stack(parts.Select(p => p.Item2!)) : null);
            },
            family.Move, start, new LeastSquaresOptions(options.MaxIterations, options.Tolerance), Math.Sqrt(data.Count) / sigma);

        LeastSquaresResult<RealMatrix> result;
        var (used, steps) = (deviation ?? 1.0, 0);
        if (loss is null || deviation is not null)
        {
            result = Minimize(a, loss is null ? 1.0 : used);
            steps = result.Iterations;
        }
        else
        {
            used = MedianDeviation(data.Residuals(a));
            result = null!;
            for (var i = 0; i < 20; i++)
            {
                result = Minimize(a, used);
                (a, steps) = (result.State, steps + result.Iterations);
                var last = used;
                used = MedianDeviation(data.Residuals(a));
                if (Math.Abs(used - last) <= 1e-6 * last) break;
            }
        }

        a = result.State;
        var final = data.Residuals(a);
        if (deviation is null && loss is null)
            used = redundancy > 0 ? Math.Sqrt(final.Sum(p => p.Residual * p.Residual) / redundancy) : double.NaN;
        var weights = final.Select(p => loss?.GetWeight(p.Residual * p.Residual / (used * used), p.Residual.Count) ?? 1.0).ToArray();
        var steepest = family.Basis(a);
        var svd = Stack(final.Select((p, i) => Math.Sqrt(weights[i]) * p.Rates * steepest)).QR(MathNet.Numerics.LinearAlgebra.Factorization.QRMethod.Thin).R.SafeSvd();
        if (!(svd.S[family.Count - 1] > 1e-11 * svd.S[0])) throw new ArgumentException(Undetermined);
        if (redundancy <= 0 && deviation is null) used = double.NaN;
        var root = steepest * svd.VT.Transpose() * DenseMatrix.CreateDiagonal(family.Count, family.Count, i => used / svd.S[i]);

        // Back to the coordinates of the data
        var back = data.ToTarget.Inverse();
        var isProjective = family is ProjectiveFamily;
        if (isProjective && data.SourcePoints.Sum(x => Math.Sign(x * a.Row(a.RowCount - 1))) < 0) a = -a;
        var matrix = back * a * data.ToSource;
        var turn = back.KroneckerProduct(data.ToSource.Transpose());
        if (isProjective)
        {
            var size = matrix.FrobeniusNorm();
            matrix /= size;
            var unit = DenseVector.OfArray(matrix.ToRowMajorArray());
            turn = (turn - unit.OuterProduct(unit * turn)) / size;
        }

        root = turn * root;
        var residuals = final.Select((p, i) => (p.Residual / Math.Sqrt(data.Weights[i]) / data.Scale).ToArray()).ToArray();

        return new Solution(matrix, root.TransposeAndMultiply(root), residuals[..data.PointCount], residuals[data.PointCount..], weights, used / data.Scale,
            result.IsConverged, steps);
    }
}

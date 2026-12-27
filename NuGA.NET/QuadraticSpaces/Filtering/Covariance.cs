using System.Numerics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra.Double;
using MathNet.Numerics.LinearAlgebra.Factorization;
using NuGA.NET.Matrices;
using NuGA.NET.Matrices.MatrixFunctions;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Spaces;
using static NuGA.NET.QuadraticSpaces.Filtering.FilterMatrices;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// A covariance P = S·Sᵀ, stored as the square root S, and directions D about which nothing is known.
/// </summary>
/// <remarks>
/// The uncertain quantity is x = x̂ + S·u + D·c. The numbers u have the mean 0 and the variance 1 and are independent, and the
/// numbers c are completely unknown. Orthogonal transformations of u do all the work of a filter, and no covariance is
/// subtracted.
/// </remarks>
public sealed class Covariance
{
    /// <summary>A covariance from its square root.</summary>
    /// <param name="root">The matrix S, with one row for each coordinate.</param>
    /// <param name="unknown">The unknown directions as columns, or null.</param>
    public Covariance(RealMatrix root, RealMatrix? unknown = null)
    {
        if (unknown is not null && unknown.RowCount != root.RowCount)
            throw new ArgumentException("The unknown directions need one row for each coordinate.");
        if (!root.Enumerate().All(double.IsFinite) || unknown is not null && !unknown.Enumerate().All(double.IsFinite))
            throw new ArgumentException("The root must be finite.");

        Root = root;
        Unknown = unknown ?? Empty(root.RowCount);
    }

    // ----------------------------------------------------------------------------------------------- construction

    /// <summary>The covariance with a symmetric positive semidefinite matrix.</summary>
    public static Covariance FromMatrix(RealMatrix matrix)
    {
        var n = matrix.RowCount;
        if (matrix.ColumnCount != n) throw new ArgumentException("A covariance must be a square matrix.");

        var unit = new double[n];
        for (var i = 0; i < n; i++) unit[i] = matrix[i, i] > 0 ? Math.Sqrt(matrix[i, i]) : 1;
        var scaled = DenseMatrix.Create(n, n, (i, j) => matrix[i, j] / unit[i] / unit[j]);
        if (!((scaled - scaled.Transpose()).Enumerate().All(x => Math.Abs(x) <= 1e-8)))
            throw new ArgumentException("A covariance must be symmetric.");

        var evd = (0.5 * (scaled + scaled.Transpose())).Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Symmetric);
        var values = evd.EigenValues.Select(x => x.Real).ToArray();
        if (n > 0 && !(values.Min() >= -1e-10 * Math.Max(1, values.Max())))
            throw new ArgumentException("A covariance must not have negative eigenvalues.");

        // An eigenvalue below the rounding error of the matrix is zero.
        return new Covariance(Compress(DenseMatrix.Create(n, n,
            (i, j) => values[j] > 1e-15 * n ? unit[i] * evd.EigenVectors[i, j] * Math.Sqrt(values[j]) : 0)));
    }

    /// <summary>Independent coordinates with the given standard deviations.</summary>
    public static Covariance FromDeviations(params IEnumerable<double> deviations)
    {
        var s = deviations.ToArray();
        if (s.Any(x => !(x >= 0))) throw new ArgumentException("A standard deviation must not be negative.");

        return new Covariance(DenseMatrix.CreateDiagonal(s.Length, s.Length, i => s[i]));
    }

    /// <summary>Independent coordinates with the same variance.</summary>
    public static Covariance FromVariance(int dimension, double variance)
        => FromDeviations(Enumerable.Repeat(variance >= 0 ? Math.Sqrt(variance) : -1, dimension));

    /// <summary>The covariance of an exact quantity.</summary>
    public static Covariance Zero(int dimension) => new(Empty(dimension));

    /// <summary>Nothing is known about the coordinates, or about the given directions.</summary>
    public static Covariance UnknownIn(int dimension, RealMatrix? directions = null)
        => new(Empty(dimension), directions ?? DenseMatrix.CreateIdentity(dimension));

    /// <summary>The covariance of independent quantities, one after the other.</summary>
    public static Covariance Join(params IEnumerable<Covariance> parts)
    {
        var list = parts.ToArray();

        return Join(list).With(() => Join(list.Select(p => p.Current)), list);

        static Covariance Join(IEnumerable<Covariance> parts)
        {
            var list = parts.ToArray();
            var n = list.Sum(p => p.Dimension);
            var (sources, start) = (new List<NoiseSource>(), 0);
            foreach (var p in list)
            {
                foreach (var (e, m) in p.Sources)
                {
                    var whole = new DenseMatrix(n, m.ColumnCount);
                    whole.SetSubMatrix(start, 0, m);
                    sources.Add(new NoiseSource(e, whole));
                }

                start += p.Dimension;
            }

            return new Covariance(BlockDiagonal(list.Select(p => p.Root)), BlockDiagonal(list.Select(p => p.Unknown))) { Sources = sources };
        }
    }

    /// <summary>The covariance with a symmetric positive semidefinite matrix.</summary>
    public static implicit operator Covariance(RealMatrix matrix) => FromMatrix(matrix);

    /// <summary>The covariance of a noise that a filter estimates.</summary>
    internal static Covariance OfEstimate(NoiseEstimate estimate) => new(estimate.Root)
    {
        Sources = [new NoiseSource(estimate, DenseMatrix.CreateIdentity(estimate.Dimension))],
        _create = () => OfEstimate(estimate)
    };

    // -------------------------------------------------------------------------------------------- estimated noises

    private Func<Covariance>? _create;

    /// <summary>The parts M·Σ·Mᵀ that come from a <see cref="NoiseEstimate"/>. A filter uses them to improve the estimates.</summary>
    internal IReadOnlyList<NoiseSource> Sources { get; private init; } = [];

    /// <summary>The covariance with the present values of its estimated parts.</summary>
    internal Covariance Current => _create?.Invoke() ?? this;

    /// <summary>The same covariance without its <see cref="Sources"/>.</summary>
    internal Covariance Fixed => Sources.Count == 0 ? this : new Covariance(Root, Unknown);

    /// <summary>Remembers how the covariance was made, if some of the parts are estimated.</summary>
    private Covariance With(Func<Covariance> create, params ReadOnlySpan<Covariance> parts)
    {
        foreach (var p in parts)
            if (p._create is not null) _create = create;

        return this;
    }

    /// <summary>
    /// The present covariance of independent copies of an estimated noise with a number of coordinates together. Other covariances stay as
    /// they are.
    /// </summary>
    internal Covariance For(int dimension)
        => Sources.Count > 0 && Dimension < dimension && dimension % Dimension == 0
            ? Join(Enumerable.Repeat(Current, dimension / Dimension)) : Current;

    private IReadOnlyList<NoiseSource> MapSources(Func<RealMatrix, RealMatrix> map)
        => Sources.Count == 0 ? Sources : Sources.Select(s => s with { Matrix = map(s.Matrix) }).ToArray();

    // ------------------------------------------------------------------------------------------------- properties

    /// <summary>The square root S.</summary>
    public RealMatrix Root { get; }

    /// <summary>The unknown directions D, as columns.</summary>
    public RealMatrix Unknown { get; }

    /// <summary>The number of coordinates.</summary>
    public int Dimension => Root.RowCount;

    /// <summary>False if nothing is known about some direction.</summary>
    public bool IsFinite => Unknown.ColumnCount == 0;

    /// <summary>The matrix S·Sᵀ.</summary>
    /// <exception cref="InvalidOperationException">A direction is unknown.</exception>
    public RealMatrix Matrix => !IsFinite
        ? throw new InvalidOperationException("The covariance has directions about which nothing is known.")
        : Root.ColumnCount == 0 ? new DenseMatrix(Dimension, Dimension) : Root.TransposeAndMultiply(Root);

    /// <summary>The standard deviation of each coordinate, infinite if an unknown direction moves it.</summary>
    public double[] Deviations
    {
        get
        {
            var (d, size) = (RowNorms(Root), RowNorms(Unknown));
            var limit = 1e-12 * size.DefaultIfEmpty(0).Max();

            return d.Select((x, i) => size[i] > limit ? double.PositiveInfinity : x).ToArray();
        }
    }

    // ------------------------------------------------------------------------------------------------- operations

    /// <summary>The covariance of f(x) for the linear map f of an outermorphism.</summary>
    public Covariance Map<TInSpace, TOutSpace>(Outermorphism<TInSpace, TOutSpace> map)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase => Map(map.Matrix);

    /// <summary>The covariance of F·x.</summary>
    public Covariance Map(RealMatrix matrix)
    {
        var root = Root.ColumnCount == 0 ? Empty(matrix.RowCount) : Compress(matrix * Root);
        var sources = MapSources(m => matrix * m);
        if (IsFinite) return new Covariance(root) { Sources = sources }.With(() => Current.Map(matrix), this);

        // The directions that F removes, or that become dependent, leave the list.
        var unknown = matrix * Unknown;
        var size = (matrix.PointwiseAbs() * Unknown.PointwiseAbs()).FrobeniusNorm();
        var svd = unknown.SafeSvd();
        var rank = svd.S.Count(s => s > 1e-13 * size);
        if (rank < unknown.ColumnCount)
            unknown = rank == 0 ? Empty(matrix.RowCount)
                : DenseMatrix.Create(matrix.RowCount, rank, (i, j) => svd.U[i, j] * svd.S[j]);
        unknown = WithoutRounding(unknown, matrix.PointwiseAbs().Multiply(DenseVector.OfArray(RowNorms(Unknown))).ToArray());

        return new Covariance(root, unknown) { Sources = sources }.With(() => Current.Map(matrix), this);
    }

    /// <summary>The covariance of the sum of two independent quantities.</summary>
    public Covariance Plus(Covariance other)
    {
        var unknown = Beside(Unknown, other.Unknown);
        if (!IsFinite && !other.IsFinite) unknown = UnknownIn(Dimension, unknown).Map(DenseMatrix.CreateIdentity(Dimension)).Unknown;

        return new Covariance(Compress(Beside(Root, other.Root)), unknown) { Sources = Sources.Count + other.Sources.Count == 0 ? [] : [.. Sources, .. other.Sources] }
            .With(() => Current.Plus(other.Current), this, other);
    }

    /// <summary>The covariance of some of the coordinates.</summary>
    public Covariance Block(int start, int count)
        => Map(DenseMatrix.Create(count, Dimension, (i, j) => j == start + i ? 1 : 0));

    /// <summary>The covariance with some of the rows.</summary>
    internal Covariance Rows(int[] rows)
    {
        return new Covariance(Choose(Root)) { Sources = MapSources(Choose) };

        RealMatrix Choose(RealMatrix a) => DenseMatrix.Create(rows.Length, a.ColumnCount, (i, j) => a[rows[i], j]);
    }

    /// <summary>The covariance after a multiplication of each coordinate by a factor, with the rows of the present root.</summary>
    internal Covariance ScaleRows(double[] factors)
    {
        return new Covariance(Scale(Root), Scale(Unknown)) { Sources = MapSources(Scale) };

        RealMatrix Scale(RealMatrix a) => DenseMatrix.Create(a.RowCount, a.ColumnCount, (i, j) => factors[i] * a[i, j]);
    }

    /// <summary>
    /// The number eᵀ·P⁻¹·e. Unknown directions count as zero. The result is infinite if the error leaves the range of P.
    /// </summary>
    public double NormalizedSquare(RealVector error)
    {
        var c = new Conditioning(this, DenseMatrix.CreateIdentity(Dimension), Zero(Dimension));

        return c.TryWhiten(error, error.PointwiseAbs(), out var y) ? y.DotProduct(y) : double.PositiveInfinity;
    }

    /// <summary>
    /// A matrix W with |W·e|² = eᵀ·P⁻¹·e. It has no rows for unknown directions, which count as zero.
    /// </summary>
    /// <exception cref="InvalidOperationException">Some direction is exact.</exception>
    public RealMatrix GetWhitening()
    {
        var size = RowNorms(Beside(Root, Unknown));
        if (size.Length == 0 || size.Any(s => s == 0)) throw Exact();

        var scale = DenseMatrix.CreateDiagonal(Dimension, Dimension, i => 1 / size[i]);
        RealMatrix rest = scale;
        if (!IsFinite)
        {
            var svd = (scale * Unknown).SafeSvd();
            var rank = svd.S.Count(s => s > 1e-13);
            if (rank == Dimension) return DenseMatrix.OfArray(new double[0, Dimension]);

            rest = svd.U.SubMatrix(0, Dimension, rank, Dimension - rank).TransposeThisAndMultiply(scale);
        }

        var root = Root.ColumnCount == 0 ? Empty(rest.RowCount) : Compress(rest * Root);
        if (root.ColumnCount < rest.RowCount || root.SafeSvd().S.Min() <= 1e-13) throw Exact();

        return SolveLower(root, rest);

        static InvalidOperationException Exact() => new("An exact direction has no weight.");
    }

    /// <inheritdoc />
    public override string ToString() => $"Covariance(deviations = [{string.Join(", ", Deviations.Select(d => d.ToString("g4")))}])";
}

/// <summary>Small matrix helpers of the filters.</summary>
internal static class FilterMatrices
{
    public static RealMatrix Empty(int rows) => new DenseMatrix(rows, 0);

    public static RealMatrix Identity(int n) => DenseMatrix.CreateIdentity(n);

    /// <summary>
    /// The unknown directions without the rows that are only rounding errors. A later measurement would count such a row as a direction that it sees.
    /// </summary>
    /// <param name="unknown">The directions, in the columns</param>
    /// <param name="size">The size of the numbers whose sum is a row</param>
    public static RealMatrix WithoutRounding(RealMatrix unknown, double[] size)
    {
        var norms = RowNorms(unknown);
        return norms.Zip(size).Any(x => x.First <= 1e-13 * x.Second)
            ? DenseMatrix.Create(unknown.RowCount, unknown.ColumnCount, (i, j) => norms[i] <= 1e-13 * size[i] ? 0 : unknown[i, j]) : unknown;
    }

    public static double[] RowNorms(RealMatrix a)
    {
        var sum = new double[a.RowCount];
        for (var j = 0; j < a.ColumnCount; j++)
            for (var i = 0; i < a.RowCount; i++)
                sum[i] += a[i, j] * a[i, j];
        for (var i = 0; i < sum.Length; i++) sum[i] = Math.Sqrt(sum[i]);

        return sum;
    }

    /// <summary>The numbers, with 1 in place of zero.</summary>
    public static double[] Positive(double[] x) => x.Select(v => v > 0 ? v : 1).ToArray();

    public static RealMatrix Beside(params RealMatrix[] parts)
    {
        var used = parts.Where(p => p.ColumnCount > 0).ToArray();

        return used.Length switch { 0 => Empty(parts[0].RowCount), 1 => used[0], _ => used.Skip(1).Aggregate(used[0], (a, b) => a.Append(b)) };
    }

    public static RealMatrix BlockDiagonal(IEnumerable<RealMatrix> parts)
    {
        var list = parts.ToArray();
        var result = new DenseMatrix(list.Sum(p => p.RowCount), list.Sum(p => p.ColumnCount));
        var (row, column) = (0, 0);
        foreach (var p in list)
        {
            if (p.ColumnCount > 0 && p.RowCount > 0) result.SetSubMatrix(row, column, p);
            (row, column) = (row + p.RowCount, column + p.ColumnCount);
        }

        return result;
    }

    /// <summary>The product, also for a matrix without columns.</summary>
    public static RealMatrix Times(RealMatrix a, RealMatrix b)
        => a.ColumnCount == 0 || b.ColumnCount == 0 ? new DenseMatrix(a.RowCount, b.ColumnCount) : a * b;

    public static RealVector Times(RealMatrix a, RealVector b) => a.ColumnCount == 0 ? new DenseVector(a.RowCount) : a * b;

    /// <summary>A lower triangular matrix with at most n columns and the same product S·Sᵀ.</summary>
    public static RealMatrix Compress(RealMatrix root)
    {
        if (root.RowCount == 0 || root.ColumnCount == 0) return Empty(root.RowCount);

        var (_, r) = Reflect(root.Transpose().ToArray(), false, out _);
        var k = Math.Min(root.RowCount, root.ColumnCount);

        return DenseMatrix.Create(root.RowCount, k, (i, j) => j > i ? 0 : r[j, j] < 0 ? -r[j, i] : r[j, i]);
    }

    /// <summary>The Householder decomposition A·Π = Q·R, with the largest remaining column first if it uses pivots.</summary>
    /// <returns>The orthogonal or unitary matrix Q, or null without pivots, and R.</returns>
    public static (T[,]? Q, T[,] R) Reflect<T>(T[,] a, bool usesPivots, out int[] order) where T : struct, INumberBase<T>
    {
        var (m, n) = (a.GetLength(0), a.GetLength(1));
        order = Enumerable.Range(0, n).ToArray();
        T[,]? q = null;
        if (usesPivots)
        {
            q = new T[m, m];
            for (var i = 0; i < m; i++) q[i, i] = T.One;
        }

        var v = new T[m];
        for (var k = 0; k < Math.Min(m, n); k++)
        {
            if (usesPivots)
            {
                var (best, size) = (k, -1d);
                for (var j = k; j < n; j++)
                {
                    var s = 0d;
                    for (var i = k; i < m; i++) s += ScalarMath.Square(a[i, j]);
                    if (s > size * (1 + 1e-14)) (best, size) = (j, s);
                }

                if (best != k)
                {
                    for (var i = 0; i < m; i++) (a[i, k], a[i, best]) = (a[i, best], a[i, k]);
                    (order[k], order[best]) = (order[best], order[k]);
                }
            }

            var max = 0d;
            for (var i = k; i < m; i++) max = Math.Max(max, ScalarMath.Abs(a[i, k]));
            if (max < 1e-300)
            {
                // The reciprocal of such a number can be infinite.
                for (var i = k + 1; i < m; i++) a[i, k] = T.Zero;
                continue;
            }

            if (k == m - 1) continue;

            var sum = 0d;
            for (var i = k; i < m; i++)
            {
                v[i] = ScalarMath.Scale(a[i, k], 1 / max);
                sum += ScalarMath.Square(v[i]);
            }

            // The sign of the first entry, or its direction in the complex plane.
            var first = ScalarMath.Abs(v[k]);
            var hasSign = first > 1e-300;
            var root = ScalarMath.Scale(hasSign ? -v[k] : T.One, Math.Sqrt(sum) / (hasSign ? first : 1));
            var factor = 1 / (sum + first * Math.Sqrt(sum));
            v[k] -= root;
            for (var j = k + 1; j < n; j++)
            {
                var dot = T.Zero;
                for (var i = k; i < m; i++) dot += ScalarMath.Conjugate(v[i]) * a[i, j];
                dot = ScalarMath.Scale(dot, factor);
                for (var i = k; i < m; i++) a[i, j] -= dot * v[i];
            }

            a[k, k] = ScalarMath.Scale(root, max);
            for (var i = k + 1; i < m; i++) a[i, k] = T.Zero;
            if (q is null) continue;

            for (var i = 0; i < m; i++)
            {
                var dot = T.Zero;
                for (var j = k; j < m; j++) dot += q[i, j] * v[j];
                dot = ScalarMath.Scale(dot, factor);
                for (var j = k; j < m; j++) q[i, j] -= dot * ScalarMath.Conjugate(v[j]);
            }
        }

        return (q, a);
    }

    /// <summary>
    /// A matrix W with Wᵀ·W = (P + diag(floor²))⁻¹, without the unknown directions.
    /// </summary>
    public static RealMatrix FlooredFactor(Covariance p, double[] floor)
    {
        var n = p.Dimension;
        var root = Compress(Beside(p.Root, DenseMatrix.CreateDiagonal(n, n, i => floor[i])));
        var w = SolveLower(root, Identity(n));
        if (p.IsFinite) return w;

        var q = (w * p.Unknown).QR(QRMethod.Thin).Q;

        return w - q * q.TransposeThisAndMultiply(w);
    }

    /// <summary>The solution of L·X = B with a lower triangular matrix L.</summary>
    public static RealMatrix SolveLower(RealMatrix lower, RealMatrix b)
    {
        var x = b.ToArray();
        for (var c = 0; c < b.ColumnCount; c++)
            for (var i = 0; i < b.RowCount; i++)
            {
                var sum = x[i, c];
                for (var j = 0; j < i; j++) sum -= lower[i, j] * x[j, c];
                x[i, c] = sum / lower[i, i];
            }

        return DenseMatrix.OfArray(x);
    }

    /// <summary>(exp(A) − 1)/A.</summary>
    public static RealMatrix Phi(RealMatrix a) => ExpAndPhi(a).Phi;

    /// <summary>exp(A) and (exp(A) − 1)/A.</summary>
    public static (RealMatrix Exp, RealMatrix Phi) ExpAndPhi(RealMatrix a)
    {
        var n = a.RowCount;
        var block = new DenseMatrix(2 * n, 2 * n);
        block.SetSubMatrix(0, 0, a);
        for (var i = 0; i < n; i++) block[i, n + i] = 1;

        var e = block.ExpViaPade().Result;

        return (e.SubMatrix(0, n, 0, n), e.SubMatrix(0, n, n, n));
    }
}

/// <summary>The operations that real and complex numbers share. The type is known to the compiler, so that nothing is boxed.</summary>
internal static class ScalarMath
{
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double Square<T>(T x) where T : struct
        => typeof(T) == typeof(double) ? (double)(object)x * (double)(object)x : Real((Complex)(object)x * Complex.Conjugate((Complex)(object)x));

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double Abs<T>(T x) where T : struct => typeof(T) == typeof(double) ? Math.Abs((double)(object)x) : ((Complex)(object)x).Magnitude;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static T Conjugate<T>(T x) where T : struct => typeof(T) == typeof(double) ? x : (T)(object)Complex.Conjugate((Complex)(object)x);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static T Scale<T>(T x, double factor) where T : struct
        => typeof(T) == typeof(double) ? (T)(object)((double)(object)x * factor) : (T)(object)((Complex)(object)x * factor);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double Real<T>(T x) where T : struct => typeof(T) == typeof(double) ? (double)(object)x : ((Complex)(object)x).Real;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static T Create<T>(Complex x) where T : struct => typeof(T) == typeof(double) ? (T)(object)x.Real : (T)(object)x;
}

/// <summary>The measurement z = H·x + v of the uncertain quantity x = x̂ + S·u + D·c.</summary>
internal sealed class Conditioning
{
    private readonly double[] _scale;
    private readonly RealMatrix? _first; // the part of the shift that determines unknown directions
    private readonly RealMatrix? _rest; // the combinations of the measurements without unknown directions, or null for all
    private readonly int[] _order;
    private readonly double[,] _triangle;
    private readonly RealMatrix _along;
    private readonly int _unknownRank;

    /// <summary>Uses a measurement.</summary>
    /// <param name="prior">The covariance of x.</param>
    /// <param name="h">The matrix H.</param>
    /// <param name="noise">The covariance of v.</param>
    /// <param name="shared">The derivative of the measurement by u, if it is not H·S.</param>
    public Conditioning(Covariance prior, RealMatrix h, Covariance noise, RealMatrix? shared = null)
    {
        if (!noise.IsFinite) throw new ArgumentException("The noise must have a finite covariance.");

        var (n, m, r) = (prior.Dimension, h.RowCount, noise.Root);
        var absolute = h.PointwiseAbs();
        var seen = shared ?? Times(h, prior.Root);
        // Rows of size 1. The size is the one before any cancellation, so a small remainder counts as zero.
        var size = shared is null ? absolute.Multiply(DenseVector.OfArray(RowNorms(prior.Root))).ToArray() : RowNorms(shared);
        var noiseSize = RowNorms(r);
        var a = DenseMatrix.OfMatrix(Beside(seen, r));
        var s = DenseMatrix.OfMatrix(Beside(prior.Root, new DenseMatrix(n, r.ColumnCount)));
        RealMatrix unknown = prior.Unknown;
        var b = Times(h, unknown);
        var unknownSize = absolute.Multiply(DenseVector.OfArray(RowNorms(unknown))).ToArray();
        var unknownNorm = RowNorms(b);
        _scale = new double[m];
        var hasUnknown = false;
        for (var i = 0; i < m; i++)
        {
            var isSeen = unknownNorm[i] > 1e-12 * unknownSize[i];
            hasUnknown |= isSeen;
            if (!isSeen && b.ColumnCount > 0) b.ClearRow(i);
            _scale[i] = isSeen ? unknownSize[i] : size[i] + noiseSize[i];
            if (!(_scale[i] > 0)) _scale[i] = 1;
            for (var j = 0; j < a.ColumnCount; j++) a[i, j] /= _scale[i];
            for (var j = 0; j < b.ColumnCount; j++) b[i, j] /= _scale[i];
        }

        if (hasUnknown)
        {
            var svd = b.SafeSvd();
            var rank = svd.S.Count(t => t > 1e-12);
            var v = svd.VT.Transpose();
            var u = svd.U;
            _first = unknown * DenseMatrix.Create(v.RowCount, rank, (i, j) => v[i, j] / svd.S[j]) * u.SubMatrix(0, m, 0, rank).Transpose();
            _rest = m > rank ? u.SubMatrix(0, m, rank, m - rank).Transpose() : new DenseMatrix(0, m);
            if (a.ColumnCount > 0)
            {
                s = DenseMatrix.OfMatrix(s - _first * a);
                a = m > rank ? DenseMatrix.OfMatrix(_rest * a) : new DenseMatrix(0, a.ColumnCount);
            }
            else a = new DenseMatrix(m - rank, 0);

            unknown = rank < v.RowCount ? WithoutRounding(unknown * v.SubMatrix(0, v.RowCount, rank, v.RowCount - rank), RowNorms(unknown)) : Empty(n);
            for (var i = 0; i < rank; i++) LogVolume += Math.Log(svd.S[i]);
            _unknownRank = rank;
        }

        var k = a.ColumnCount;
        var (q, triangle) = Reflect(a.Transpose().ToArray(), true, out _order);
        _triangle = triangle;
        while (Rank < Math.Min(k, a.RowCount) && Math.Abs(triangle[Rank, Rank]) > 1e-14 * Math.Max(k, m)) Rank++;

        var turned = k == 0 ? Empty(n) : s * DenseMatrix.OfArray(q!);
        _along = Rank == 0 ? Empty(n) : turned.SubMatrix(0, n, 0, Rank);
        Posterior = new Covariance(k == Rank ? Empty(n) : Compress(turned.SubMatrix(0, n, Rank, k - Rank)), unknown);
        for (var i = 0; i < Rank; i++) LogVolume += Math.Log(Math.Abs(triangle[i, i]));
        LogVolume += hasUnknown || Rank == m ? _scale.Sum(Math.Log) : _order.Take(Rank).Sum(i => Math.Log(_scale[i]));
    }

    /// <summary>The number of independent measured numbers that can be compared with the prediction.</summary>
    public int Rank { get; }

    /// <summary>The covariance of x after the measurement.</summary>
    public Covariance Posterior { get; }

    private double LogVolume { get; }

    private double[] Reduce(RealVector innovation)
    {
        var e = DenseVector.Create(_scale.Length, i => innovation[i] / _scale[i]);

        return (_rest is null ? e : _rest.RowCount == 0 ? new DenseVector(0) : _rest * e).ToArray();
    }

    private double[] Solve(double[] e)
    {
        var y = new double[Rank];
        for (var i = 0; i < Rank; i++)
        {
            var sum = e[_order[i]];
            for (var j = 0; j < i; j++) sum -= _triangle[j, i] * y[j];
            y[i] = sum / _triangle[i, i];
        }

        return y;
    }

    /// <summary>
    /// The matrix W that whitens an innovation. Wᵀ·W is the inverse of the covariance of the innovation, without the directions about which
    /// nothing was known before.
    /// </summary>
    public RealMatrix GetWhiteningMatrix()
        => DenseMatrix.OfColumnArrays(Enumerable.Range(0, _scale.Length).Select(j => Solve(Reduce(new DenseVector(_scale.Length) { [j] = 1 }))));

    /// <summary>
    /// The innovation in units of its standard deviations. The result is false if exact parts of the measurement contradict each
    /// other or the state.
    /// </summary>
    /// <param name="innovation">The measurement minus its prediction.</param>
    /// <param name="size">The size of the numbers whose difference is the innovation.</param>
    /// <param name="whitened">The independent numbers with variance 1.</param>
    public bool TryWhiten(RealVector innovation, RealVector size, out RealVector whitened)
    {
        var e = Reduce(innovation);
        var y = Solve(e);
        whitened = DenseVector.Create(Rank, i => y[i]);
        var full = 0d;
        for (var i = 0; i < _scale.Length; i++) full += Math.Pow((size[i] + Math.Abs(innovation[i])) / _scale[i], 2);
        var limit = 1e-8 * Math.Sqrt(full);
        for (var i = Rank; i < e.Length; i++)
        {
            var left = e[_order[i]];
            for (var j = 0; j < Rank; j++) left -= _triangle[j, i] * y[j];
            if (!(Math.Abs(left) <= limit)) return false;
        }

        return true;
    }

    /// <inheritdoc cref="TryWhiten" />
    /// <exception cref="InvalidOperationException">Exact parts contradict each other.</exception>
    public RealVector Whiten(RealVector innovation, RealVector size) => TryWhiten(innovation, size, out var y) ? y : throw Contradiction();

    public static InvalidOperationException Contradiction()
        => new("An exact measurement contradicts the state or another exact measurement.");

    /// <summary>The change of the estimate.</summary>
    public RealVector Shift(RealVector innovation, RealVector whitened)
    {
        var d = Times(_along, whitened);

        return _first is null ? d : d + _first * DenseVector.Create(_scale.Length, i => innovation[i] / _scale[i]);
    }

    /// <summary>The matrix K with shift = K·innovation.</summary>
    public RealMatrix GetGain()
    {
        var m = _scale.Length;
        var k = new DenseMatrix(_along.RowCount, m);
        for (var j = 0; j < m; j++)
        {
            var unit = new DenseVector(m) { [j] = 1 };
            TryWhiten(unit, unit, out var y);
            k.SetColumn(j, Shift(unit, y));
        }

        return k;
    }

    /// <summary>
    /// The logarithm of the density of the measurement. A direction about which nothing was known before has no finite density,
    /// and its infinite constant is left out.
    /// </summary>
    public double GetLogLikelihood(RealVector whitened)
        => -0.5 * (whitened.DotProduct(whitened) + (Rank + _unknownRank) * Math.Log(2 * Math.PI)) - LogVolume;
}

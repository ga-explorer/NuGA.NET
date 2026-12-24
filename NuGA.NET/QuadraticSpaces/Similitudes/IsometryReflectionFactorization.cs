using System.Numerics;
using System.Runtime.InteropServices;
using MathNet.Numerics;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.Matrices.MatrixFunctions;
using NuGA.NET.Scalars;

namespace NuGA.NET.QuadraticSpaces.Similitudes
{
    /// <summary>
    /// Factors a metric isometry into the smallest number of reflections. Every space uses this kernel. It works in
    /// canonical coordinates, where the metric is M = diag(η) with entries ±1 and 0, and it returns normals with
    /// A = H(n₀)·H(n₁)⋯.
    /// <para>
    /// <b>How many reflections are needed.</b> Let r = rank(A − I), and let d be the dimension of the part of im(A − I)
    /// that lies in the radical of the metric. The smallest number of reflections is r + d, or r + d + 2 if A ≠ I and the
    /// span of the normals is totally isotropic. For a non-degenerate metric d = 0, and this is Scherk's theorem, the sharp
    /// form of the Cartan–Dieudonné theorem. The minimum is at most the dimension n, with one exception: a translation
    /// along a null direction in the signature (1, 1, 1) needs 4 reflections, with n = 3.
    /// </para>
    /// <para>
    /// <b>Algorithm.</b> (1) Elimination: the normal A·eⱼ − eⱼ maps A·eⱼ to eⱼ and lowers the rank of A − I by one. The column
    /// with the best pivot is used in each step. This is always sufficient for a definite metric. (2) Schur form: if a
    /// pivot is almost null, the kernel uses A = I − U·S⁻¹·Uᵀ·M, where U is an orthonormal basis of the span of the normals
    /// and S + Sᵀ = Uᵀ·M·U. A basis in which S is triangular consists of reflection normals. The real Schur form gives such
    /// a basis up to 2×2 blocks, and each block is split into two normals. (3) If the map cannot be reproduced accurately,
    /// or if S is skew, one reflection in a basis vector is split off first. This is only done while the number of
    /// reflections stays at most n.
    /// </para>
    /// <para>
    /// The product of the normals is compared with A before a result of an indefinite or degenerate metric is accepted.
    /// </para>
    /// </summary>
    internal static class IsometryReflectionFactorization
    {
        private const double Epsilon = Float64Utils.MachineEpsilon;
        private const int MixingTries = 12;
        private const int MaxSplitVectors = 8;
        private static readonly double SqrtEpsilon = Math.Sqrt(Epsilon);

        /// <summary>
        /// Returns normals n₀, n₁, … with A = H(n₀)·H(n₁)⋯ for an isometry A of diag(η). The list has the smallest possible
        /// length, unless that would lose accuracy and a longer list with at most n normals does not. It is longer than n
        /// only if no shorter list reproduces A to about √ε·‖A‖.
        /// </summary>
        /// <param name="a">Column-major entries of the isometry. They are not changed.</param>
        /// <param name="eta">Diagonal of M, with entries ±1 and 0.</param>
        /// <param name="dim">Dimension n of the space.</param>
        /// <param name="nullTolerance">Normals with |⟨n, n⟩| ≤ nullTolerance·‖n‖² are not used, because similitudes reject them.</param>
        /// <exception cref="ArgumentException">The matrix has a NaN or infinite entry.</exception>
        /// <exception cref="InvalidOperationException">The matrix is not an isometry, or does not fix the radical.</exception>
        public static List<double[]> Factorize(ReadOnlySpan<double> a, ReadOnlySpan<double> eta, int dim, double nullTolerance = 0.0)
        {
            foreach (var value in a)
                if (!double.IsFinite(value))
                    throw new ArgumentException("Matrix contains NaN or infinity.", nameof(a));

            // The non-radical coordinates come first in the working order, so that they are contiguous.
            var order = new int[dim];
            var regularCount = 0;
            for (var i = 0; i < dim; i++)
                if (eta[i] != 0.0) order[regularCount++] = i;

            var filled = regularCount;
            for (var i = 0; i < dim; i++)
                if (eta[i] == 0.0) order[filled++] = i;

            for (var t = regularCount; t < dim; t++)
                CheckRadicalColumn(a.Slice(order[t] * dim, dim), order[t]);

            if (regularCount == 0)
                return [];

            var signs = new double[regularCount];
            for (var t = 0; t < regularCount; t++)
                signs[t] = eta[order[t]];

            // The n × m matrix of the non-radical columns. The radical columns are known: they are unit vectors.
            var map = new double[dim * regularCount];
            for (var c = 0; c < regularCount; c++)
            {
                var column = a.Slice(order[c] * dim, dim);
                for (var r = 0; r < dim; r++)
                    map[c * dim + r] = column[order[r]];
            }

            // Rescaling the radical coordinates is a symmetry of the metric. It keeps far translations well scaled.
            var radicalScale = 1.0;
            for (var c = 0; c < regularCount; c++)
                for (var r = regularCount; r < dim; r++)
                    radicalScale = Math.Max(radicalScale, Math.Abs(map[c * dim + r]));

            if (radicalScale > 1.0)
                for (var c = 0; c < regularCount; c++)
                    for (var r = regularCount; r < dim; r++)
                        map[c * dim + r] /= radicalScale;

            // The deviation of the columns from ⟨aⱼ, aⱼ⟩ = ηⱼ measures the errors of the input.
            var norm = 1.0;
            var defect = 0.0;
            for (var c = 0; c < regularCount; c++)
            {
                var column = map.AsSpan(c * dim, dim);
                norm = Math.Max(norm, Dot(column, column));
                defect = Math.Max(defect, Math.Abs(WeightedSquares(signs, column[..regularCount]) - signs[c]));
            }

            norm = Math.Sqrt(norm);
            var noise = 2.0 * Math.Sqrt(dim) * defect / norm;
            var tolerance = 8.0 * Epsilon * dim * norm + noise;
            var acceptedError = Math.Min((16.0 * Epsilon * dim * norm + 4.0 * noise) * norm, 1e-2 * norm);

            var isDefinite = regularCount == dim && Array.TrueForAll(signs, d => d == signs[0]);
            var normals = Eliminate((double[])map.Clone(), signs, dim, tolerance, Math.Min(0.1, 1.0 / norm));
            if (normals is null || !isDefinite)
                normals = Search(new Candidates(map, signs, dim, norm, acceptedError, radicalScale, nullTolerance), tolerance, normals);

            // Undo the scaling and the reordering.
            for (var k = 0; k < normals.Count; k++)
            {
                var normal = new double[dim];
                for (var r = 0; r < dim; r++)
                    normal[order[r]] = r < regularCount ? normals[k][r] : normals[k][r] * radicalScale;

                normals[k] = normal;
            }

            return normals;
        }

        private static void CheckRadicalColumn(ReadOnlySpan<double> column, int index)
        {
            var deviationSq = 0.0;
            var normSq = 0.0;
            for (var i = 0; i < column.Length; i++)
            {
                var delta = i == index ? column[i] - 1.0 : column[i];
                normSq += column[i] * column[i];
                deviationSq += delta * delta;
            }

            if (Math.Sqrt(deviationSq) > SqrtEpsilon * Math.Max(1.0, Math.Sqrt(normSq)))
                throw new InvalidOperationException(
                    "Cannot decompose isometry: it does not fix the radical (null) subspace pointwise; such maps are not products of reflections.");
        }

        /// <summary>
        /// Pivoted reduction to the identity with one reflection per step. Returns null if the best pivot is almost null,
        /// that is, if |⟨n, n⟩| is below minQuality·‖n‖².
        /// </summary>
        /// <param name="map">The n × m matrix of the non-radical columns, overwritten.</param>
        /// <param name="signs">The m non-zero entries of η.</param>
        /// <param name="n">Dimension.</param>
        /// <param name="tolerance">Columns closer than this to their unit vector are treated as fixed.</param>
        /// <param name="minQuality">Smallest accepted |⟨n, n⟩|/‖n‖².</param>
        private static List<double[]>? Eliminate(double[] map, double[] signs, int n, double tolerance, double minQuality)
        {
            var m = signs.Length;
            var toleranceSq = tolerance * tolerance;
            var normals = new List<double[]>(m);

            // Positions 0..t−1 are done. index[p] is the coordinate that is now at the position p.
            var index = new int[n];
            for (var i = 0; i < n; i++) index[i] = i;
            var active = (double[])signs.Clone();
            var normal = new double[n];
            var coNormal = new double[m];

            for (var t = 0; t < m; t++)
            {
                var pivot = -1;
                double pivotHead = 0.0, pivotMetric = 0.0, pivotSize = 0.0, bestScore = 0.0, largest = 0.0, largestRegular = 0.0;

                for (var c = t; c < m; c++)
                {
                    var column = map.AsSpan(c * n, n);
                    var head = column[c];
                    var sign = active[c];

                    column[c] = 0.0;
                    var regular = column[t..m];
                    var tailMetric = WeightedSquares(active.AsSpan(t, m - t), regular);
                    var tailRegular = Dot(regular, regular);
                    var tailRadical = Dot(column[m..], column[m..]);
                    column[c] = head;

                    // aⱼⱼ − 1, without cancellation for aⱼⱼ near 1: ηⱼ·(aⱼⱼ² − 1) = −tailMetric.
                    var dj = head > 0.0 ? -sign * tailMetric / (head + 1.0) : head - 1.0;
                    var q = sign * dj * dj + tailMetric;
                    var size = dj * dj + tailRegular + tailRadical;

                    largest = Math.Max(largest, size);
                    largestRegular = Math.Max(largestRegular, dj * dj + tailRegular);

                    var score = size > toleranceSq ? q * q / size : 0.0;
                    if (score > bestScore || pivot < 0)
                        (pivot, pivotHead, pivotMetric, pivotSize, bestScore) = (c, dj, q, size, score);
                }

                if (!(largest > toleranceSq))
                    return normals;

                if (!(Math.Abs(pivotMetric) >= minQuality * pivotSize) || pivotMetric == 0.0)
                {
                    // What is left may be a translation x + z·⟨w, x⟩, which is a product of two reflections.
                    if (n - m != 1 || largestRegular > toleranceSq)
                        return null;

                    var first = new double[n];
                    var qw = 0.0;
                    var ww = 0.0;
                    for (var c = t; c < m; c++)
                    {
                        var w = map[c * n + m] * active[c];
                        first[index[c]] = w;
                        ww += w * w;
                        qw += active[c] * w * w;
                    }

                    if (!(Math.Abs(qw) >= minQuality * ww) || qw == 0.0)
                        return null;

                    var scale = 1.0 / Math.Sqrt(Math.Abs(qw));
                    for (var i = 0; i < m; i++) first[i] *= scale;
                    var second = (double[])first.Clone();
                    first[m] = 0.25 * qw * scale;
                    second[m] = -0.25 * qw * scale;
                    normals.Add(first);
                    normals.Add(second);
                    return normals;
                }

                // Move the pivot to the position t, in the rows and in the columns.
                if (pivot != t)
                {
                    for (var i = t; i < n; i++)
                        (map[t * n + i], map[pivot * n + i]) = (map[pivot * n + i], map[t * n + i]);
                    for (var c = t; c < m; c++)
                        (map[c * n + t], map[c * n + pivot]) = (map[c * n + pivot], map[c * n + t]);
                    (index[t], index[pivot]) = (index[pivot], index[t]);
                    (active[t], active[pivot]) = (active[pivot], active[t]);
                }

                var inverse = 1.0 / Math.Sqrt(Math.Abs(pivotMetric));
                normal[t] = pivotHead * inverse;
                for (var i = t + 1; i < n; i++) normal[i] = map[t * n + i] * inverse;
                for (var i = t; i < m; i++) coNormal[i] = active[i] * normal[i];

                // Column t becomes a unit vector, and so does row t, because the reduced map is an isometry.
                var factor = pivotMetric > 0.0 ? -2.0 : 2.0;
                for (var c = t + 1; c < m; c++)
                {
                    var column = map.AsSpan(c * n, n);
                    var overlap = Dot(coNormal.AsSpan(t, m - t), column[t..m]);
                    if (overlap != 0.0)
                        AddScaled(column[t..], factor * overlap, normal.AsSpan(t));
                }

                var result = new double[n];
                for (var i = t; i < n; i++) result[index[i]] = normal[i];
                normals.Add(result);
            }

            return normals;
        }

        /// <summary>
        /// Looks for an accurate factorisation with at most n reflections, and with more only if there is none.
        /// </summary>
        private static List<double[]> Search(Candidates search, double tolerance, List<double[]>? normals)
        {
            var (map, n, norm) = (search.Map, search.Dimensions, search.Norm);
            search.Offer(normals);

            if (!search.IsDone)
                search.AddSchur(map, null, tolerance, n);

            if (!search.IsDone)
                search.AddSplit(tolerance, n);

            if (!search.IsDone && !(search.Error <= SqrtEpsilon * norm))
            {
                // Treat smaller deviations from the identity as zero, and only then allow more than n reflections.
                search.AddSchur(map, null, SqrtEpsilon * norm, n);
                if (!(search.Error <= SqrtEpsilon * norm))
                    search.AddSplit(tolerance, n + 2);
            }

            // For norm > 1e12 the rounding errors allow any result, so an error above 1% of the norm is never accepted.
            var limit = Math.Min(1e-2 * norm, Math.Max(1e-4 * norm, 100.0 * search.AcceptedError));
            if (search.Normals is not null && search.Error <= limit)
                return search.Normals;

            throw new InvalidOperationException(
                norm * norm * Epsilon > 1.0
                    ? $"Cannot decompose isometry: its condition number (about {norm * norm:E1}) exceeds 1/ε, so it cannot be factorized into reflections in double precision."
                    : search.Normals is null && search.HasNullNormals
                        ? "Cannot decompose isometry: a reflection normal is null to working precision, for example because of a very long translation."
                        : "Cannot decompose isometry: the input is not a metric isometry.");
        }

        /// <summary>Keeps the most accurate factorisation found so far.</summary>
        private sealed class Candidates(
            double[] map, double[] signs, int n, double norm, double acceptedError, double radicalScale, double nullTolerance)
        {
            public double[] Map => map;

            public int Dimensions => n;

            public double Norm => norm;

            public double AcceptedError => acceptedError;

            private readonly double[] _product = new double[map.Length];

            public List<double[]>? Normals { get; private set; }

            public double Error { get; private set; } = double.PositiveInfinity;

            /// <summary>True if a factorisation was not kept because one of its normals is almost null.</summary>
            public bool HasNullNormals { get; private set; }

            public bool IsDone => Error <= acceptedError;

            /// <summary>Keeps the normals if their product is closer to the map than all earlier ones.</summary>
            public void Offer(List<double[]>? normals)
            {
                if (normals is null) return;

                if (normals.Exists(IsNull))
                {
                    HasNullNormals = true;
                    return;
                }

                var error = ProductError(normals);
                if (error < Error)
                    (Normals, Error) = (normals, error);
            }

            /// <summary>True if a similitude would reject the normal, in the original scale of the radical coordinates.</summary>
            private bool IsNull(double[] normal)
            {
                var m = signs.Length;
                var regular = normal.AsSpan(0, m);
                var radical = normal.AsSpan(m);
                var normSq = Dot(regular, regular) + Dot(radical, radical) * radicalScale * radicalScale;

                return !(Math.Abs(WeightedSquares(signs, regular)) > nullTolerance * normSq);
            }

            /// <summary>Largest entry of |H(n₀)·H(n₁)⋯ − A|.</summary>
            private double ProductError(List<double[]> normals)
            {
                var m = signs.Length;
                Array.Clear(_product);
                for (var c = 0; c < m; c++) _product[c * n + c] = 1.0;

                var coNormal = new double[m];
                for (var k = normals.Count - 1; k >= 0; k--)
                {
                    var normal = normals[k];
                    for (var i = 0; i < m; i++) coNormal[i] = signs[i] * normal[i];

                    var q = Dot(coNormal, normal.AsSpan(0, m));
                    if (q == 0.0) return double.PositiveInfinity;

                    var factor = -2.0 / q;
                    for (var c = 0; c < m; c++)
                    {
                        var column = _product.AsSpan(c * n, n);
                        AddScaled(column, factor * Dot(coNormal, column[..m]), normal);
                    }
                }

                var error = 0.0;
                for (var i = 0; i < map.Length; i++)
                {
                    var difference = Math.Abs(_product[i] - map[i]);
                    if (!double.IsFinite(difference)) return double.PositiveInfinity;
                    if (difference > error) error = difference;
                }

                return error;
            }

            /// <summary>Splits off a reflection in a basis vector, then factorises the rest.</summary>
            public void AddSplit(double tolerance, int limit)
            {
                for (var j = 0; j < Math.Min(signs.Length, MaxSplitVectors) && !IsDone; j++)
                {
                    var normal = new double[n];
                    normal[j] = 1.0;

                    var rest = (double[])map.Clone();
                    for (var c = 0; c < signs.Length; c++)
                        rest[c * n + j] = -rest[c * n + j];

                    AddSchur(rest, normal, tolerance, limit);
                }
            }

            /// <summary>
            /// Offers the normals of an isometry, after an optional first normal, if there are at most <paramref name="limit"/>.
            /// </summary>
            public void AddSchur(double[] isometry, double[]? first, double tolerance, int limit)
            {
                try
                {
                    var e = WallMatrix(isometry, signs, n, tolerance);
                    var svd = e.SafeSvd();
                    var rank = 0;
                    while (rank < n && svd.S[rank] > tolerance) rank++;

                    if (rank + (first is null ? 0 : 1) > limit)
                        return;

                    if (rank == 0)
                    {
                        Offer(first is null ? [] : [first]);
                        return;
                    }

                    var u = DenseMatrix.OfMatrix(svd.U.SubMatrix(0, n, 0, rank));
                    var inverseS = (DenseMatrix)u.TransposeThisAndMultiply(e * u);
                    var s = (DenseMatrix)inverseS.Inverse();
                    foreach (var value in s.Values)
                        if (!double.IsFinite(value)) return;

                    // The symmetric part of S is known: S + Sᵀ = Uᵀ·M·U. Using it removes the errors that small rotation
                    // angles amplify.
                    for (var j = 0; j < rank; j++)
                        for (var i = 0; i <= j; i++)
                        {
                            var symmetric = 0.0;
                            for (var r = 0; r < signs.Length; r++) symmetric += u[r, i] * signs[r] * u[r, j];
                            symmetric *= 0.5;

                            var skew = i == j ? 0.0 : 0.5 * (s[i, j] - s[j, i]);
                            s[i, j] = symmetric + skew;
                            s[j, i] = symmetric - skew;
                        }

                    // For large boosts, the small entries of S are inaccurate, so S⁻¹ is reduced first.
                    var inverseFirst = norm > 2.0;
                    Offer(SchurNormals(u, inverseFirst ? inverseS : s, inverseFirst, first));
                    if (IsDone) return;

                    Offer(SchurNormals(u, inverseFirst ? s : inverseS, !inverseFirst, first));
                    if (IsDone || rank <= 2) return;

                    AddMixed(u, s, first);
                }
                catch (NonConvergenceException)
                {
                    // Another candidate may still work. The caller throws if none does.
                }
            }

            /// <summary>
            /// Mixes a skew block of S with the other blocks, by splitting off a general normal first.
            /// </summary>
            private void AddMixed(DenseMatrix u, DenseMatrix s, double[]? first)
            {
                var rank = s.RowCount;
                var random = new Random(0);

                for (var attempt = 0; attempt < MixingTries && !IsDone; attempt++)
                {
                    var c = DenseVector.Create(rank, _ => 2.0 * random.NextDouble() - 1.0);
                    c.Divide(c.L2Norm(), c);

                    var sc = s * c;
                    if (Math.Abs(c * sc) < 1e-3 / norm) continue;

                    // The columns 1, 2, … of the Householder matrix that maps S·c to a multiple of e₀ span (S·c)⊥.
                    var h = sc.Clone();
                    h[0] += h[0] >= 0.0 ? sc.L2Norm() : -sc.L2Norm();
                    var scale = 2.0 / h.DotProduct(h);
                    var complement = DenseMatrix.Create(rank, rank - 1,
                        (i, j) => (i == j + 1 ? 1.0 : 0.0) - scale * h[i] * h[j + 1]);

                    var normals = SchurNormals(
                        (DenseMatrix)(u * complement),
                        (DenseMatrix)complement.TransposeThisAndMultiply(s * complement),
                        false,
                        null
                    );

                    if (normals is null) continue;

                    normals.Insert(0, (u * c).ToArray());
                    if (first is not null) normals.Insert(0, first);
                    Offer(normals);
                }
            }
        }

        /// <summary>
        /// The matrix E with A = I − E·M whose row space and column space are both the span of the normals. For a
        /// non-degenerate metric it is (I − A)·M. The radical columns of E are not determined by A. They follow from the
        /// extension of A to an isometry of a larger, non-degenerate space. The free skew part of that extension is chosen
        /// so that the rank of E is as small as possible.
        /// </summary>
        private static DenseMatrix WallMatrix(double[] map, double[] signs, int n, double tolerance)
        {
            var m = signs.Length;
            var z = n - m;
            var result = new DenseMatrix(n, n);

            for (var c = 0; c < m; c++)
                for (var r = 0; r < n; r++)
                    result[r, c] = ((r == c ? 1.0 : 0.0) - map[c * n + r]) * signs[c];

            if (z == 0) return result;

            // With the blocks B and C of A, the radical columns are B·η·Cᵀ and ½·C·η·Cᵀ − K, with K skew.
            var g = new DenseMatrix(m, z);
            for (var k = 0; k < z; k++)
                for (var c = 0; c < m; c++)
                {
                    var weight = signs[c] * map[c * n + m + k];
                    for (var r = 0; r < m; r++) g[r, k] += map[c * n + r] * weight;
                }

            for (var k = 0; k < z; k++)
            {
                for (var r = 0; r < m; r++) result[r, m + k] = g[r, k];
                for (var i = 0; i < z; i++)
                {
                    var sum = 0.0;
                    for (var c = 0; c < m; c++) sum += map[c * n + m + i] * signs[c] * map[c * n + m + k];
                    result[m + i, m + k] = 0.5 * sum;
                }
            }

            if (z == 1) return result;

            // K = skew(C·η·Y⁺·B·η·Cᵀ), where Y = (I − B)·η.
            var svd = result.SubMatrix(0, m, 0, m).SafeSvd();
            var solution = new DenseMatrix(m, z);
            for (var i = 0; i < m && svd.S[i] > tolerance; i++)
                for (var k = 0; k < z; k++)
                {
                    var coordinate = 0.0;
                    for (var r = 0; r < m; r++) coordinate += svd.U[r, i] * g[r, k];
                    coordinate /= svd.S[i];
                    for (var r = 0; r < m; r++) solution[r, k] += svd.VT[i, r] * coordinate;
                }

            for (var k = 0; k < z; k++)
                for (var i = 0; i < k; i++)
                {
                    var skew = 0.0;
                    for (var c = 0; c < m; c++)
                        skew += signs[c] * (map[c * n + m + i] * solution[c, k] - map[c * n + m + k] * solution[c, i]);

                    result[m + i, m + k] -= 0.5 * skew;
                    result[m + k, m + i] += 0.5 * skew;
                }

            return result;
        }

        /// <summary>
        /// Normals from the real Schur form of S, or of S⁻¹ if <paramref name="isInverse"/> is true. Returns null if a 2×2 block
        /// is skew.
        /// </summary>
        private static List<double[]>? SchurNormals(DenseMatrix basis, DenseMatrix matrix, bool isInverse, double[]? first)
        {
            var schur = matrix.RealSchur(Epsilon);
            if (!schur.Success) return null;

            var t = schur.QuasiTriangularMatrix;
            var vectors = basis * schur.SchurVectors;
            var k = t.RowCount;
            var normals = new List<double[]>(k + 1);
            if (first is not null) normals.Add(first);

            for (var i = 0; i < k; i++)
            {
                if (i + 1 == k || t[i + 1, i] == 0.0)
                {
                    normals.Add(vectors.Column(i).ToArray());
                    continue;
                }

                var (s00, s01, s10, s11) = (t[i, i], t[i, i + 1], t[i + 1, i], t[i + 1, i + 1]);
                if (isInverse)
                {
                    var det = s00 * s11 - s01 * s10;
                    (s00, s01, s10, s11) = (s11 / det, -s01 / det, -s10 / det, s00 / det);
                }

                if (!SplitBlock(s00, s01, s10, s11, out var c1, out var c2))
                    return null;

                var x = vectors.Column(i);
                var y = vectors.Column(i + 1);
                normals.Add((x * c1.X + y * c1.Y).ToArray());
                normals.Add((x * c2.X + y * c2.Y).ToArray());
                i++;
            }

            return normals;
        }

        /// <summary>
        /// Finds unit vectors c₁ and c₂ with c₂ᵀ·S·c₁ = 0 for a 2×2 block S, such that |c₁ᵀ·S·c₁| and |c₂ᵀ·S·c₂| are large.
        /// Returns false if S is skew.
        /// </summary>
        private static bool SplitBlock(
            double s00, double s01, double s10, double s11, out (double X, double Y) c1, out (double X, double Y) c2)
        {
            var det = Math.Abs(s00 * s11 - s01 * s10);

            // The eigenvectors of the symmetric part of S, the axes, and the directions halfway between the eigenvectors.
            var eigen = 0.5 * Math.Atan2(s01 + s10, s00 - s11);
            Span<double> angles = [eigen, eigen + 0.5 * Math.PI, 0.0, 0.5 * Math.PI, eigen + 0.25 * Math.PI, eigen - 0.25 * Math.PI, 0.0, 0.0];
            var count = 6;

            // The directions with ‖S·c‖² = |det S| give two pivots of the same size. ‖S·c‖² = p + ρ·cos(2φ − ψ).
            var (g00, g01, g11) = (s00 * s00 + s10 * s10, s00 * s01 + s10 * s11, s01 * s01 + s11 * s11);
            var radius = Math.Sqrt(0.25 * (g00 - g11) * (g00 - g11) + g01 * g01);
            var offset = det - 0.5 * (g00 + g11);
            if (Math.Abs(offset) < radius)
            {
                var psi = Math.Atan2(2.0 * g01, g00 - g11);
                var delta = Math.Acos(offset / radius);
                angles[count++] = 0.5 * (psi + delta);
                angles[count++] = 0.5 * (psi - delta);
            }

            var best = 0.0;
            c1 = c2 = default;
            foreach (var angle in angles[..count])
            {
                var (y, x) = Math.SinCos(angle);
                var (u, v) = (s00 * x + s01 * y, s10 * x + s11 * y);
                var normSq = u * u + v * v;
                var pivot = Math.Abs(x * u + y * v);
                var quality = normSq > 0.0 ? Math.Min(pivot, det * pivot / normSq) : 0.0;
                if (!(quality > best)) continue;

                best = quality;
                var norm = Math.Sqrt(normSq);
                c1 = (x, y);
                c2 = (v / norm, -u / norm);
            }

            return best > 0.0;
        }

        /// <summary>Σ xᵢ·yᵢ</summary>
        private static double Dot(ReadOnlySpan<double> x, ReadOnlySpan<double> y)
        {
            var xs = MemoryMarshal.Cast<double, Vector<double>>(x);
            var ys = MemoryMarshal.Cast<double, Vector<double>>(y);
            var sums = Vector<double>.Zero;
            for (var i = 0; i < xs.Length; i++) sums += xs[i] * ys[i];

            var sum = System.Numerics.Vector.Sum(sums);
            for (var i = xs.Length * Vector<double>.Count; i < x.Length; i++) sum += x[i] * y[i];
            return sum;
        }

        /// <summary>Σ wᵢ·xᵢ²</summary>
        private static double WeightedSquares(ReadOnlySpan<double> w, ReadOnlySpan<double> x)
        {
            var ws = MemoryMarshal.Cast<double, Vector<double>>(w);
            var xs = MemoryMarshal.Cast<double, Vector<double>>(x);
            var sums = Vector<double>.Zero;
            for (var i = 0; i < xs.Length; i++) sums += ws[i] * xs[i] * xs[i];

            var sum = System.Numerics.Vector.Sum(sums);
            for (var i = xs.Length * Vector<double>.Count; i < x.Length; i++) sum += w[i] * x[i] * x[i];
            return sum;
        }

        /// <summary>y ← y + f·x</summary>
        private static void AddScaled(Span<double> y, double f, ReadOnlySpan<double> x)
        {
            var ys = MemoryMarshal.Cast<double, Vector<double>>(y);
            var xs = MemoryMarshal.Cast<double, Vector<double>>(x);
            var factor = new Vector<double>(f);
            for (var i = 0; i < ys.Length; i++) ys[i] += factor * xs[i];
            for (var i = ys.Length * Vector<double>.Count; i < y.Length; i++) y[i] += f * x[i];
        }
    }
}

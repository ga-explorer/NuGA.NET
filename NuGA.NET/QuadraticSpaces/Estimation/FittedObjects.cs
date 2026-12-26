using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.Scalars;

namespace NuGA.NET.QuadraticSpaces.Estimation;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;
using EuclideanVectorTangent = VectorTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;
using EuclideanSubspaceTangent = SubspaceTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;

/// <summary>The best flat through data points.</summary>
/// <param name="Center">The weighted mean of the points, which is a point of the flat.</param>
/// <param name="Attitude">The unit blade of the directions of the flat.</param>
/// <param name="SquaredError">The weighted sum of the squared distances.</param>
public sealed record FlatFit(RealVector Center, EuclideanSubspace Attitude, double SquaredError);

/// <summary>The best flat through data points, with rates.</summary>
/// <inheritdoc cref="FlatFit" path="/param"/>
public sealed record FlatFitTangent(EuclideanVectorTangent Center, EuclideanSubspaceTangent Attitude, Float64ScalarJet SquaredError);

/// <summary>The best point pair, circle or sphere through data points.</summary>
/// <param name="Center">The centre.</param>
/// <param name="Attitude">The unit blade of the flat that contains the round.</param>
/// <param name="Radius">The radius.</param>
/// <param name="SquaredError">The weighted sum of the squared distances.</param>
/// <param name="IsConverged">True if the iteration reached a minimum.</param>
public sealed record RoundFit(RealVector Center, EuclideanSubspace Attitude, double Radius, double SquaredError, bool IsConverged);

/// <summary>The best point pair, circle or sphere through data points, with rates.</summary>
/// <inheritdoc cref="RoundFit" path="/param"/>
public sealed record RoundFitTangent(
    EuclideanVectorTangent Center, EuclideanSubspaceTangent Attitude, Float64ScalarJet Radius, Float64ScalarJet SquaredError, bool IsConverged);

/// <summary>The main subspace of a data matrix.</summary>
/// <param name="Subspace">The unit blade of the subspace.</param>
/// <param name="SquaredError">The sum of the squared distances of the rows from the subspace.</param>
public sealed record SubspaceFit(EuclideanSubspace Subspace, double SquaredError);

/// <summary>The main subspace of a data matrix, with rates.</summary>
/// <inheritdoc cref="SubspaceFit" path="/param"/>
public sealed record SubspaceFitTangent(EuclideanSubspaceTangent Subspace, Float64ScalarJet SquaredError);

/// <summary>Flats, rounds and subspaces fitted to data points of a Euclidean space, with derivatives by the points.</summary>
/// <remarks>
/// The points are plain vectors, or vectors with rates from <see cref="WithRates"/> or <see cref="WithAllRates"/>. With rates the
/// results show how a fitted object changes when its data points move. The results can go to the encoders of the CGA and PGA spaces.
/// </remarks>
public static class FittedObjects
{
    /// <summary>Two parts of the data with a relative difference below this limit are not separated.</summary>
    private const double Separation = 1e-10;

    private static SpaceFamily<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude> GetSpace(int n)
        => new QuadraticSpaceFamily<EuclideanQuadraticSpace, EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>(
            EuclideanQuadraticSpace.Euclidean(n)) { Metric = DenseMatrix.CreateIdentity(n) };

    /// <summary>Points that move along one or more directions.</summary>
    /// <param name="points">The points.</param>
    /// <param name="directions">For each direction the velocities of all points.</param>
    public static EuclideanVectorTangent[] WithRates(IReadOnlyList<RealVector> points, params IReadOnlyList<RealVector>[] directions)
    {
        if (points.Count == 0 || directions.Any(d => d.Count != points.Count))
            throw new ArgumentException("Expected at least one point, and one velocity for each point.");
        var space = GetSpace(points[0].Count);

        return points.Select((x, i) => new EuclideanVectorTangent(space, x, directions.Select(d => d[i]).ToArray())).ToArray();
    }

    /// <summary>
    /// Points with one direction for each component of each point. Direction i·n + j + 1 moves the component j of the point i,
    /// where i and j start at 0.
    /// </summary>
    public static EuclideanVectorTangent[] WithAllRates(IReadOnlyList<RealVector> points)
    {
        var n = points.Count == 0 ? 0 : points[0].Count;

        return WithRates(points, Enumerable.Range(0, points.Count * n).Select(k => (IReadOnlyList<RealVector>)points
            .Select((_, i) => (RealVector)DenseVector.Create(n, j => i * n + j == k ? 1 : 0)).ToArray()).ToArray());
    }

    // ----------------------------------------------------------------------------------------------------------- data

    /// <summary>The points as a matrix with one point in each row, and their rates.</summary>
    private sealed class Data
    {
        public Data(IReadOnlyList<EuclideanVectorTangent> points, IReadOnlyList<double>? weights)
        {
            if (points.Count == 0) throw new ArgumentException("Expected at least one point.");
            foreach (var x in points) points[0].Check(x);
            First = points[0];
            X = DenseMatrix.OfRowVectors(points.Select(x => x.Value));
            if (!X.Enumerate().All(double.IsFinite)) throw new ArgumentException("Expected finite points.");
            Rates = First.Map(p => (RealMatrix)DenseMatrix.OfRowVectors(points.Select(x => x.D[p])));
            W = weights?.ToArray() ?? Enumerable.Repeat(1d, points.Count).ToArray();
            if (W.Length != points.Count || W.Any(w => !(w >= 0)) || !W.Any(w => w > 0))
                throw new ArgumentException("Expected one weight for each point, at least one of them positive.");
        }

        public EuclideanVectorTangent First { get; }
        public RealMatrix X { get; }
        public RealMatrix[] Rates { get; }
        public double[] W { get; }
        public double TotalWeight => W.Sum();

        public RealVector Mean(RealMatrix x)
            => Enumerable.Range(0, W.Length).Select(i => x.Row(i) * (W[i] / TotalWeight)).Aggregate((a, b) => a + b);

        /// <summary>The rows minus a vector, times the roots of the weights.</summary>
        public RealMatrix Scaled(RealMatrix x, RealVector origin)
            => DenseMatrix.Create(x.RowCount, x.ColumnCount, (i, j) => Math.Sqrt(W[i]) * (x[i, j] - origin[j]));

        public EuclideanSubspaceTangent Blade(RealMatrix q, RealMatrix[] n)
        {
            var value = First.Space.Subspace(q, 1);
            var turn = q.ColumnCount > 0 ? q.TransposeThisAndMultiply(First.Space.Basis(value)) : null;

            return new EuclideanSubspaceTangent(First.Space, value, First.ZeroRates, turn is null ? n : n.Select(x => x * turn).ToArray());
        }
    }

    private static EuclideanVectorTangent[] Lift(IReadOnlyList<RealVector> points) => WithRates(points);

    /// <summary>
    /// The k main right singular vectors of a matrix, a basis of the other directions, the sum of the other squared singular
    /// values, and the rates.
    /// </summary>
    /// <remarks>
    /// The derivative needs only a separation of the kept part from the other part. Equal singular values inside one part cause
    /// no problem, because the subspace does not depend on the choice of their vectors.
    /// </remarks>
    private static (RealMatrix Q, RealMatrix[] N, double Error, double[] ErrorRates) GetMainDirections(RealMatrix a, RealMatrix[] da, int k)
    {
        var n = a.ColumnCount;
        if (k < 0 || k > n) throw new ArgumentException($"The dimension must be from 0 to {n}.");
        var svd = a.SafeSvd();
        var s = Enumerable.Range(0, n).Select(i => i < svd.S.Count ? svd.S[i] : 0).ToArray();
        if (k > 0 && k < n && s[k - 1] - s[k] <= Separation * s[0])
            throw new ArgumentException(
                "The kept part and the other part of the data are not separated, so the best subspace is not unique.");
        var v = svd.VT.Transpose();
        var error = s.Skip(k).Sum(x => x * x);
        if (k == n) return (Oriented(v), da.Select(_ => (RealMatrix)new DenseMatrix(n, n)).ToArray(), 0, new double[da.Length]);

        var other = v.SubMatrix(0, n, k, n - k);
        var ao = a * other;
        var errorRates = da.Select(d => 2 * ao.PointwiseMultiply(d * other).RowSums().Sum()).ToArray();
        if (k == 0) return (new DenseMatrix(n, 0), da.Select(_ => (RealMatrix)new DenseMatrix(n, 0)).ToArray(), error, errorRates);

        var kept = Oriented(v.SubMatrix(0, n, 0, k));
        var ak = a * kept;

        // The rates of AᵀA between the two parts, divided by the differences of its eigenvalues.
        return (kept, da.Select(d =>
        {
            var cross = (d * other).TransposeThisAndMultiply(ak) + ao.TransposeThisAndMultiply(d * kept);
            cross.MapIndexedInplace((i, j, x) => x / ((s[j] - s[k + i]) * (s[j] + s[k + i])));

            return other * cross;
        }).ToArray(), error, errorRates);
    }

    /// <summary>The basis with an orientation that depends only on its span: a large k×k minor of the matrix is positive.</summary>
    private static RealMatrix Oriented(RealMatrix q)
    {
        var k = q.ColumnCount;
        var rows = new List<int>();
        var rest = q;
        for (var i = 0; i < k; i++) // the row that is farthest from the span of the rows so far
        {
            var sizes = rest.EnumerateRows().Select(r => r.DotProduct(r)).ToArray();
            var row = Array.FindIndex(sizes, x => x > (1 - 1e-8) * sizes.Max());
            rows.Add(row);
            var e = rest.Row(row) / Math.Sqrt(sizes[row]);
            rest -= (rest * e).OuterProduct(e);
        }

        rows.Sort();
        if (DenseMatrix.OfRowVectors(rows.Select(q.Row)).Determinant() >= 0) return q;

        q = q.Clone();
        q.SetColumn(k - 1, -q.Column(k - 1));

        return q;
    }

    // ------------------------------------------------------------------------------------------- flats and subspaces

    /// <summary>The subspace through the origin that is closest to the rows of a data matrix.</summary>
    /// <param name="rows">The rows of the matrix.</param>
    /// <param name="dimension">The dimension k of the subspace.</param>
    /// <exception cref="ArgumentException">
    /// The singular values number k and k + 1 are equal, where the best subspace is not unique.
    /// </exception>
    public static SubspaceFitTangent GetPrincipalSubspace(IReadOnlyList<EuclideanVectorTangent> rows, int dimension)
    {
        var d = new Data(rows, null);
        var (q, n, error, errorRates) = GetMainDirections(d.X, d.Rates, dimension);

        return new SubspaceFitTangent(d.Blade(q, n), d.First.Number(error, p => errorRates[p]));
    }

    /// <inheritdoc cref="GetPrincipalSubspace(IReadOnlyList{VectorTangent{EuclideanSubspace,EuclideanBivector,EuclideanSimilitude}},int)"/>
    public static SubspaceFit GetPrincipalSubspace(IReadOnlyList<RealVector> rows, int dimension)
    {
        var fit = GetPrincipalSubspace(Lift(rows), dimension);

        return new SubspaceFit(fit.Subspace.Value, fit.SquaredError.Value);
    }

    /// <summary>The flat with the smallest sum of squared distances: a line for the dimension 1, a plane for 2.</summary>
    /// <param name="points">The points.</param>
    /// <param name="dimension">The dimension of the flat.</param>
    /// <param name="weights">The weights of the squared distances, or null for 1.</param>
    /// <exception cref="ArgumentException">The points do not decide the direction of the flat.</exception>
    public static FlatFitTangent FitFlat(IReadOnlyList<EuclideanVectorTangent> points, int dimension, IReadOnlyList<double>? weights = null)
    {
        var d = new Data(points, weights);
        var center = d.Mean(d.X);
        var centerRates = d.Rates.Select(d.Mean).ToArray();
        var (q, n, error, errorRates) = GetMainDirections(
            d.Scaled(d.X, center), d.Rates.Select((x, p) => d.Scaled(x, centerRates[p])).ToArray(), dimension);

        return new FlatFitTangent(
            new EuclideanVectorTangent(d.First.Space, center, centerRates), d.Blade(q, n), d.First.Number(error, p => errorRates[p]));
    }

    /// <inheritdoc cref="FitFlat(IReadOnlyList{VectorTangent{EuclideanSubspace,EuclideanBivector,EuclideanSimilitude}},int,IReadOnlyList{double})"/>
    public static FlatFit FitFlat(IReadOnlyList<RealVector> points, int dimension, IReadOnlyList<double>? weights = null)
    {
        var fit = FitFlat(Lift(points), dimension, weights);

        return new FlatFit(fit.Center.Value, fit.Attitude.Value, fit.SquaredError.Value);
    }

    // -------------------------------------------------------------------------------------------------------- rounds

    /// <summary>
    /// The sum of the squared distances ½·Σ w·((ρ − r)² + h²) to a round in the flat c + span Q as a function of c, Q and r. ρ is
    /// the distance from c in the flat, and h is the distance from the flat.
    /// </summary>
    /// <remarks>
    /// A step d has the parts dc, then the (n − k)×k matrix D row by row, then dr. It moves c by dc, Q by V·D and r by dr, where V
    /// is a basis of the complement of Q.
    /// </remarks>
    private sealed class Round
    {
        private readonly RealMatrix _x;
        private readonly double[] _w;
        private readonly int _n, _k, _size;
        private readonly RealVector[] _a, _b, _u;
        private readonly double[] _rho;
        private readonly RealMatrix[] _da;
        private readonly RealVector[] _dRho;

        public Round(RealMatrix x, double[] w, RealVector c, RealMatrix q, double r)
        {
            (_x, _w, Center, Q, Radius) = (x, w, c, q, r);
            (_n, _k) = (q.RowCount, q.ColumnCount);
            _size = _n + (_n - _k) * _k + 1;
            V = CalculusMatrices.Complement(q);
            var y = x.EnumerateRows().Select(v => v - c).ToArray();
            _a = y.Select(v => q.TransposeThisAndMultiply(v)).ToArray();
            _b = y.Select(v => _k < _n ? V.TransposeThisAndMultiply(v) : new DenseVector(1)).ToArray();
            _rho = _a.Select(v => v.L2Norm()).ToArray();
            if (!_rho.All(v => v > 0)) throw new ArgumentException("A point is at the centre of the round.");
            _u = _a.Select((v, i) => v / _rho[i]).ToArray();

            // The rates of the coordinates a = Qᵀ(x − c) in the flat.
            _da = _b.Select(b =>
            {
                var m = new DenseMatrix(_k, _size);
                for (var j = 0; j < _k; j++)
                {
                    for (var i = 0; i < _n; i++) m[j, i] = -q[i, j];
                    for (var i = 0; i < _n - _k; i++) m[j, _n + i * _k + j] = b[i];
                }

                return (RealMatrix)m;
            }).ToArray();
            _dRho = _da.Select((m, i) => m.TransposeThisAndMultiply(_u[i])).ToArray();
        }

        public RealVector Center { get; }
        public RealMatrix Q { get; }
        public RealMatrix V { get; }
        public double Radius { get; }

        public RealVector GetResiduals() => DenseVector.OfEnumerable(Enumerable.Range(0, _w.Length)
            .SelectMany(i => _b[i].Take(_n - _k).Prepend(_rho[i] - Radius).Select(v => Math.Sqrt(_w[i]) * v)));

        public RealMatrix GetJacobian()
        {
            var rows = _n - _k + 1;
            var result = new DenseMatrix(_w.Length * rows, _size);
            for (var i = 0; i < _w.Length; i++)
            {
                var root = Math.Sqrt(_w[i]);
                for (var j = 0; j < _size; j++) result[i * rows, j] = root * _dRho[i][j];
                result[i * rows, _size - 1] = -root;
                for (var e = 0; e < _n - _k; e++) // b′ = −Vᵀdc − D·a
                {
                    for (var j = 0; j < _n; j++) result[i * rows + 1 + e, j] = -root * V[j, e];
                    for (var j = 0; j < _k; j++) result[i * rows + 1 + e, _n + e * _k + j] = -root * _a[i][j];
                }
            }

            return result;
        }

        public RealVector GetGradient() => GetJacobian().TransposeThisAndMultiply(GetResiduals());

        /// <summary>The second derivatives of ½·Σ w·(|y|² − 2rρ + r²).</summary>
        public RealMatrix GetHessian()
        {
            var second = (RealMatrix)new DenseMatrix(_size, _size);
            var last = (RealVector)new DenseVector(_size);
            for (var i = 0; i < _w.Length; i++)
            {
                var side = _da[i] - _u[i].OuterProduct(_dRho[i]);
                second += side.TransposeThisAndMultiply(side) * (_w[i] / _rho[i]);
                last += _w[i] * _dRho[i];
                // u·a″ = −2(V·D·u)·dc − ρ|D·u|²
                for (var e = 0; e < _n - _k; e++)
                    for (var j = 0; j < _k; j++)
                    {
                        var column = _n + e * _k + j;
                        for (var l = 0; l < _n; l++)
                        {
                            var mixed = _w[i] * V[l, e] * _u[i][j];
                            second[l, column] -= mixed;
                            second[column, l] -= mixed;
                        }

                        for (var l = 0; l < _k; l++) second[column, _n + e * _k + l] -= _w[i] * _rho[i] * _u[i][j] * _u[i][l];
                    }
            }

            var total = _w.Sum();
            var h = -Radius * second;
            for (var j = 0; j < _n; j++) h[j, j] += total;
            h.SetRow(_size - 1, -last);
            h.SetColumn(_size - 1, -last);
            h[_size - 1, _size - 1] = total;

            return h;
        }

        /// <summary>The rate of the gradient when the points move and the round stays.</summary>
        public RealVector GetGradientRate(RealMatrix dx)
        {
            var result = (RealVector)new DenseVector(_size);
            for (var i = 0; i < _w.Length; i++)
            {
                var x = dx.Row(i);
                var shift = Q.TransposeThisAndMultiply(x);
                var radial = shift.DotProduct(_u[i]);
                result -= _da[i].TransposeThisAndMultiply(shift - radial * _u[i]) * (Radius * _w[i] / _rho[i]);
                for (var j = 0; j < _n; j++) result[j] -= _w[i] * x[j];
                for (var e = 0; e < _n - _k; e++)
                    for (var j = 0; j < _k; j++)
                        result[_n + e * _k + j] -= Radius * _w[i] * V.Column(e).DotProduct(x) * _u[i][j];
                result[_size - 1] -= _w[i] * radial;
            }

            return result;
        }

        /// <summary>Half of the rate of the squared error. Only the points change it, because the gradient by the round is zero.</summary>
        public double GetErrorRate(RealMatrix dx)
        {
            var sum = 0d;
            for (var i = 0; i < _w.Length; i++)
            {
                var toward = Q * _u[i] * (_rho[i] - Radius);
                if (_k < _n) toward += V * _b[i];
                sum += _w[i] * toward.DotProduct(dx.Row(i));
            }

            return sum;
        }

        /// <summary>V·D for the matrix D of a step.</summary>
        public RealMatrix GetBasisRate(RealVector d)
            => _k == _n ? new DenseMatrix(_n, _k) : V * DenseMatrix.Create(_n - _k, _k, (e, j) => d[_n + e * _k + j]);

        public Round Move(RealVector d)
        {
            // The QR factorization keeps the orientation if the diagonal entries of R are positive.
            var qr = (Q + GetBasisRate(d)).QR(MathNet.Numerics.LinearAlgebra.Factorization.QRMethod.Thin);
            var q = qr.Q.Clone();
            for (var j = 0; j < _k; j++)
                if (qr.R[j, j] < 0) q.SetColumn(j, -q.Column(j));

            return new Round(_x, _w, Center + d.SubVector(0, _n), q, Radius + d[_size - 1]);
        }
    }

    private static ArgumentException Undecided() => new("The points do not decide the round.");

    /// <summary>The round with the smallest sum of squared distances to the points.</summary>
    /// <param name="points">The points.</param>
    /// <param name="dimension">
    /// The dimension of the flat that contains the round: 2 for a circle, 3 for a sphere. Null stands for the dimension of the space.
    /// </param>
    /// <param name="weights">The weights of the squared distances, or null for 1.</param>
    /// <exception cref="ArgumentException">The points do not decide the round.</exception>
    public static RoundFitTangent FitRound(
        IReadOnlyList<EuclideanVectorTangent> points, int? dimension = null, IReadOnlyList<double>? weights = null)
    {
        var d = new Data(points, weights);
        var n = d.X.ColumnCount;
        var k = dimension ?? n;
        if (k < 1 || k > n) throw new ArgumentException($"The dimension must be from 1 to {n}.");

        // Coordinates near the origin with size 1 keep the equations well conditioned.
        var origin = d.Mean(d.X);
        var total = d.TotalWeight;
        var unit = d.Scaled(d.X, origin).FrobeniusNorm() / Math.Sqrt(total);
        if (unit == 0) throw Undecided();
        var x = (RealMatrix)DenseMatrix.Create(d.W.Length, n, (i, j) => (d.X[i, j] - origin[j]) / unit);
        var scaled = d.Scaled(x, new DenseVector(n));
        var q = GetMainDirections(scaled, [], k).Q;

        // The start is linear: 2c·a + (r² − c²) = a² for the coordinates a in the flat.
        var a = scaled * q;
        var rows = DenseMatrix.Create(a.RowCount, k + 1, (i, j) => j < k ? 2 * a[i, j] : Math.Sqrt(d.W[i]));
        var right = DenseVector.Create(a.RowCount, i => (x.Row(i) * q).DotProduct(a.Row(i)));
        var s = rows.SafeSvd().S;
        if (s.Count < k + 1 || !(s[k] > Separation * s[0])) throw Undecided();
        var start = LeastSquares.Solve(rows, right, 0);
        var c = start.SubVector(0, k);
        var result = LeastSquares.Minimize((f, withRates) => (f.GetResiduals(), withRates ? f.GetJacobian() : null), (f, step) => f.Move(step),
            new Round(x, d.W, q * c, q, Math.Sqrt(Math.Max(0, start[k] + c.DotProduct(c)))), size: Math.Sqrt(total));

        var best = result.State;
        for (var i = 0; i < 2; i++) // Newton steps give the last digits
        {
            var h = best.GetHessian();
            var lambda = h.Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Symmetric).EigenValues.Select(v => v.Real).ToArray();
            if (!(lambda.Min() > Separation * lambda.Max())) throw Undecided();
            best = best.Move(h.Solve(-best.GetGradient()));
        }

        // The rates are for the coordinates with the unit of length `unit`, and the origin stays fixed.
        var lu = best.GetHessian().LU();
        var rates = d.Rates.Select(dx => -lu.Solve(best.GetGradientRate(dx / unit))).ToArray();
        var error = best.GetResiduals();

        return new RoundFitTangent(
            new EuclideanVectorTangent(d.First.Space, origin + unit * best.Center, rates.Select(v => unit * v.SubVector(0, n)).ToArray()),
            d.Blade(best.Q, rates.Select(best.GetBasisRate).ToArray()),
            d.First.Number(unit * best.Radius, p => unit * rates[p][^1]),
            d.First.Number(unit * unit * error.DotProduct(error), p => 2 * unit * best.GetErrorRate(d.Rates[p])),
            result.IsConverged);
    }

    /// <inheritdoc cref="FitRound(IReadOnlyList{VectorTangent{EuclideanSubspace,EuclideanBivector,EuclideanSimilitude}},int?,IReadOnlyList{double})"/>
    public static RoundFit FitRound(IReadOnlyList<RealVector> points, int? dimension = null, IReadOnlyList<double>? weights = null)
    {
        var fit = FitRound(Lift(points), dimension, weights);

        return new RoundFit(fit.Center.Value, fit.Attitude.Value, fit.Radius.Value, fit.SquaredError.Value, fit.IsConverged);
    }
}

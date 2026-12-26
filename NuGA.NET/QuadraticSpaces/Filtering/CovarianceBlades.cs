using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using static NuGA.NET.QuadraticSpaces.Filtering.FilterMatrices;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

/// <summary>Covariances as blades, for the analysis of linear filters.</summary>
/// <remarks>
/// The covariance P of n coordinates is the subspace of all vectors (P·y, y) of a space with 2n dimensions. An exact state is the
/// subspace of the vectors (0, y), and a completely unknown one is the subspace of the vectors (x, 0). The principal angles to the
/// first one have the eigenvalues of P as tangents, so nothing special happens at 0 or infinity. One step of the filter is a linear
/// relation between such subspaces, see <see cref="FilterStep"/>.
/// </remarks>
public static class CovarianceBlades
{
    /// <summary>The blade of the vectors (P·y, y) in the Euclidean space with 2n dimensions.</summary>
    /// <param name="covariance">The covariance, also with unknown directions.</param>
    public static EuclideanSubspace ToBlade(this Covariance covariance)
        => EuclideanQuadraticSpace.Euclidean(2 * covariance.Dimension).Subspace(GetBasis(covariance));

    /// <summary>The covariance of a blade, the inverse of <see cref="ToBlade"/>.</summary>
    public static Covariance FromBlade(EuclideanSubspace blade) => FromBasis(blade.BasisMatrix);

    /// <summary>The invariant distance √Σ log²λ of two covariances, with the eigenvalues λ of P₁⁻¹·P₂.</summary>
    /// <remarks>
    /// It does not depend on the coordinates of the state. No step of a filter makes it larger. It is infinite if one of them is
    /// singular or has unknown directions.
    /// </remarks>
    public static double GetDistance(Covariance first, Covariance second)
    {
        if (first.Dimension != second.Dimension) throw new ArgumentException("The covariances need the same dimension.");
        if (!first.IsFinite || !second.IsFinite) return double.PositiveInfinity;

        try
        {
            second.GetWhitening();

            return 2 * Math.Sqrt(Times(first.GetWhitening(), second.Root).SafeSvd().S.Sum(s => Math.Log(s) * Math.Log(s)));
        }
        catch (InvalidOperationException)
        {
            return double.PositiveInfinity;
        }
    }

    /// <summary>The directions of a state that no measurement shows.</summary>
    /// <remarks>
    /// n measurements with errors of variance 1 and without process noise turn the blade of an unknown first state by the angles
    /// of the result. The missing directions are the first states that make no difference to any measurement. The angles depend on
    /// the units.
    /// </remarks>
    /// <param name="matrix">The matrix F of a step in time.</param>
    /// <param name="measurementMatrix">The matrix H of a measurement.</param>
    /// <param name="tolerance">Smaller relative singular values count as zero.</param>
    public static ObservabilityResult GetObservability(RealMatrix matrix, RealMatrix measurementMatrix, double tolerance = 1e-10)
    {
        var n = matrix.RowCount;
        if (matrix.ColumnCount != n || measurementMatrix.ColumnCount != n) throw new ArgumentException("The sizes of the matrices do not agree.");

        var (rows, scaled, part) = (new List<RealMatrix>(), new List<RealMatrix>(), measurementMatrix);
        for (var k = 0; k < n; k++)
        {
            if (k > 0) part *= matrix;
            rows.Add(part.Transpose());
            // A large or small power of F does not change the kernel.
            scaled.Add(part.Transpose() / Math.Max(part.FrobeniusNorm(), 1e-300));
        }

        var svd = Beside([.. scaled]).SafeSvd();
        var rank = svd.S.Count(s => s > tolerance * Math.Max(svd.S.Max(), 1e-300));
        var missing = rank == n ? null : EuclideanQuadraticSpace.Euclidean(n).Subspace(svd.U.SubMatrix(0, n, rank, n - rank));
        var angles = Beside([.. rows]).SafeSvd().S.Take(rank).Select(s => Math.Atan(s * s)).Concat(Enumerable.Repeat(0d, n - rank)).Order().ToArray();

        return new ObservabilityResult(angles, missing);
    }

    /// <summary>The directions of a state that the noise never moves.</summary>
    /// <remarks>
    /// n steps with the noise G·w turn the blade of an exact state by the angles of the result. The missing directions are
    /// orthogonal to all states that the noise can reach from zero.
    /// </remarks>
    /// <param name="matrix">The matrix F of a step in time.</param>
    /// <param name="noiseMatrix">The matrix G.</param>
    /// <param name="tolerance">Smaller relative singular values count as zero.</param>
    public static ObservabilityResult GetReachability(RealMatrix matrix, RealMatrix noiseMatrix, double tolerance = 1e-10)
        => GetObservability(matrix.Transpose(), noiseMatrix.Transpose(), tolerance);

    /// <summary>An orthonormal basis of the strongest directions of the columns.</summary>
    internal static RealMatrix GetSpan(RealMatrix columns, int rank) => columns.SafeSvd().U.SubMatrix(0, columns.RowCount, 0, rank);

    private static RealMatrix GetBasis(Covariance p)
    {
        var (n, q) = (p.Dimension, p.Unknown.ColumnCount);
        var u = q > 0 ? p.Unknown.SafeSvd().U : Identity(n);
        var basis = new DenseMatrix(2 * n, n);
        if (q > 0) basis.SetSubMatrix(0, 0, u.SubMatrix(0, n, 0, q));
        if (q == n) return basis;

        var y = u.SubMatrix(0, n, q, n - q);
        if (p.Root.ColumnCount > 0) basis.SetSubMatrix(0, q, p.Root * p.Root.TransposeThisAndMultiply(y));
        basis.SetSubMatrix(n, q, y);

        return GetSpan(basis, n);
    }

    internal static Covariance FromBasis(RealMatrix basis)
    {
        var n = basis.ColumnCount;
        if (basis.RowCount != 2 * n) throw new ArgumentException("The blade needs the dimension n in a space with 2n dimensions.");

        var a = basis.SubMatrix(0, n, 0, n);
        var svd = basis.SubMatrix(n, n, 0, n).SafeSvd();
        var (rank, v) = (svd.S.Count(s => s > 1e-13), svd.VT.Transpose());
        var unknown = rank == n ? Empty(n) : a * v.SubMatrix(0, n, rank, n - rank);
        if (rank == 0) return new Covariance(Empty(n), unknown);

        // For x = P·y and y = B·c, the matrix of P on the known directions is A·B⁺ in the basis of the singular vectors.
        var u = svd.U.SubMatrix(0, n, 0, rank);
        var p = u.TransposeThisAndMultiply(a * v.SubMatrix(0, n, 0, rank));
        p = DenseMatrix.Create(rank, rank, (i, j) => p[i, j] / svd.S[j]);
        var limit = 1e-6 * Math.Max(1, p.Enumerate().Max(Math.Abs));
        var evd = (0.5 * (p + p.Transpose())).Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Symmetric);
        if ((p - p.Transpose()).Enumerate().Max(Math.Abs) > limit || evd.EigenValues.Min(x => x.Real) < -limit)
            throw new ArgumentException("The blade does not belong to a covariance.");

        return new Covariance(u * evd.EigenVectors * DenseMatrix.CreateDiagonal(rank, rank, i => Math.Sqrt(Math.Max(evd.EigenValues[i].Real, 0))), unknown);
    }
}

/// <summary>The test of a linear system with principal angles.</summary>
/// <param name="Angles">
/// The principal angles between the blade of the state and the blade of an unknown or an exact state, in growing order. A zero
/// angle belongs to a missing direction.
/// </param>
/// <param name="Missing">The blade of the directions that are missing, or null.</param>
public sealed record ObservabilityResult(IReadOnlyList<double> Angles, EuclideanSubspace? Missing)
{
    /// <summary>True if no direction is missing.</summary>
    public bool IsComplete => Missing is null;
}

/// <summary>The covariances of a filter after a long time.</summary>
/// <param name="Prediction">The covariance before a measurement. It solves the discrete algebraic Riccati equation.</param>
/// <param name="Estimate">The covariance after a measurement.</param>
/// <param name="Gain">The matrix K with x̂ + K·(z − H·x̂) as the estimate.</param>
/// <param name="ClosedLoop">
/// The matrix F·(1 − K·H) of the prediction error. The filter forgets its start if all eigenvalues are inside the unit circle.
/// </param>
/// <param name="IsStable">True if the filter forgets its start.</param>
public sealed record SteadyState(Covariance Prediction, Covariance Estimate, RealMatrix Gain, RealMatrix ClosedLoop, bool IsStable);

/// <summary>A measurement and then a step in time as a linear relation between the blades of covariances.</summary>
/// <remarks>
/// The system is x′ = F·x + w and z = H·x + v. Singular matrices are allowed. The methods are for analysis. To run a filter, use
/// <see cref="LinearKalmanFilter"/>.
/// </remarks>
public sealed class FilterStep
{
    private readonly RealMatrix _relation;

    /// <summary>A measurement and then a step in time.</summary>
    /// <param name="matrix">The matrix F.</param>
    /// <param name="noise">The covariance of w.</param>
    /// <param name="measurementMatrix">The matrix H, or null for a step without a measurement.</param>
    /// <param name="measurementNoise">The covariance of v, or null for exact measurements.</param>
    public FilterStep(RealMatrix matrix, Covariance noise, RealMatrix? measurementMatrix = null, Covariance? measurementNoise = null)
    {
        var n = matrix.RowCount;
        var h = measurementMatrix ?? new DenseMatrix(0, n);
        // An estimated noise counts with its present value.
        noise = noise.Current.Fixed;
        var r = measurementNoise?.Current.Fixed ?? Covariance.Zero(h.RowCount);
        if (matrix.ColumnCount != n || noise.Dimension != n || h.ColumnCount != n || r.Dimension != h.RowCount)
            throw new ArgumentException("The sizes of the matrices do not agree.");
        if (!noise.IsFinite || !r.IsFinite) throw new ArgumentException("The noise must have a finite covariance.");

        (Matrix, Noise, MeasurementMatrix, MeasurementNoise) = (matrix, noise, h, r);
        _relation = Create(Enumerable.Repeat(1d, n).ToArray());
    }

    private FilterStep(FilterStep first, RealMatrix relation)
        => (Matrix, Noise, MeasurementMatrix, MeasurementNoise, _relation)
            = (first.Matrix, first.Noise, first.MeasurementMatrix, first.MeasurementNoise, relation);

    /// <summary>The matrix F.</summary>
    public RealMatrix Matrix { get; }

    /// <summary>The covariance of w.</summary>
    public Covariance Noise { get; }

    /// <summary>The matrix H.</summary>
    public RealMatrix MeasurementMatrix { get; }

    /// <summary>The covariance of v.</summary>
    public Covariance MeasurementNoise { get; }

    /// <summary>The number of coordinates of the state.</summary>
    public int Dimension => Matrix.RowCount;

    /// <summary>The blade of the covariance after the step.</summary>
    public EuclideanSubspace Apply(EuclideanSubspace blade)
    {
        if (blade.BasisMatrix.RowCount != 2 * Dimension || blade.BasisMatrix.ColumnCount != Dimension)
            throw new ArgumentException("The blade does not belong to a covariance of this state.");

        return EuclideanQuadraticSpace.Euclidean(2 * Dimension).Subspace(Apply(_relation, blade.BasisMatrix));
    }

    /// <summary>The blade of the covariance after this many steps. The number of operations grows like its logarithm.</summary>
    public EuclideanSubspace Apply(EuclideanSubspace blade, long count)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(count);

        for (var relation = _relation; count > 0; count >>= 1)
        {
            if ((count & 1) != 0) blade = new FilterStep(this, relation).Apply(blade);
            if (count > 1) relation = Follow(relation, relation);
        }

        return blade;
    }

    /// <summary>The covariances after a long time from an unknown start.</summary>
    /// <remarks>
    /// The relation of a step is doubled until the number of steps has no influence any more, and Newton's method removes the
    /// rounding errors. F can be singular, and measurements can be exact. Directions that no measurement shows stay unknown if they
    /// do not decay.
    /// </remarks>
    public SteadyState GetSteadyState()
    {
        var n = Dimension;
        var lost = GetLostDirections();
        if (lost.ColumnCount > 0)
        {
            // These directions stay unknown, and they have no influence on the others.
            if (lost.ColumnCount == n) return GetResult(new Covariance(Empty(n), lost));

            var rest = lost.SafeSvd().U.SubMatrix(0, n, lost.ColumnCount, n - lost.ColumnCount);
            var small = new FilterStep(rest.TransposeThisAndMultiply(Matrix * rest), Noise.Map(rest.Transpose()), MeasurementMatrix * rest, MeasurementNoise);

            return GetResult(new Covariance(Times(rest, small.GetSteadyState().Prediction.Root), lost));
        }

        var units = Enumerable.Repeat(1d, n).ToArray();
        var p = Noise;
        for (var pass = 0; pass < 2; pass++)
        {
            var scale = DenseMatrix.CreateDiagonal(n, n, i => units[i]);
            p = Double(Create(units));
            p = new Covariance(Times(scale, p.Root), Times(scale, p.Unknown));
            // The angles are most accurate for covariances near 1.
            units = p.Deviations.Select(d => double.IsFinite(d) && d > 0 ? d : 1).ToArray();
        }

        // One step with square roots removes most rounding errors of the products.
        for (var k = 0; k < 2; k++) p = new Conditioning(p, MeasurementMatrix, MeasurementNoise).Posterior.Map(Matrix).Plus(Noise);
        for (var k = 0; k < 4; k++)
        {
            var result = GetResult(p);
            if (!result.IsStable) return result;

            // Newton's method: the covariance of a filter that always uses this gain, as a sum without subtractions.
            var step = result.ClosedLoop;
            p = Accumulate(step, Beside(Noise.Root, Times(Matrix * result.Gain, MeasurementNoise.Root)));
        }

        return GetResult(p);
    }

    /// <summary>The covariance P = A·P·Aᵀ + S·Sᵀ of a state after many stable steps with the matrix A and this noise.</summary>
    internal static Covariance Accumulate(RealMatrix step, RealMatrix noiseRoot)
    {
        var root = Compress(noiseRoot);
        for (var i = 0; i < 60 && root.ColumnCount > 0; i++)
        {
            var more = step * root;
            var (added, size) = (RowNorms(more), RowNorms(root));
            if (Enumerable.Range(0, added.Length).All(j => added[j] <= 1e-17 * size[j])) break;

            (root, step) = (Compress(Beside(root, more)), step * step);
        }

        return new Covariance(root);
    }

    private SteadyState GetResult(Covariance p)
    {
        var c = new Conditioning(p, MeasurementMatrix, MeasurementNoise);
        var gain = c.GetGain();
        var loop = Matrix * (Identity(Dimension) - Times(gain, MeasurementMatrix));

        return new SteadyState(p, c.Posterior, gain, loop, p.IsFinite && loop.Evd().EigenValues.Max(x => x.Magnitude) < 1 - 1e-9);
    }

    private Covariance Double(RealMatrix relation)
    {
        var n = Dimension;
        // Every positive definite start has the same limit as an unknown one, and it also forgets directions that only decay.
        var (blade, change) = (Apply(relation, Identity(n).Stack(Identity(n)) / Math.Sqrt(2)), double.PositiveInfinity);
        for (var k = 0; k < 60; k++)
        {
            var last = blade;
            blade = Apply(relation, blade);
            var before = change;
            change = (blade - last * last.TransposeThisAndMultiply(blade)).FrobeniusNorm();
            // The changes decrease until only rounding errors are left.
            if (change <= 1e-15 || change <= 1e-7 && change >= 0.4 * before) break;

            relation = Follow(relation, relation);
        }

        return CovarianceBlades.FromBasis(blade);
    }

    /// <summary>The directions that no measurement shows and that do not decay.</summary>
    private RealMatrix GetLostDirections()
    {
        var n = Dimension;
        var basis = MeasurementMatrix.RowCount == 0 ? Identity(n)
            : CovarianceBlades.GetObservability(Matrix, MeasurementMatrix).Missing?.BasisMatrix ?? Empty(n);
        if (basis.ColumnCount == 0) return basis;

        // The factors of the characteristic polynomial for the decaying part remove this part.
        var f = basis.TransposeThisAndMultiply(Matrix * basis);
        var (rest, count) = (Identity(f.RowCount), 0);
        foreach (var x in f.Evd().EigenValues)
        {
            if (x.Magnitude >= 1 - 1e-6) count++;
            else if (x.Imaginary >= 0)
            {
                var factor = x.Imaginary == 0 ? f - x.Real * Identity(f.RowCount)
                    : f * f - 2 * x.Real * f + x.Magnitude * x.Magnitude * Identity(f.RowCount);
                rest = factor * rest;
                rest /= Math.Max(rest.FrobeniusNorm(), 1e-300);
            }
        }

        return count == 0 ? Empty(n) : basis * CovarianceBlades.GetSpan(rest, count);
    }

    /// <summary>An orthonormal basis of the pairs of a vector before and a vector after the step.</summary>
    private RealMatrix Create(double[] units)
    {
        var (n, m) = (Dimension, MeasurementMatrix.RowCount);
        var f = DenseMatrix.Create(n, n, (i, j) => Matrix[i, j] * units[j] / units[i]);
        var q = DenseMatrix.Create(n, Noise.Root.ColumnCount, (i, j) => Noise.Root[i, j] / units[i]);
        // (x, Fᵀ·y) to (F·x + Q·y, y)
        var prediction = new DenseMatrix(4 * n, 2 * n);
        for (var i = 0; i < n; i++) prediction[i, i] = prediction[3 * n + i, n + i] = 1;
        prediction.SetSubMatrix(n, n, f.Transpose());
        prediction.SetSubMatrix(2 * n, 0, f);
        if (q.ColumnCount > 0) prediction.SetSubMatrix(2 * n, n, q.TransposeAndMultiply(q));
        if (m == 0) return CovarianceBlades.GetSpan(prediction, 2 * n);

        // (x, y) to (x, y + Hᵀ·μ) with R·μ = H·x
        var h = MeasurementMatrix * DenseMatrix.CreateDiagonal(n, n, i => units[i]);
        var r = MeasurementNoise.Root;
        var size = Positive(RowNorms(Beside(h, r)));
        h = DenseMatrix.Create(m, n, (i, j) => h[i, j] / size[i]);
        r = DenseMatrix.Create(m, r.ColumnCount, (i, j) => r[i, j] / size[i]);
        var both = h.Append(r.ColumnCount == 0 ? new DenseMatrix(m, m) : -r.TransposeAndMultiply(r)).SafeSvd();
        var rank = both.S.Count(s => s > 1e-14 * both.S.Max());
        var free = both.VT.SubMatrix(rank, n + m - rank, 0, n + m).Transpose();
        var (x, k) = (free.SubMatrix(0, n, 0, free.ColumnCount), free.ColumnCount);
        var update = new DenseMatrix(4 * n, k + n);
        update.SetSubMatrix(0, 0, x);
        update.SetSubMatrix(2 * n, 0, x);
        update.SetSubMatrix(3 * n, 0, h.TransposeThisAndMultiply(free.SubMatrix(n, m, 0, k)));
        for (var i = 0; i < n; i++) update[n + i, k + i] = update[3 * n + i, k + i] = 1;

        return Follow(CovarianceBlades.GetSpan(update, 2 * n), CovarianceBlades.GetSpan(prediction, 2 * n));
    }

    private static RealMatrix Apply(RealMatrix relation, RealMatrix blade)
    {
        var n = blade.ColumnCount;
        // The part of the pairs whose first vector is in the subspace.
        var across = blade.SafeSvd().U.SubMatrix(0, 2 * n, n, n);
        var c = GetKernel(across.TransposeThisAndMultiply(relation.SubMatrix(0, 2 * n, 0, 2 * n)));

        return CovarianceBlades.GetSpan(relation.SubMatrix(2 * n, 2 * n, 0, 2 * n) * c, n);
    }

    /// <summary>The pairs (a, c) for which some b has (a, b) in the first relation and (b, c) in the second one.</summary>
    private static RealMatrix Follow(RealMatrix first, RealMatrix second)
    {
        var k = first.ColumnCount;
        var both = GetKernel(first.SubMatrix(k, k, 0, k).Append(-second.SubMatrix(0, k, 0, k)));

        return CovarianceBlades.GetSpan((first.SubMatrix(0, k, 0, k) * both.SubMatrix(0, k, 0, both.ColumnCount))
            .Stack(second.SubMatrix(k, k, 0, k) * both.SubMatrix(k, k, 0, both.ColumnCount)), k);
    }

    /// <summary>An orthonormal basis of the vectors that the matrix, whose size is about 1, maps to zero.</summary>
    private static RealMatrix GetKernel(RealMatrix a)
    {
        var svd = a.SafeSvd();
        var rank = svd.S.Count(s => s > 1e-13);

        return svd.VT.SubMatrix(rank, a.ColumnCount - rank, 0, a.ColumnCount).Transpose();
    }
}

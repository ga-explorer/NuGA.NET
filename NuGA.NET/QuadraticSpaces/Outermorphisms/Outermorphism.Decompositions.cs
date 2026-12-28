using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace NuGA.NET.QuadraticSpaces.Outermorphisms;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

public partial class Outermorphism<TInSpace, TOutSpace>
{
    private OutermorphismSvd<TInSpace, TOutSpace>? _metricSvd;

    /// <summary>The principal directions and stretches. Both metrics must be positive definite.</summary>
    /// <exception cref="InvalidOperationException">A metric is not positive definite.</exception>
    public OutermorphismSvd<TInSpace, TOutSpace> SingularValueDecomposition() => _metricSvd ??= new OutermorphismSvd<TInSpace, TOutSpace>(this);

    /// <summary>The parts f = isometry ∘ stretch.</summary>
    /// <remarks>
    /// They exist for every map between spaces with positive definite metrics. For other metrics the method needs an invertible map, and
    /// the parts need not exist.
    /// </remarks>
    /// <exception cref="InvalidOperationException">The map has no polar decomposition in this metric.</exception>
    public PolarDecomposition<TInSpace, TOutSpace> PolarDecomposition() => PolarDecomposition<TInSpace, TOutSpace>.Of(this);

    /// <summary>The largest factor by which the map stretches a vector. Both metrics must be positive definite.</summary>
    /// <exception cref="InvalidOperationException">A metric is not positive definite.</exception>
    public double Norm() => SingularValueDecomposition().SingularValues[0];

    /// <summary>The largest factor for the volume of a k-blade divided by the smallest one. It is infinite if a k-blade maps to 0.</summary>
    /// <remarks>
    /// For the grade 1 these are the lengths of vectors. For the grade of the whole space there is only one factor, so the number is 1.
    /// </remarks>
    /// <param name="grade">The grade k.</param>
    /// <exception cref="InvalidOperationException">A metric is not positive definite.</exception>
    public double ConditionNumber(int grade = 1) => SingularValueDecomposition().ConditionNumber(grade);

    /// <summary>
    /// The number √(Σ log² sᵢ) for the stretches sᵢ: the size of the logarithm of the stretch (the Hencky strain).
    /// </summary>
    /// <remarks>
    /// It is 0 for an isometry, and f and its inverse have the same distance. It is infinite if a vector maps to 0. Both metrics must be
    /// positive definite.
    /// </remarks>
    /// <exception cref="InvalidOperationException">A metric is not positive definite.</exception>
    public double DistanceToIsometry()
    {
        var svd = SingularValueDecomposition();

        return svd.Rank < Matrix.ColumnCount ? double.PositiveInfinity : Math.Sqrt(svd.SingularValues.Sum(s => Math.Log(s) * Math.Log(s)));
    }

    /// <summary>
    /// The nearest map whose image has at most <paramref name="rank"/> dimensions. Both metrics must be positive definite.
    /// </summary>
    /// <exception cref="InvalidOperationException">A metric is not positive definite.</exception>
    public virtual Outermorphism<TInSpace, TOutSpace> LowRankApproximation(int rank)
        => new(InputSpace, OutputSpace, SingularValueDecomposition().TruncatedMatrix(rank));

    /// <summary>The map that takes y to the shortest x for which f(x) is as near as possible to y.</summary>
    /// <remarks>
    /// Lengths are those of the two metrics, so a metric can hold the weights of measurements. The metrics must be positive definite,
    /// except for an invertible map, whose inverse this is.
    /// </remarks>
    /// <param name="rank">Keeps only the largest stretches, which suppresses noise. Null keeps all that are not zero.</param>
    /// <exception cref="InvalidOperationException">A metric is not positive definite.</exception>
    public virtual Outermorphism<TOutSpace, TInSpace> Pseudoinverse(int? rank = null)
        => rank is null && IsInvertible ? Inverse() : new(OutputSpace, InputSpace, SingularValueDecomposition().PseudoinverseMatrix(rank));

    /// <summary>The map f·exp(t·log(f⁻¹·g)), which is f at t = 0 and g at t = 1. Both maps must be invertible.</summary>
    /// <param name="other">The map g.</param>
    /// <param name="t">The parameter t.</param>
    /// <exception cref="InvalidOperationException">
    /// f⁻¹·g has no real logarithm, for example because the determinants have different signs.
    /// </exception>
    public Outermorphism<TInSpace, TOutSpace> Interpolate(Outermorphism<TInSpace, TOutSpace> other, double t)
    {
        ArgumentNullException.ThrowIfNull(other);
        if (!OutermorphismCore.HaveSameMetric(InputSpace, other.InputSpace) || !OutermorphismCore.HaveSameMetric(OutputSpace, other.OutputSpace))
            throw new ArgumentException("Both maps need the same spaces.", nameof(other));

        var step = new Outermorphism<TInSpace>(
            InputSpace, InverseMatrix() * other.Matrix, KnownInverse is null || other.KnownInverse is null ? null : other.KnownInverse * Matrix);

        return Compose((Outermorphism<TInSpace, TInSpace>)step.FractionalPower(t));
    }
}

/// <summary>
/// The singular value decomposition f(vᵢ) = sᵢ·uᵢ of a map between two spaces with positive definite metrics.
/// </summary>
/// <remarks>
/// The vectors vᵢ are orthonormal in the metric of the input space and the uᵢ in the one of the output space. The stretches sᵢ are in
/// descending order. The unit k-blades that grow most are the ones of the first k vectors, and their factor is s₁⋯s_k. The extension
/// methods InputSubspace and OutputSubspace return these blades.
/// </remarks>
public sealed class OutermorphismSvd<TInSpace, TOutSpace>
    where TInSpace : QuadraticSpaceBase
    where TOutSpace : QuadraticSpaceBase
{
    private readonly RealMatrix _inputRows;

    private readonly RealMatrix _outputRows;

    internal OutermorphismSvd(Outermorphism<TInSpace, TOutSpace> map)
    {
        var (toIn, fromIn) = OutermorphismCore.OrthonormalCoordinates(map.InputSpace);
        var (toOut, fromOut) = OutermorphismCore.OrthonormalCoordinates(map.OutputSpace);
        var a = toOut * map.Matrix * fromIn;
        var svd = NuGA.NET.Matrices.SafeSvdUtils.SafeSvd(a);
        var k = Math.Min(a.RowCount, a.ColumnCount);
        var (u, vt) = (svd.U.SubMatrix(0, a.RowCount, 0, k), svd.VT.SubMatrix(0, k, 0, a.ColumnCount));
        var v = fromIn * vt.Transpose();
        for (var i = 0; i < k; i++)
        {
            // The signs of a pair (u, v) are arbitrary. The largest number in each v is positive here.
            var column = v.Column(i);
            if (column[column.AbsoluteMaximumIndex()] >= 0.0) continue;
            v.SetColumn(i, -column);
            u.SetColumn(i, -u.Column(i));
            vt.SetRow(i, -vt.Row(i));
        }

        Outermorphism = map;
        SingularValues = svd.S.ToArray();
        InputVectors = v;
        OutputVectors = fromOut * u;
        _inputRows = vt * toIn;
        _outputRows = u.Transpose() * toOut;
    }

    /// <summary>The map.</summary>
    public Outermorphism<TInSpace, TOutSpace> Outermorphism { get; }

    /// <summary>The stretches sᵢ, from the largest to the smallest one.</summary>
    public IReadOnlyList<double> SingularValues { get; }

    /// <summary>The matrix with the columns vᵢ. Do not change its entries.</summary>
    public RealMatrix InputVectors { get; }

    /// <summary>The matrix with the columns uᵢ. Do not change its entries.</summary>
    public RealMatrix OutputVectors { get; }

    /// <summary>The number of stretches above the Rank tolerance times the largest one.</summary>
    public int Rank => SingularValues.Count(s => s > Outermorphism.InputSpace.Tolerances.Rank * SingularValues[0]);

    /// <summary>The largest gain divided by the smallest one for k-blades. It is infinite if a k-blade maps to 0.</summary>
    /// <param name="grade">The grade k.</param>
    public double ConditionNumber(int grade = 1)
    {
        CheckGrade(grade);
        var n = SingularValues.Count;
        if (grade > 0 && (n < InputVectors.RowCount || SingularValues[^1] == 0.0)) return double.PositiveInfinity;

        // The common stretches cancel.
        var k = Math.Min(grade, n - grade);

        return Enumerable.Range(0, Math.Max(k, 0)).Aggregate(1.0, (x, i) => x * (SingularValues[i] / SingularValues[n - 1 - i]));
    }

    private void CheckGrade(int grade)
    {
        if (grade < 0 || grade > InputVectors.RowCount)
            throw new ArgumentOutOfRangeException(nameof(grade), "The grade must be between 0 and the dimension of the input space.");
    }

    /// <summary>The largest factor for the volume of a k-blade: a length for the grade 1, an area for 2, and so on.</summary>
    /// <param name="grade">The grade k.</param>
    public double LargestGain(int grade = 1)
    {
        CheckGrade(grade);

        return grade > SingularValues.Count ? 0.0 : SingularValues.Take(grade).Aggregate(1.0, (x, y) => x * y);
    }

    /// <summary>The smallest factor for the volume of a k-blade. It is 0 if a k-blade maps to 0.</summary>
    /// <param name="grade">The grade k.</param>
    public double SmallestGain(int grade = 1)
    {
        CheckGrade(grade);

        return grade > 0 && SingularValues.Count < InputVectors.RowCount ? 0.0 : SingularValues.TakeLast(grade).Aggregate(1.0, (x, y) => x * y);
    }

    internal void CheckCount(int count)
    {
        if (count < 1 || count > SingularValues.Count)
            throw new ArgumentOutOfRangeException(nameof(count), $"The number of dimensions must be between 1 and {SingularValues.Count}.");
    }

    internal RealMatrix TruncatedMatrix(int rank)
    {
        CheckCount(rank);

        return Combine(OutputVectors, i => SingularValues[i], _inputRows, rank);
    }

    internal RealMatrix PseudoinverseMatrix(int? rank)
    {
        if (rank is { } count) CheckCount(count);

        return Combine(InputVectors, i => 1.0 / SingularValues[i], _outputRows, Math.Min(rank ?? Rank, Rank));
    }

    internal RealMatrix Solve(RealMatrix y)
        => InputVectors * (_outputRows * y).MapIndexed(
            (i, _, v) => i < Rank ? v / SingularValues[i] : 0.0, MathNet.Numerics.LinearAlgebra.Zeros.Include);

    /// <summary>The matrix of the isometry, and its inverse if it is square.</summary>
    internal (RealMatrix Matrix, RealMatrix? Inverse) IsometryMatrices()
        => (OutputVectors * _inputRows, InputVectors.RowCount == OutputVectors.RowCount ? InputVectors * _outputRows : null);

    /// <summary>The self-adjoint matrix of the input space with the same stretches.</summary>
    internal RealMatrix StretchMatrix() => Combine(InputVectors, i => SingularValues[i], _inputRows, SingularValues.Count);

    private static RealMatrix Combine(RealMatrix columns, Func<int, double> factor, RealMatrix rows, int count)
        => count == 0
            ? new DenseMatrix(columns.RowCount, rows.ColumnCount)
            : columns.SubMatrix(0, columns.RowCount, 0, count) * DenseMatrix.CreateDiagonal(count, count, factor) * rows.SubMatrix(0, count, 0, rows.ColumnCount);
}

/// <summary>The parts of a map f = isometry ∘ stretch.</summary>
/// <param name="Outermorphism">The map f.</param>
/// <param name="Isometry">
/// The nearest map that keeps all inner products. If the output space is smaller, it keeps those of the vectors orthogonal to the
/// kernel. It is a reflection or rotoreflection if the determinant is negative.
/// </param>
/// <param name="Stretch">The self-adjoint operator of the input space that acts first.</param>
public sealed record PolarDecomposition<TInSpace, TOutSpace>(
    Outermorphism<TInSpace, TOutSpace> Outermorphism, Outermorphism<TInSpace, TOutSpace> Isometry, Outermorphism<TInSpace> Stretch)
    where TInSpace : QuadraticSpaceBase
    where TOutSpace : QuadraticSpaceBase
{
    /// <summary>The self-adjoint operator P of the output space with f = P ∘ isometry.</summary>
    public Outermorphism<TOutSpace> OutputStretch()
        => new(Outermorphism.OutputSpace, Outermorphism.Matrix * Isometry.Adjoint().Matrix);

    internal static PolarDecomposition<TInSpace, TOutSpace> Of(Outermorphism<TInSpace, TOutSpace> f)
    {
        QuadraticSpaceBase x = f.InputSpace, y = f.OutputSpace;
        if (x.IsPositiveDefinite && y.IsPositiveDefinite)
        {
            var svd = f.SingularValueDecomposition();
            var (matrix, inverse) = svd.IsometryMatrices();

            return new PolarDecomposition<TInSpace, TOutSpace>(
                f, new Outermorphism<TInSpace, TOutSpace>(f.InputSpace, f.OutputSpace, matrix, inverse),
                new Outermorphism<TInSpace>(f.InputSpace, svd.StretchMatrix()));
        }

        if (x.IsDegenerate || y.IsDegenerate || !f.IsInvertible)
            throw new InvalidOperationException(
                "The polar decomposition needs positive definite metrics, or an invertible map and metrics that are not degenerate.");

        var n = x.Dimensions;
        double LogDeterminant(RealMatrix a) => a.LU().U.Diagonal().Sum(d => Math.Log(Math.Abs(d)));
        var goal = 0.5 * (LogDeterminant(x.MetricMatrix) + LogDeterminant(y.MetricMatrixInverse));
        RealMatrix w = f.Matrix;
        var (isScaled, last) = (true, double.PositiveInfinity);
        for (var i = 0; i < 100; i++)
        {
            // Newton's method. The average of W and its inverse adjoint converges to the isometry.
            var size = LogDeterminant(w);
            if (!double.IsFinite(size)) break;
            var factor = isScaled ? Math.Exp((goal - size) / n) : 1.0;
            var step = 0.5 * (factor * w + y.MetricMatrixInverse * w.Inverse().Transpose() * x.MetricMatrix / factor);
            var change = (step - w).FrobeniusNorm() / Math.Max(step.FrobeniusNorm(), 1e-300);
            w = step;
            if (!double.IsFinite(change)) break;
            if (change <= 1e-15 * n || (change <= 1e-10 && change >= last))
            {
                var inverse = x.MetricMatrixInverse * w.Transpose() * y.MetricMatrix;
                var isometry = new Outermorphism<TInSpace, TOutSpace>(f.InputSpace, f.OutputSpace, w, inverse);
                var stretch = new Outermorphism<TInSpace>(f.InputSpace, inverse * f.Matrix);
                if (isometry.IsIsometry() && stretch.Matrix.Evd().EigenValues.All(e => e.Real > 0.0))
                    return new PolarDecomposition<TInSpace, TOutSpace>(f, isometry, stretch);
                break;
            }

            // Near the solution the scaling only adds rounding errors.
            isScaled = isScaled && change > 1e-2;
            last = change;
        }

        throw new InvalidOperationException("The map has no polar decomposition in this metric.");
    }
}

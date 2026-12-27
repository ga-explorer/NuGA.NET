using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Spaces;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace NuGA.NET.QuadraticSpaces.Outermorphisms;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// The extension f(a ∧ b) = f(a) ∧ f(b) of a linear map x ↦ A·x from one quadratic space to another one.
/// <para>
/// A is an m×n matrix, where m is the dimension of the output space and n the one of the input space. The object cannot be
/// changed. The static class <see cref="Outermorphism"/> creates it.
/// </para>
/// <para>
/// The methods whose result is a subspace or a bivector, such as MapSubspace, MapBivector, Image, Kernel and PullBack, are
/// extension methods in this namespace, with one version for each class of quadratic space. This gives them the exact result
/// type: a map into a <see cref="CanonicalQuadraticSpace"/> returns canonical subspaces.
/// </para>
/// </summary>
/// <remarks>
/// A blade whose image has a smaller dimension maps to the zero blade. If A has full column rank, no blade maps to zero. Use a
/// similitude where the map is one: it is more accurate, and it has an exact inverse and a logarithm.
/// </remarks>
/// <typeparam name="TInSpace">The class of the input space.</typeparam>
/// <typeparam name="TOutSpace">The class of the output space.</typeparam>
public partial class Outermorphism<TInSpace, TOutSpace>
    where TInSpace : QuadraticSpaceBase
    where TOutSpace : QuadraticSpaceBase
{
    private const long MaxCompoundEntries = 4_000_000;

    private readonly Lazy<XGaQuadraticSpaceAlgebra> _inputAlgebra;

    private readonly Lazy<XGaQuadraticSpaceAlgebra> _outputAlgebra;

    private MathNet.Numerics.LinearAlgebra.Factorization.Svd<double>? _svd;

    private int? _rank;

    /// <summary>Creates the map. The inverse is given if it is known, so that the map counts as invertible.</summary>
    internal Outermorphism(TInSpace inputSpace, TOutSpace outputSpace, RealMatrix matrix, RealMatrix? knownInverse = null)
    {
        ArgumentNullException.ThrowIfNull(inputSpace);
        ArgumentNullException.ThrowIfNull(outputSpace);
        ArgumentNullException.ThrowIfNull(matrix);
        if (matrix.RowCount != outputSpace.Dimensions || matrix.ColumnCount != inputSpace.Dimensions)
            throw new ArgumentException(
                $"The matrix needs the size {outputSpace.Dimensions}×{inputSpace.Dimensions}, one row for each output dimension and one column for each input dimension.",
                nameof(matrix));

        Matrix = DenseMatrix.OfMatrix(matrix);
        if (!Matrix.Values.All(double.IsFinite))
            throw new ArgumentException("The matrix must be finite.", nameof(matrix));

        InputSpace = inputSpace;
        OutputSpace = outputSpace;
        KnownInverse = knownInverse is null ? null : DenseMatrix.OfMatrix(knownInverse);
        _inputAlgebra = new Lazy<XGaQuadraticSpaceAlgebra>(() => new XGaQuadraticSpaceAlgebra(InputSpace));
        _outputAlgebra = new Lazy<XGaQuadraticSpaceAlgebra>(() => new XGaQuadraticSpaceAlgebra(OutputSpace));
    }

    /// <summary>The space of the objects to map.</summary>
    public TInSpace InputSpace { get; }

    /// <summary>The space of the images.</summary>
    public TOutSpace OutputSpace { get; }

    /// <summary>The m×n matrix A. Do not change its entries.</summary>
    protected internal DenseMatrix Matrix { get; }

    /// <summary>The matrix A⁻¹, or null if only a computation can tell whether it exists.</summary>
    protected internal DenseMatrix? KnownInverse { get; }

    /// <summary>A copy of the m×n matrix A.</summary>
    public RealMatrix GetMatrix() => Matrix.Clone();

    // ----------------------------------------------------------------------------------------------------- properties

    internal MathNet.Numerics.LinearAlgebra.Factorization.Svd<double> Svd => _svd ??= Matrix.SafeSvd();

    /// <summary>The number of singular values above the Rank tolerance times the largest one.</summary>
    public int Rank => _rank ??= KnownInverse is not null
        ? Matrix.ColumnCount
        : Svd.S.Count(s => s > InputSpace.Tolerances.Rank * Svd.S[0]);

    /// <summary>True if only 0 maps to 0.</summary>
    public bool IsInjective => Rank == Matrix.ColumnCount;

    /// <summary>True if the images fill the output space.</summary>
    public bool IsSurjective => Rank == Matrix.RowCount;

    /// <summary>True if the map has an inverse.</summary>
    public bool IsInvertible => IsInjective && Matrix.RowCount == Matrix.ColumnCount;

    /// <summary>Lengths up to this number are rounding errors of a map that loses a dimension.</summary>
    internal double Floor => IsInjective ? 0.0 : InputSpace.Tolerances.Rank * Matrix.FrobeniusNorm();

    /// <summary>The number c with AᵀM_outA = c·M_in, or null. If c is given, only this number is tested.</summary>
    private double? FindSquaredFactor(double? given)
    {
        var n = Matrix.ColumnCount;
        var expected = InputSpace.MetricMatrix;
        var gram = Matrix.TransposeThisAndMultiply(OutputSpace.GetMetricWeightedColumnVectors(Matrix));
        var norms = Matrix.ColumnNorms(2);
        var scale = OutputSpace.MetricEntryScale;

        double square;
        if (given.HasValue)
        {
            square = given.Value;
        }
        else
        {
            // Least squares, with weights that make the rounding errors of all entries equal.
            double sum = 0, total = 0;
            for (var j = 0; j < n; j++)
                for (var i = 0; i < n; i++)
                {
                    var size = scale * norms[i] * norms[j];
                    if (expected[i, j] == 0.0 || !(size > 0.0)) continue;
                    sum += gram[i, j] / size * (expected[i, j] / size);
                    total += expected[i, j] / size * (expected[i, j] / size);
                }

            square = total > 0.0 ? sum / total : 0.0;
        }

        for (var j = 0; j < n; j++)
            for (var i = 0; i < n; i++)
            {
                var bound = InputSpace.MetricCheckTolerance * Math.Max(Math.Abs(square * expected[i, j]), scale * norms[i] * norms[j]);
                if (!(Math.Abs(gram[i, j] - square * expected[i, j]) <= bound)) return null;
            }

        return square;
    }

    // ------------------------------------------------------------------------------------------- vectors, multivectors

    /// <summary>The image A·x of a vector.</summary>
    public RealVector MapVector(RealVector vector)
    {
        ArgumentNullException.ThrowIfNull(vector);

        return vector.Count == Matrix.ColumnCount
            ? Matrix * vector
            : throw new ArgumentException("The vector must have the dimension of the input space.", nameof(vector));
    }

    /// <summary>The images of the columns of a matrix.</summary>
    public RealMatrix MapColumnVectors(RealMatrix columnVectors)
    {
        ArgumentNullException.ThrowIfNull(columnVectors);

        return columnVectors.RowCount == Matrix.ColumnCount
            ? Matrix * columnVectors
            : throw new ArgumentException("The columns must have the dimension of the input space.", nameof(columnVectors));
    }

    /// <summary>The geometric algebra of the input space. <see cref="MapMultivector"/> takes its multivectors.</summary>
    public XGaQuadraticSpaceAlgebra InputAlgebra => _inputAlgebra.Value;

    /// <summary>The geometric algebra of the output space. <see cref="MapMultivector"/> returns its multivectors.</summary>
    public XGaQuadraticSpaceAlgebra OutputAlgebra => _outputAlgebra.Value;

    /// <summary>The image of a multivector of <see cref="InputAlgebra"/>. It belongs to <see cref="OutputAlgebra"/>.</summary>
    public XGaFloat64Multivector MapMultivector(XGaFloat64Multivector multivector)
    {
        ArgumentNullException.ThrowIfNull(multivector);
        var images = Matrix.EnumerateColumns().Select(c => OutputAlgebra.FromVector(c)).ToArray();

        return XGaQuadraticSpaceAlgebra.Map(InputAlgebra.ToCoordinates(multivector), images, OutputAlgebra.Processor);
    }

    /// <summary>The normal of the image of a hyperplane. See <see cref="InverseAdjoint"/>.</summary>
    public RealVector MapHyperplaneNormal(RealVector normal) => InverseAdjoint().MapVector(normal);

    // ----------------------------------------------------------------------------------------------------- operations

    /// <summary>The map "first <paramref name="first"/>, then this one".</summary>
    public Outermorphism<TFirstSpace, TOutSpace> Compose<TFirstSpace>(Outermorphism<TFirstSpace, TInSpace> first)
        where TFirstSpace : QuadraticSpaceBase
    {
        ArgumentNullException.ThrowIfNull(first);
        var (matrix, inverse) = ComposeCore(first.OutputSpace, first.Matrix, first.KnownInverse);

        return new Outermorphism<TFirstSpace, TOutSpace>(first.InputSpace, OutputSpace, matrix, inverse);
    }

    private protected (RealMatrix, RealMatrix?) ComposeCore(TInSpace space, RealMatrix matrix, RealMatrix? inverse)
    {
        if (!OutermorphismCore.HaveSameMetric(InputSpace, space))
            throw new ArgumentException("The output space of the first map must be the input space of the second one.");

        return (Matrix * matrix, KnownInverse is null || inverse is null ? null : inverse * KnownInverse);
    }

    /// <summary>The inverse map.</summary>
    /// <exception cref="InvalidOperationException">The map is not invertible.</exception>
    public virtual Outermorphism<TOutSpace, TInSpace> Inverse()
        => new(OutputSpace, InputSpace, InverseMatrix(), Matrix);

    private protected RealMatrix InverseMatrix()
    {
        if (!IsInvertible) throw new InvalidOperationException("The map is not invertible.");
        if (KnownInverse is not null) return KnownInverse;

        var (scaled, r, c) = OutermorphismCore.Equilibrate(Matrix);
        var inverse = scaled.Inverse();

        return DenseMatrix.Create(c.Length, r.Length, (i, j) => Math.ScaleB(inverse[i, j], -c[i] - r[j]));
    }

    /// <summary>
    /// The map with the matrix Aᵀ. It uses no metric. See <see cref="Adjoint"/> for the map that depends on the metrics.
    /// </summary>
    public virtual Outermorphism<TOutSpace, TInSpace> Transpose()
        => new(OutputSpace, InputSpace, Matrix.Transpose(), KnownInverse?.Transpose());

    /// <summary>
    /// The map f̄ with f(X)·Y = X·f̄(Y) for all blades. Its matrix is M_in⁻¹·Aᵀ·M_out.
    /// </summary>
    /// <exception cref="InvalidOperationException">
    /// The metric of the input space is degenerate, as in PGA. <see cref="Transpose"/> exists in every metric.
    /// </exception>
    public virtual Outermorphism<TOutSpace, TInSpace> Adjoint()
    {
        var (matrix, inverse) = AdjointMatrices();

        return new Outermorphism<TOutSpace, TInSpace>(OutputSpace, InputSpace, matrix, inverse);
    }

    private protected (RealMatrix, RealMatrix?) AdjointMatrices()
        => (AdjointMatrix(InputSpace, OutputSpace, Matrix),
            KnownInverse is null || OutputSpace.IsDegenerate ? null : AdjointMatrix(OutputSpace, InputSpace, KnownInverse));

    private static RealMatrix AdjointMatrix(QuadraticSpaceBase input, QuadraticSpaceBase output, RealMatrix matrix)
        => input.IsDegenerate
            ? throw new InvalidOperationException(
                "A map from a space with a degenerate metric has no adjoint. Use Transpose, or InverseTranspose for the hyperplanes of PGA.")
            : input.MetricMatrixInverse * output.GetMetricWeightedColumnVectors(matrix).Transpose();

    /// <summary>
    /// The map with the matrix A⁻ᵀ, which maps the coefficients p of a hyperplane pᵀx = 0.
    /// </summary>
    /// <remarks>
    /// The vectors of PGA are such coefficients, so this is the map of planes, lines and points in PGA if A maps homogeneous
    /// points.
    /// </remarks>
    public virtual Outermorphism<TInSpace, TOutSpace> InverseTranspose() => Inverse().Transpose();

    /// <summary>
    /// The map f̄⁻¹. If n is a normal of a hyperplane, then f̄⁻¹(n) is one of the image of the hyperplane, and dual (IPNS)
    /// blades map in the same way. The metric of the output space must not be degenerate. For an isometry this is f itself.
    /// </summary>
    public virtual Outermorphism<TInSpace, TOutSpace> InverseAdjoint() => Inverse().Adjoint();

    /// <summary>
    /// The matrix of the map on k-vectors. The basis blades are in the order of ascending bit masks.
    /// </summary>
    /// <param name="grade">The grade k.</param>
    public RealMatrix CompoundMatrix(int grade)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(grade);
        var (m, n) = (Matrix.RowCount, Matrix.ColumnCount);
        if (OutermorphismCore.Binomial(m, grade) * OutermorphismCore.Binomial(n, grade) > MaxCompoundEntries)
            throw new ArgumentOutOfRangeException(nameof(grade), "The compound matrix is too large.");

        return OutermorphismCore.CompoundMatrix(Matrix, grade);
    }

    /// <inheritdoc />
    public override string ToString()
        => $"Outermorphism({InputSpace.GetType().Name}({Matrix.ColumnCount}) -> {OutputSpace.GetType().Name}({Matrix.RowCount}))";
}

using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.Spaces;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;

namespace NuGA.NET.QuadraticSpaces.Outermorphisms;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// Creates outermorphisms. The methods with one space return an <see cref="Outermorphism{TSpace}"/>, the ones with two spaces an
/// <see cref="Outermorphism{TInSpace,TOutSpace}"/>.
/// <para>
/// A similitude, a reflection, a projection or a scaling can also map to a second space, if both spaces have the same dimension and
/// metric matrix. The classes of the two spaces may differ.
/// </para>
/// </summary>
public static class Outermorphism
{
    // -------------------------------------------------------------------------------------------------- from matrices

    /// <summary>The map x ↦ A·x between two spaces.</summary>
    /// <param name="inputSpace">The input space, with n dimensions.</param>
    /// <param name="outputSpace">The output space, with m dimensions.</param>
    /// <param name="matrix">The m×n matrix A.</param>
    public static Outermorphism<TInSpace, TOutSpace> FromMatrix<TInSpace, TOutSpace>(TInSpace inputSpace, TOutSpace outputSpace, RealMatrix matrix)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
        => new(inputSpace, outputSpace, matrix);

    /// <summary>The map x ↦ A·x of a space to itself.</summary>
    /// <param name="space">The space, with n dimensions.</param>
    /// <param name="matrix">The n×n matrix A.</param>
    public static Outermorphism<TSpace> FromMatrix<TSpace>(TSpace space, RealMatrix matrix) where TSpace : QuadraticSpaceBase
        => new(space, matrix);

    /// <summary>The map that takes each basis vector of the input space to a given vector.</summary>
    /// <param name="inputSpace">The input space.</param>
    /// <param name="outputSpace">The output space.</param>
    /// <param name="images">One vector of the output space for each input dimension.</param>
    public static Outermorphism<TInSpace, TOutSpace> FromImages<TInSpace, TOutSpace>(
        TInSpace inputSpace, TOutSpace outputSpace, params RealVector[] images)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
        => new(inputSpace, outputSpace, DenseMatrix.OfColumnVectors(images));

    /// <summary>The map that takes each basis vector of a space to a given vector of the same space.</summary>
    public static Outermorphism<TSpace> FromImages<TSpace>(TSpace space, params RealVector[] images) where TSpace : QuadraticSpaceBase
        => new(space, DenseMatrix.OfColumnVectors(images));

    /// <summary>
    /// The map that takes the columns of one matrix to those of another one, in the sense of least squares. If the input vectors do
    /// not span the space, the directions orthogonal to them (Euclidean) map to 0.
    /// </summary>
    public static Outermorphism<TInSpace, TOutSpace> FromFrames<TInSpace, TOutSpace>(
        TInSpace inputSpace, TOutSpace outputSpace, RealMatrix inputFrame, RealMatrix outputFrame)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
        => new(inputSpace, outputSpace, FrameMap(inputSpace, inputFrame, outputFrame));

    /// <summary>As the version with two spaces, for a map of a space to itself.</summary>
    public static Outermorphism<TSpace> FromFrames<TSpace>(TSpace space, RealMatrix inputFrame, RealMatrix outputFrame)
        where TSpace : QuadraticSpaceBase
        => new(space, FrameMap(space, inputFrame, outputFrame));

    private static RealMatrix FrameMap(QuadraticSpaceBase space, RealMatrix x, RealMatrix y)
    {
        if (x.ColumnCount != y.ColumnCount)
            throw new ArgumentException("The two frames need the same number of vectors.");

        // Y·X⁺ from the singular value decomposition of X.
        var svd = x.SafeSvd();
        var result = new DenseMatrix(y.RowCount, x.RowCount);
        for (var i = 0; i < svd.S.Count && svd.S[i] > space.Tolerances.Rank * svd.S[0]; i++)
            result.Add((y * svd.VT.Row(i) / svd.S[i]).OuterProduct(svd.U.Column(i)), result);

        return result;
    }

    // -------------------------------------------------------------------------------------- identity and coordinates

    /// <summary>The identity.</summary>
    public static Outermorphism<TSpace> Identity<TSpace>(TSpace space) where TSpace : QuadraticSpaceBase => Scaling(space, 1.0);

    /// <summary>The identity between two spaces with the same metric matrix.</summary>
    public static Outermorphism<TInSpace, TOutSpace> Identity<TInSpace, TOutSpace>(TInSpace inputSpace, TOutSpace outputSpace)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
        => Scaling(inputSpace, outputSpace, 1.0);

    /// <summary>The map x ↦ factor·x. A blade of grade k is multiplied by factorᵏ.</summary>
    public static Outermorphism<TSpace> Scaling<TSpace>(TSpace space, double factor) where TSpace : QuadraticSpaceBase
    {
        ArgumentNullException.ThrowIfNull(space);
        var (matrix, inverse) = ScalingMatrices(space.Dimensions, factor);

        return new Outermorphism<TSpace>(space, matrix, inverse);
    }

    /// <summary>The map x ↦ factor·x between two spaces with the same metric matrix.</summary>
    public static Outermorphism<TInSpace, TOutSpace> Scaling<TInSpace, TOutSpace>(TInSpace inputSpace, TOutSpace outputSpace, double factor)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
    {
        ArgumentNullException.ThrowIfNull(inputSpace);
        OutermorphismCore.RequireSameMetric(inputSpace, outputSpace);
        var (matrix, inverse) = ScalingMatrices(inputSpace.Dimensions, factor);

        return new Outermorphism<TInSpace, TOutSpace>(inputSpace, outputSpace, matrix, inverse);
    }

    private static (RealMatrix, RealMatrix?) ScalingMatrices(int n, double factor)
        => (DenseMatrix.CreateDiagonal(n, n, factor), factor == 0.0 ? null : DenseMatrix.CreateDiagonal(n, n, 1.0 / factor));

    /// <summary>The map whose output coordinate i is the input coordinate <c>indices[i]</c>.</summary>
    public static Outermorphism<TInSpace, TOutSpace> CoordinateSelection<TInSpace, TOutSpace>(
        TInSpace inputSpace, TOutSpace outputSpace, params int[] indices)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
    {
        if (indices.Length != outputSpace.Dimensions)
            throw new ArgumentException("Expected one index for each output dimension.", nameof(indices));

        var matrix = new DenseMatrix(outputSpace.Dimensions, inputSpace.Dimensions);
        for (var i = 0; i < indices.Length; i++) matrix[i, indices[i]] = 1.0;

        return new Outermorphism<TInSpace, TOutSpace>(inputSpace, outputSpace, matrix);
    }

    /// <summary>The map whose input coordinate i becomes the output coordinate <c>indices[i]</c>. The other ones are 0.</summary>
    public static Outermorphism<TInSpace, TOutSpace> CoordinateEmbedding<TInSpace, TOutSpace>(
        TInSpace inputSpace, TOutSpace outputSpace, params int[] indices)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
    {
        if (indices.Length != inputSpace.Dimensions || indices.Distinct().Count() != indices.Length)
            throw new ArgumentException("Expected a different index for each input dimension.", nameof(indices));

        var matrix = new DenseMatrix(outputSpace.Dimensions, inputSpace.Dimensions);
        for (var i = 0; i < indices.Length; i++) matrix[indices[i], i] = 1.0;

        return new Outermorphism<TInSpace, TOutSpace>(inputSpace, outputSpace, matrix);
    }

    /// <summary>
    /// An isometry between two spaces with the same signature, such as the canonical and the Witt layout of CGA. It goes through the
    /// canonical coordinates of both spaces, so it agrees with the converters of the library.
    /// </summary>
    public static Outermorphism<TInSpace, TOutSpace> ChangeOfCoordinates<TInSpace, TOutSpace>(TInSpace inputSpace, TOutSpace outputSpace)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
    {
        ArgumentNullException.ThrowIfNull(inputSpace);
        ArgumentNullException.ThrowIfNull(outputSpace);
        if (inputSpace.Signature != outputSpace.Signature)
            throw new ArgumentException("The two spaces have different signatures, so there is no isometry between them.");

        var (a, b) = (new XGaQuadraticSpaceAlgebra(inputSpace), new XGaQuadraticSpaceAlgebra(outputSpace));

        return new Outermorphism<TInSpace, TOutSpace>(
            inputSpace, outputSpace, b.ToCoordinatesMatrix * a.ToProcessorMatrix, a.ToCoordinatesMatrix * b.ToProcessorMatrix);
    }

    // ------------------------------------------------------------------------------------------------- from similitudes

    /// <summary>The matrix s·R of a similitude as an outermorphism.</summary>
    public static Outermorphism<TSpace> FromSimilitude<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude> similitude)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        => new(similitude.BaseSpace, similitude.GetSimilarityMatrix(), InverseMatrix(similitude));

    /// <summary>The matrix s·R of a similitude as a map to a second space with the same metric matrix.</summary>
    public static Outermorphism<TSpace, TOutSpace> FromSimilitude<TSpace, TSubspace, TBivector, TSimilitude, TOutSpace>(
        QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude> similitude, TOutSpace outputSpace)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        where TOutSpace : QuadraticSpaceBase
    {
        OutermorphismCore.RequireSameMetric(similitude.BaseSpace, outputSpace);

        return new Outermorphism<TSpace, TOutSpace>(similitude.BaseSpace, outputSpace, similitude.GetSimilarityMatrix(), InverseMatrix(similitude));
    }

    private static RealMatrix? InverseMatrix<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude> similitude)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        => similitude.ScalingFactor == 0.0 ? null : similitude.GetInverse().GetSimilarityMatrix();

    /// <summary>
    /// The skew-adjoint operator x ↦ B·x of a bivector. See <see cref="OuterDerivation"/> for the rotation that it generates.
    /// </summary>
    public static Outermorphism<TSpace> FromBivector<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude> bivector)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        => new(bivector.BaseSpace, bivector.GetIsometryGeneratorMatrix());

    // ------------------------------------------------------------------------------------------ hyperplanes, by normal

    /// <summary>The reflection x ↦ x − 2·(x·n)/(n·n)·n in the hyperplane with the normal n.</summary>
    /// <exception cref="InvalidOperationException">The normal is a null vector.</exception>
    public static Outermorphism<TSpace> HyperplaneReflection<TSpace>(TSpace space, RealVector normal) where TSpace : QuadraticSpaceBase
    {
        var matrix = SubtractNormal(space, normal, 2.0);

        return new Outermorphism<TSpace>(space, matrix, matrix);
    }

    /// <summary>The reflection in a hyperplane as a map to a second space with the same metric matrix.</summary>
    /// <exception cref="InvalidOperationException">The normal is a null vector.</exception>
    public static Outermorphism<TInSpace, TOutSpace> HyperplaneReflection<TInSpace, TOutSpace>(
        TInSpace inputSpace, TOutSpace outputSpace, RealVector normal)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
    {
        var matrix = SubtractNormal(inputSpace, normal, 2.0);
        OutermorphismCore.RequireSameMetric(inputSpace, outputSpace);

        return new Outermorphism<TInSpace, TOutSpace>(inputSpace, outputSpace, matrix, matrix);
    }

    /// <summary>The projection x ↦ x − (x·n)/(n·n)·n on the hyperplane with the normal n.</summary>
    /// <exception cref="InvalidOperationException">The normal is a null vector.</exception>
    public static Outermorphism<TSpace> HyperplaneProjection<TSpace>(TSpace space, RealVector normal) where TSpace : QuadraticSpaceBase
        => new(space, SubtractNormal(space, normal, 1.0));

    /// <summary>The projection on a hyperplane as a map to a second space with the same metric matrix.</summary>
    /// <exception cref="InvalidOperationException">The normal is a null vector.</exception>
    public static Outermorphism<TInSpace, TOutSpace> HyperplaneProjection<TInSpace, TOutSpace>(
        TInSpace inputSpace, TOutSpace outputSpace, RealVector normal)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
    {
        var matrix = SubtractNormal(inputSpace, normal, 1.0);
        OutermorphismCore.RequireSameMetric(inputSpace, outputSpace);

        return new Outermorphism<TInSpace, TOutSpace>(inputSpace, outputSpace, matrix);
    }

    private static RealMatrix SubtractNormal(QuadraticSpaceBase space, RealVector normal, double factor)
    {
        ArgumentNullException.ThrowIfNull(space);
        ArgumentNullException.ThrowIfNull(normal);
        if (normal.Count != space.Dimensions)
            throw new ArgumentException("The normal must have the dimension of the space.", nameof(normal));

        var size = normal.AbsoluteMaximum() is var x && double.IsNaN(x) ? x : Math.Abs(x);
        if (!(size > 0.0) || !double.IsFinite(size))
            throw new ArgumentException("Normal vector must be non-zero and finite.", nameof(normal));

        // A power of 2 keeps the squares in range and is exact.
        var n = normal.Map(v => Math.ScaleB(v, -Math.ILogB(size)), MathNet.Numerics.LinearAlgebra.Zeros.Include).ToArray();
        var m = space.GetMetricWeightedVector(DenseVector.OfArray(n)).ToArray();
        var square = SimilitudeAccuracy.CompensatedDot(n, m);
        if (!(Math.Abs(square) > space.Tolerances.Zero * space.MetricEntryScale * n.Sum(v => v * v)))
            throw new InvalidOperationException("The normal is a null vector, so it defines no reflection or projection.");

        return DenseMatrix.Create(n.Length, n.Length, (i, j) => (i == j ? 1.0 : 0.0) - n[i] * (factor / square * m[j]));
    }

    // -------------------------------------------------------------------------------------------------- from subspaces

    /// <summary>The metric projection P on a subspace.</summary>
    /// <exception cref="InvalidOperationException">The subspace is null.</exception>
    public static Outermorphism<TSpace> SubspaceProjection<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> subspace)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        => new(subspace.BaseSpace, CombineProjection(subspace, 1.0, 0.0));

    /// <summary>The metric projection on a subspace as a map to a second space with the same metric matrix.</summary>
    /// <exception cref="InvalidOperationException">The subspace is null.</exception>
    public static Outermorphism<TSpace, TOutSpace> SubspaceProjection<TSpace, TSubspace, TBivector, TSimilitude, TOutSpace>(
        QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> subspace, TOutSpace outputSpace)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        where TOutSpace : QuadraticSpaceBase
    {
        OutermorphismCore.RequireSameMetric(subspace.BaseSpace, outputSpace);

        return new Outermorphism<TSpace, TOutSpace>(subspace.BaseSpace, outputSpace, CombineProjection(subspace, 1.0, 0.0));
    }

    /// <summary>The rejection 1 − P from a subspace.</summary>
    /// <exception cref="InvalidOperationException">The subspace is null.</exception>
    public static Outermorphism<TSpace> SubspaceRejection<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> subspace)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        => new(subspace.BaseSpace, CombineProjection(subspace, -1.0, 1.0));

    /// <summary>The rejection from a subspace as a map to a second space with the same metric matrix.</summary>
    /// <exception cref="InvalidOperationException">The subspace is null.</exception>
    public static Outermorphism<TSpace, TOutSpace> SubspaceRejection<TSpace, TSubspace, TBivector, TSimilitude, TOutSpace>(
        QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> subspace, TOutSpace outputSpace)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        where TOutSpace : QuadraticSpaceBase
    {
        OutermorphismCore.RequireSameMetric(subspace.BaseSpace, outputSpace);

        return new Outermorphism<TSpace, TOutSpace>(subspace.BaseSpace, outputSpace, CombineProjection(subspace, -1.0, 1.0));
    }

    /// <summary>The reflection 2P − 1 in a subspace. It keeps the vectors of the subspace.</summary>
    /// <exception cref="InvalidOperationException">The subspace is null.</exception>
    public static Outermorphism<TSpace> SubspaceReflection<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> subspace)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        var matrix = CombineProjection(subspace, 2.0, -1.0);

        return new Outermorphism<TSpace>(subspace.BaseSpace, matrix, matrix);
    }

    /// <summary>The reflection in a subspace as a map to a second space with the same metric matrix.</summary>
    /// <exception cref="InvalidOperationException">The subspace is null.</exception>
    public static Outermorphism<TSpace, TOutSpace> SubspaceReflection<TSpace, TSubspace, TBivector, TSimilitude, TOutSpace>(
        QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> subspace, TOutSpace outputSpace)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        where TOutSpace : QuadraticSpaceBase
    {
        OutermorphismCore.RequireSameMetric(subspace.BaseSpace, outputSpace);
        var matrix = CombineProjection(subspace, 2.0, -1.0);

        return new Outermorphism<TSpace, TOutSpace>(subspace.BaseSpace, outputSpace, matrix, matrix);
    }

    /// <summary>The matrix a·P + b.</summary>
    private static RealMatrix CombineProjection<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> subspace, double a, double b)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        if (subspace.IsNull())
            throw new InvalidOperationException("The subspace is null (its metric is degenerate), so it defines no projection or reflection.");

        var matrix = DenseMatrix.OfMatrix(a * subspace.GetProjectionMatrix());
        for (var i = 0; i < matrix.RowCount; i++) matrix[i, i] += b;

        return matrix;
    }

    /// <summary>An isometry from a small canonical space whose image is a given subspace.</summary>
    /// <remarks>
    /// The small space has the dimension and the signature of the subspace, and its pseudoscalar maps to a positive multiple of the blade.
    /// In a positive definite subspace the matrix is Q·L⁻ᵀ for the stored basis Q and the Cholesky factor L of QᵀMQ.
    /// </remarks>
    public static Outermorphism<CanonicalQuadraticSpace, TSpace> SubspaceEmbedding<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> subspace)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        var (space, q) = (subspace.BaseSpace, subspace.BasisMatrix);
        var k = q.ColumnCount;
        if (k == 0) throw new ArgumentException("A scalar spans no subspace.", nameof(subspace));

        var g = q.TransposeThisAndMultiply(space.GetMetricWeightedColumnVectors(q));
        g = 0.5 * (g + g.Transpose());
        var limit = space.Tolerances.Rank * space.MetricEntryScale;
        var evd = g.Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Symmetric);
        var values = evd.EigenValues.Select(x => x.Real).ToArray();
        var eta = new double[k];
        RealMatrix basis;
        if (values.Min() > limit)
        {
            Array.Fill(eta, 1.0);
            basis = g.Cholesky().Factor.LowerTriangle().Solve(q.Transpose()).Transpose();
        }
        else
        {
            var signs = values.Select(x => Math.Abs(x) <= limit ? 0.0 : Math.Sign(x)).ToArray();
            var order = Enumerable.Range(0, k).OrderBy(i => signs[i] > 0 ? 0 : signs[i] < 0 ? 1 : 2).ToArray();
            var turn = DenseMatrix.OfColumnVectors(order.Select(i => evd.EigenVectors.Column(i)));
            if (turn.Determinant() < 0.0) turn.SetColumn(k - 1, -turn.Column(k - 1));
            for (var j = 0; j < k; j++)
            {
                eta[j] = signs[order[j]];
                if (eta[j] != 0.0) turn.SetColumn(j, turn.Column(j) / Math.Sqrt(Math.Abs(values[order[j]])));
            }

            basis = q * turn;
        }

        if (subspace.Weight < 0.0) basis.SetColumn(k - 1, -basis.Column(k - 1));

        return new Outermorphism<CanonicalQuadraticSpace, TSpace>(CanonicalQuadraticSpace.Canonical(eta), space, basis);
    }

    /// <summary>The map limited to a subspace of the input space, in the coordinates of <see cref="SubspaceEmbedding"/>.</summary>
    public static Outermorphism<CanonicalQuadraticSpace, TOutSpace> Restrict<TSpace, TSubspace, TBivector, TSimilitude, TOutSpace>(
        this Outermorphism<TSpace, TOutSpace> map, QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> inputSubspace)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        where TOutSpace : QuadraticSpaceBase
        => map.Compose(SubspaceEmbedding(inputSubspace));

    /// <summary>
    /// The map followed by the projection on a subspace of the output space, in the coordinates of <see cref="SubspaceEmbedding"/>.
    /// Nothing is lost if the subspace contains the images.
    /// </summary>
    /// <exception cref="ArgumentException">The subspace is null.</exception>
    public static Outermorphism<TInSpace, CanonicalQuadraticSpace> RestrictOutput<TInSpace, TSpace, TSubspace, TBivector, TSimilitude>(
        this Outermorphism<TInSpace, TSpace> map, QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> outputSubspace)
        where TInSpace : QuadraticSpaceBase
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        => outputSubspace.IsNull()
            ? throw new ArgumentException("The subspace is null (its metric is degenerate), so it defines no projection.", nameof(outputSubspace))
            : SubspaceEmbedding(outputSubspace).Adjoint().Compose(map);

    /// <summary>
    /// The factor of the metric volume in a subspace: a length for a vector, an area for a 2-blade, and so on.
    /// </summary>
    /// <exception cref="ArgumentException">The subspace has no volume, because it is zero or null.</exception>
    public static double VolumeFactor<TSpace, TSubspace, TBivector, TSimilitude, TOutSpace>(
        this Outermorphism<TSpace, TOutSpace> map, QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> subspace)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        where TOutSpace : QuadraticSpaceBase
    {
        if (!OutermorphismCore.HaveSameMetric(map.InputSpace, subspace.BaseSpace))
            throw new ArgumentException("The object must belong to the input space.", nameof(subspace));
        if (subspace.Weight == 0.0 || subspace.IsNull())
            throw new ArgumentException("The subspace has no volume, because it is zero or null.", nameof(subspace));

        return subspace.SubspaceDimensions == 0 ? 1.0 : OutermorphismCore.VolumeFactor(map, subspace.BasisMatrix);
    }

    /// <summary>
    /// The map (x₁, x₂, …) ↦ (f₁(x₁), f₂(x₂), …), whose matrix has the matrices of the maps as blocks. The spaces must have the metrics of
    /// the maps as blocks.
    /// </summary>
    public static Outermorphism<TInSpace, TOutSpace> DirectSum<TInSpace, TOutSpace, TIn, TOut>(
        TInSpace inputSpace, TOutSpace outputSpace, params Outermorphism<TIn, TOut>[] maps)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase where TIn : QuadraticSpaceBase where TOut : QuadraticSpaceBase
    {
        if (maps.Length == 0) throw new ArgumentException("Expected at least one map.", nameof(maps));
        CheckBlocks(inputSpace, maps.Select(f => f.InputSpace.MetricMatrix));
        CheckBlocks(outputSpace, maps.Select(f => f.OutputSpace.MetricMatrix));

        return new Outermorphism<TInSpace, TOutSpace>(
            inputSpace, outputSpace, Blocks(maps.Select(f => f.Matrix)), maps.All(f => f.KnownInverse is not null) ? Blocks(maps.Select(f => f.KnownInverse!)) : null);
    }

    /// <summary>The direct sum of maps between Euclidean spaces.</summary>
    public static Outermorphism<EuclideanQuadraticSpace, EuclideanQuadraticSpace> DirectSum(
        params Outermorphism<EuclideanQuadraticSpace, EuclideanQuadraticSpace>[] maps)
        => maps.Length == 0
            ? throw new ArgumentException("Expected at least one map.", nameof(maps))
            : DirectSum(
                EuclideanQuadraticSpace.Euclidean(maps.Sum(f => f.InputSpace.Dimensions)),
                EuclideanQuadraticSpace.Euclidean(maps.Sum(f => f.OutputSpace.Dimensions)), maps);

    private static RealMatrix Blocks(IEnumerable<RealMatrix> matrices)
    {
        var blocks = matrices.ToArray();
        var result = new DenseMatrix(blocks.Sum(a => a.RowCount), blocks.Sum(a => a.ColumnCount));
        var (r, c) = (0, 0);
        foreach (var a in blocks)
        {
            result.SetSubMatrix(r, c, a);
            (r, c) = (r + a.RowCount, c + a.ColumnCount);
        }

        return result;
    }

    private static void CheckBlocks(QuadraticSpaceBase space, IEnumerable<RealMatrix> metrics)
    {
        var expected = Blocks(metrics);
        if (space.Dimensions != expected.RowCount
            || !((space.MetricMatrix - expected).Enumerate().Max(Math.Abs) <= space.Tolerances.Equivalence * space.MetricEntryScale))
            throw new ArgumentException("The metric of the space must consist of the metrics of the maps.");
    }

    // --------------------------------------------------------------------------------------------- means and random maps

    /// <summary>The map m with Σ wᵢ·log(m⁻¹·fᵢ) = 0, for invertible maps between the same two spaces.</summary>
    /// <remarks>
    /// For rotations about one axis it has the mean angle, and for commuting stretches the geometric mean. If all maps are composed with a
    /// map on either side, so is the mean. For similitudes it is a similitude.
    /// </remarks>
    /// <param name="maps">The maps.</param>
    /// <param name="weights">The weights, or null for equal ones.</param>
    /// <param name="maxIterations">The largest number of steps.</param>
    /// <exception cref="InvalidOperationException">
    /// The maps are too far apart for a mean, for example because their determinants have different signs.
    /// </exception>
    public static Outermorphism<TInSpace, TOutSpace> GetMean<TInSpace, TOutSpace>(
        IReadOnlyList<Outermorphism<TInSpace, TOutSpace>> maps, IReadOnlyList<double>? weights = null, int maxIterations = 200)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
    {
        var (matrix, inverse) = OutermorphismMean.Of(maps, weights, maxIterations);

        return new Outermorphism<TInSpace, TOutSpace>(maps[0].InputSpace, maps[0].OutputSpace, matrix, inverse);
    }

    /// <summary>The map m with Σ wᵢ·log(m⁻¹·fᵢ) = 0, for invertible maps of a space to itself.</summary>
    /// <param name="maps">The maps.</param>
    /// <param name="weights">The weights, or null for equal ones.</param>
    /// <param name="maxIterations">The largest number of steps.</param>
    /// <exception cref="InvalidOperationException">
    /// The maps are too far apart for a mean, for example because their determinants have different signs.
    /// </exception>
    public static Outermorphism<TSpace> GetMean<TSpace>(
        IReadOnlyList<Outermorphism<TSpace>> maps, IReadOnlyList<double>? weights = null, int maxIterations = 200)
        where TSpace : QuadraticSpaceBase
    {
        var (matrix, inverse) = OutermorphismMean.Of<TSpace, TSpace>(maps, weights, maxIterations);

        return new Outermorphism<TSpace>(maps[0].Space, matrix, inverse);
    }

    /// <summary>A random map with given stretches between spaces with positive definite metrics.</summary>
    /// <param name="random">The random generator. It draws two orthonormal frames, one for each space.</param>
    /// <param name="inputSpace">The input space.</param>
    /// <param name="outputSpace">The output space.</param>
    /// <param name="singularValues">The stretches, one for each dimension of the smaller space.</param>
    public static Outermorphism<TInSpace, TOutSpace> RandomWithSingularValues<TInSpace, TOutSpace>(
        Random random, TInSpace inputSpace, TOutSpace outputSpace, params double[] singularValues)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
        => new(inputSpace, outputSpace, RandomMatrix(random, inputSpace, outputSpace, singularValues));

    /// <summary>A random map of a space with a positive definite metric to itself, with given stretches.</summary>
    /// <param name="random">The random generator.</param>
    /// <param name="space">The space.</param>
    /// <param name="singularValues">The stretches, one for each dimension.</param>
    public static Outermorphism<TSpace> RandomWithSingularValues<TSpace>(Random random, TSpace space, params double[] singularValues)
        where TSpace : QuadraticSpaceBase
        => new(space, RandomMatrix(random, space, space, singularValues));

    private static RealMatrix RandomMatrix(Random random, QuadraticSpaceBase input, QuadraticSpaceBase output, double[] singularValues)
    {
        ArgumentNullException.ThrowIfNull(random);
        if (singularValues.Length != Math.Min(input.Dimensions, output.Dimensions) || !singularValues.All(s => s >= 0.0))
            throw new ArgumentException("Expected one non-negative number for each dimension of the smaller space.", nameof(singularValues));

        var (toIn, fromOut) = (OutermorphismCore.OrthonormalCoordinates(input).To, OutermorphismCore.OrthonormalCoordinates(output).From);
        RealMatrix Frame(int n) => DenseMatrix.Create(n, singularValues.Length, (_, _) => MathNet.Numerics.Distributions.Normal.Sample(random, 0.0, 1.0))
            .QR(MathNet.Numerics.LinearAlgebra.Factorization.QRMethod.Thin).Q;

        return fromOut * Frame(output.Dimensions) * DenseMatrix.OfDiagonalArray(singularValues) * Frame(input.Dimensions).Transpose() * toIn;
    }

    // ------------------------------------------------------------------------------------------------------ other forms

    /// <summary>The operator with the same matrix, for a map from a space to itself that is stored with two type arguments.</summary>
    public static Outermorphism<TSpace> ToOperator<TSpace>(this Outermorphism<TSpace, TSpace> map) where TSpace : QuadraticSpaceBase
    {
        OutermorphismCore.RequireSameMetric(map.InputSpace, map.OutputSpace);

        return map as Outermorphism<TSpace> ?? new Outermorphism<TSpace>(map.InputSpace, map.Matrix, map.KnownInverse);
    }

    /// <summary>
    /// The operator of an outermorphism of multivectors. Its processor must be the one of
    /// <see cref="XGaQuadraticSpaceAlgebra"/> for this space.
    /// </summary>
    public static Outermorphism<TSpace> FromXGaOutermorphism<TSpace>(TSpace space, IXGaFloat64Outermorphism outermorphism)
        where TSpace : QuadraticSpaceBase
    {
        var algebra = new XGaQuadraticSpaceAlgebra(space);
        if (!outermorphism.Processor.HasSameSignature(algebra.Processor))
            throw new ArgumentException("The outermorphism belongs to a processor with a different signature.", nameof(outermorphism));

        return new Outermorphism<TSpace>(
            space, algebra.ToCoordinatesMatrix * outermorphism.GetVectorMapArray(space.Dimensions) * algebra.ToProcessorMatrix);
    }
}

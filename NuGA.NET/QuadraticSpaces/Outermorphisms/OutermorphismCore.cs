using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.Matrices.MatrixFunctions;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;

namespace NuGA.NET.QuadraticSpaces.Outermorphisms;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

/// <summary>The computations behind the typed methods of the outermorphisms.</summary>
internal static class OutermorphismCore
{
    /// <summary>Whether two spaces, possibly of different classes, have the same dimension and metric matrix.</summary>
    public static bool HaveSameMetric(QuadraticSpaceBase a, QuadraticSpaceBase b)
    {
        if (ReferenceEquals(a, b)) return true;
        if (a.Dimensions != b.Dimensions) return false;

        var limit = a.Tolerances.Equivalence * Math.Max(a.MetricEntryScale, b.MetricEntryScale);
        var (m, k) = (a.MetricMatrix, b.MetricMatrix);
        for (var j = 0; j < a.Dimensions; j++)
            for (var i = 0; i < a.Dimensions; i++)
                if (!(Math.Abs(m[i, j] - k[i, j]) <= limit)) return false;

        return true;
    }

    public static void RequireSameMetric(QuadraticSpaceBase inputSpace, QuadraticSpaceBase outputSpace)
    {
        ArgumentNullException.ThrowIfNull(outputSpace);
        if (!HaveSameMetric(inputSpace, outputSpace))
            throw new ArgumentException("The two spaces need the same dimension and the same metric matrix.");
    }

    private static void RequireMember(QuadraticSpaceBase space, QuadraticSpaceBase objectSpace, string name)
    {
        if (!HaveSameMetric(space, objectSpace))
            throw new ArgumentException($"The object must belong to the {name} space.");
    }

    private static TSubspace BladeImage<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space, RealMatrix matrix, RealMatrix basis, double weight, double floor)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        if (basis.ColumnCount == 0) return space.Scalar(weight);
        if (basis.ColumnCount > space.Dimensions) return space.ScalarZero();

        var (image, imageWeight, isOrthonormal) = ImageFrame(matrix, basis, weight, floor);

        return image.ColumnCount == 0 ? space.ScalarZero() : space.Subspace(image, imageWeight, isOrthonormal);
    }

    /// <summary>
    /// A basis and the weight of the blade w·(A·q₁) ∧ … ∧ (A·q_k) for an orthonormal basis Q. Lengths up to the floor count as zero, and
    /// the basis has no columns then. The basis is orthonormal unless the weight is too large for a number.
    /// </summary>
    private static (RealMatrix Basis, double Weight, bool IsOrthonormal) ImageFrame(RealMatrix matrix, RealMatrix basis, double weight, double floor)
    {
        var k = basis.ColumnCount;
        if (floor == 0.0 && k > 1)
        {
            var sizes = matrix.EnumerateColumns().Select(c => c.InfinityNorm()).ToArray();
            if (sizes.Min() > 0.0 && 100.0 * sizes.Min() < sizes.Max())
            {
                // The columns of A have very different sizes, so the vectors A·q can be nearly parallel to the largest one. A second
                // basis of the blade with the sizes in it keeps the small ones. Powers of 2 are exact.
                var scale = sizes.Select(x => Math.ScaleB(1.0, Math.ILogB(x) + 1)).ToArray();
                var (scaled, scaledWeight) = SortedImage(PivotedColumns(DenseMatrix.Create(scale.Length, k, (i, j) => scale[i] * basis[i, j])), weight, 0.0);
                if (scaled.ColumnCount == k && double.IsFinite(scaledWeight) && scaledWeight != 0.0)
                {
                    (basis, weight) = (scaled, scaledWeight);
                    matrix = DenseMatrix.Create(matrix.RowCount, scale.Length, (i, j) => matrix[i, j] / scale[j]);
                }
            }
        }

        var mapped = matrix * basis;
        if (!mapped.ToColumnMajorArray().All(double.IsFinite))
            throw new ArgumentException("The image of the blade is not finite.");

        var (image, imageWeight) = SortedImage(mapped, weight, floor);

        return double.IsFinite(imageWeight) ? (image, imageWeight, true) : (mapped, weight, false);
    }

    /// <summary>
    /// The columns in the order of a factorization with column pivoting. A column is negated if this keeps the orientation.
    /// </summary>
    private static DenseMatrix PivotedColumns(DenseMatrix a)
    {
        var columns = a.EnumerateColumns().ToArray();
        var largest = a.Values.Max(Math.Abs);
        var rest = columns.Select(c => c / largest).ToArray();
        for (var i = 0; i < columns.Length; i++)
        {
            var j = Enumerable.Range(i, columns.Length - i).MaxBy(p => rest[p].L2Norm());
            if (j != i)
            {
                (columns[i], columns[j]) = (columns[j], -columns[i]);
                (rest[i], rest[j]) = (rest[j], rest[i]);
            }

            var size = rest[i].L2Norm();
            if (!(size > 0.0)) continue;
            var u = rest[i] / size;
            for (var p = i + 1; p < rest.Length; p++) rest[p] -= u.DotProduct(rest[p]) * u;
        }

        return DenseMatrix.OfColumnVectors(columns);
    }

    /// <summary>The orthonormal basis and the weight of w·a₁ ∧ … ∧ a_k, without columns if it counts as zero.</summary>
    /// <remarks>
    /// The exact result does not depend on the order of the rows. With the largest rows first, the factorization stays accurate if the
    /// rows have very different sizes.
    /// </remarks>
    private static (RealMatrix Basis, double Weight) SortedImage(RealMatrix mapped, double weight, double floor)
    {
        var order = Enumerable.Range(0, mapped.RowCount).OrderByDescending(i => mapped.Row(i).InfinityNorm()).ToArray();
        var (q, imageWeight) = GrassmannSubspace.OrthonormalizeImage(
            DenseMatrix.Create(mapped.RowCount, mapped.ColumnCount, (i, j) => mapped[order[i], j]), weight, floor);
        var result = new DenseMatrix(mapped.RowCount, q.ColumnCount);
        for (var i = 0; i < order.Length; i++)
            for (var j = 0; j < q.ColumnCount; j++) result[order[i], j] = q[i, j];

        return (result, imageWeight);
    }

    /// <summary>B, r and c with A = 2ʳ·B·2ᶜ for the integers r of the rows and c of the columns, so that B has entries up to 1.</summary>
    public static (DenseMatrix Scaled, int[] Rows, int[] Columns) Equilibrate(DenseMatrix a)
    {
        var r = a.EnumerateRows().Select(x => Exponent(x.InfinityNorm())).ToArray();
        var b = DenseMatrix.Create(a.RowCount, a.ColumnCount, (i, j) => Math.ScaleB(a[i, j], -r[i]));
        var c = b.EnumerateColumns().Select(x => Exponent(x.InfinityNorm())).ToArray();

        return (DenseMatrix.Create(a.RowCount, a.ColumnCount, (i, j) => Math.ScaleB(b[i, j], -c[j])), r, c);

        static int Exponent(double x) => x > 0.0 ? Math.ILogB(x) + 1 : 0;
    }

    public static TSubspace MapSubspace<TIn, TOut, TSpace, TSubspace, TBivector, TSimilitude>(
        Outermorphism<TIn, TOut> map, QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> output, QuadraticSubspaceBase subspace, QuadraticSpaceBase subspaceSpace)
        where TIn : QuadraticSpaceBase where TOut : QuadraticSpaceBase
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        RequireMember(map.InputSpace, subspaceSpace, "input");

        return BladeImage(output, map.Matrix, subspace.BasisMatrix, subspace.Weight, map.Floor);
    }

    private static RealMatrix Congruence(RealMatrix a, RealMatrix c)
    {
        var x = (a * c).TransposeAndMultiply(a);

        return 0.5 * (x - x.Transpose());
    }

    public static TBivector MapBivector<TIn, TOut, TSpace, TSubspace, TBivector, TSimilitude>(
        Outermorphism<TIn, TOut> map, QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> output, QuadraticBivectorBase bivector, QuadraticSpaceBase bivectorSpace)
        where TIn : QuadraticSpaceBase where TOut : QuadraticSpaceBase
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        RequireMember(map.InputSpace, bivectorSpace, "input");

        return output.BivectorFromCoefficientsMatrix(Congruence(map.Matrix, bivector.CoefficientsMatrix));
    }

    // ------------------------------------------------------------------------------------------------------- tangents

    private static void RequireMember<TIn, TOut>(Outermorphism<TIn, TOut> map, DenseMatrix metric)
        where TIn : QuadraticSpaceBase where TOut : QuadraticSpaceBase
    {
        var expected = map.InputSpace.MetricMatrix;
        if (metric.RowCount != expected.RowCount
            || !((expected - metric).ToColumnMajorArray().Max(Math.Abs) <= map.InputSpace.Tolerances.Equivalence * map.InputSpace.MetricEntryScale))
            throw new ArgumentException("The object must belong to the input space.");
    }

    public static VectorTangent<TSubspace, TBivector, TSimilitude> MapVector<TIn, TOut, TSubspace, TBivector, TSimilitude, TS, TB, TV>(
        Outermorphism<TIn, TOut> map, QuadraticSpaceCalculus<TSubspace, TBivector, TSimilitude> output, VectorTangent<TS, TB, TV> vector)
        where TIn : QuadraticSpaceBase where TOut : QuadraticSpaceBase
        where TSubspace : class where TBivector : class where TSimilitude : class
        where TS : class where TB : class where TV : class
    {
        RequireMember(map, vector.Metric);

        return new VectorTangent<TSubspace, TBivector, TSimilitude>(
            output.Space, map.Matrix * vector.Value, vector.D.Select(d => map.Matrix * d).ToArray());
    }

    public static SubspaceTangent<TSubspace, TBivector, TSimilitude> MapSubspace<TIn, TOut, TSpace, TSubspace, TBivector, TSimilitude, TS, TB, TV>(
        Outermorphism<TIn, TOut> map, QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> output, SubspaceTangent<TS, TB, TV> subspace)
        where TIn : QuadraticSpaceBase where TOut : QuadraticSpaceBase
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        where TS : class where TB : class where TV : class
    {
        RequireMember(map, subspace.Metric);
        var basis = subspace.Space.Basis(subspace.Value);
        var weight = subspace.Space.Weight(subspace.Value);

        return SubspaceTangent<TSubspace, TBivector, TSimilitude>.FromFrame(
            output.GetCalculus().Space, BladeImage(output, map.Matrix, basis, weight, map.Floor), weight,
            map.Matrix * basis, subspace.N.Select(n => (RealMatrix)(map.Matrix * n)).ToArray(), subspace.Rho);
    }

    public static BivectorTangent<TSubspace, TBivector, TSimilitude> MapBivector<TIn, TOut, TSpace, TSubspace, TBivector, TSimilitude, TS, TB, TV>(
        Outermorphism<TIn, TOut> map, QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> output, BivectorTangent<TS, TB, TV> bivector)
        where TIn : QuadraticSpaceBase where TOut : QuadraticSpaceBase
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        where TS : class where TB : class where TV : class
    {
        RequireMember(map, bivector.Metric);

        return new BivectorTangent<TSubspace, TBivector, TSimilitude>(
            output.GetCalculus().Space,
            output.BivectorFromCoefficientsMatrix(Congruence(map.Matrix, bivector.Space.Coefficients(bivector.Value))),
            bivector.D.Select(d => Congruence(map.Matrix, d)).ToArray());
    }

    // --------------------------------------------------------------------------------------- kernel, image, pull-back

    public static TSubspace Kernel<TIn, TOut, TSpace, TSubspace, TBivector, TSimilitude>(
        Outermorphism<TIn, TOut> map, QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> input)
        where TIn : QuadraticSpaceBase where TOut : QuadraticSpaceBase
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        var (n, rank) = (input.Dimensions, map.Rank);

        return rank == n
            ? input.Scalar(1.0)
            : input.Subspace(map.Svd.VT.SubMatrix(rank, n - rank, 0, n).Transpose(), 1.0, assumeOrthonormal: true);
    }

    public static TSubspace Image<TIn, TOut, TSpace, TSubspace, TBivector, TSimilitude>(
        Outermorphism<TIn, TOut> map, QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> output)
        where TIn : QuadraticSpaceBase where TOut : QuadraticSpaceBase
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        => map.Rank == 0
            ? output.Scalar(1.0)
            : output.Subspace(map.Svd.U.SubMatrix(0, output.Dimensions, 0, map.Rank), 1.0, assumeOrthonormal: true);

    public static TSubspace PullBack<TIn, TOut, TSpace, TSubspace, TBivector, TSimilitude>(
        Outermorphism<TIn, TOut> map, QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> input,
        QuadraticSubspaceBase dual, QuadraticSpaceBase subspaceSpace)
        where TIn : QuadraticSpaceBase where TOut : QuadraticSpaceBase
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        RequireMember(map.OutputSpace, subspaceSpace, "output");
        var image = BladeImage(input, map.Matrix.Transpose(), dual.BasisMatrix, dual.Weight, map.Transpose().Floor);

        return image.Weight == 0.0 ? input.ScalarZero() : image.HodgeUndual();
    }

    public static TSimilitude? TryToSimilitude<TSpace, TSubspace, TBivector, TSimilitude, TOut>(
        Outermorphism<TSpace, TOut> map, QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        where TOut : QuadraticSpaceBase
    {
        if (!map.IsSimilitude()) return null;

        try
        {
            return space.SimilitudeFromSimilarityMatrix(map.Matrix);
        }
        catch (Exception e) when (e is ArgumentException or InvalidOperationException or ArithmeticException)
        {
            return null;
        }
    }

    public static TSimilitude ToSimilitude<TSpace, TSubspace, TBivector, TSimilitude, TOut>(
        Outermorphism<TSpace, TOut> map, QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        where TOut : QuadraticSpaceBase
        => TryToSimilitude(map, space)
           ?? throw new InvalidOperationException("The map is not a similitude. Use NearestSimilitude for an approximation.");

    public static TSimilitude NearestSimilitude<TSpace, TSubspace, TBivector, TSimilitude, TOut>(
        Outermorphism<TSpace, TOut> map, QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        where TOut : QuadraticSpaceBase
    {
        RequireSameMetric(map.InputSpace, map.OutputSpace);
        var polar = map.PolarDecomposition();
        var factor = polar.Stretch.Trace() / space.Dimensions;

        return factor > 0.0
            ? space.SimilitudeFromIsometryMatrix(polar.Isometry.Matrix, factor)
            : throw new InvalidOperationException("The zero map has no nearest similitude.");
    }

    // ------------------------------------------------------------------------------------------- volumes and functions

    /// <summary>The factor of the metric volume of the span of an orthonormal basis.</summary>
    public static double VolumeFactor<TIn, TOut>(Outermorphism<TIn, TOut> map, RealMatrix basis)
        where TIn : QuadraticSpaceBase where TOut : QuadraticSpaceBase
    {
        var volume = Volume(map.InputSpace, basis);
        if (!(volume > map.InputSpace.Tolerances.Rank * Math.Pow(map.InputSpace.MetricEntryScale, 0.5 * basis.ColumnCount)))
            throw new ArgumentException("The subspace has no volume, because it is zero or null.");
        if (basis.ColumnCount > map.OutputSpace.Dimensions) return 0.0;
        var (image, weight, isOrthonormal) = ImageFrame(map.Matrix, basis, 1.0, map.Floor);
        if (image.ColumnCount == 0) return 0.0;
        if (!isOrthonormal) throw new ArgumentException("The image of the blade is not finite.");

        return Math.Abs(weight) * Volume(map.OutputSpace, image) / volume;
    }

    private static double Volume(QuadraticSpaceBase space, RealMatrix basis)
        => Math.Sqrt(Math.Abs(basis.TransposeThisAndMultiply(space.GetMetricWeightedColumnVectors(basis)).Determinant()));

    /// <summary>T and T⁻¹ for coordinates in which the metric is the identity.</summary>
    public static (RealMatrix To, RealMatrix From) OrthonormalCoordinates(QuadraticSpaceBase space)
    {
        if (!space.IsPositiveDefinite)
            throw new InvalidOperationException(
                "This needs positive definite metrics in both spaces. In PGA it exists for the linear part of an affine map.");
        if (space is EuclideanQuadraticSpace)
        {
            var identity = DenseMatrix.CreateIdentity(space.Dimensions);

            return (identity, identity);
        }

        var algebra = new GeometricAlgebra.Spaces.XGaQuadraticSpaceAlgebra(space);

        return (algebra.ToProcessorMatrix, algebra.ToCoordinatesMatrix);
    }

    private static readonly double[] Pade13 = CreatePade13();

    private static double[] CreatePade13()
    {
        var c = new double[14];
        c[0] = 1.0;
        for (var k = 1; k < c.Length; k++) c[k] = c[k - 1] * (14 - k) / (k * (27 - k));

        return c;
    }

    /// <summary>exp(A) by scaling, the Padé approximation of degree 13 and squaring.</summary>
    /// <remarks>
    /// It scales to the 1-norm 2 or less. The usual limits are larger and can lose three digits for norms between 3 and 20.
    /// </remarks>
    public static RealMatrix Exponential(RealMatrix a)
    {
        var size = a.L1Norm();
        if (!double.IsFinite(size)) throw new ArgumentException("The matrix must be finite.");
        var squarings = size > 0.0 ? Math.Max(Math.ILogB(size), 0) : 0;
        var x = a.Map(v => Math.ScaleB(v, -squarings));
        RealMatrix one = DenseMatrix.CreateIdentity(a.RowCount);
        var square = x * x;
        var (even, odd) = (Pade13[12] * one, Pade13[13] * one);
        for (var k = 10; k >= 0; k -= 2) (even, odd) = (even * square + Pade13[k] * one, odd * square + Pade13[k + 1] * one);
        odd = x * odd;
        // This form of (V − U)⁻¹(V + U) has smaller rounding errors, because the matrix of the system is near the identity.
        var result = one + 2.0 * (even - odd).Solve(odd);
        for (var i = 0; i < squarings; i++) result *= result;

        return result;
    }

    public static RealMatrix PrincipalLogarithm<TSpace>(Outermorphism<TSpace> map) where TSpace : QuadraticSpaceBase
    {
        RealMatrix a = map.Matrix;
        var n = a.RowCount;
        if (!map.IsInvertible) throw new InvalidOperationException("The map is singular, so it has no logarithm.");

        // Rounding errors split a double eigenvalue into a pair with a distance of about the root of the precision.
        if (a.Evd().EigenValues.Any(e => e.Real <= 0.0 && Math.Abs(e.Imaginary) <= 1e-7 * e.Magnitude))
        {
            if (map.IsSimilitude())
                try
                {
                    var similitude = CanonicalSimilitudeOf(map, out var to, out var from);
                    if (similitude is not null)
                        return from * similitude.GetLogarithmMatrix() * to + DenseMatrix.CreateDiagonal(n, n, Math.Log(similitude.ScalingFactor));
                }
                catch (Exception e) when (e is ArgumentException or InvalidOperationException or ArithmeticException)
                {
                    // The exception below explains it.
                }

            throw new InvalidOperationException("The map has a negative eigenvalue, so it has no principal logarithm.");
        }

        var size = map.Matrix.Values.Max(Math.Abs);
        var result = PadeMatrixFunctions.LogViaPade(a / size).Result + DenseMatrix.CreateDiagonal(n, n, Math.Log(size));
        if (!result.Enumerate().All(double.IsFinite) || !((Exponential(result) - a).FrobeniusNorm() <= 1e-6 * a.FrobeniusNorm()))
            throw new InvalidOperationException(
                "The logarithm of the map is not accurate, because the map is nearly singular or has a nearly negative eigenvalue.");

        return result;
    }

    /// <summary>A similitude in canonical coordinates. This works for a space of any class.</summary>
    internal static CanonicalSimilitude? CanonicalSimilitudeOf<TSpace>(Outermorphism<TSpace> map, out RealMatrix to, out RealMatrix from)
        where TSpace : QuadraticSpaceBase
    {
        var algebra = new GeometricAlgebra.Spaces.XGaQuadraticSpaceAlgebra(map.Space);
        (to, from) = (algebra.ToProcessorMatrix, algebra.ToCoordinatesMatrix);
        var (_, q, r) = map.Space.Signature;
        var space = CanonicalQuadraticSpace.Canonical(Enumerable.Range(0, map.Space.Dimensions).Select(i => i < q ? -1.0 : i < q + r ? 0.0 : 1.0).ToArray());

        return TryToSimilitude<CanonicalQuadraticSpace, CanonicalSubspace, CanonicalBivector, CanonicalSimilitude, CanonicalQuadraticSpace>(
            new Outermorphism<CanonicalQuadraticSpace>(space, to * map.Matrix * from, map.KnownInverse is { } inverse ? to * inverse * from : null), space);
    }

    // ----------------------------------------------------------------------------------------------- compound matrices

    public static double Binomial(int n, int k)
    {
        if (k > n) return 0;
        var result = 1.0;
        for (var i = 1; i <= k; i++) result = result * (n - k + i) / i;

        return result;
    }

    private static string Key(IEnumerable<int> indices) => string.Join(',', indices);

    /// <summary>The subsets of size k of 0 … n−1 in the order of ascending bit masks.</summary>
    private static List<int[]> Subsets(int n, int k)
    {
        if (k == 0) return [[]];
        var result = new List<int[]>();
        for (var last = k - 1; last < n; last++)
            result.AddRange(Subsets(last, k - 1).Select(s => (int[])[.. s, last]));

        return result;
    }

    public static RealMatrix AdditiveCompoundMatrix(DenseMatrix matrix, int grade)
    {
        var n = matrix.RowCount;
        var size = Binomial(n, grade);
        if (size * size > 4_000_000) throw new ArgumentOutOfRangeException(nameof(grade), "The compound matrix is too large.");
        if (grade > n) return new DenseMatrix(0, 0);
        var blades = Subsets(n, grade);
        var position = blades.Select((s, i) => (Key: Key(s), i)).ToDictionary(p => p.Key, p => p.i);
        var result = new DenseMatrix(blades.Count, blades.Count);
        for (var column = 0; column < blades.Count; column++)
            foreach (var j in blades[column])
            {
                // The vector j is replaced by its image. The parts of the image along the other vectors of the blade vanish.
                var rest = blades[column].Where(x => x != j).ToArray();
                for (var i = 0; i < n; i++)
                {
                    if (rest.Contains(i)) continue;
                    var between = rest.Count(x => x > Math.Min(i, j) && x < Math.Max(i, j));
                    result[position[Key(rest.Append(i).Order())], column] += between % 2 == 0 ? matrix[i, j] : -matrix[i, j];
                }
            }

        return result;
    }

    public static RealMatrix CompoundMatrix(DenseMatrix matrix, int grade)
    {
        var (m, n) = (matrix.RowCount, matrix.ColumnCount);
        if (grade > m || grade > n) return new DenseMatrix((int)Binomial(m, grade), (int)Binomial(n, grade));

        // The minors of the columns J come from those of J without its last column, by expansion along this column.
        var minors = new Dictionary<string, double[]> { [""] = [1.0] };
        var rows = Subsets(m, 0);
        for (var k = 1; k <= grade; k++)
        {
            var position = rows.Select((s, i) => (Key: Key(s), i)).ToDictionary(p => p.Key, p => p.i);
            rows = Subsets(m, k);
            var removed = rows.Select(s => Enumerable.Range(0, k).Select(p => position[Key(s.Where((_, i) => i != p))]).ToArray()).ToArray();
            var next = new Dictionary<string, double[]>();
            foreach (var columns in Subsets(n, k))
            {
                var last = columns[^1];
                var previous = minors[Key(columns[..^1])];
                var values = new double[rows.Count];
                for (var r = 0; r < values.Length; r++)
                    for (var p = 0; p < k; p++)
                    {
                        var term = matrix[rows[r][p], last] * previous[removed[r][p]];
                        values[r] += (k - 1 - p) % 2 == 0 ? term : -term;
                    }

                next[Key(columns)] = values;
            }

            minors = next;
        }

        return DenseMatrix.OfColumnArrays(Subsets(n, grade).Select(s => minors[Key(s)]));
    }
}

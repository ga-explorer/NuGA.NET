using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Spaces;

/// <summary>
/// The full geometric algebra of a quadratic space of any metric, and the link between the multivectors of
/// NuGA.NET.GeometricAlgebra and the subspaces, bivectors and similitudes of NuGA.NET.QuadraticSpaces.
/// <para>
/// A processor has an orthonormal basis: q vectors that square to −1 come first, then r null vectors, then the vectors
/// that square to +1. The quadratic space may have any basis, for example the null basis of a Witt space or the basis of
/// a dense symmetric metric matrix. This class holds the matrix T from the coordinates of the space to those of
/// <see cref="Processor"/>. The conversions from the quadratic space return multivectors of <see cref="Processor"/>, on
/// which all products and maps of the library work.
/// </para>
/// <para>
/// A <i>coordinate multivector</i> has the coefficients on the wedges e_i ∧ e_j ∧ … of the basis of the space. It is
/// stored with the Euclidean processor, because only the outer product is the same in every basis. Use
/// <see cref="FromCoordinates"/> and <see cref="ToCoordinates"/> to change between the two forms, and <see cref="Gp"/>,
/// <see cref="Lcp"/> and <see cref="Sp"/> to multiply coordinate multivectors in the metric of the space.
/// </para>
/// </summary>
public sealed class XGaQuadraticSpaceAlgebra
{
    private readonly XGaFloat64Vector[] _toProcessor;
    private readonly XGaFloat64Vector[] _toCoordinates;

    /// <summary>The quadratic space.</summary>
    public QuadraticSpaceBase Space { get; }

    /// <summary>The processor with the signature of the space.</summary>
    public XGaFloat64Processor Processor { get; }

    /// <summary>The number of dimensions n of the space.</summary>
    public int Dimensions => Space.Dimensions;

    /// <summary>The matrix T that maps the coordinates of a vector in the space to those in the processor.</summary>
    public Matrix<double> ToProcessorMatrix { get; }

    /// <summary>The matrix T⁻¹.</summary>
    public Matrix<double> ToCoordinatesMatrix { get; }

    /// <summary>Creates the algebra of a quadratic space.</summary>
    /// <param name="space">A Euclidean, canonical, Sylvester or Witt space.</param>
    public XGaQuadraticSpaceAlgebra(QuadraticSpaceBase space)
    {
        ArgumentNullException.ThrowIfNull(space);

        var n = space.Dimensions;
        var identity = DenseMatrix.CreateIdentity(n);

        // Coordinates in which the metric is diagonal with the entries η of a canonical space.
        var (canonical, toCanonical, fromCanonical) = space switch
        {
            EuclideanQuadraticSpace => (CanonicalQuadraticSpace.Euclidean(n), identity, identity),
            CanonicalQuadraticSpace s => (s, identity, identity),
            WittQuadraticSpace s => (s.CanonicalSpace, s.MapColumnVectorsToCanonical(identity), s.MapColumnVectorsFromCanonical(identity)),
            SylvesterQuadraticSpace s => (s.BaseMetricSpace, s.MapColumnVectorsToBaseSpace(identity), s.MapColumnVectorsFromBaseSpace(identity)),
            _ => throw new NotSupportedException($"Quadratic spaces of type {space.GetType().Name} are not supported.")
        };

        // The processor needs the order −1, 0, +1.
        var order = Enumerable.Range(0, n).OrderBy(i => canonical.MetricMatrixDiagonalItem(i)).ToArray();

        Space = space;
        var (_, q, r) = canonical.Signature;
        Processor = XGaFloat64Processor.Create(q, r);
        ToProcessorMatrix = DenseMatrix.OfRowVectors(order.Select(i => toCanonical.Row(i)));
        ToCoordinatesMatrix = DenseMatrix.OfColumnVectors(order.Select(i => fromCanonical.Column(i)));

        _toProcessor = ToProcessorMatrix.EnumerateColumns().Select(c => Processor.Vector(c.ToArray())).ToArray();
        _toCoordinates = ToCoordinatesMatrix.EnumerateColumns().Select(c => XGaFloat64Processor.Euclidean.Vector(c.ToArray())).ToArray();
    }

    // ---------------------------------------------------------------- coordinates

    /// <summary>The multivector of <see cref="Processor"/> for a coordinate multivector.</summary>
    public XGaFloat64Multivector FromCoordinates(XGaFloat64Multivector coordinates)
        => Map(coordinates, _toProcessor, Processor);

    /// <summary>The coordinate multivector of a multivector of <see cref="Processor"/>.</summary>
    public XGaFloat64Multivector ToCoordinates(XGaFloat64Multivector multivector)
        => Map(CheckProcessor(multivector), _toCoordinates, XGaFloat64Processor.Euclidean);

    /// <summary>The multivector of <see cref="Processor"/> for a vector of the space.</summary>
    public XGaFloat64Vector FromVector(Vector<double> vector)
        => vector.Count == Dimensions
            ? Processor.Vector((ToProcessorMatrix * vector).ToArray())
            : throw new ArgumentException("The vector must have the dimension of the space.", nameof(vector));

    /// <summary>The coordinates in the space of a vector of <see cref="Processor"/>.</summary>
    public Vector<double> ToVector(XGaFloat64Vector vector)
    {
        CheckProcessor(vector);

        return ToCoordinatesMatrix * DenseVector.Create(Dimensions, i => vector.Scalar(i));
    }

    /// <summary>The geometric product of two coordinate multivectors in the metric of the space.</summary>
    public XGaFloat64Multivector Gp(XGaFloat64Multivector a, XGaFloat64Multivector b)
        => ToCoordinates(FromCoordinates(a).Gp(FromCoordinates(b)));

    /// <summary>The left contraction of two coordinate multivectors in the metric of the space.</summary>
    public XGaFloat64Multivector Lcp(XGaFloat64Multivector a, XGaFloat64Multivector b)
        => ToCoordinates(FromCoordinates(a).Lcp(FromCoordinates(b)));

    /// <summary>The scalar product of two coordinate multivectors in the metric of the space.</summary>
    public double Sp(XGaFloat64Multivector a, XGaFloat64Multivector b)
        => FromCoordinates(a).Gp(FromCoordinates(b)).Scalar();

    // The outermorphism with the given images of the basis vectors. The terms are visited in the order of their index
    // lists, so the outer products of common first factors are computed once.
    internal static XGaFloat64Multivector Map(XGaFloat64Multivector source, XGaFloat64Vector[] images, XGaFloat64Processor target)
    {
        var composer = target.CreateMultivectorComposer();
        var indices = new List<int>();
        var products = new List<XGaFloat64KVector> { target.Scalar(1d) };

        var terms = source.IdScalarPairs
            .Select(p => (Indices: p.Key.ToArray(), Scalar: p.Value))
            .OrderBy(p => p.Indices, Comparer<int[]>.Create((x, y) => x.AsSpan().SequenceCompareTo(y)));

        foreach (var (term, scalar) in terms)
        {
            if (term.Length > 0 && term[^1] >= images.Length)
                throw new ArgumentException("The multivector uses basis vectors beyond the dimension of the space.", nameof(source));

            var common = 0;
            while (common < indices.Count && common < term.Length && indices[common] == term[common]) common++;
            indices.RemoveRange(common, indices.Count - common);
            products.RemoveRange(common + 1, products.Count - common - 1);

            for (var i = common; i < term.Length; i++)
            {
                indices.Add(term[i]);
                products.Add(products[^1].Op(images[term[i]]));
            }

            composer.AddKVectorScaled(products[^1], scalar);
        }

        return composer.GetMultivector();
    }

    private XGaFloat64Multivector CheckProcessor(XGaFloat64Multivector multivector)
        => multivector.Metric.HasSameSignature(Processor)
            ? multivector
            : throw new ArgumentException("The multivector belongs to a processor with a different signature.", nameof(multivector));

    // ---------------------------------------------------------------- subspaces, bivectors and similitudes

    /// <summary>The blade w·q₁ ∧ … ∧ q_k of a subspace.</summary>
    public XGaFloat64KVector FromSubspace(QuadraticSubspaceBase subspace)
    {
        CheckDimensions(subspace.BasisMatrix.RowCount);

        XGaFloat64KVector blade = Processor.Scalar(subspace.Weight);
        foreach (var column in subspace.BasisMatrix.EnumerateColumns())
            blade = blade.Op(FromVector(column));

        return blade;
    }

    /// <summary>The derivative of a blade as a k-vector: ρw·q₁ ∧ … ∧ q_k + w·Σ_j q₁ ∧ … ∧ n_j ∧ … ∧ q_k.</summary>
    /// <param name="rate">The rate of a blade of this space.</param>
    public XGaFloat64KVector FromSubspaceRate(QuadraticSubspaceRate rate)
    {
        ArgumentNullException.ThrowIfNull(rate);

        // The sum over j is the derivative of the outer product of the columns, so it is a jet of first order.
        XGaFloat64MultivectorJet? blade = null;
        for (var j = 0; j < rate.Basis.ColumnCount; j++)
        {
            var column = XGaFloat64MultivectorJet.Variable(FromVector(rate.Basis.Column(j)), FromVector(rate.N.Column(j)));
            blade = blade is null ? column : blade.Op(column);
        }

        if (blade is null) return Processor.Scalar(rate.WeightRate);

        return (rate.WeightRate * blade.Value + rate.Weight * blade.Derivative()).GetKVectorPart(rate.Basis.ColumnCount);
    }

    /// <summary>The grade-2 multivector of a bivector.</summary>
    public XGaFloat64Bivector FromBivector(QuadraticBivectorBase bivector)
    {
        CheckDimensions(bivector.CoefficientsMatrix.RowCount);

        var c = ToProcessorMatrix * bivector.CoefficientsMatrix * ToProcessorMatrix.Transpose();
        var composer = Processor.CreateBivectorComposer();
        for (var j = 1; j < Dimensions; j++)
            for (var i = 0; i < j; i++)
                composer.SetBivectorTerm(i, j, 0.5 * (c[i, j] - c[j, i]));

        return composer.GetBivector();
    }

    /// <summary>
    /// The versor n₀·n₁·… of the reflection normals of a similitude. The scaling factor is not part of a versor, so it is
    /// not used here.
    /// </summary>
    public XGaFloat64Multivector FromSimilitude(QuadraticSimilitudeBase similitude)
    {
        CheckDimensions(similitude.ReflectionVectorsMatrix.RowCount);

        XGaFloat64Multivector versor = Processor.Scalar(1d);
        foreach (var column in similitude.ReflectionVectorsMatrix.EnumerateColumns())
            versor = versor.Gp(FromVector(column));

        return versor;
    }

    /// <summary>
    /// The factors of a blade: a weight c and an n × k matrix B in the coordinates of the space, so that the blade is
    /// c·b₁ ∧ … ∧ b_k.
    /// </summary>
    /// <exception cref="ArgumentException">The k-vector is not a blade to within the relative tolerance.</exception>
    public (double Weight, Matrix<double> Basis) BladeFactors(XGaFloat64KVector blade, double tolerance = 1e-10)
    {
        var n = Dimensions;
        var terms = ToCoordinates(blade).IdScalarPairs.ToDictionary(p => p.Key, p => p.Value);
        if (terms.Count == 0)
            return (0d, new DenseMatrix(n, 0));

        var pivot = terms.MaxBy(p => Math.Abs(p.Value));
        var rows = pivot.Key.ToArray();
        var k = rows.Length;
        var basis = new DenseMatrix(n, k);

        for (var j = 0; j < k; j++)
        {
            // Replacing the vector rows[j] of the pivot by e_m gives the coordinate m of b_j.
            var rest = rows.Where(i => i != rows[j]).ToArray();
            for (var m = 0; m < n; m++)
            {
                if (rest.Contains(m) || !terms.TryGetValue(IndexSet.Create(rest.Append(m).Order().ToArray(), false), out var value)) continue;

                var passed = rest.Count(i => i > m) - rest.Count(i => i > rows[j]);
                basis[m, j] = (passed % 2 == 0 ? value : -value) / pivot.Value;
            }
        }

        // The wedge of the factors must reproduce the blade.
        XGaFloat64KVector product = XGaFloat64Processor.Euclidean.Scalar(pivot.Value);
        foreach (var column in basis.EnumerateColumns())
            product = product.Op(XGaFloat64Processor.Euclidean.Vector(column.ToArray()));

        var norm = Math.Sqrt(terms.Values.Sum(x => x * x));
        var error = terms.Sum(p => Math.Pow(p.Value - product.GetBasisBladeScalar(p.Key), 2))
                    + product.IdScalarPairs.Where(p => !terms.ContainsKey(p.Key)).Sum(p => p.Value * p.Value);
        if (Math.Sqrt(error) > tolerance * norm)
            throw new ArgumentException("The k-vector is not a blade (an outer product of vectors).", nameof(blade));

        return (pivot.Value, basis);
    }

    /// <summary>The matrix of the orthogonal map x ↦ V·x̂·V⁻¹ of a versor, in the coordinates of the space.</summary>
    public Matrix<double> VersorToMatrix(XGaFloat64Multivector versor)
    {
        CheckProcessor(versor);

        var inverse = versor.VersorInverse();
        var odd = versor.IsOdd();
        if (!odd && !versor.IsEven())
            throw new ArgumentException("A versor is either even or odd.", nameof(versor));

        return DenseMatrix.OfColumnVectors(_toProcessor.Select(e =>
        {
            var image = ToVector(versor.Gp(e).Gp(inverse).GetVectorPart());
            return odd ? -image : image;
        }));
    }

    private void CheckDimensions(int rows)
    {
        if (rows != Dimensions)
            throw new ArgumentException("The object belongs to a space of another dimension.");
    }
}

/// <summary>
/// The conversions of <see cref="XGaQuadraticSpaceAlgebra"/> that return typed objects of a quadratic space.
/// </summary>
public static class XGaQuadraticSpaceAlgebraUtils
{
    /// <summary>The full geometric algebra of a quadratic space.</summary>
    public static XGaQuadraticSpaceAlgebra CreateGeometricAlgebra(this QuadraticSpaceBase space) => new(space);

    extension<TSpace, TSubspace, TBivector, TSimilitude>(QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        /// <summary>The subspace of a blade.</summary>
        /// <param name="algebra">The algebra of this space.</param>
        /// <param name="blade">A blade of the processor of the algebra.</param>
        public TSubspace SubspaceFromBlade(XGaQuadraticSpaceAlgebra algebra, XGaFloat64KVector blade)
        {
            CheckSpace(space, algebra);
            var (weight, basis) = algebra.BladeFactors(blade);

            return basis.ColumnCount == 0 ? space.Scalar(weight) : space.Subspace(basis, weight);
        }

        /// <summary>The bivector of a grade-2 multivector.</summary>
        /// <param name="algebra">The algebra of this space.</param>
        /// <param name="bivector">A bivector of the processor of the algebra.</param>
        public TBivector BivectorFromMultivector(XGaQuadraticSpaceAlgebra algebra, XGaFloat64Bivector bivector)
        {
            CheckSpace(space, algebra);
            var n = space.Dimensions;
            var c = DenseMatrix.Create(n, n, (i, j) => i < j ? bivector.Scalar(i, j) : i > j ? -bivector.Scalar(j, i) : 0d);
            var result = algebra.ToCoordinatesMatrix * c * algebra.ToCoordinatesMatrix.Transpose();

            return space.BivectorFromCoefficientsMatrix((result - result.Transpose()) * 0.5);
        }

        /// <summary>The similitude x ↦ s·V·x̂·V⁻¹ of a versor V.</summary>
        /// <param name="algebra">The algebra of this space.</param>
        /// <param name="versor">A versor of the processor of the algebra.</param>
        /// <param name="scalingFactor">The scale s.</param>
        public TSimilitude SimilitudeFromVersor(XGaQuadraticSpaceAlgebra algebra, XGaFloat64Multivector versor, double scalingFactor = 1d)
        {
            CheckSpace(space, algebra);

            return space.SimilitudeFromIsometryMatrix(algebra.VersorToMatrix(versor), scalingFactor);
        }
    }

    private static void CheckSpace(QuadraticSpaceBase space, XGaQuadraticSpaceAlgebra algebra)
    {
        if (!ReferenceEquals(space, algebra.Space) && !(space.GetType() == algebra.Space.GetType() && space.MetricMatrix.Equals(algebra.Space.MetricMatrix)))
            throw new ArgumentException("The algebra belongs to another space.", nameof(algebra));
    }
}

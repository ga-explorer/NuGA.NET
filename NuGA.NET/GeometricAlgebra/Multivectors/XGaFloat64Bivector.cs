using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.Dictionary;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Text;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

/// <summary>
/// A sparse k-vector of grade 2 with <c>double</c> coefficients: a linear combination of basis bivectors e_i ∧ e_j, i &lt; j.
/// </summary>
public sealed partial class XGaFloat64Bivector :
    XGaFloat64KVector
{
    private readonly IReadOnlyDictionary<IndexSet, double> _idScalarDictionary;


    /// <inheritdoc />
    public override string MultivectorClassName
        => "Generic Bivector";

    /// <inheritdoc />
    public override int Count
        => _idScalarDictionary.Count;

    /// <inheritdoc />
    public override int Grade
        => 2;

    /// <inheritdoc />
    public override bool IsZero
        => _idScalarDictionary.Count == 0;

    /// <inheritdoc />
    public override IEnumerable<int> KVectorGrades
    {
        get
        {
            if (!IsZero) yield return 2;
        }
    }

    /// <inheritdoc />
    public override IEnumerable<IndexSet> Ids
        => _idScalarDictionary.Keys;

    /// <inheritdoc />
    public override IEnumerable<double> Scalars
        => _idScalarDictionary.Values;

    /// <inheritdoc />
    public override IEnumerable<KeyValuePair<IndexSet, double>> IdScalarPairs
        => _idScalarDictionary;

    /// <summary>
    /// Gets the index scalar tuples.
    /// </summary>
    public IEnumerable<(int i, int j, double scalar)> IndexScalarTuples
        => _idScalarDictionary.Select(pair =>
        {
            var (i, j) = pair.Key.FirstIndexPair;
            var scalar = pair.Value;

            return (i, j, scalar);
        });

    /// <inheritdoc />
    public override IEnumerable<XGaBasisBlade> BasisBlades
        => _idScalarDictionary.Keys.Select(Metric.BasisBlade);


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64Bivector</c> type.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64Bivector(XGaFloat64Processor processor)
        : base(processor)
    {
        _idScalarDictionary = new EmptyDictionary<IndexSet, double>();
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64Bivector</c> type.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <param name="basisScalarPair">The basis scalar pair.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64Bivector(XGaFloat64Processor processor, KeyValuePair<IndexSet, double> basisScalarPair)
        : base(processor)
    {
        _idScalarDictionary =
            new SingleItemDictionary<IndexSet, double>(basisScalarPair);

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64Bivector</c> type.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <param name="scalarDictionary">The scalar dictionary.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64Bivector(XGaFloat64Processor processor, IReadOnlyDictionary<IndexSet, double> scalarDictionary)
        : base(processor)
    {
        _idScalarDictionary = scalarDictionary;

        Debug.Assert(IsValid());
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return _idScalarDictionary.IsValidBivectorDictionary();
    }


    /// <summary>
    /// Gets the vector basis.
    /// </summary>
    /// <returns>The vector basis.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<XGaFloat64Vector> GetVectorBasis()
    {
        if (IsZero)
            throw new InvalidOperationException("The zero bivector has no vector basis");

        return GetVectorBasis(Processor.VectorTerm(0));
    }

    /// <summary>
    /// Gets the vector basis.
    /// </summary>
    /// <param name="closestBasisVectorIndex">The closest basis vector index.</param>
    /// <returns>The vector basis.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<XGaFloat64Vector> GetVectorBasis(int closestBasisVectorIndex)
    {
        var closestVector = Processor.VectorTerm(closestBasisVectorIndex);

        return GetVectorBasis(closestVector);
    }

    /// <summary>
    /// Factors this 2-blade B into a pair of vectors with e1 ^ e2 = B, where e1 is a unit
    /// vector. The first vector is the normalized contraction of <paramref name="closestVector"/>
    /// into B, if that is well conditioned, and is otherwise found from the basis vectors.
    /// </summary>
    /// <param name="closestVector">The closest vector.</param>
    /// <returns>The vector basis.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Pair<XGaFloat64Vector> GetVectorBasis(XGaFloat64Vector closestVector)
    {
        if (IsZero)
            throw new InvalidOperationException("The zero bivector has no vector basis");

        const double threshold = 1e-3;
        var magnitude = EMagnitude();

        // Try a basis orthogonal under the metric. It is only accepted when the
        // contraction is far from zero and far from being a null vector
        var e1 = closestVector.Lcp(this);
        var e1Norm = e1.EMagnitude();

        if (e1Norm > threshold * magnitude * closestVector.EMagnitude())
        {
            e1 = e1.Divide(e1Norm);

            var signature = e1.SpSquared();

            if (Math.Abs(signature) > threshold)
            {
                e1 = e1.Divide(Math.Sqrt(Math.Abs(signature)));

                // e1 << (e1 ^ e2) = (e1 . e1) e2
                return new Pair<XGaFloat64Vector>(
                    e1,
                    signature > 0 ? e1.Lcp(this) : e1.Lcp(this).Negative()
                );
            }
        }

        // The given vector is (nearly) orthogonal to this plane, or leads to a null
        // vector: use the basis vector having the largest component in the plane. The
        // Euclidean contraction gives e1 ^ e2 = B whatever the metric is
        var (maxId, _) = IdScalarPairs.MaxBy(p => Math.Abs(p.Value));

        e1 = Processor.VectorTerm(maxId.FirstIndex).ELcp(this).DivideByEMagnitude();

        return new Pair<XGaFloat64Vector>(e1, e1.ELcp(this));
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IReadOnlyDictionary<IndexSet, double> GetIdScalarDictionary()
    {
        return _idScalarDictionary;
    }

    /// <inheritdoc />
    public override IEnumerable<KeyValuePair<XGaBasisBlade, double>> BasisScalarPairs
    {
        get
        {
            return _idScalarDictionary.Select(p =>
                new KeyValuePair<XGaBasisBlade, double>(Metric.BasisBlade(p.Key), p.Value)
            );
        }
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsKey(IndexSet key)
    {
        return !IsZero && _idScalarDictionary.ContainsKey(key);
    }

    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar GetScalarPart()
    {
        return Processor.ScalarZero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector GetVectorPart()
    {
        return Processor.VectorZero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector GetVectorPart(Func<int, bool> filterFunc)
    {
        return Processor.VectorZero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector GetVectorPart(Func<double, bool> filterFunc)
    {
        return Processor.VectorZero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector GetVectorPart(Func<int, double, bool> filterFunc)
    {
        return Processor.VectorZero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector GetBivectorPart()
    {
        return this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector GetHigherKVectorPart(int grade)
    {
        return Processor.HigherKVectorZero(grade);
    }

    /// <summary>
    /// Gets the bivector part of this element.
    /// </summary>
    /// <param name="filterFunc">A predicate selecting the pairs of basis blades that contribute to the result.</param>
    /// <returns>The bivector part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector GetBivectorPart(Func<int, int, bool> filterFunc)
    {
        if (IsZero) return this;

        var idScalarDictionary =
            _idScalarDictionary.Where(term =>
                filterFunc(term.Key.FirstIndex, term.Key.LastIndex)
            ).ToDictionary();

        return Processor.Bivector(idScalarDictionary);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector GetPart(Func<IndexSet, bool> filterFunc)
    {
        if (IsZero) return this;

        var idScalarDictionary = _idScalarDictionary
            .Where(
                p => filterFunc(p.Key)
            ).ToDictionary();

        return Processor.Bivector(idScalarDictionary);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector GetPart(Func<double, bool> filterFunc)
    {
        if (IsZero) return this;

        var idScalarDictionary = _idScalarDictionary
            .Where(
                p => filterFunc(p.Value)
            ).ToDictionary();

        return Processor.Bivector(idScalarDictionary);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector GetPart(Func<IndexSet, double, bool> filterFunc)
    {
        if (IsZero) return this;

        var idScalarDictionary = _idScalarDictionary
            .Where(
                p => filterFunc(p.Key, p.Value)
            ).ToDictionary();

        return Processor.Bivector(idScalarDictionary);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double Scalar()
    {
        return 0d;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double GetBasisBladeScalar(IndexSet basisBlade)
    {
        return _idScalarDictionary.GetValueOrDefault(basisBlade, 0d);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool TryGetScalarValue(out double scalar)
    {
        scalar = 0d;
        return false;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool TryGetBasisBladeScalarValue(IndexSet basisBlade, out double scalar)
    {
        if (_idScalarDictionary.TryGetValue(basisBlade, out scalar))
            return true;

        scalar = 0d;
        return false;
    }
    

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        if (IsZero) return "0";

        return BasisScalarPairs
            .OrderBy(p => p.Key.Id)
            .Select(p => $"{p.Value:G} {p.Key}")
            .ConcatenateText(" + ");
    }
}
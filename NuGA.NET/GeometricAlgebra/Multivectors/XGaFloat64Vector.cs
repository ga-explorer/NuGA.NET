using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Dictionary;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Text;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

/// <summary>
/// A sparse k-vector of grade 1 with <c>double</c> coefficients: a linear combination of basis vectors e_i, i = 0, 1, 2, ...
/// </summary>
public sealed partial class XGaFloat64Vector :
    XGaFloat64KVector
{
    private readonly IReadOnlyDictionary<IndexSet, double> _idScalarDictionary;


    /// <inheritdoc />
    public override string MultivectorClassName
        => "Generic Vector";

    /// <inheritdoc />
    public override int Count
        => _idScalarDictionary.Count;

    /// <inheritdoc />
    public override int Grade
        => 1;

    /// <inheritdoc />
    public override bool IsZero
        => _idScalarDictionary.Count == 0;

    /// <inheritdoc />
    public override IEnumerable<IndexSet> Ids
        => _idScalarDictionary.Keys;

    /// <inheritdoc />
    public override IEnumerable<double> Scalars
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get => _idScalarDictionary.Values;
    }

    /// <summary>
    /// Gets the index scalar pairs.
    /// </summary>
    public IEnumerable<KeyValuePair<int, double>> IndexScalarPairs
        => _idScalarDictionary.Select(p =>
            new KeyValuePair<int, double>(p.Key.FirstIndex, p.Value)
        );

    /// <inheritdoc />
    public override IEnumerable<KeyValuePair<IndexSet, double>> IdScalarPairs
        => _idScalarDictionary;

    /// <inheritdoc />
    public override IEnumerable<KeyValuePair<XGaBasisBlade, double>> BasisScalarPairs
    {
        get
        {
            return _idScalarDictionary.Select(p =>
                new KeyValuePair<XGaBasisBlade, double>(
                    Metric.BasisBlade(p.Key),
                    p.Value
                )
            );
        }
    }

    /// <inheritdoc />
    public override IEnumerable<int> KVectorGrades
    {
        get
        {
            if (!IsZero) yield return 1;
        }
    }


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64Vector</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64Vector(XGaFloat64Processor metric)
        : base(metric)
    {
        _idScalarDictionary = new EmptyDictionary<IndexSet, double>();
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64Vector</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="basisScalarPair">The basis scalar pair.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64Vector(XGaFloat64Processor metric, KeyValuePair<IndexSet, double> basisScalarPair)
        : base(metric)
    {
        _idScalarDictionary =
            new SingleItemDictionary<IndexSet, double>(basisScalarPair);

        Debug.Assert(IsValid());
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64Vector</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="idScalarDictionary">The id scalar dictionary.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64Vector(XGaFloat64Processor metric, IReadOnlyDictionary<IndexSet, double> idScalarDictionary)
        : base(metric)
    {
        _idScalarDictionary = idScalarDictionary;

        Debug.Assert(IsValid());
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return _idScalarDictionary.IsValidVectorDictionary();
    }

    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IReadOnlyDictionary<IndexSet, double> GetIdScalarDictionary()
    {
        return _idScalarDictionary;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsKey(IndexSet key)
    {
        return !IsZero && _idScalarDictionary.ContainsKey(key);
    }

    /// <summary>
    /// Gets the term scalar by index.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The term scalar by index.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetTermScalarByIndex(int index)
    {
        var id = index.ToUnitIndexSet();

        return GetBasisBladeScalar(id);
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
        return this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector GetVectorPart(Func<int, bool> filterFunc)
    {
        if (IsZero) return this;

        var idScalarDictionary =
            _idScalarDictionary.Where(term =>
                filterFunc(term.Key.FirstIndex)
            ).ToDictionary();

        return Processor.Vector(idScalarDictionary);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector GetVectorPart(Func<double, bool> filterFunc)
    {
        if (IsZero) return this;

        var idScalarDictionary =
            _idScalarDictionary.Where(term =>
                filterFunc(term.Value)
            ).ToDictionary();

        return Processor.Vector(idScalarDictionary);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector GetVectorPart(Func<int, double, bool> filterFunc)
    {
        if (IsZero) return this;

        var idScalarDictionary =
            _idScalarDictionary.Where(term =>
                filterFunc(term.Key.FirstIndex, term.Value)
            ).ToDictionary();

        return Processor.Vector(idScalarDictionary);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector GetBivectorPart()
    {
        return Processor.BivectorZero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector GetHigherKVectorPart(int grade)
    {
        return Processor.HigherKVectorZero(grade);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector GetPart(Func<IndexSet, bool> filterFunc)
    {
        if (IsZero) return this;

        var idScalarDictionary = _idScalarDictionary
            .Where(
                p => filterFunc(p.Key)
            ).ToDictionary();

        return Processor.Vector(idScalarDictionary);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector GetPart(Func<double, bool> filterFunc)
    {
        if (IsZero) return this;

        var idScalarDictionary = _idScalarDictionary
            .Where(
                p => filterFunc(p.Value)
            ).ToDictionary();

        return Processor.Vector(idScalarDictionary);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector GetPart(Func<IndexSet, double, bool> filterFunc)
    {
        if (IsZero) return this;

        var idScalarDictionary = _idScalarDictionary
            .Where(
                p => filterFunc(p.Key, p.Value)
            ).ToDictionary();

        return Processor.Vector(idScalarDictionary);
    }



    /// <inheritdoc />
    public override IEnumerable<XGaBasisBlade> BasisBlades
        => _idScalarDictionary.Keys.Select(Metric.BasisBlade);

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double Scalar()
    {
        return 0d;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double GetBasisBladeScalar(IndexSet basisBladeId)
    {
        return _idScalarDictionary.GetValueOrDefault(basisBladeId, 0d);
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
    public override bool TryGetBasisBladeScalarValue(IndexSet basisBladeId, out double scalar)
    {
        if (basisBladeId.IsUnitSet && _idScalarDictionary.TryGetValue(basisBladeId, out scalar))
            return true;

        scalar = 0d;
        return false;
    }

    /// <summary>
    /// Gets the dominant basis blade.
    /// </summary>
    /// <returns>The dominant basis blade.</returns>
    public IXGaSignedBasisBlade GetDominantBasisBlade()
    {
        if (_idScalarDictionary.Count == 0)
            return new XGaBasisBlade(Metric, IndexSet.EmptySet);

        var dominantId = IndexSet.EmptySet;
        var dominantScalar = 0d;

        foreach (var (id, scalar) in _idScalarDictionary)
        {
            var absScalar = scalar.Abs();

            if (absScalar <= dominantScalar)
                continue;

            //if (absScalar == dominantScalar && id.Grade() <= dominantId.Grade()) 
            //    continue;

            dominantId = id;
            dominantScalar = absScalar;
        }

        return new XGaBasisBlade(Metric, dominantId);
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
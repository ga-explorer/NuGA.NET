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
/// A multivector of grade 0 (a single scalar times the unit basis scalar) with <c>double</c> coefficients.
/// </summary>
public sealed partial class XGaFloat64Scalar :
    XGaFloat64KVector,
    IFloat64Scalar
{
    private readonly double _scalar;

    /// <summary>
    /// Gets the scalar value.
    /// </summary>
    public double ScalarValue
        => _scalar;

    /// <inheritdoc />
    public override string MultivectorClassName
        => "Generic Scalar";

    /// <inheritdoc />
    public override int Count
        => IsZero ? 0 : 1;

    /// <inheritdoc />
    public override int Grade
        => 0;

    /// <inheritdoc />
    public override bool IsZero { get; }

    /// <summary>
    /// Gets a value indicating whether this object is one.
    /// </summary>
    public bool IsOne
        => ScalarValue.IsOne();

    /// <summary>
    /// Gets a value indicating whether this object is minus one.
    /// </summary>
    public bool IsMinusOne
        => ScalarValue.IsMinusOne();


    /// <inheritdoc />
    public override IEnumerable<int> KVectorGrades
    {
        get
        {
            if (!IsZero) yield return 0;
        }
    }

    /// <inheritdoc />
    public override IEnumerable<XGaBasisBlade> BasisBlades
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get
        {
            if (!IsZero) yield return Processor.UnitBasisScalar;
        }
    }

    /// <inheritdoc />
    public override IEnumerable<IndexSet> Ids
    {
        get
        {
            if (!IsZero) yield return IndexSet.EmptySet;
        }
    }

    /// <inheritdoc />
    public override IEnumerable<double> Scalars
    {
        get
        {
            if (!IsZero) yield return ScalarValue;
        }
    }

    /// <inheritdoc />
    public override IEnumerable<KeyValuePair<XGaBasisBlade, double>> BasisScalarPairs
    {
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        get
        {
            if (!IsZero)
                yield return new KeyValuePair<XGaBasisBlade, double>(
                    Metric.UnitBasisScalar,
                    ScalarValue
                );
        }
    }

    /// <inheritdoc />
    public override IEnumerable<KeyValuePair<IndexSet, double>> IdScalarPairs
    {
        get
        {
            if (!IsZero)
                yield return new KeyValuePair<IndexSet, double>(
                    IndexSet.EmptySet,
                    ScalarValue
                );
        }
    }


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64Scalar</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="scalar">The scalar value.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64Scalar(XGaFloat64Processor metric, double scalar)
        : base(metric)
    {
        Debug.Assert(
            scalar.IsValid()
        );

        _scalar = scalar;
        IsZero = scalar.IsZero();
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64Scalar</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="scalar">The scalar value.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64Scalar(XGaFloat64Processor metric, IFloat64Scalar scalar)
        : base(metric)
    {
        Debug.Assert(
            scalar.IsValid()
        );

        _scalar = scalar.ToScalar();
        IsZero = scalar.IsZero();
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64Scalar</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64Scalar(XGaFloat64Processor metric)
        : base(metric)
    {
        _scalar = 0d;
        IsZero = true;
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64Scalar</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="idScalarDictionary">The id scalar dictionary.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64Scalar(XGaFloat64Processor metric, IReadOnlyDictionary<IndexSet, double> idScalarDictionary)
        : base(metric)
    {
        _scalar = idScalarDictionary.GetValueOrDefault(IndexSet.EmptySet, 0d);

        Debug.Assert(
            _scalar.IsValid()
        );

        IsZero = _scalar.IsZero();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return ScalarValue.IsValid();
    }

    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IReadOnlyDictionary<IndexSet, double> GetIdScalarDictionary()
    {
        return IsZero
            ? new EmptyDictionary<IndexSet, double>()
            : new SingleItemDictionary<IndexSet, double>(IndexSet.EmptySet, _scalar);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsKey(IndexSet key)
    {
        return key.IsEmptySet && !IsZero;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar GetScalarPart()
    {
        return this;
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
    public override XGaFloat64Scalar GetPart(Func<IndexSet, bool> filterFunc)
    {
        return IsZero || filterFunc(IndexSet.EmptySet)
            ? this
            : Processor.ScalarZero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar GetPart(Func<double, bool> filterFunc)
    {
        return IsZero || filterFunc(ScalarValue)
            ? this
            : Processor.ScalarZero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar GetPart(Func<IndexSet, double, bool> filterFunc)
    {
        return IsZero || filterFunc(IndexSet.EmptySet, ScalarValue)
            ? this
            : Processor.ScalarZero;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double Scalar()
    {
        return _scalar;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double GetBasisBladeScalar(IndexSet basisBladeId)
    {
        return basisBladeId.IsEmptySet
            ? _scalar
            : 0d;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool TryGetScalarValue(out double scalar)
    {
        if (!IsZero)
        {
            scalar = ScalarValue;
            return true;
        }

        scalar = 0d;
        return false;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool TryGetBasisBladeScalarValue(IndexSet basisBlade, out double scalar)
    {
        if (basisBlade.IsEmptySet)
        {
            scalar = ScalarValue;
            return true;
        }

        scalar = 0d;
        return false;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private bool Equals(XGaFloat64Scalar other)
    {
        return Equals(_scalar, other._scalar);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool Equals(object? obj)
    {
        return ReferenceEquals(this, obj) || obj is XGaFloat64Scalar other && Equals(other);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override int GetHashCode()
    {
        return _scalar.GetHashCode();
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
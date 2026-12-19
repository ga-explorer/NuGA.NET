using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

/// <summary>
/// A mutable builder of a k-vector of a fixed grade with <c>double</c> coefficients. Terms are accumulated in a dictionary
/// (adding to an existing id sums the scalars) and the final k-vector is produced by
/// <c>GetKVector</c> and the typed getters. All products are implemented as
/// <c>Add*Terms</c> methods on composers.
/// </summary>
public sealed partial class XGaFloat64KVectorComposer :
    XGaFloat64MultivectorComposer
{
    private readonly Float64ScalarComposer _scalarComposer 
        = Float64ScalarComposer.Create();

    private Dictionary<IndexSet, double> _idScalarDictionary
        = IndexSetUtils.CreateIndexSetDictionary<double>();


    /// <summary>
    /// Gets the grade of this element.
    /// </summary>
    public int Grade { get; }

    /// <inheritdoc />
    public override IEnumerable<int> KVectorGrades
    {
        get
        {
            if (!IsZero) yield return Grade;
        }
    }

    /// <inheritdoc />
    public override IEnumerable<IndexSet> Ids
    {
        get
        {
            if (IsZero) return [];

            if (IsScalar)
                return [IndexSet.EmptySet];

            return _idScalarDictionary.Keys;
        }
    }

    /// <inheritdoc />
    public override IEnumerable<double> Scalars
    {
        get
        {
            if (IsZero) return [];

            if (IsScalar)
                return [_scalarComposer.ScalarValue];

            return _idScalarDictionary.Values;
        }
    }

    /// <inheritdoc />
    public override IEnumerable<KeyValuePair<IndexSet, double>> IdScalarPairs
    {
        get
        {
            if (IsZero) return [];

            if (IsScalar)
                return [new KeyValuePair<IndexSet, double>(
                    IndexSet.EmptySet, 
                    _scalarComposer.ScalarValue
                )];

            return _idScalarDictionary;
        }
    }
    
    /// <summary>
    /// Gets a value indicating whether this object is scalar.
    /// </summary>
    public bool IsScalar 
        => Grade == 0;

    /// <inheritdoc />
    public override bool IsZero
        => IsScalar 
            ? _scalarComposer.IsZero 
            : _idScalarDictionary.Count == 0;


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64KVectorComposer</c> type.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <param name="grade">The grade.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64KVectorComposer(XGaFloat64Processor processor, int grade)
        : base(processor)
    {
        if (grade < 0)
            throw new ArgumentOutOfRangeException(nameof(grade));

        Grade = grade;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        if (Grade < 0) 
            return false;

        if (IsScalar)
            return _idScalarDictionary.Count == 0 && 
                   _scalarComposer.IsValid();

        if (_idScalarDictionary.Count == 0) 
            return true;

        return _idScalarDictionary.All(
            p => 
                p.Key.Count == Grade &&
                p.Value.IsValid() &&
                !p.Value.IsZero()
        );
    }

    /// <summary>
    /// Clears the given operand.
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer Clear()
    {
        _scalarComposer.Clear();
        _idScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        return this;
    }

    
    /// <summary>
    /// Clears the scalar term.
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer ClearScalarTerm()
    {
        _scalarComposer.Clear();

        return this;
    }

    /// <summary>
    /// Clears the vector term.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer ClearVectorTerm(int index)
    {
        _idScalarDictionary.Remove(
            index.ToUnitIndexSet()
        );

        return this;
    }

    /// <summary>
    /// Clears the bivector term.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer ClearBivectorTerm(int index1, int index2)
    {
        _idScalarDictionary.Remove(
            IndexSet.Pair(index1, index2)
        );

        return this;
    }

    /// <summary>
    /// Clears the bivector term.
    /// </summary>
    /// <param name="indexPair">The index pair.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer ClearBivectorTerm(IPair<int> indexPair)
    {
        _idScalarDictionary.Remove(
            IndexSet.Pair(indexPair.Item1, indexPair.Item2)
        );

        return this;
    }

    /// <summary>
    /// Clears the term.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer ClearTerm(IndexSet basisBladeId)
    {
        if (basisBladeId.IsEmptySet)
            _scalarComposer.Clear();
        else
            _idScalarDictionary.Remove(basisBladeId);

        return this;
    }

    
    /// <summary>
    /// Gets the scalar term value.
    /// </summary>
    /// <returns>The scalar term value.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetScalarTermValue()
    {
        return _scalarComposer.ScalarValue;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double GetScalarTermScalarValue()
    {
        return IsScalar
            ? _scalarComposer.ScalarValue 
            : 0d;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double GetTermScalarValue(IndexSet basisBladeId)
    {
        return basisBladeId.IsEmptySet 
            ? _scalarComposer.ScalarValue 
            : _idScalarDictionary.GetValueOrDefault(basisBladeId, 0d);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer RemoveTerm(IndexSet basisBladeId)
    {
        if (basisBladeId.IsEmptySet)
            _scalarComposer.Clear();
        else
            _idScalarDictionary.Remove(basisBladeId);

        return this;
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer RemoveTerm(params int[] indexList)
    {
        return indexList.TryGetBasisBladeIdSign(out var id, out _) 
            ? RemoveTerm(id)
            : this;
    }

    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer SetScalarTerm(double scalar)
    {
        if (Grade != 0)
            throw new InvalidOperationException();

        _scalarComposer.SetScalarValue(scalar);

        return this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer SetVectorTerm(int index, double scalar)
    {
        var id = index.ToUnitIndexSet();

        return SetTerm(id, scalar);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer SetBivectorTerm(int index1, int index2, double scalar)
    {
        return index1.TryGetBasisBivectorIdSign(index2, out var id, out var sign) 
            ? SetTerm(id, scalar * sign) 
            : this;
    }
    
    /// <summary>
    /// Sets the trivector term.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <param name="index3">The zero-based index of the third basis vector.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SetTrivectorTerm(int index1, int index2, int index3, double scalar)
    {
        SetTerm(
            IndexSet.Triplet(index1, index2, index3),
            scalar
        );

        return this;
    }

    /// <summary>
    /// Sets the bivector term.
    /// </summary>
    /// <param name="indexPair">The index pair.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SetBivectorTerm(IPair<int> indexPair, double scalar)
    {
        SetTerm(
            IndexSet.Pair(indexPair.Item1, indexPair.Item2),
            scalar
        );

        return this;
    }

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public XGaFloat64KVectorComposer SetTerm(ulong id, double scalar)
    //{
    //    return id == 0UL 
    //        ? SetScalarTerm(scalar) 
    //        : SetTerm(id.ToUInt64IndexSet(), scalar);
    //}
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer SetTerm(IndexSet basisBladeId, double scalar)
    {
        if (basisBladeId.IsEmptySet)
            return SetScalarTerm(scalar);

        Debug.Assert(scalar.IsValid());

        if (scalar.IsZero())
        {
            _idScalarDictionary.Remove(basisBladeId);
            return this;
        }

        if (basisBladeId.Count != Grade)
            throw new InvalidOperationException();

        if (_idScalarDictionary.ContainsKey(basisBladeId))
            _idScalarDictionary[basisBladeId] = scalar;
        else
            _idScalarDictionary.Add(basisBladeId, scalar);

        return this;
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer SetTerm(int[] indexList, double scalarValue)
    {
        return indexList.TryGetBasisBladeIdSign(out var id, out var sign) 
            ? SetTerm(id, scalarValue * sign) 
            : this;
    }


    /// <summary>
    /// Sets the vector terms.
    /// </summary>
    /// <param name="firstIndex">The first index.</param>
    /// <param name="scalarList">The scalar list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SetVectorTerms(int firstIndex, IEnumerable<double> scalarList)
    {
        var i = firstIndex;
        foreach (var scalar in scalarList)
            SetVectorTerm(i++, scalar);

        return this;
    }

    /// <summary>
    /// Sets the vector terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SetVectorTerms(IEnumerable<KeyValuePair<int, double>> termList)
    {
        foreach (var (index, scalar) in termList)
            SetVectorTerm(index, scalar);

        return this;
    }

    /// <summary>
    /// Sets the k-vector.
    /// </summary>
    /// <param name="kv">The k-vector operand.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SetKVector(XGaFloat64KVector kv)
    {
        if (kv is XGaFloat64Scalar s)
            return SetScalarTerm(s.ScalarValue);

        foreach (var (basis, scalar) in kv.IdScalarPairs)
            SetTerm(basis, scalar);

        return this;
    }

    /// <summary>
    /// Sets the k-vector negative.
    /// </summary>
    /// <param name="kv">The k-vector operand.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SetKVectorNegative(XGaFloat64KVector kv)
    {
        if (kv is XGaFloat64Scalar s)
            return SetScalarTerm(-s.ScalarValue);

        foreach (var (basis, scalar) in kv.IdScalarPairs)
            SetTerm(basis, -scalar);

        return this;
    }

    /// <summary>
    /// Sets the k-vector scaled.
    /// </summary>
    /// <param name="kv">The k-vector operand.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SetKVectorScaled(XGaFloat64KVector kv, double scalingFactor)
    {
        if (kv is XGaFloat64Scalar s)
            return SetScalarTerm(s.ScalarValue * scalingFactor);

        foreach (var (basis, scalar) in kv.IdScalarPairs)
            SetTerm(basis, scalar * scalingFactor);

        return this;
    }

    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer AddScalarTerm(double scalar)
    {
        SetScalarTerm(GetScalarTermValue() + scalar);

        return this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer AddVectorTerm(int index, double scalar)
    {
        var id = index.ToUnitIndexSet();

        return AddTerm(id, scalar);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer AddBivectorTerm(int index1, int index2, double scalar)
    {
        return index1.TryGetBasisBivectorIdSign(index2, out var id, out var sign) 
            ? AddTerm(id, scalar * sign) 
            : this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer AddTerm(int[] indexList, double scalarValue)
    {
        return indexList.TryGetBasisBladeIdSign(out var id, out var sign) 
            ? AddTerm(id, scalarValue * sign) 
            : this;
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer AddTerm(IndexSet basisBladeId, double scalar)
    {
        if (scalar.IsZero())
            return this;

        if (basisBladeId.IsEmptySet)
            AddScalarTerm(scalar);

        Debug.Assert(scalar.IsValid());
        
        if (basisBladeId.Count != Grade)
            throw new InvalidOperationException();
        
        if (_idScalarDictionary.TryGetValue(basisBladeId, out var scalar1))
        {
            var scalar2 = scalar1 + scalar;

            Debug.Assert(scalar2.IsValid());

            if (scalar2.IsZero())
                _idScalarDictionary.Remove(basisBladeId);
            else
                _idScalarDictionary[basisBladeId] = scalar2;
        }
        else
            _idScalarDictionary.Add(basisBladeId, scalar);

        return this;
    }


    /// <summary>
    /// Adds the vector terms.
    /// </summary>
    /// <param name="firstIndex">The first index.</param>
    /// <param name="scalarList">The scalar list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer AddVectorTerms(int firstIndex, IEnumerable<double> scalarList)
    {
        var i = firstIndex;
        foreach (var scalar in scalarList)
            AddVectorTerm(i++, scalar);

        return this;
    }

    /// <summary>
    /// Adds the vector terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer AddVectorTerms(IEnumerable<KeyValuePair<int, double>> termList)
    {
        foreach (var (basisBlade, scalar) in termList)
            AddVectorTerm(basisBlade, scalar);

        return this;
    }

    /// <summary>
    /// Adds the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer AddTerms(IEnumerable<KeyValuePair<IndexSet, double>> termList)
    {
        foreach (var (basisBlade, scalar) in termList)
            AddTerm(basisBlade, scalar);

        return this;
    }


    /// <summary>
    /// Adds the k-vector.
    /// </summary>
    /// <param name="kv">The k-vector operand.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer AddKVector(XGaFloat64KVector kv)
    {
        if (kv is XGaFloat64Scalar s)
            AddScalarTerm(s.ScalarValue);

        foreach (var (basisBlade, scalar) in kv.IdScalarPairs)
            AddTerm(basisBlade, scalar);

        return this;
    }

    /// <summary>
    /// Adds the k-vector scaled.
    /// </summary>
    /// <param name="kv">The k-vector operand.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer AddKVectorScaled(XGaFloat64KVector kv, double scalingFactor)
    {
        if (kv is XGaFloat64Scalar s)
            AddScalarTerm(s.ScalarValue * scalingFactor);

        foreach (var (basisBlade, scalar) in kv.IdScalarPairs)
            AddTerm(
                basisBlade,
                scalar * scalingFactor
            );

        return this;
    }

    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer SubtractScalarTerm(double scalar)
    {
        SetScalarTerm(GetScalarTermValue() - scalar);

        return this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer SubtractVectorTerm(int index, double scalar)
    {
        var id = index.ToUnitIndexSet();

        return SubtractTerm(id, scalar);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer SubtractBivectorTerm(int index1, int index2, double scalar)
    {
        return index1.TryGetBasisBivectorIdSign(index2, out var id, out var sign) 
            ? SubtractTerm(id, scalar * sign) 
            : this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer SubtractTerm(int[] indexList, double scalarValue)
    {
        return indexList.TryGetBasisBladeIdSign(out var id, out var sign) 
            ? SubtractTerm(id, scalarValue * sign) 
            : this;
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVectorComposer SubtractTerm(IndexSet basisBladeId, double scalar)
    {
        if (scalar.IsZero())
            return this;

        if (basisBladeId.IsEmptySet)
            SubtractScalarTerm(scalar);

        Debug.Assert(scalar.IsValid());

        if (basisBladeId.Count != Grade)
            throw new InvalidOperationException();

        if (_idScalarDictionary.TryGetValue(basisBladeId, out var scalar1))
        {
            var scalar2 = scalar1 - scalar;

            Debug.Assert(scalar2.IsValid());

            if (scalar2.IsZero())
                _idScalarDictionary.Remove(basisBladeId);
            else
                _idScalarDictionary[basisBladeId] = scalar2;
        }
        else
            _idScalarDictionary.Add(basisBladeId, -scalar);

        return this;
    }


    /// <summary>
    /// Subtracts the vector terms.
    /// </summary>
    /// <param name="firstIndex">The first index.</param>
    /// <param name="scalarList">The scalar list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SubtractVectorTerms(int firstIndex, IEnumerable<double> scalarList)
    {
        var i = firstIndex;
        foreach (var scalar in scalarList)
            SubtractVectorTerm(i++, scalar);

        return this;
    }

    /// <summary>
    /// Subtracts the vector terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SubtractVectorTerms(IEnumerable<KeyValuePair<int, double>> termList)
    {
        foreach (var (basisBlade, scalar) in termList)
            SubtractVectorTerm(basisBlade, scalar);

        return this;
    }

    /// <summary>
    /// Subtracts the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SubtractTerms(IEnumerable<KeyValuePair<IndexSet, double>> termList)
    {
        foreach (var (basisBlade, scalar) in termList)
            SubtractTerm(basisBlade, scalar);

        return this;
    }


    /// <summary>
    /// Subtracts the k-vector.
    /// </summary>
    /// <param name="kv">The k-vector operand.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SubtractKVector(XGaFloat64Multivector kv)
    {
        if (kv is XGaFloat64Scalar s)
            SubtractScalarTerm(s.ScalarValue);

        foreach (var (basisBlade, scalar) in kv.IdScalarPairs)
            SubtractTerm(basisBlade, scalar);

        return this;
    }

    /// <summary>
    /// Subtracts the k-vector scaled.
    /// </summary>
    /// <param name="kv">The k-vector operand.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SubtractKVectorScaled(XGaFloat64KVector kv, double scalingFactor)
    {
        if (kv is XGaFloat64Scalar s)
            SubtractScalarTerm(s.ScalarValue * scalingFactor);

        foreach (var (basisBlade, scalar) in kv.IdScalarPairs)
            SubtractTerm(
                basisBlade,
                scalar * scalingFactor
            );

        return this;
    }


    /// <summary>
    /// Sets the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SetTerm(XGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero)
            return RemoveTerm(basisBlade.Id);

        var scalar = basisBlade.IsPositive
            ? 1d
            : -1d;

        return SetTerm(
            basisBlade.Id,
            scalar
        );
    }

    /// <summary>
    /// Sets the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SetTerm(XGaSignedBasisBlade basisBlade, double scalar)
    {
        if (basisBlade.IsZero || scalar.IsZero())
            return RemoveTerm(basisBlade.Id);

        var scalar1 = basisBlade.IsPositive
            ? scalar
            : -scalar;

        return SetTerm(
            basisBlade.Id,
            scalar1
        );
    }

    /// <summary>
    /// Sets the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SetTerms(IEnumerable<KeyValuePair<IndexSet, double>> termList)
    {
        foreach (var (basis, scalar) in termList)
            SetTerm(basis, scalar);

        return this;
    }

    /// <summary>
    /// Sets the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SetTerms(IEnumerable<KeyValuePair<XGaSignedBasisBlade, double>> termList)
    {
        foreach (var (basis, scalar) in termList)
            SetTerm(basis, scalar);

        return this;
    }


    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer AddTerm(IndexSet basisBladeId, double scalar1, double scalar2)
    {
        var scalar = scalar1 * scalar2;

        if (scalar.IsZero())
            return this;

        return AddTerm(
            basisBladeId,
            scalar
        );
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer AddTerm(IXGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero)
            return this;

        var scalar = basisBlade.IsPositive
            ? 1d
            : -1d;

        return AddTerm(
            basisBlade.Id,
            scalar
        );
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer AddTerm(IXGaSignedBasisBlade basisBlade, double scalar)
    {
        if (basisBlade.IsZero || scalar.IsZero())
            return this;

        var scalar1 = basisBlade.IsPositive
            ? scalar
            : -scalar;

        return AddTerm(
            basisBlade.Id,
            scalar1
        );
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer AddTerm(IXGaSignedBasisBlade basisBlade, double scalar1, double scalar2)
    {
        var scalar = scalar1 * scalar2;

        if (basisBlade.IsZero || scalar.IsZero())
            return this;

        return AddTerm(
            basisBlade.Id,
            basisBlade.IsPositive ? scalar : -scalar
        );
    }

    /// <summary>
    /// Adds the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer AddTerms(IEnumerable<KeyValuePair<XGaSignedBasisBlade, double>> termList)
    {
        foreach (var (basis, scalar) in termList)
            AddTerm(basis, scalar);

        return this;
    }

    
    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SubtractTerm(IndexSet basisBladeId, double scalar1, double scalar2)
    {
        var scalar = scalar1 * scalar2;

        if (scalar.IsZero())
            return this;

        return SubtractTerm(
            basisBladeId,
            scalar
        );
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SubtractTerm(XGaSignedBasisBlade basisBlade)
    {
        if (basisBlade.IsZero)
            return this;

        var scalar = basisBlade.IsPositive
            ? 1d
            : -1d;

        return SubtractTerm(
            basisBlade.Id,
            scalar
        );
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SubtractTerm(XGaSignedBasisBlade basisBlade, double scalar)
    {
        if (basisBlade.IsZero || scalar.IsZero())
            return this;

        var scalar1 = basisBlade.IsPositive
            ? scalar
            : -scalar;

        return SubtractTerm(
            basisBlade.Id,
            scalar1
        );
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar1">The first scalar.</param>
    /// <param name="scalar2">The second scalar.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SubtractTerm(XGaSignedBasisBlade basisBlade, double scalar1, double scalar2)
    {
        var scalar = scalar1 * scalar2;

        if (basisBlade.IsZero || scalar.IsZero())
            return this;

        if (basisBlade.IsNegative)
            scalar = -scalar;

        return SubtractTerm(
            basisBlade.Id,
            scalar
        );
    }

    /// <summary>
    /// Subtracts the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer SubtractTerms(IEnumerable<KeyValuePair<XGaSignedBasisBlade, double>> termList)
    {
        foreach (var (basis, scalar) in termList)
            SubtractTerm(basis, scalar);

        return this;
    }


    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64KVectorComposer MapScalars(Func<double, double> mappingFunction)
    {
        if (IsZero) return this;

        if (IsScalar)
            return SetScalarTerm(
                mappingFunction(GetScalarTermValue())
            );

        var idScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (id, scalar) in _idScalarDictionary)
        {
            var scalar1 = mappingFunction(scalar);

            if (!scalar1.IsValid())
                throw new InvalidOperationException();

            if (!scalar1.IsZero())
                idScalarDictionary.Add(id, scalar1);
        }

        _idScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64KVectorComposer MapScalars(Func<IndexSet, double, double> mappingFunction)
    {
        if (IsZero) return this;
        
        if (IsScalar)
            return SetScalarTerm(
                mappingFunction(IndexSet.EmptySet, GetScalarTermValue())
            );

        var idScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (id, scalar) in _idScalarDictionary)
        {
            var scalar1 = mappingFunction(id, scalar);

            if (!scalar1.IsValid())
                throw new InvalidOperationException();

            if (!scalar1.IsZero())
                idScalarDictionary.Add(id, scalar1);
        }

        _idScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the basis blades.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64KVectorComposer MapBasisBlades(Func<IndexSet, IndexSet> mappingFunction)
    {
        if (IsZero) return this;

        if (IsScalar)
        {
            if (!mappingFunction(IndexSet.EmptySet).IsEmptySet)
                throw new InvalidOperationException();

            return this;
        }

        var idScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (id, scalar) in IdScalarPairs)
        {
            var id1 = mappingFunction(id);

            if (idScalarDictionary.TryGetValue(id1, out var scalar2))
            {
                var scalar1 = scalar2 + scalar;

                if (!scalar1.IsValid())
                    throw new InvalidOperationException();

                if (scalar1.IsZero())
                    idScalarDictionary.Remove(id1);
                else
                    idScalarDictionary[id1] = scalar1;
            }
            else
            {
                idScalarDictionary.Add(id1, scalar);
            }
        }

        if (idScalarDictionary.Keys.Any(id => id.Count != Grade))
            throw new InvalidOperationException();
        
        _idScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the basis blades.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64KVectorComposer MapBasisBlades(Func<IndexSet, double, IndexSet> mappingFunction)
    {
        if (IsZero) return this;
        
        if (IsScalar)
        {
            if (!mappingFunction(IndexSet.EmptySet, _scalarComposer.ScalarValue).IsEmptySet)
                throw new InvalidOperationException();

            return this;
        }

        var idScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (id, scalar) in _idScalarDictionary)
        {
            var id1 = mappingFunction(id, scalar);

            if (idScalarDictionary.TryGetValue(id1, out var scalar2))
            {
                var scalar1 = scalar2 + scalar;

                if (!scalar1.IsValid())
                    throw new InvalidOperationException();

                if (scalar1.IsZero())
                    idScalarDictionary.Remove(id1);
                else
                    idScalarDictionary[id1] = scalar1;
            }
            else
            {
                idScalarDictionary.Add(id1, scalar);
            }
        }
        
        if (idScalarDictionary.Keys.Any(id => id.Count != Grade))
            throw new InvalidOperationException();

        _idScalarDictionary = idScalarDictionary;

        return this;
    }

    /// <summary>
    /// Maps the terms.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64KVectorComposer MapTerms(Func<IndexSet, double, KeyValuePair<IndexSet, double>> mappingFunction)
    {
        if (IsZero) return this;
        
        if (IsScalar)
        {
            var (id, scalar) = 
                mappingFunction(
                    IndexSet.EmptySet, 
                    _scalarComposer.ScalarValue
                );

            if (!id.IsEmptySet)
                throw new InvalidOperationException();

            return SetScalarTerm(scalar);
        }

        var idScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (id, scalar) in _idScalarDictionary)
        {
            var term1 = mappingFunction(id, scalar);

            if (term1.Value.IsZero())
                continue;

            if (idScalarDictionary.TryGetValue(term1.Key, out var scalar2))
            {
                var scalar1 = scalar2 + term1.Value;

                if (!scalar1.IsValid())
                    throw new InvalidOperationException();

                if (scalar1.IsZero())
                    idScalarDictionary.Remove(term1.Key);
                else
                    idScalarDictionary[term1.Key] = scalar1;
            }
            else
            {
                idScalarDictionary.Add(term1.Key, term1.Value);
            }
        }
        
        if (idScalarDictionary.Keys.Any(id => id.Count != Grade))
            throw new InvalidOperationException();

        _idScalarDictionary = idScalarDictionary;

        return this;
    }


    /// <summary>
    /// Computes the negative of this element.
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer Negative()
    {
        if (IsZero) return this;

        if (IsScalar)
            return SetScalarTerm(
                -GetScalarTermValue()
            );

        _idScalarDictionary = _idScalarDictionary.ToDictionary(
            p => p.Key,
            p => -p.Value
        );

        return this;
    }

    /// <summary>
    /// Multiplies this element by a scalar.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer Times(double scalarFactor)
    {
        return MapScalars(s => s * scalarFactor);
    }

    /// <summary>
    /// Divides this element by a scalar.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer Divide(double scalarFactor)
    {
        var s1 = 1d / scalarFactor;

        return MapScalars(s => s * s1);
    }

    /// <summary>
    /// Computes the reverse of this element (the order of the basis vectors in every basis blade is reversed: grade k is multiplied by (-1)^(k(k-1)/2)).
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer Reverse()
    {
        return Grade.ReverseIsNegativeOfGrade() ? Negative() : this;
    }

    /// <summary>
    /// Computes the grade involution of this element (grade k is multiplied by (-1)^k).
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer GradeInvolution()
    {
        return Grade.GradeInvolutionIsNegativeOfGrade() ? Negative() : this;
    }

    /// <summary>
    /// Computes the Clifford conjugate of this element, the composition of the reverse and the grade involution.
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer CliffordConjugate()
    {
        return Grade.CliffordConjugateIsNegativeOfGrade() ? Negative() : this;
    }

    /// <summary>
    /// Computes the conjugate.
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVectorComposer Conjugate()
    {
        return MapScalars((id, scalar) =>
            Metric.HermitianConjugateSign(id) * scalar
        );
    }

    /// <summary>
    /// Computes the Euclidean squared norm of this element (sum of squared coefficients).
    /// </summary>
    /// <returns>The resulting scalar.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar ENormSquared()
    {
        if (IsScalar)
            return _scalarComposer.ScalarValue.Square();

        var scalarList =
            _idScalarDictionary
                .Values
                .Select(s => s * s);

        return scalarList.Sum();
    }

    /// <summary>
    /// Computes the Euclidean norm of this element (square root of the sum of squared coefficients).
    /// </summary>
    /// <returns>The resulting scalar.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar ENorm()
    {
        return ENormSquared().Sqrt();
    }

    /// <summary>
    /// Computes the metric squared norm A ∗ Ã of this element (may be negative or zero in non-Euclidean metrics).
    /// </summary>
    /// <returns>The resulting scalar.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar NormSquared()
    {
        var scalarList =
            IdScalarPairs
                .Select(p =>
                    Metric.Signature(p.Key) * p.Value * p.Value
                );

        return scalarList.Sum();
    }

    /// <summary>
    /// Computes the metric norm sqrt(|A Ã|) of this element.
    /// </summary>
    /// <returns>The resulting scalar.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Float64Scalar Norm()
    {
        return NormSquared().SqrtOfAbs();
    }


    /// <summary>
    /// Gets the scalar part of this element.
    /// </summary>
    /// <returns>The scalar part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Scalar GetScalarPart()
    {
        return _scalarComposer.GetXGaFloat64Scalar(Processor);
    }

    /// <summary>
    /// Gets the vector part of this element.
    /// </summary>
    /// <returns>The vector part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector GetVectorPart()
    {
        if (Grade != 1 || IsZero)
            return Processor.VectorZero;

        var idScalarDictionary =
            _idScalarDictionary
                .ToDictionary(
                    p => p.Key,
                    p => p.Value
                );

        return Processor.Vector(idScalarDictionary);
    }

    /// <summary>
    /// Gets the bivector part of this element.
    /// </summary>
    /// <returns>The bivector part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector GetBivectorPart()
    {
        if (Grade != 2 || IsZero)
            return Processor.BivectorZero;

        var idScalarDictionary =
            _idScalarDictionary
                .ToDictionary(
                    p => p.Key,
                    p => p.Value
                );

        return Processor.Bivector(idScalarDictionary);
    }

    /// <summary>
    /// Gets the higher k-vector part of this element.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The higher k-vector part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64HigherKVector GetHigherKVectorPart(int grade)
    {
        if (Grade != grade || IsZero)
            return Processor.HigherKVectorZero(grade);

        var idScalarDictionary =
            _idScalarDictionary
                .ToDictionary(
                    p => p.Key,
                    p => p.Value
                );

        return Processor.HigherKVector(grade, idScalarDictionary);
    }
        
    /// <summary>
    /// Gets the k-vector part of this element.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The k-vector part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetKVectorPart(int grade)
    {
        return grade switch
        {
            < 0 => throw new InvalidOperationException(),
            0 => GetScalarPart(),
            1 => GetVectorPart(),
            2 => GetBivectorPart(),
            _ => GetHigherKVectorPart(grade)
        };
    }

    
    /// <summary>
    /// Gets the scalar.
    /// </summary>
    /// <returns>The scalar.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Scalar GetScalar()
    {
        if (!IsScalar)
            throw new InvalidOperationException();
        
        var mv = 
            _scalarComposer.GetXGaFloat64Scalar(Processor);

        _scalarComposer.Clear();

        return mv;
    }

    /// <summary>
    /// Gets the vector.
    /// </summary>
    /// <returns>The vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector GetVector()
    {
        Debug.Assert(
            IsZero ||
            _idScalarDictionary.Keys.All(id => id.Count == 1)
        );
        
        if (Grade != 1)
            throw new InvalidOperationException();
        
        if (_idScalarDictionary.Count == 0)
            return Processor.VectorZero;

        var mv = 
            Processor.Vector(_idScalarDictionary);
        
        _idScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        return mv;
    }

    /// <summary>
    /// Gets the bivector.
    /// </summary>
    /// <returns>The bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector GetBivector()
    {
        Debug.Assert(
            IsZero ||
            _idScalarDictionary.Keys.All(id => id.Count == 2)
        );

        if (Grade != 2)
            throw new InvalidOperationException();
        
        if (_idScalarDictionary.Count == 0)
            return Processor.BivectorZero;

        var mv = 
            Processor.Bivector(_idScalarDictionary);
        
        _idScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        return mv;
    }
        
    /// <summary>
    /// Gets the higher k-vector.
    /// </summary>
    /// <returns>The higher k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64HigherKVector GetHigherKVector()
    {
        Debug.Assert(
            IsZero ||
            _idScalarDictionary.Keys.All(id => id.Count == Grade)
        );

        if (Grade < 3)
            throw new InvalidOperationException();

        if (_idScalarDictionary.Count == 0)
            return Processor.HigherKVectorZero(Grade);

        var mv = 
            Processor.HigherKVector(Grade, _idScalarDictionary);

        _idScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        return mv;
    }

    /// <summary>
    /// Gets the k-vector.
    /// </summary>
    /// <returns>The k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetKVector()
    {
        if (IsZero)
            return Processor.ScalarZero; 

        return Grade switch
        {
            < 0 => throw new InvalidOperationException(),
            0 => GetScalar(),
            1 => GetVector(),
            2 => GetBivector(),
            _ => GetHigherKVector()
        };
    }

    /// <summary>
    /// Gets the graded multivector.
    /// </summary>
    /// <returns>The graded multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivector GetGradedMultivector()
    {
        if (IsZero)
            return Processor.GradedMultivectorZero;

        var gradeKVectorDictionary = new Dictionary<int, XGaFloat64KVector>();

        var kVector = GetKVector();
        gradeKVectorDictionary.Add(kVector.Grade, kVector);

        return Processor.GradedMultivector(gradeKVectorDictionary);
    }

    /// <summary>
    /// Gets the uniform multivector.
    /// </summary>
    /// <returns>The uniform multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64UniformMultivector GetUniformMultivector()
    {
        if (IsZero)
            return Processor.UniformMultivectorZero;

        if (IsScalar)
        {
            var mv = 
                _scalarComposer.GetXGaFloat64UniformMultivector(Processor);

            _scalarComposer.Clear();

            return mv;
        }
        else
        {
            var mv = 
                Processor.UniformMultivector(_idScalarDictionary);

            _idScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

            return mv;
        }
    }

    /// <summary>
    /// Gets the multivector.
    /// </summary>
    /// <returns>The multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Multivector GetMultivector()
    {
        return IsZero 
            ? Processor.ScalarZero 
            : GetKVector();
    }
}
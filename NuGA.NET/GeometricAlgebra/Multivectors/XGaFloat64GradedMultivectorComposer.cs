using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Extensions;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

/// <summary>
/// A mutable builder of a graded multivector with <c>double</c> coefficients: one k-vector composer per grade.
/// Terms are accumulated and summed; <c>GetMultivector</c> produces the result
/// (the most specific k-vector type when only one grade is present).
/// </summary>
public sealed partial class XGaFloat64GradedMultivectorComposer :
    XGaFloat64MultivectorComposer
{
    private readonly Float64ScalarComposer _scalarComposer;

    private Dictionary<int, Dictionary<IndexSet, double>> _gradeKVectorDictionary
        = new Dictionary<int, Dictionary<IndexSet, double>>();


    /// <inheritdoc />
    public override IEnumerable<int> KVectorGrades
        => _gradeKVectorDictionary.Keys;

    /// <inheritdoc />
    public override IEnumerable<IndexSet> Ids 
        => _gradeKVectorDictionary.SelectMany(d => d.Value.Keys);

    /// <inheritdoc />
    public override IEnumerable<double> Scalars 
        => _gradeKVectorDictionary.SelectMany(d => d.Value.Values);

    /// <inheritdoc />
    public override IEnumerable<KeyValuePair<IndexSet, double>> IdScalarPairs
        => _gradeKVectorDictionary.SelectMany(p => p.Value);
    
    /// <inheritdoc />
    public override bool IsZero
        => _gradeKVectorDictionary.Count == 0;


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64GradedMultivectorComposer</c> type.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64GradedMultivectorComposer(XGaFloat64Processor processor)
        : base(processor)
    {
        _scalarComposer = Float64ScalarComposer.Create();
    }
    

    /// <inheritdoc />
    public override bool IsValid()
    {
        if (_gradeKVectorDictionary.Count == 0) 
            return true;

        foreach (var (grade, idScalarDict) in _gradeKVectorDictionary)
        {
            if (grade < 0 || 
                idScalarDict.Any(p => 
                    p.Key.Count != grade ||
                    !p.Value.IsValid() ||
                    p.Value.IsZero()
                )) return false;
        }

        return true;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64MultivectorComposer RemoveTerm(IndexSet id)
    {
        var grade = id.Count;

        if (!_gradeKVectorDictionary.TryGetValue(grade, out var idScalarDict))
            return this;

        idScalarDict.Remove(id);

        return this;
    }

    /// <summary>
    /// Clears the given operand.
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer Clear()
    {
        _scalarComposer.Clear();
        _gradeKVectorDictionary = new Dictionary<int, Dictionary<IndexSet, double>>();

        return this;
    }

    /// <summary>
    /// Clears the scalar.
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer ClearScalar()
    {
        _gradeKVectorDictionary.Remove(0);

        return this;
    }
    
    /// <summary>
    /// Clears the vector.
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer ClearVector()
    {
        _gradeKVectorDictionary.Remove(1);

        return this;
    }
    
    /// <summary>
    /// Clears the bivector.
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer ClearBivector()
    {
        _gradeKVectorDictionary.Remove(2);

        return this;
    }
    
    /// <summary>
    /// Clears the k-vector.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer ClearKVector(int grade)
    {
        _gradeKVectorDictionary.Remove(grade);

        return this;
    }

    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double GetScalarTermScalarValue()
    {
        return _gradeKVectorDictionary.TryGetValue(0, out var idScalarDict) 
            ? idScalarDict.GetValueOrDefault(IndexSet.EmptySet, 0d) 
            : 0d;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double GetTermScalarValue(IndexSet id)
    {
        return _gradeKVectorDictionary.TryGetValue(id.Count, out var idScalarDict) 
            ? idScalarDict.GetValueOrDefault(id, 0d) 
            : 0d;
    }

    
    /// <inheritdoc />
    public override XGaFloat64GradedMultivectorComposer SetScalarTerm(double scalarValue)
    {
        if (!scalarValue.IsValid())
            throw new InvalidOperationException();

        if (scalarValue.IsZero())
        {
            _gradeKVectorDictionary.Remove(0);

            return this;
        }

        if (_gradeKVectorDictionary.TryGetValue(0, out var idScalarDict))
        {
            idScalarDict[IndexSet.EmptySet] = scalarValue;

            return this;
        }

        idScalarDict = IndexSetUtils.CreateIndexSetDictionary<double>();
        idScalarDict.Add(IndexSet.EmptySet, scalarValue);

        _gradeKVectorDictionary.Add(0, idScalarDict);

        return this;
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64GradedMultivectorComposer SetVectorTerm(int index, double scalar)
    {
        var id = index.ToUnitIndexSet();

        return SetTerm(id, scalar);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64GradedMultivectorComposer SetBivectorTerm(int index1, int index2, double scalar)
    {
        return index1.TryGetBasisBivectorIdSign(index2, out var id, out var sign) 
            ? SetTerm(id, scalar * sign)
            : this;
    }
    
    /// <summary>
    /// Sets the bivector term.
    /// </summary>
    /// <param name="indexPair">The index pair.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer SetBivectorTerm(IPair<int> indexPair, double scalar)
    {
        SetTerm(
            IndexSet.Pair(indexPair.Item1, indexPair.Item2),
            scalar
        );

        return this;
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
    public XGaFloat64GradedMultivectorComposer SetTrivectorTerm(int index1, int index2, int index3, double scalar)
    {
        SetTerm(
            IndexSet.Triplet(index1, index2, index3),
            scalar
        );

        return this;
    }

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public XGaFloat64GradedMultivectorComposer SetTerm(ulong id, double scalarValue)
    //{
    //    return SetTerm(id.ToUInt64IndexSet(), scalarValue);
    //}

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64GradedMultivectorComposer SetTerm(int[] indexList, double scalar)
    {
        return indexList.TryGetBasisBladeIdSign(out var id, out var sign) 
            ? SetTerm(id, scalar * sign) 
            : this;
    }

    /// <inheritdoc />
    public override XGaFloat64GradedMultivectorComposer SetTerm(IndexSet id, double scalarValue)
    {
        if (id.IsEmptySet) 
            return SetScalarTerm(scalarValue);

        if (!scalarValue.IsValid())
            throw new InvalidOperationException();

        var grade = id.Count;

        if (scalarValue.IsZero())
        {
            if (!_gradeKVectorDictionary.TryGetValue(grade, out var idScalarDict)) 
                return this;
            
            idScalarDict.Remove(id);

            if (idScalarDict.Count == 0)
                _gradeKVectorDictionary.Remove(grade);

            return this;
        }
        
        {
            if (!_gradeKVectorDictionary.TryGetValue(grade, out var idScalarDict))
            {
                idScalarDict = IndexSetUtils.CreateIndexSetDictionary<double>();

                _gradeKVectorDictionary.Add(grade, idScalarDict);
            }

            Debug.Assert(idScalarDict is not null);

            if (idScalarDict.ContainsKey(id))
                idScalarDict[id] = scalarValue;
            else
                idScalarDict.Add(id, scalarValue);

            return this;
        }
    }
    
    /// <summary>
    /// Sets the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64GradedMultivectorComposer SetTerms(IEnumerable<KeyValuePair<IndexSet, double>> termList)
    {
        var gradeKVectorGroups = 
            termList.Where(
                t => !t.Value.IsZero()
            ).GroupBy(t => t.Key.Count);

        foreach (var group in gradeKVectorGroups)
            SetKVectorTerms(group.Key, group);

        return this;
    }
    
    /// <summary>
    /// Sets the k-vector terms.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="idScalarPairs">The (basis blade id, scalar) terms.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64GradedMultivectorComposer SetKVectorTerms(int grade, IEnumerable<KeyValuePair<IndexSet, double>> idScalarPairs)
    {
        var idScalarDict = 
            IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (id, scalar) in idScalarPairs)
        {
            if (id.Count != grade || !scalar.IsValid())
                throw new InvalidOperationException();

            if (!scalar.IsZero())
                idScalarDict.Add(id, scalar);
        }

        if (idScalarDict.Count == 0)
            _gradeKVectorDictionary.Remove(grade);
        else if (_gradeKVectorDictionary.ContainsKey(grade))
            _gradeKVectorDictionary[grade] = idScalarDict;
        else
            _gradeKVectorDictionary.Add(grade, idScalarDict);

        return this;
    }

    /// <summary>
    /// Sets the k-vector.
    /// </summary>
    /// <param name="kv">The k-vector operand.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64GradedMultivectorComposer SetKVector(XGaFloat64KVector kv)
    {
        var grade = kv.Grade;

        if (kv.IsZero)
        {
            _gradeKVectorDictionary.Remove(grade);

            return this;
        }
        
        var idScalarDict = 
            kv.ToDictionary(
                p => p.Key, 
                p => p.Value
            );

        if (_gradeKVectorDictionary.ContainsKey(grade))
            _gradeKVectorDictionary[grade] = idScalarDict;
        else
            _gradeKVectorDictionary.Add(grade, idScalarDict);

        return this;
    }
    
    /// <summary>
    /// Sets the k-vector negative.
    /// </summary>
    /// <param name="kv">The k-vector operand.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64GradedMultivectorComposer SetKVectorNegative(XGaFloat64KVector kv)
    {
        var grade = kv.Grade;

        if (kv.IsZero)
        {
            _gradeKVectorDictionary.Remove(grade);

            return this;
        }

        var idScalarDict = 
            kv.ToDictionary(
                p => p.Key, 
                p => -p.Value
            );

        if (_gradeKVectorDictionary.ContainsKey(grade))
            _gradeKVectorDictionary[grade] = idScalarDict;
        else
            _gradeKVectorDictionary.Add(grade, idScalarDict);

        return this;
    }
    
    /// <summary>
    /// Sets the k-vector scaled.
    /// </summary>
    /// <param name="kv">The k-vector operand.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64GradedMultivectorComposer SetKVectorScaled(XGaFloat64KVector kv, double scalingFactor)
    {
        if (!scalingFactor.IsValid())
            throw new InvalidOperationException();

        var grade = kv.Grade;

        if (kv.IsZero || scalingFactor.IsZero())
        {
            _gradeKVectorDictionary.Remove(grade);

            return this;
        }

        var idScalarDict = 
            kv.ToDictionary(
                p => p.Key, 
                p => p.Value * scalingFactor
            );

        if (_gradeKVectorDictionary.ContainsKey(grade))
            _gradeKVectorDictionary[grade] = idScalarDict;
        else
            _gradeKVectorDictionary.Add(grade, idScalarDict);

        return this;
    }

    /// <summary>
    /// Sets the k-vectors.
    /// </summary>
    /// <param name="kvList">The k-vector list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer SetKVectors(IEnumerable<XGaFloat64KVector> kvList)
    {
        foreach (var kv in kvList)
            SetKVector(kv);

        return this;
    }
    
    /// <summary>
    /// Sets the k-vectors negative.
    /// </summary>
    /// <param name="kvList">The k-vector list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer SetKVectorsNegative(IEnumerable<XGaFloat64KVector> kvList)
    {
        foreach (var kv in kvList)
            SetKVectorNegative(kv);

        return this;
    }

    /// <summary>
    /// Sets the multivector.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer SetMultivector(XGaFloat64Multivector mv)
    {
        foreach (var kv in mv.GetKVectorParts())
            SetKVector(kv);

        return this;
    }

    /// <summary>
    /// Sets the multivector negative.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer SetMultivectorNegative(XGaFloat64Multivector mv)
    {
        foreach (var kv in mv.GetKVectorParts())
            SetKVectorNegative(kv);

        return this;
    }
    
    /// <summary>
    /// Sets the multivector scaled.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer SetMultivectorScaled(XGaFloat64Multivector mv, double scalingFactor)
    {
        foreach (var kv in mv.GetKVectorParts())
            SetKVectorScaled(kv, scalingFactor);

        return this;
    }


    /// <summary>
    /// Sets the k-vector negative.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer SetKVectorNegative(int grade)
    {
        if (!_gradeKVectorDictionary.TryGetValue(grade, out var idScalarDict))
            return this;
        
        var idScalarDict1 = 
            IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (id, scalar) in idScalarDict)
            idScalarDict1.Add(id, -scalar);

        _gradeKVectorDictionary[grade] = idScalarDict1;

        return this;
    }
    
    /// <summary>
    /// Sets the k-vectors negative.
    /// </summary>
    /// <param name="gradeList">The grade list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer SetKVectorsNegative(params int[] gradeList)
    {
        foreach (var grade in gradeList)
            SetKVectorNegative(grade);

        return this;
    }
    
    /// <summary>
    /// Sets the k-vectors negative.
    /// </summary>
    /// <param name="gradeFilter">The grade filter.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer SetKVectorsNegative(Func<int, bool> gradeFilter)
    {
        var gradeList = 
            _gradeKVectorDictionary.Keys.Where(gradeFilter).ToArray();

        foreach (var grade in gradeList)
            SetKVectorNegative(grade);

        return this;
    }
    

    /// <summary>
    /// Scales the k-vector.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer ScaleKVector(int grade, double scalingFactor)
    {
        if (!scalingFactor.IsValid())
            throw new InvalidOperationException();

        if (scalingFactor.IsZero())
            return ClearKVector(grade);

        if (!_gradeKVectorDictionary.TryGetValue(grade, out var idScalarDict))
            return this;
        
        var idScalarDict1 = 
            IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (id, scalar) in idScalarDict)
            idScalarDict1.Add(id, scalar * scalingFactor);

        _gradeKVectorDictionary[grade] = idScalarDict1;

        return this;
    }


    /// <inheritdoc />
    public override XGaFloat64GradedMultivectorComposer AddScalarTerm(double scalarValue)
    {
        if (scalarValue.IsZero())
            return this;

        if (!_gradeKVectorDictionary.TryGetValue(0, out var idScalarDict))
        {
            idScalarDict = IndexSetUtils.CreateIndexSetDictionary<double>();
            idScalarDict.Add(IndexSet.EmptySet, scalarValue);

            _gradeKVectorDictionary.Add(0, idScalarDict);

            return this;
        }

        var scalarNew = idScalarDict[IndexSet.EmptySet] + scalarValue;

        if (scalarNew.IsZero())
            _gradeKVectorDictionary.Remove(0);
        else
            idScalarDict[IndexSet.EmptySet] = scalarNew;

        return this;
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64GradedMultivectorComposer AddTerm(int[] indexList, double scalarValue)
    {
        return indexList.TryGetBasisBladeIdSign(out var id, out var sign) 
            ? AddTerm(id, scalarValue * sign) 
            : this;
    }

    /// <inheritdoc />
    public override XGaFloat64GradedMultivectorComposer AddTerm(IndexSet id, double scalarValue)
    {
        if (scalarValue.IsZero())
            return this;

        var grade = id.Count;

        if (!_gradeKVectorDictionary.TryGetValue(grade, out var idScalarDict))
        {
            idScalarDict = IndexSetUtils.CreateIndexSetDictionary<double>();
            idScalarDict.Add(id, scalarValue);

            _gradeKVectorDictionary.Add(grade, idScalarDict);

            return this;
        }
        
        if (!idScalarDict.TryGetValue(id, out var scalarOld))
        {
            if (idScalarDict.ContainsKey(id))
                idScalarDict[id] = scalarValue;
            else
                idScalarDict.Add(id, scalarValue);

            return this;
        }

        var scalarNew = scalarOld + scalarValue;

        if (scalarNew.IsZero())
        {
            idScalarDict.Remove(id);

            if (idScalarDict.Count == 0)
                _gradeKVectorDictionary.Remove(grade);
        }
        else
        {
            if (idScalarDict.ContainsKey(id))
                idScalarDict[id] = scalarNew;
            else
                idScalarDict.Add(id, scalarNew);
        }

        return this;
    }
    
    /// <summary>
    /// Adds the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer AddTerms(IEnumerable<KeyValuePair<IndexSet, double>> termList)
    {
        var gradeKVectorGroups = 
            termList
                .Where(
                    t => !t.Value.IsZero()
                ).GroupBy(t => t.Key.Count);

        foreach (var group in gradeKVectorGroups)
            AddKVectorTerms(group.Key, group);

        return this;
    }
    
    /// <summary>
    /// Adds the k-vector terms.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="idScalarPairs">The (basis blade id, scalar) terms.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64GradedMultivectorComposer AddKVectorTerms(int grade, IEnumerable<KeyValuePair<IndexSet, double>> idScalarPairs)
    {
        var idScalarDict = 
            IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (id, scalar) in idScalarPairs)
        {
            if (id.Count != grade || !scalar.IsValid())
                throw new InvalidOperationException();

            if (!scalar.IsZero())
                idScalarDict.Add(id, scalar);
        }

        if (!_gradeKVectorDictionary.TryGetValue(grade, out var idScalarDictOld))
        {
            if (idScalarDict.Count == 0)
                _gradeKVectorDictionary.Remove(grade);
            else
                _gradeKVectorDictionary.Add(grade, idScalarDict);

            return this;
        }

        foreach (var (id, scalarOld) in idScalarDictOld)
        {
            if (idScalarDict.TryGetValue(id, out var scalarNew))
            {
                var scalar = scalarOld + scalarNew;

                if (scalar.IsZero())
                    idScalarDict.Remove(id);
                else
                    idScalarDict[id] = scalar;
            }
            else
            {
                idScalarDict.Add(id, scalarOld);
            }
        }
        
        if (idScalarDict.Count == 0)
            _gradeKVectorDictionary.Remove(grade);
        else
            _gradeKVectorDictionary[grade] = idScalarDict;
        
        return this;
    }

    /// <summary>
    /// Adds the k-vector.
    /// </summary>
    /// <param name="kv">The k-vector operand.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64GradedMultivectorComposer AddKVector(XGaFloat64KVector kv)
    {
        if (kv.IsZero) return this;

        var grade = kv.Grade;

        var idScalarDict = 
            IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (id, scalar) in kv)
            idScalarDict.Add(id, scalar);

        if (!_gradeKVectorDictionary.TryGetValue(grade, out var idScalarDictOld))
        {
            _gradeKVectorDictionary.Add(grade, idScalarDict);

            return this;
        }

        foreach (var (id, scalarOld) in idScalarDictOld)
        {
            if (idScalarDict.TryGetValue(id, out var scalarNew))
            {
                var scalar = scalarOld + scalarNew;

                if (scalar.IsZero())
                    idScalarDict.Remove(id);
                else
                    idScalarDict[id] = scalar;
            }
            else
            {
                idScalarDict.Add(id, scalarOld);
            }
        }
        
        if (idScalarDict.Count == 0)
            _gradeKVectorDictionary.Remove(grade);
        else
            _gradeKVectorDictionary[grade] = idScalarDict;

        return this;
    }
    
    /// <summary>
    /// Adds the k-vector scaled.
    /// </summary>
    /// <param name="kv">The k-vector operand.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64GradedMultivectorComposer AddKVectorScaled(XGaFloat64KVector kv, double scalingFactor)
    {
        if (!scalingFactor.IsValid())
            throw new InvalidOperationException();

        if (kv.IsZero || scalingFactor.IsZero()) return this;

        var grade = kv.Grade;

        var idScalarDict = 
            IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (id, scalar) in kv)
            idScalarDict.Add(id, scalar * scalingFactor);

        if (!_gradeKVectorDictionary.TryGetValue(grade, out var idScalarDictOld))
        {
            _gradeKVectorDictionary.Add(grade, idScalarDict);

            return this;
        }

        foreach (var (id, scalarOld) in idScalarDictOld)
        {
            if (idScalarDict.TryGetValue(id, out var scalarNew))
            {
                var scalar = scalarOld + scalarNew;

                if (scalar.IsZero())
                    idScalarDict.Remove(id);
                else
                    idScalarDict[id] = scalar;
            }
            else
            {
                idScalarDict.Add(id, scalarOld);
            }
        }
        
        if (idScalarDict.Count == 0)
            _gradeKVectorDictionary.Remove(grade);
        else
            _gradeKVectorDictionary[grade] = idScalarDict;

        return this;
    }
    
    /// <summary>
    /// Adds the k-vectors.
    /// </summary>
    /// <param name="kvList">The k-vector list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer AddKVectors(IEnumerable<XGaFloat64KVector> kvList)
    {
        foreach (var kv in kvList)
            AddKVector(kv);

        return this;
    }

    /// <summary>
    /// Adds the multivector.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer AddMultivector(XGaFloat64Multivector mv)
    {
        foreach (var kv in mv.GetKVectorParts())
            AddKVector(kv);

        return this;
    }
    
    /// <summary>
    /// Adds the multivector scaled.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer AddMultivectorScaled(XGaFloat64Multivector mv, double scalingFactor)
    {
        foreach (var kv in mv.GetKVectorParts())
            AddKVectorScaled(kv, scalingFactor);

        return this;
    }


    /// <inheritdoc />
    public override XGaFloat64GradedMultivectorComposer SubtractScalarTerm(double scalarValue)
    {
        if (scalarValue.IsZero())
            return this;

        if (!_gradeKVectorDictionary.TryGetValue(0, out var idScalarDict))
        {
            idScalarDict = IndexSetUtils.CreateIndexSetDictionary<double>();
            idScalarDict.Add(IndexSet.EmptySet, -scalarValue);

            _gradeKVectorDictionary.Add(0, idScalarDict);

            return this;
        }

        var scalarNew = idScalarDict[IndexSet.EmptySet] - scalarValue;

        if (scalarNew.IsZero())
            _gradeKVectorDictionary.Remove(0);
        else
            idScalarDict[IndexSet.EmptySet] = scalarNew;

        return this;
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64GradedMultivectorComposer SubtractVectorTerm(int index, double scalarValue)
    {
        var id = index.ToUnitIndexSet();

        return SubtractTerm(id, scalarValue);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64GradedMultivectorComposer SubtractBivectorTerm(int index1, int index2, double scalarValue)
    {
        return index1.TryGetBasisBivectorIdSign(index2, out var id, out var sign) 
            ? SubtractTerm(id, scalarValue * sign) 
            : this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64GradedMultivectorComposer SubtractTerm(int[] indexList, double scalarValue)
    {
        return indexList.TryGetBasisBladeIdSign(out var id, out var sign) 
            ? SubtractTerm(id, scalarValue * sign) 
            : this;
    }

    /// <inheritdoc />
    public override XGaFloat64GradedMultivectorComposer SubtractTerm(IndexSet id, double scalarValue)
    {
        if (scalarValue.IsZero())
            return this;

        var grade = id.Count;

        if (!_gradeKVectorDictionary.TryGetValue(grade, out var idScalarDict))
        {
            idScalarDict = IndexSetUtils.CreateIndexSetDictionary<double>();
            idScalarDict.Add(id, -scalarValue);

            _gradeKVectorDictionary.Add(grade, idScalarDict);

            return this;
        }
        
        if (!idScalarDict.TryGetValue(id, out var scalarOld))
        {
            if (idScalarDict.ContainsKey(id))
                idScalarDict[id] = -scalarValue;
            else
                idScalarDict.Add(id, -scalarValue);

            return this;
        }

        var scalarNew = scalarOld - scalarValue;

        if (scalarNew.IsZero())
        {
            idScalarDict.Remove(id);

            if (idScalarDict.Count == 0)
                _gradeKVectorDictionary.Remove(grade);
        }
        else
        {
            if (idScalarDict.ContainsKey(id))
                idScalarDict[id] = scalarNew;
            else
                idScalarDict.Add(id, scalarNew);
        }

        return this;
    }
    
    /// <summary>
    /// Subtracts the terms.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer SubtractTerms(IEnumerable<KeyValuePair<IndexSet, double>> termList)
    {
        var gradeKVectorGroups = 
            termList.Where(
                t => !t.Value.IsZero()
            ).GroupBy(t => t.Key.Count);

        foreach (var group in gradeKVectorGroups)
            SubtractKVectorTerms(group.Key, group);

        return this;
    }
    
    /// <summary>
    /// Subtracts the k-vector terms.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="idScalarPairs">The (basis blade id, scalar) terms.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64GradedMultivectorComposer SubtractKVectorTerms(int grade, IEnumerable<KeyValuePair<IndexSet, double>> idScalarPairs)
    {
        var idScalarDict = 
            IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (id, scalar) in idScalarPairs)
        {
            if (id.Count != grade || !scalar.IsValid())
                throw new InvalidOperationException();

            if (!scalar.IsZero())
                idScalarDict.Add(id, -scalar);
        }

        if (!_gradeKVectorDictionary.TryGetValue(grade, out var idScalarDictOld))
        {
            if (idScalarDict.Count == 0)
                _gradeKVectorDictionary.Remove(grade);
            else
                _gradeKVectorDictionary.Add(grade, idScalarDict);

            return this;
        }

        foreach (var (id, scalarOld) in idScalarDictOld)
        {
            if (idScalarDict.TryGetValue(id, out var scalarNew))
            {
                var scalar = scalarOld + scalarNew;

                if (scalar.IsZero())
                    idScalarDict.Remove(id);
                else
                    idScalarDict[id] = scalar;
            }
            else
            {
                idScalarDict.Add(id, scalarOld);
            }
        }
        
        if (idScalarDict.Count == 0)
            _gradeKVectorDictionary.Remove(grade);
        else
            _gradeKVectorDictionary[grade] = idScalarDict;

        return this;
    }

    /// <summary>
    /// Subtracts the k-vector.
    /// </summary>
    /// <param name="kv">The k-vector operand.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64GradedMultivectorComposer SubtractKVector(XGaFloat64KVector kv)
    {
        if (kv.IsZero) return this;

        var grade = kv.Grade;

        var idScalarDict = 
            IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (id, scalar) in kv)
            idScalarDict.Add(id, -scalar);

        if (!_gradeKVectorDictionary.TryGetValue(grade, out var idScalarDictOld))
        {
            _gradeKVectorDictionary.Add(grade, idScalarDict);

            return this;
        }

        foreach (var (id, scalarOld) in idScalarDictOld)
        {
            if (idScalarDict.TryGetValue(id, out var scalarNew))
            {
                var scalar = scalarOld + scalarNew;

                if (scalar.IsZero())
                    idScalarDict.Remove(id);
                else
                    idScalarDict[id] = scalar;
            }
            else
            {
                idScalarDict.Add(id, scalarOld);
            }
        }

        if (idScalarDict.Count == 0)
            _gradeKVectorDictionary.Remove(grade);
        else
            _gradeKVectorDictionary[grade] = idScalarDict;

        return this;
    }
    
    /// <summary>
    /// Subtracts the k-vectors.
    /// </summary>
    /// <param name="kvList">The k-vector list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer SubtractKVectors(IEnumerable<XGaFloat64KVector> kvList)
    {
        foreach (var kv in kvList)
            SubtractKVector(kv);

        return this;
    }

    /// <summary>
    /// Subtracts the multivector.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer SubtractMultivector(XGaFloat64Multivector mv)
    {
        foreach (var kv in mv.GetKVectorParts())
            SubtractKVector(kv);

        return this;
    }
    
    
    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64GradedMultivectorComposer MapScalars(Func<double, double> mappingFunction)
    {
        var gradeKVectorDict = new Dictionary<int, Dictionary<IndexSet, double>>();

        foreach (var (grade, idScalarDictOld) in _gradeKVectorDictionary)
        {
            var idScalarDict = 
                IndexSetUtils.CreateIndexSetDictionary<double>();

            foreach (var (id, scalarOld) in idScalarDictOld)
            {
                var scalar = mappingFunction(scalarOld);
                
                if (!scalar.IsValid())
                    throw new InvalidOperationException();

                if (!scalar.IsZero())
                    idScalarDict.Add(id, scalar);
            }

            if (idScalarDict.Count > 0)
                gradeKVectorDict.Add(grade, idScalarDict);
        }

        _gradeKVectorDictionary = gradeKVectorDict;

        return this;
    }
    
    /// <summary>
    /// Maps the scalars.
    /// </summary>
    /// <param name="mappingFunction">The mapping function.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public XGaFloat64GradedMultivectorComposer MapScalars(Func<IndexSet, double, double> mappingFunction)
    {
        var gradeKVectorDict = new Dictionary<int, Dictionary<IndexSet, double>>();

        foreach (var (grade, idScalarDictOld) in _gradeKVectorDictionary)
        {
            var idScalarDict = 
                IndexSetUtils.CreateIndexSetDictionary<double>();

            foreach (var (id, scalarOld) in idScalarDictOld)
            {
                var scalar = mappingFunction(id, scalarOld);
                
                if (!scalar.IsValid())
                    throw new InvalidOperationException();

                if (!scalar.IsZero())
                    idScalarDict.Add(id, scalar);
            }

            if (idScalarDict.Count > 0)
                gradeKVectorDict.Add(grade, idScalarDict);
        }

        _gradeKVectorDictionary = gradeKVectorDict;

        return this;
    }

    /// <summary>
    /// Computes the negative of this element.
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer Negative()
    {
        return MapScalars(s => -s);
    }

    /// <summary>
    /// Multiplies this element by a scalar.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer Times(double scalarFactor)
    {
        return MapScalars(s => s * scalarFactor);
    }

    /// <summary>
    /// Divides this element by a scalar.
    /// </summary>
    /// <param name="scalarFactor">The scalar factor.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer Divide(double scalarFactor)
    {
        var s1 = 1d / scalarFactor;

        return MapScalars(s => s * s1);
    }

    /// <summary>
    /// Computes the reverse of this element (the order of the basis vectors in every basis blade is reversed: grade k is multiplied by (-1)^(k(k-1)/2)).
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer Reverse()
    {
        return SetKVectorsNegative(
            grade => grade.ReverseIsNegativeOfGrade()
        );
    }

    /// <summary>
    /// Computes the grade involution of this element (grade k is multiplied by (-1)^k).
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer GradeInvolution()
    {
        return SetKVectorsNegative(
            grade => grade.GradeInvolutionIsNegativeOfGrade()
        );
    }

    /// <summary>
    /// Computes the Clifford conjugate of this element, the composition of the reverse and the grade involution.
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer CliffordConjugate()
    {
        return SetKVectorsNegative(
            grade => grade.CliffordConjugateIsNegativeOfGrade()
        );
    }

    /// <summary>
    /// Computes the conjugate.
    /// </summary>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivectorComposer Conjugate()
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
        var scalarList =
            _gradeKVectorDictionary
                .Values
                .SelectMany(p => p.Values)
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
            _gradeKVectorDictionary.Values
                .SelectMany(p => p)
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
        return _gradeKVectorDictionary.TryGetValue(0, out var idScalarDict)
            ? Processor.Scalar(idScalarDict[IndexSet.EmptySet])
            : Processor.ScalarZero;
    }

    /// <summary>
    /// Gets the vector part of this element.
    /// </summary>
    /// <returns>The vector part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector GetVectorPart()
    {
        return _gradeKVectorDictionary.TryGetValue(1, out var idScalarDict)
            ? Processor.Vector(idScalarDict)
            : Processor.VectorZero;
    }

    /// <summary>
    /// Gets the bivector part of this element.
    /// </summary>
    /// <returns>The bivector part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector GetBivectorPart()
    {
        return _gradeKVectorDictionary.TryGetValue(2, out var idScalarDict)
            ? Processor.Bivector(idScalarDict)
            : Processor.BivectorZero;
    }

    /// <summary>
    /// Gets the higher k-vector part of this element.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The higher k-vector part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64HigherKVector GetHigherKVectorPart(int grade)
    {
        return _gradeKVectorDictionary.TryGetValue(grade, out var idScalarDict)
            ? Processor.HigherKVector(grade, idScalarDict)
            : Processor.HigherKVectorZero(grade);
    }
        
    /// <summary>
    /// Gets the k-vector part of this element.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The k-vector part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetKVectorPart(int grade)
    {
        if (!_gradeKVectorDictionary.TryGetValue(grade, out var idScalarDict))
            return Processor.KVectorZero(grade);
        
        return grade switch
        {
            < 0 => throw new InvalidOperationException(),
            0 => Processor.Scalar(idScalarDict[IndexSet.EmptySet]),
            1 => Processor.Vector(idScalarDict),
            2 => Processor.Bivector(idScalarDict),
            _ => Processor.HigherKVectorZero(grade)
        };
    }


    /// <summary>
    /// Gets the scalar.
    /// </summary>
    /// <returns>The scalar.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Scalar GetScalar()
    {
        Debug.Assert(
            _gradeKVectorDictionary.Count == 0 ||
            (_gradeKVectorDictionary.Count == 1 && _gradeKVectorDictionary.Keys.First() == 0)
        );

        if (_gradeKVectorDictionary.Count > 1)
            throw new InvalidOperationException();
        
        if (_gradeKVectorDictionary.Count == 0)
            return Processor.ScalarZero;
        
        var (grade, idScalarDict) = 
            _gradeKVectorDictionary.First();
        
        if (grade != 0)
            throw new InvalidOperationException();
        
        Debug.Assert(
            idScalarDict.Count == 1 &&
            idScalarDict.Keys.First().IsEmptySet
        );

        var mv = 
            Processor.Scalar(idScalarDict.Values.First());

        _gradeKVectorDictionary = new Dictionary<int, Dictionary<IndexSet, double>>();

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
            _gradeKVectorDictionary.Count == 0 ||
            (_gradeKVectorDictionary.Count == 1 && _gradeKVectorDictionary.Keys.First() == 1)
        );
        
        if (_gradeKVectorDictionary.Count > 1)
            throw new InvalidOperationException();

        if (_gradeKVectorDictionary.Count == 0)
            return Processor.VectorZero;

        var (grade, idScalarDict) = 
            _gradeKVectorDictionary.First();

        if (grade != 1)
            throw new InvalidOperationException();

        var mv = 
            Processor.Vector(idScalarDict);

        _gradeKVectorDictionary = new Dictionary<int, Dictionary<IndexSet, double>>();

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
            _gradeKVectorDictionary.Count == 0 ||
            (_gradeKVectorDictionary.Count == 1 && _gradeKVectorDictionary.Keys.First() == 2)
        );
        
        if (_gradeKVectorDictionary.Count > 1)
            throw new InvalidOperationException();

        if (_gradeKVectorDictionary.Count == 0)
            return Processor.BivectorZero;

        var (grade, idScalarDict) = 
            _gradeKVectorDictionary.First();

        if (grade != 2)
            throw new InvalidOperationException();

        var mv = 
            Processor.Bivector(idScalarDict);

        _gradeKVectorDictionary = new Dictionary<int, Dictionary<IndexSet, double>>();

        return mv;
    }
        
    /// <summary>
    /// Gets the higher k-vector.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The higher k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64HigherKVector GetHigherKVector(int grade)
    {
        Debug.Assert(
            _gradeKVectorDictionary.Count == 0 || 
            (_gradeKVectorDictionary.Count == 1 && _gradeKVectorDictionary.Keys.First() == grade)
        );
        
        if (grade < 3 || _gradeKVectorDictionary.Count > 1)
            throw new InvalidOperationException();
        
        if (_gradeKVectorDictionary.Count == 0)
            return Processor.HigherKVectorZero(grade);
        
        var (grade1, idScalarDict) = 
            _gradeKVectorDictionary.First();

        if (grade1 != grade)
            throw new InvalidOperationException();

        var mv = 
            Processor.HigherKVector(grade, idScalarDict);

        _gradeKVectorDictionary = new Dictionary<int, Dictionary<IndexSet, double>>();

        return mv;
    }
    
    /// <summary>
    /// Gets the k-vector.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetKVector(int grade)
    {
        return grade switch
        {
            < 0 => throw new InvalidOperationException(),
            0 => GetScalar(),
            1 => GetVector(),
            2 => GetBivector(),
            _ => GetHigherKVector(grade)
        };
    }
    
    /// <summary>
    /// Gets the graded multivector.
    /// </summary>
    /// <returns>The graded multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivector GetGradedMultivector()
    {
        if (_gradeKVectorDictionary.Count == 0)
            return Processor.GradedMultivectorZero;

        var mv = Processor.GradedMultivector(
                _gradeKVectorDictionary.ToDictionary(
                    p => p.Key,
                    p => Processor.KVector(p.Key, p.Value)
                )
            );

        _gradeKVectorDictionary = new Dictionary<int, Dictionary<IndexSet, double>>();

        return mv;
    }

    /// <summary>
    /// Gets the uniform multivector.
    /// </summary>
    /// <returns>The uniform multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64UniformMultivector GetUniformMultivector()
    {
        if (_gradeKVectorDictionary.Count == 0)
            return Processor.UniformMultivectorZero;

        var mv = Processor.UniformMultivector(
            IdScalarPairs.ToDictionary(
                p => p.Key, 
                p => p.Value
            )
        );
        
        _gradeKVectorDictionary = new Dictionary<int, Dictionary<IndexSet, double>>();

        return mv;
    }

    /// <summary>
    /// Gets the multivector.
    /// </summary>
    /// <returns>The multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Multivector GetMultivector()
    {
        if (_gradeKVectorDictionary.Count == 0)
            return Processor.ScalarZero;

        if (_gradeKVectorDictionary.Count == 1)
        {
            var (grade, idScalarDict) = 
                _gradeKVectorDictionary.First();

            var mv = Processor.KVector(grade, idScalarDict);
        
            _gradeKVectorDictionary = new Dictionary<int, Dictionary<IndexSet, double>>();

            return mv;
        }

        {
            var gradeKVectorDictionary = new Dictionary<int, XGaFloat64KVector>();

            foreach (var (grade, idScalarDictionary) in _gradeKVectorDictionary)
            {
                if (grade == 0)
                {
                    var scalar = Processor.Scalar(
                        idScalarDictionary.Values.First()
                    );

                    gradeKVectorDictionary.Add(grade, scalar);

                    continue;
                }

                var idScalarDict =
                    IndexSetUtils.CreateIndexSetDictionary<double>();

                idScalarDict.AddRange(idScalarDictionary);

                var kVector = Processor.KVector(
                    grade,
                    idScalarDict
                );

                gradeKVectorDictionary.Add(grade, kVector);
            }

            var mv = 
                Processor.GradedMultivector(gradeKVectorDictionary);
        
            _gradeKVectorDictionary = new Dictionary<int, Dictionary<IndexSet, double>>();

            return mv;
        }
    }
}
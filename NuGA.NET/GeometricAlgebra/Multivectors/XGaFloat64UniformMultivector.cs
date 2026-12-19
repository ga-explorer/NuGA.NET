using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Dictionary;
using NuGA.NET.Structures.Extensions;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Text;

//using Open.Collections;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

/// <summary>
/// A sparse general multivector with <c>double</c> coefficients stored in a single (basis blade id, scalar) dictionary,
/// without grouping by grade. It is a simple reference representation useful for validation
/// and for operations that do not benefit from grade grouping.
/// </summary>
public sealed partial class XGaFloat64UniformMultivector :
    XGaFloat64Multivector
{
    private readonly IReadOnlyDictionary<IndexSet, double> _idScalarDictionary;


    /// <inheritdoc />
    public override string MultivectorClassName
        => "Generic Uniform Multivector";

    /// <inheritdoc />
    public override int Count
        => _idScalarDictionary.Count;

    /// <inheritdoc />
    public override IEnumerable<int> KVectorGrades
        => _idScalarDictionary
            .Keys
            .Select(k => k.Count)
            .Distinct();

    /// <inheritdoc />
    public override bool IsZero
        => _idScalarDictionary.Count == 0;

    /// <inheritdoc />
    public override IEnumerable<XGaBasisBlade> BasisBlades
        => _idScalarDictionary.Keys.Select(Metric.BasisBlade);

    /// <inheritdoc />
    public override IEnumerable<IndexSet> Ids
        => _idScalarDictionary.Keys;

    /// <inheritdoc />
    public override IEnumerable<double> Scalars
        => _idScalarDictionary.Values;

    /// <inheritdoc />
    public override IEnumerable<KeyValuePair<IndexSet, double>> IdScalarPairs
        => _idScalarDictionary;

    /// <inheritdoc />
    public override IEnumerable<KeyValuePair<XGaBasisBlade, double>> BasisScalarPairs
        => _idScalarDictionary.Select(p =>
            new KeyValuePair<XGaBasisBlade, double>(
                Metric.BasisBlade(p.Key),
                p.Value
            )
        );



    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64UniformMultivector</c> type.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64UniformMultivector(XGaFloat64Processor processor)
        : base(processor)
    {
        _idScalarDictionary =
            new EmptyDictionary<IndexSet, double>();
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64UniformMultivector</c> type.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <param name="basisScalarPair">The basis scalar pair.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64UniformMultivector(XGaFloat64Processor processor, KeyValuePair<IndexSet, double> basisScalarPair)
        : base(processor)
    {
        _idScalarDictionary =
            new SingleItemDictionary<IndexSet, double>(basisScalarPair);

        Debug.Assert(
            _idScalarDictionary.IsValidMultivectorDictionary()
        );
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64UniformMultivector</c> type.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    /// <param name="idScalarDictionary">The id scalar dictionary.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64UniformMultivector(XGaFloat64Processor processor, IReadOnlyDictionary<IndexSet, double> idScalarDictionary)
        : base(processor)
    {
        _idScalarDictionary =
            idScalarDictionary;

        Debug.Assert(
            _idScalarDictionary.IsValidMultivectorDictionary()
        );
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsValid()
    {
        return _idScalarDictionary.IsValidMultivectorDictionary();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsScalar()
    {
        return IsZero || _idScalarDictionary.Keys.All(id => id.IsEmptySet);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsVector()
    {
        return IsZero || _idScalarDictionary.Keys.All(id => id.Count == 1);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsBivector()
    {
        return IsZero || _idScalarDictionary.Keys.All(id => id.Count == 2);
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsTrivector()
    {
        return IsZero || _idScalarDictionary.Keys.All(id => id.Count == 3);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsKVector(int grade)
    {
        return IsZero || _idScalarDictionary.Keys.All(id => id.Count == grade);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsOdd()
    {
        return !IsZero && _idScalarDictionary.Keys.All(
            id => id.Grade().IsOdd()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsOdd(int maxGrade)
    {
        return !IsZero && _idScalarDictionary.Keys.All(
            id => id.Grade().IsOdd(maxGrade)
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsEven()
    {
        return !IsZero && _idScalarDictionary.Keys.All(
            id => id.Grade().IsEven()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsEven(int maxGrade)
    {
        return !IsZero && _idScalarDictionary.Keys.All(
            id => id.Grade().IsEven(maxGrade)
        );
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsScalarPart()
    {
        return _idScalarDictionary.Keys.Any(b => b.Count == 0);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsVectorPart()
    {
        return _idScalarDictionary.Keys.Any(b => b.Count == 1);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsBivectorPart()
    {
        return _idScalarDictionary.Keys.Any(b => b.Count == 2);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsKVectorPart(int grade)
    {
        return _idScalarDictionary.Keys.Any(b => b.Count == grade);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsOddPart()
    {
        return !IsZero && _idScalarDictionary.Keys.Any(
            id => id.Grade().IsOdd()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsOddPart(int maxGrade)
    {
        return !IsZero && _idScalarDictionary.Keys.Any(
            id => id.Grade().IsOdd(maxGrade)
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsEvenPart()
    {
        return !IsZero && _idScalarDictionary.Keys.Any(
            id => id.Grade().IsEven()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsEvenPart(int maxGrade)
    {
        return !IsZero && _idScalarDictionary.Keys.Any(
            id => id.Grade().IsEven(maxGrade)
        );
    }


    /// <summary>
    /// Gets the id scalar dictionary.
    /// </summary>
    /// <returns>The id scalar dictionary.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IReadOnlyDictionary<IndexSet, double> GetIdScalarDictionary()
    {
        return _idScalarDictionary;
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override int GetMinGrade()
    {
        return IsZero ? 0 : _idScalarDictionary.Keys.Min(id => id.Count);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override int GetMaxGrade()
    {
        return IsZero ? 0 : _idScalarDictionary.Keys.Max(id => id.Count);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsKey(IndexSet key)
    {
        return !IsZero && _idScalarDictionary.ContainsKey(key);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override int GetKVectorCount()
    {
        return _idScalarDictionary
            .Keys
            .Select(k => k.Count)
            .Distinct()
            .Count();
    }



    /// <inheritdoc />
    public override IEnumerable<XGaFloat64KVector> GetKVectorParts()
    {
        if (_idScalarDictionary.Count == 0)
            yield break;

        if (_idScalarDictionary.Count == 1)
        {
            yield return Processor.KVectorTerm(
                _idScalarDictionary.First()
            );

            yield break;
        }

        var gradeGroup =
            _idScalarDictionary.GroupBy(
                basisScalarPair => basisScalarPair.Key.Count
            );

        foreach (var gradeBasisScalarPairGroups in gradeGroup)
        {
            var grade = gradeBasisScalarPairGroups.Key;

            if (grade == 0)
            {
                yield return Processor.Scalar(
                    gradeBasisScalarPairGroups.First().Value
                );

                continue;
            }

            var idScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

            idScalarDictionary.AddRange(gradeBasisScalarPairGroups);

            yield return Processor.KVector(
                grade,
                idScalarDictionary
            );
        }
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double Scalar()
    {
        return _idScalarDictionary.GetValueOrDefault(IndexSet.EmptySet, 0d);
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
        if (_idScalarDictionary.TryGetValue(IndexSet.EmptySet, out scalar))
            return true;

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
    public override XGaFloat64Scalar GetScalarPart()
    {
        return _idScalarDictionary.TryGetValue(IndexSet.EmptySet, out var scalarValue)
            ? Processor.Scalar(scalarValue)
            : Processor.ScalarZero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector GetVectorPart()
    {
        return Processor
            .CreateVectorComposer()
            .SetTerms(_idScalarDictionary.Where(p => p.Key.Count == 1))
            .GetVector();
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector GetVectorPart(Func<int, bool> filterFunc)
    {
        return Processor
            .CreateVectorComposer()
            .SetTerms(
                _idScalarDictionary.Where(p => 
                    p.Key.Grade() == 1 &&
                    filterFunc(p.Key.FirstIndex)
                )
            ).GetVector();
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector GetVectorPart(Func<double, bool> filterFunc)
    {
        return Processor
            .CreateVectorComposer()
            .SetTerms(
                _idScalarDictionary.Where(p => 
                    p.Key.Grade() == 1 &&
                    filterFunc(p.Value)
                )
            ).GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector GetVectorPart(Func<int, double, bool> filterFunc)
    {
        return Processor
            .CreateVectorComposer()
            .SetTerms(
                _idScalarDictionary.Where(p => 
                    p.Key.Grade() == 1 &&
                    filterFunc(p.Key.FirstIndex, p.Value)
                )
            ).GetVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector GetBivectorPart()
    {
        return Processor
            .CreateBivectorComposer()
            .SetTerms(
                _idScalarDictionary.Where(
                    p => p.Key.Count == 2
                )
            ).GetBivector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector GetHigherKVectorPart(int grade)
    {
        if (grade < 3)
            throw new ArgumentOutOfRangeException(nameof(grade));

        return Processor
            .CreateKVectorComposer(grade)
            .SetTerms(_idScalarDictionary.Where(p => p.Key.Count == grade))
            .GetHigherKVector();
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector GetPart(Func<IndexSet, bool> filterFunc)
    {
        if (IsZero) return this;

        var idScalarPairs = 
            IdScalarPairs.Where(
                p => filterFunc(p.Key)
            ).ToDictionary(
                p => p.Key, 
                p => p.Value
            );

        return Processor
            .CreateUniformComposer()
            .SetTerms(idScalarPairs)
            .GetUniformMultivector();
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector GetPart(Func<double, bool> filterFunc)
    {
        if (IsZero) return this;

        var idScalarPairs = 
            IdScalarPairs.Where(
                p => filterFunc(p.Value)
            ).ToDictionary(
                p => p.Key,
                p => p.Value
            );

        return Processor
            .CreateUniformComposer()
            .SetTerms(idScalarPairs)
            .GetUniformMultivector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector GetPart(Func<IndexSet, double, bool> filterFunc)
    {
        if (IsZero) return this;

        var idScalarPairs = 
            IdScalarPairs.Where(
                p => filterFunc(p.Key, p.Value)
            ).ToDictionary(
                p => p.Key,
                p => p.Value
            );

        return Processor
            .CreateUniformComposer()
            .SetTerms(idScalarPairs)
            .GetUniformMultivector();
    }
        

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVector GetKVectorPart(int grade)
    {
        if (grade < 0)
            throw new ArgumentOutOfRangeException(nameof(grade));

        return grade switch
        {
            0 => GetScalarPart(),
            1 => GetVectorPart(),
            2 => GetBivectorPart(),
            _ => Processor
                .CreateKVectorComposer(grade)
                .SetTerms(_idScalarDictionary.Where(p => p.Key.Count == grade))
                .GetHigherKVector()
        };
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVector GetFirstKVectorPart()
    {
        return GetKVectorPart(GetMinGrade());
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetEvenPart()
    {
        if (IsZero) return this;

        var idScalarDictionary =
            _idScalarDictionary
                .Where(p => p.Key.Count.IsEven())
                .ToDictionary(p => p.Key, p => p.Value);

        return Processor.UniformMultivector(
            idScalarDictionary
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetEvenPart(int maxGrade)
    {
        if (IsZero) return this;

        var idScalarDictionary =
            _idScalarDictionary
                .Where(p => p.Key.Count.IsEven(maxGrade))
                .ToDictionary(p => p.Key, p => p.Value);

        return Processor.UniformMultivector(
            idScalarDictionary
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetOddPart()
    {
        if (IsZero) return this;

        var idScalarDictionary =
            _idScalarDictionary
                .Where(p => p.Key.Count.IsOdd())
                .ToDictionary(p => p.Key, p => p.Value);

        return Processor.UniformMultivector(
            idScalarDictionary
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetOddPart(int maxGrade)
    {
        if (IsZero) return this;

        var idScalarDictionary =
            _idScalarDictionary
                .Where(p => p.Key.Count.IsOdd(maxGrade))
                .ToDictionary(p => p.Key, p => p.Value);

        return Processor.UniformMultivector(
            idScalarDictionary
        );
    }
        
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override string ToString()
    {
        if (IsZero) return "0";

        return BasisScalarPairs
            .OrderBy(p => p.Key.Id.Count)
            .ThenBy(p => p.Key.Id)
            .Select(p => $"{p.Value:G} {p.Key}")
            .ConcatenateText(" + ");
    }
}
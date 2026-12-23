using System.Collections.Immutable;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Combinations;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Random;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

/// <summary>
/// A mutable builder that accumulates terms and produces a random. Composers are the low-level engine behind all products and sums.
/// </summary>
public class XGaFloat64RandomComposer :
    Float64RandomComposer
{
    private readonly IReadOnlyList<int> _kVectorSpaceDimensions;


    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public XGaFloat64Processor Processor { get; private set; }

    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric
        => Processor;

    /// <summary>
    /// Gets the dimension of the smallest base vector space containing all basis vectors used by this object.
    /// </summary>
    public int VSpaceDimensions { get; }

    /// <summary>
    /// Gets the GA space dimensions.
    /// </summary>
    public int GaSpaceDimensions
        => 1 << VSpaceDimensions;

    /// <summary>
    /// Gets the max grade.
    /// </summary>
    public int MaxGrade
        => VSpaceDimensions;

    /// <summary>
    /// Gets the grade count.
    /// </summary>
    public int GradeCount
        => VSpaceDimensions + 1;


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64RandomComposer</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64RandomComposer(XGaFloat64Processor metric, int vSpaceDimensions)
    {
        if (vSpaceDimensions is < 2 or > 31)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        Processor = metric;
        VSpaceDimensions = vSpaceDimensions;

        _kVectorSpaceDimensions =
            [
                ..GradeCount
                    .GetRange()
                    .Select(grade => (int)VSpaceDimensions.GetBinomialCoefficient(grade))
            ];
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64RandomComposer</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="seed">The seed.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64RandomComposer(XGaFloat64Processor metric, int vSpaceDimensions, int seed)
        : base(seed)
    {
        if (vSpaceDimensions is < 2 or > 31)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        Processor = metric;
        VSpaceDimensions = vSpaceDimensions;

        _kVectorSpaceDimensions =
            [
                ..GradeCount
                    .GetRange()
                    .Select(grade => (int)VSpaceDimensions.GetBinomialCoefficient(grade))
            ];
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64RandomComposer</c> type.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="randomGenerator">The random number generator.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal XGaFloat64RandomComposer(XGaFloat64Processor metric, int vSpaceDimensions, Random randomGenerator)
        : base(randomGenerator)
    {
        if (vSpaceDimensions is < 2 or > 31)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        Processor = metric;
        VSpaceDimensions = vSpaceDimensions;

        _kVectorSpaceDimensions =
            [
                ..GradeCount
                    .GetRange()
                    .Select(grade => (int)VSpaceDimensions.GetBinomialCoefficient(grade))
            ];
    }


    /// <summary>
    /// Gets the grade.
    /// </summary>
    /// <returns>The grade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int GetGrade()
    {
        return RandomGenerator.Next(GradeCount);
    }

    /// <summary>
    /// Gets the grade.
    /// </summary>
    /// <param name="minGrade">The min grade.</param>
    /// <returns>The grade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int GetGrade(int minGrade)
    {
        if (minGrade < 0 || minGrade > VSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(minGrade));

        return RandomGenerator.Next(minGrade, MaxGrade + 1);
    }

    /// <summary>
    /// Gets the grade.
    /// </summary>
    /// <param name="minGrade">The min grade.</param>
    /// <param name="maxGrade">The max grade.</param>
    /// <returns>The grade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int GetGrade(int minGrade, int maxGrade)
    {
        if (minGrade < 0 || minGrade > VSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(minGrade));

        if (maxGrade < 0 || maxGrade > VSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(maxGrade));

        return minGrade <= maxGrade
            ? RandomGenerator.Next(minGrade, maxGrade + 1)
            : RandomGenerator.Next(maxGrade, minGrade + 1);
    }

    /// <summary>
    /// Gets the basis vector id.
    /// </summary>
    /// <returns>The basis vector id.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IndexSet GetBasisVectorId()
    {
        return GetBasisVectorIndex().BasisVectorIndexToId();
    }

    /// <summary>
    /// Gets the basis bivector id.
    /// </summary>
    /// <returns>The basis bivector id.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IndexSet GetBasisBivectorId()
    {
        return IndexSet.Create(
            RandomGenerator.GetDistinctIndices(2, VSpaceDimensions) 
        );
    }

    /// <summary>
    /// Gets the basis blade id.
    /// </summary>
    /// <returns>The basis blade id.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IndexSet GetBasisBladeId()
    {
        return IndexSet.CreateFromUInt64Pattern(
            (ulong)RandomGenerator.Next(1 << VSpaceDimensions)
        );
    }

    /// <summary>
    /// Gets the basis blade id.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The basis blade id.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IndexSet GetBasisBladeId(int grade)
    {
        return IndexSet.Create(
            RandomGenerator.GetDistinctIndices(grade, VSpaceDimensions) 
        );
    }

    /// <summary>
    /// Gets the basis blade grade index.
    /// </summary>
    /// <returns>The basis blade grade index.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public (uint grade, ulong index) GetBasisBladeGradeIndex()
    {
        return GetBasisBladeId().BasisBladeIdToGradeIndex();
    }

    /// <summary>
    /// Gets the basis vector index.
    /// </summary>
    /// <returns>The basis vector index.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public int GetBasisVectorIndex()
    {
        return RandomGenerator.Next(VSpaceDimensions);
    }

    /// <summary>
    /// Gets the basis bivector index.
    /// </summary>
    /// <returns>The basis bivector index.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ulong GetBasisBivectorIndex()
    {
        return (ulong)RandomGenerator.Next(_kVectorSpaceDimensions[2]);
    }

    /// <summary>
    /// Gets the basis blade index.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The basis blade index.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public ulong GetBasisBladeIndex(int grade)
    {
        return (ulong)RandomGenerator.Next(_kVectorSpaceDimensions[grade]);
    }


    /// <summary>
    /// Gets the k-vector index scalar dictionary.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The k-vector index scalar dictionary.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Dictionary<ulong, double> GetKVectorIndexScalarDictionary(int grade)
    {
        var kvSpaceDimensions =
            _kVectorSpaceDimensions[grade];

        return Enumerable
            .Range(0, kvSpaceDimensions)
            .ToDictionary(
                index => (ulong)index,
                _ => GetScalarValue()
            );
    }

    /// <summary>
    /// Gets the k-vector index scalar dictionary.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="minValue">The min value.</param>
    /// <param name="maxValue">The max value.</param>
    /// <returns>The k-vector index scalar dictionary.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Dictionary<ulong, double> GetKVectorIndexScalarDictionary(int grade, double minValue, double maxValue)
    {
        var kvSpaceDimensions =
            _kVectorSpaceDimensions[grade];

        return Enumerable
            .Range(0, kvSpaceDimensions)
            .ToDictionary(
                index => (ulong)index,
                _ => GetScalarValue(minValue, maxValue)
            );
    }


    /// <summary>
    /// Gets the basis vector.
    /// </summary>
    /// <returns>The basis vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade GetBasisVector()
    {
        var id =
            GetBasisVectorIndex().ToUnitIndexSet();

        return new XGaBasisBlade(Processor, id);
    }

    /// <summary>
    /// Gets the basis bivector.
    /// </summary>
    /// <returns>The basis bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade GetBasisBivector()
    {
        var indexList =
            RandomGenerator
                .GetDistinctIndices(2, VSpaceDimensions)
                .ToImmutableArray();

        var id =
            new Pair<int>(indexList[0], indexList[1]).ToPairIndexSet();

        return new XGaBasisBlade(Processor, id);
    }

    /// <summary>
    /// Gets the basis k-vector.
    /// </summary>
    /// <returns>The basis k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade GetBasisKVector()
    {
        return GetBasisKVector(
            GetGrade(3)
        );
    }

    /// <summary>
    /// Gets the basis k-vector.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The basis k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade GetBasisKVector(int grade)
    {
        if (grade < 3)
            throw new ArgumentOutOfRangeException(nameof(grade));

        var id =
            RandomGenerator
                .GetDistinctIndices(grade, VSpaceDimensions)
                .ToIndexSet(false);

        return new XGaBasisBlade(Processor, id);
    }

    /// <summary>
    /// Gets the basis blade.
    /// </summary>
    /// <returns>The basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade GetBasisBlade()
    {
        return GetBasisBlade(
            GetGrade()
        );
    }

    /// <summary>
    /// Gets the basis blade.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaBasisBlade GetBasisBlade(int grade)
    {
        return grade switch
        {
            < 0 => throw new ArgumentOutOfRangeException(nameof(grade)),
            0 => Processor.UnitBasisScalar,
            1 => GetBasisVector(),
            2 => GetBasisBivector(),
            _ => GetBasisKVector(grade)
        };
    }


    /// <summary>
    /// Gets the signed basis scalar.
    /// </summary>
    /// <returns>The signed basis scalar.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IXGaSignedBasisBlade GetSignedBasisScalar()
    {
        var sign = RandomGenerator.GetSign();

        return Processor.SignedBasisScalar(sign);
    }

    /// <summary>
    /// Gets the signed basis vector.
    /// </summary>
    /// <returns>The signed basis vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade GetSignedBasisVector()
    {
        var sign = RandomGenerator.GetSign();

        return GetBasisVector().ToSignedBasisBlade(sign);
    }

    /// <summary>
    /// Gets the signed basis bivector.
    /// </summary>
    /// <returns>The signed basis bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade GetSignedBasisBivector()
    {
        var sign = RandomGenerator.GetSign();
        var basis = GetBasisBivector();

        return basis.ToSignedBasisBlade(sign);
    }

    /// <summary>
    /// Gets the signed basis k-vector.
    /// </summary>
    /// <returns>The signed basis k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade GetSignedBasisKVector()
    {
        var sign = RandomGenerator.GetSign();
        var basis = GetBasisKVector();

        return basis.ToSignedBasisBlade(sign);
    }

    /// <summary>
    /// Gets the signed basis k-vector.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The signed basis k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade GetSignedBasisKVector(int grade)
    {
        var sign = RandomGenerator.GetSign();
        var basis = GetBasisKVector(grade);

        return basis.ToSignedBasisBlade(sign);
    }

    /// <summary>
    /// Gets the signed basis blade.
    /// </summary>
    /// <returns>The signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade GetSignedBasisBlade()
    {
        var sign = RandomGenerator.GetSign();
        var basis = GetBasisBlade();

        return basis.ToSignedBasisBlade(sign);
    }

    /// <summary>
    /// Gets the signed basis blade.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The signed basis blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaSignedBasisBlade GetSignedBasisBlade(int grade)
    {
        var sign = RandomGenerator.GetSign();
        var basis = GetBasisBlade(grade);

        return basis.ToSignedBasisBlade(sign);
    }


    /// <summary>
    /// Gets the scalar.
    /// </summary>
    /// <returns>The scalar.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Scalar GetScalar()
    {
        return Processor.Scalar(GetScalarValue());
    }
    
    /// <summary>
    /// Gets the vector.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector GetVector(int index)
    {
        return Processor.VectorTerm(index, GetScalarValue());
    }

    /// <summary>
    /// Gets the bivector.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector GetBivector(int index)
    {
        return Processor.BivectorTerm(
            index.BasisBivectorIndexToId(),
            GetScalarValue()
        );
    }

    /// <summary>
    /// Gets the k-vector.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetKVector(ulong id)
    {
        return Processor.KVectorTerm(
            id,
            GetScalarValue()
        );
    }

    /// <summary>
    /// Gets the vector.
    /// </summary>
    /// <param name="minValue">The min value.</param>
    /// <param name="maxValue">The max value.</param>
    /// <param name="sparseVector">The sparse vector.</param>
    /// <returns>The vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector GetVector(double minValue, double maxValue, bool sparseVector = true)
    {
        if (sparseVector)
        {
            var termsCount = RandomGenerator.Next(1, VSpaceDimensions + 1);

            var indexScalarDictionary =
                VSpaceDimensions
                    .GetRange()
                    .Shuffled(RandomGenerator)
                    .Take(termsCount)
                    .Select(p => 
                        new KeyValuePair<IndexSet, double>(
                            p.ToUnitIndexSet(),
                            GetScalarValue(minValue, maxValue)
                        )
                    );

            return Processor
                .CreateVectorComposer()
                .SetTerms(indexScalarDictionary)
                .GetVector();
        }
        else
        {
            var scalarArray =
                VSpaceDimensions
                    .GetRange()
                    .Select(_ => GetScalarValue(minValue, maxValue));

            return Processor.Vector(scalarArray);
        }
    }

    /// <summary>
    /// Gets the vector.
    /// </summary>
    /// <param name="sparseVector">The sparse vector.</param>
    /// <returns>The vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector GetVector(bool sparseVector = true)
    {
        if (sparseVector)
        {
            var termsCount = RandomGenerator.Next(1, VSpaceDimensions + 1);

            var indexScalarDictionary =
                VSpaceDimensions
                    .GetRange()
                    .Shuffled(RandomGenerator)
                    .Take(termsCount)
                    .Select(p => 
                        new KeyValuePair<IndexSet, double>(
                            p.ToUnitIndexSet(),
                            GetScalarValue()
                        )
                    );

            return Processor
                .CreateVectorComposer()
                .SetTerms(indexScalarDictionary)
                .GetVector();
        }
        else
        {
            var scalarArray =
                VSpaceDimensions
                    .GetRange()
                    .Select(_ => GetScalarValue());

            return Processor.Vector(scalarArray);
        }
    }

    /// <summary>
    /// Gets the sparse vector.
    /// </summary>
    /// <param name="termsCount">The terms count.</param>
    /// <returns>The sparse vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Vector GetSparseVector(int termsCount)
    {
        if (termsCount > VSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(termsCount));

        var indexScalarDictionary =
            VSpaceDimensions
                .GetRange()
                .Shuffled(RandomGenerator)
                .Take(termsCount)
                .Select(p => 
                    new KeyValuePair<IndexSet, double>(
                        p.ToUnitIndexSet(),
                        GetScalarValue()
                    )
                );

        return Processor
            .CreateVectorComposer()
            .SetTerms(indexScalarDictionary)
            .GetVector();
    }

    /// <summary>
    /// Gets the bivector.
    /// </summary>
    /// <returns>The bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector GetBivector()
    {
        var kvSpaceDimensions =
            VSpaceDimensions.GetBinomialCoefficient(2);

        var indexScalarDictionary =
            Enumerable
                .Range(0, (int)kvSpaceDimensions)
                .Select(index => 
                    new KeyValuePair<IndexSet, double>(
                        index.BasisBivectorIndexToId(),
                        GetScalarValue()
                    )
                );

        return Processor
            .CreateBivectorComposer()
            .SetTerms(indexScalarDictionary)
            .GetBivector();
    }

    /// <summary>
    /// Gets the bivector.
    /// </summary>
    /// <param name="minValue">The min value.</param>
    /// <param name="maxValue">The max value.</param>
    /// <returns>The bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector GetBivector(double minValue, double maxValue)
    {
        var kvSpaceDimensions =
            VSpaceDimensions.GetBinomialCoefficient(2);

        var indexScalarDictionary =
            Enumerable
                .Range(0, (int)kvSpaceDimensions)
                .Select(index => 
                    new KeyValuePair<IndexSet, double>(
                        index.BasisBivectorIndexToId(),
                        GetScalarValue(minValue, maxValue)
                    )
                );

        return Processor
            .CreateBivectorComposer()
            .SetTerms(indexScalarDictionary)
            .GetBivector();
    }

    /// <summary>
    /// Gets the sparse bivector.
    /// </summary>
    /// <param name="termsCount">The terms count.</param>
    /// <returns>The sparse bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector GetSparseBivector(int termsCount)
    {
        var kvSpaceDimensions =
            (int)VSpaceDimensions.GetBinomialCoefficient(2);

        if (termsCount > kvSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(termsCount));

        var indexScalarDictionary =
            Enumerable
                .Range(0, kvSpaceDimensions)
                .Shuffled(RandomGenerator)
                .Take(termsCount)
                .Select(index => 
                    new KeyValuePair<IndexSet, double>(
                        index.BasisBivectorIndexToId(), 
                        GetScalarValue()
                    )
                );

        return Processor
            .CreateBivectorComposer()
            .SetTerms(indexScalarDictionary)
            .GetBivector();
    }

    /// <summary>
    /// Gets the sparse bivector.
    /// </summary>
    /// <param name="termsCount">The terms count.</param>
    /// <param name="minValue">The min value.</param>
    /// <param name="maxValue">The max value.</param>
    /// <returns>The sparse bivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Bivector GetSparseBivector(int termsCount, double minValue, double maxValue)
    {
        var kvSpaceDimensions =
            (int)VSpaceDimensions.GetBinomialCoefficient(2);

        if (termsCount > kvSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(termsCount));

        var indexScalarDictionary =
            Enumerable
                .Range(0, kvSpaceDimensions)
                .Shuffled(RandomGenerator)
                .Take(termsCount)
                .Select(index => 
                    new KeyValuePair<IndexSet, double>(
                        index.BasisBivectorIndexToId(), 
                        GetScalarValue(minValue, maxValue)
                    )
                );

        return Processor
            .CreateBivectorComposer()
            .SetTerms(indexScalarDictionary)
            .GetBivector();
    }

    /// <summary>
    /// Gets the k-vector.
    /// </summary>
    /// <returns>The k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetKVector()
    {
        return GetKVectorOfGrade(GetGrade());
    }

    /// <summary>
    /// Gets the k-vector.
    /// </summary>
    /// <param name="minValue">The min value.</param>
    /// <param name="maxValue">The max value.</param>
    /// <returns>The k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetKVector(double minValue, double maxValue)
    {
        return GetKVectorOfGrade(GetGrade(), minValue, maxValue);
    }

    /// <summary>
    /// Gets the k-vector of grade.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The k-vector of grade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetKVectorOfGrade(int grade)
    {
        var kvSpaceDimensions =
            VSpaceDimensions.GetBinomialCoefficient(grade);

        var indexScalarDictionary =
            Enumerable
                .Range(0, (int)kvSpaceDimensions)
                .ToDictionary(
                    index => BasisBladeUtils.BasisBladeGradeIndexToId((uint)grade, (ulong)index),
                    _ => GetScalarValue()
                );

        return Processor.KVector(grade, indexScalarDictionary);
    }

    /// <summary>
    /// Gets the k-vector of grade.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="minValue">The min value.</param>
    /// <param name="maxValue">The max value.</param>
    /// <returns>The k-vector of grade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetKVectorOfGrade(int grade, double minValue, double maxValue)
    {
        var kvSpaceDimensions =
            VSpaceDimensions.GetBinomialCoefficient(grade);

        var indexScalarDictionary =
            Enumerable
                .Range(0, (int)kvSpaceDimensions)
                .ToDictionary(
                    index => BasisBladeUtils.BasisBladeGradeIndexToId((uint)grade, (ulong)index),
                    _ => GetScalarValue(minValue, maxValue)
                );

        return Processor.KVector(grade, indexScalarDictionary);
    }

    /// <summary>
    /// Gets the sparse k-vector of grade.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="termsCount">The terms count.</param>
    /// <returns>The sparse k-vector of grade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetSparseKVectorOfGrade(int grade, int termsCount)
    {
        var kvSpaceDimensions =
            (int)VSpaceDimensions.GetBinomialCoefficient(grade);

        if (termsCount > kvSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(termsCount));

        var indexScalarDictionary =
            Enumerable
                .Range(0, kvSpaceDimensions)
                .Shuffled(RandomGenerator)
                .Take(termsCount)
                .ToDictionary(
                    index => BasisBladeUtils.BasisBladeGradeIndexToId((uint)grade, (ulong)index),
                    _ => GetScalarValue()
                );

        return Processor.KVector(grade, indexScalarDictionary);
    }

    /// <summary>
    /// Gets the sparse k-vector of grade.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="termsCount">The terms count.</param>
    /// <param name="minValue">The min value.</param>
    /// <param name="maxValue">The max value.</param>
    /// <returns>The sparse k-vector of grade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetSparseKVectorOfGrade(int grade, int termsCount, double minValue, double maxValue)
    {
        var kvSpaceDimensions =
            (int)VSpaceDimensions.GetBinomialCoefficient(grade);

        if (termsCount > kvSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(termsCount));

        var indexScalarDictionary =
            Enumerable
                .Range(0, kvSpaceDimensions)
                .Shuffled(RandomGenerator)
                .Take(termsCount)
                .ToDictionary(
                    index => BasisBladeUtils.BasisBladeGradeIndexToId((uint)grade, (ulong)index),
                    _ => GetScalarValue(minValue, maxValue)
                );

        return Processor.KVector(grade, indexScalarDictionary);
    }

    /// <summary>
    /// Gets the multivector.
    /// </summary>
    /// <returns>The multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivector GetMultivector()
    {
        var gaSpaceDimensions = GaSpaceDimensions;

        var idScalarDictionary =
            Enumerable
                .Range(0, gaSpaceDimensions)
                .Select(index => 
                    new KeyValuePair<IndexSet, double>(
                        ((ulong)index).ToUInt64IndexSet(),
                        GetScalarValue()
                    )
                );

        return Processor
            .CreateMultivectorComposer()
            .SetTerms(idScalarDictionary)
            .GetGradedMultivector();
    }

    /// <summary>
    /// Gets the multivector.
    /// </summary>
    /// <param name="minValue">The min value.</param>
    /// <param name="maxValue">The max value.</param>
    /// <returns>The multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivector GetMultivector(double minValue, double maxValue)
    {
        var gaSpaceDimensions = GaSpaceDimensions;
            
        var idScalarDictionary =
            Enumerable
                .Range(0, gaSpaceDimensions)
                .Select(index => 
                    new KeyValuePair<IndexSet, double>(
                        ((ulong)index).ToUInt64IndexSet(),
                        GetScalarValue(minValue, maxValue)
                    )
                );

        return Processor
            .CreateMultivectorComposer()
            .SetTerms(idScalarDictionary)
            .GetGradedMultivector();
    }

    /// <summary>
    /// Gets the multivector.
    /// </summary>
    /// <param name="termsCount">The terms count.</param>
    /// <returns>The multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivector GetMultivector(int termsCount)
    {
        var gaSpaceDimensions = GaSpaceDimensions;

        if (termsCount > gaSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(termsCount));

        var idScalarDictionary =
            Enumerable
                .Range(0, gaSpaceDimensions)
                .Shuffled(RandomGenerator)
                .Take(termsCount)
                .Select(index => 
                    new KeyValuePair<IndexSet, double>(
                        ((ulong)index).ToUInt64IndexSet(),
                        GetScalarValue()
                    )
                );

        return Processor
            .CreateMultivectorComposer()
            .SetTerms(idScalarDictionary)
            .GetGradedMultivector();
    }

    /// <summary>
    /// Gets the multivector.
    /// </summary>
    /// <param name="termsCount">The terms count.</param>
    /// <param name="minValue">The min value.</param>
    /// <param name="maxValue">The max value.</param>
    /// <returns>The multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64GradedMultivector GetMultivector(int termsCount, double minValue, double maxValue)
    {
        var gaSpaceDimensions = GaSpaceDimensions;

        if (termsCount > gaSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(termsCount));
            
        var idScalarDictionary =
            Enumerable
                .Range(0, gaSpaceDimensions)
                .Shuffled(RandomGenerator)
                .Take(termsCount)
                .Select(index => 
                    new KeyValuePair<IndexSet, double>(
                        ((ulong)index).ToUInt64IndexSet(),
                        GetScalarValue(minValue, maxValue)
                    )
                );

        return Processor
            .CreateMultivectorComposer()
            .SetTerms(idScalarDictionary)
            .GetGradedMultivector();
    }
    
    /// <summary>
    /// Gets the uniform multivector.
    /// </summary>
    /// <param name="termsCount">The terms count.</param>
    /// <returns>The uniform multivector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64UniformMultivector GetUniformMultivector(int termsCount)
    {
        var gaSpaceDimensions = GaSpaceDimensions;

        if (termsCount > gaSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(termsCount));

        var idScalarDictionary =
            Enumerable
                .Range(0, gaSpaceDimensions)
                .Shuffled(RandomGenerator)
                .Take(termsCount)
                .Select(index => 
                    new KeyValuePair<IndexSet, double>(
                        (IndexSet)index,
                        GetScalarValue()
                    )
                );

        return Processor
            .CreateUniformComposer()
            .SetTerms(idScalarDictionary)
            .GetUniformMultivector();
    }

    /// <summary>
    /// Gets the vectors.
    /// </summary>
    /// <param name="count">The number of items.</param>
    /// <returns>The vectors.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<XGaFloat64Vector> GetVectors(int count)
    {
        while (count > 0)
        {
            yield return GetVector();
            count--;
        }
    }

    /// <summary>
    /// Gets the blade.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The blade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64KVector GetBlade(int grade)
    {
        if (grade == 0U)
            return GetScalar();

        if (grade == 1U)
            return GetVector();

        return GetVectors(grade).Op(Processor);
    }

    /// <summary>
    /// Gets the Euclidean pure rotor.
    /// </summary>
    /// <returns>The Euclidean pure rotor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64PureRotor GetEuclideanPureRotor()
    {
        return GetVector().CreatePureRotor(GetVector());
    }
}
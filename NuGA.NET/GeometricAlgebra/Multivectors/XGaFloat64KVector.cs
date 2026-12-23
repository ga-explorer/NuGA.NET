using System.Collections.Immutable;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Combinations;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Text;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

/// <summary>
/// Abstract base of homogeneous multivectors (all stored terms have the same grade k) with <c>double</c> coefficients.
/// Concrete types are the scalar, vector, bivector and higher k-vector.
/// </summary>
public abstract partial class XGaFloat64KVector :
    XGaFloat64Multivector
{
    /// <summary>
    /// Gets the grade of this element.
    /// </summary>
    public abstract int Grade { get; }

    /// <summary>
    /// Gets the k-vector space dimensions.
    /// </summary>
    public ulong KvSpaceDimensions
        => IsZero ? 1 : VSpaceDimensions.GetBinomialCoefficient(Grade);


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64KVector</c> type.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    protected XGaFloat64KVector(XGaFloat64Processor processor)
        : base(processor)
    {
    }

    
    /// <summary>
    /// Compare ratio between number of stored terms and total number of
    /// GA terms for this k-vector with given ratio
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsKVectorSparsityLessThan(double sparsityRatio)
    {
        if (sparsityRatio is < 0 or > 1)
            throw new ArgumentOutOfRangeException(nameof(sparsityRatio));

        return Math.Log2(Count) - NumericalUtils.BinomialLog2ViaEntropy(VSpaceDimensions, Grade) < Math.Log2(sparsityRatio);
    }
    
    /// <summary>
    /// Compare ratio between number of stored terms and total number of
    /// GA terms for this k-vector with given ratio
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsKVectorSparsityMoreThan(double sparsityRatio)
    {
        if (sparsityRatio is < 0 or > 1)
            throw new ArgumentOutOfRangeException(nameof(sparsityRatio));

        return Math.Log2(Count) - NumericalUtils.BinomialLog2ViaEntropy(VSpaceDimensions, Grade) > Math.Log2(sparsityRatio);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsScalar()
    {
        return IsZero || Grade == 0;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsVector()
    {
        return IsZero || Grade == 1;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsBivector()
    {
        return IsZero || Grade == 2;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsTrivector()
    {
        return IsZero || Grade == 3;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsKVector(int grade)
    {
        return IsZero || Grade == grade;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsOdd()
    {
        return Grade.IsOdd();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsOdd(int maxGrade)
    {
        return Grade.IsOdd(maxGrade);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsEven()
    {
        return Grade.IsEven();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool IsEven(int maxGrade)
    {
        return Grade.IsEven(maxGrade);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsScalarPart()
    {
        return !IsZero && Grade == 0;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsVectorPart()
    {
        return !IsZero && Grade == 1;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsBivectorPart()
    {
        return !IsZero && Grade == 2;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsKVectorPart(int grade)
    {
        return !IsZero && Grade == grade;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsOddPart()
    {
        return !IsZero && Grade.IsOdd();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsOddPart(int maxGrade)
    {
        return !IsZero && Grade.IsOdd(maxGrade);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsEvenPart()
    {
        return !IsZero && Grade.IsEven();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override bool ContainsEvenPart(int maxGrade)
    {
        return !IsZero && Grade.IsEven(maxGrade);
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override int GetMinGrade()
    {
        return IsZero ? 0 : Grade;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override int GetMaxGrade()
    {
        return IsZero ? 0 : Grade;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override int GetKVectorCount()
    {
        return IsZero ? 0 : 1;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVector GetKVectorPart(int grade)
    {
        return grade == Grade
            ? this
            : Processor.KVectorZero(grade);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVector GetFirstKVectorPart()
    {
        return IsZero
            ? Processor.ScalarZero
            : this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetEvenPart()
    {
        return IsEven()
            ? this
            : Processor.ScalarZero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetEvenPart(int maxGrade)
    {
        return IsEven(maxGrade)
            ? this
            : Processor.ScalarZero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetOddPart()
    {
        return IsOdd()
            ? this
            : Processor.ScalarZero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetOddPart(int maxGrade)
    {
        return IsOdd(maxGrade)
            ? this
            : Processor.ScalarZero;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IEnumerable<XGaFloat64KVector> GetKVectorParts()
    {
        if (!IsZero) yield return this;
    }

    /// <summary>
    /// Gets the id scalar dictionary.
    /// </summary>
    /// <returns>The id scalar dictionary.</returns>
    public abstract IReadOnlyDictionary<IndexSet, double> GetIdScalarDictionary();

    /// <summary>
    /// Gets the k-vector array items.
    /// </summary>
    /// <returns>The k-vector array items.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<KeyValuePair<ulong, double>> GetKVectorArrayItems()
    {
        return IdScalarPairs.Select(
            term =>
                new KeyValuePair<ulong, double>(
                    term.Key.BasisBladeIdToIndex(),
                    term.Value
                )
        );
    }


    /// <summary>
    /// Analyze this k-vector, assumed to be a blade, into a set of orthonormal
    /// vectors, where their outer product is equal to the original blade, up to
    /// a scalar factor
    /// </summary>
    /// <returns>The resulting i read only list.</returns>
    public IReadOnlyList<XGaFloat64Vector> BladeToVectors()
    {
        // Find basis blade with the largest scalar magnitude in the current blade
        var maxId = IndexSet.EmptySet;
        var maxScalar = 0d;

        foreach (var (id, scalar) in IdScalarPairs)
        {
            var scalar1 = Math.Abs(scalar);

            if (scalar1 <= maxScalar)
                continue;

            maxId = id;
            maxScalar = scalar1;
        }

        var probeVectors =
            maxId
                .Select(index => Processor.VectorTerm(index))
                .ToImmutableArray();

        return BladeToVectors(probeVectors);
    }

    /// <summary>
    /// Computes the blade to vectors.
    /// </summary>
    /// <param name="probeBasisVectorIndices">The probe basis vector indices.</param>
    /// <returns>The resulting i read only list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IReadOnlyList<XGaFloat64Vector> BladeToVectors(params int[] probeBasisVectorIndices)
    {
        var probeVectors =
            probeBasisVectorIndices
                .Select(index => Processor.VectorTerm(index))
                .ToImmutableArray();

        return BladeToVectors(probeVectors);
    }

    /// <summary>
    /// Analyze this k-vector, assumed to be a blade, into a set of orthonormal
    /// vectors, where their outer product is equal to the original blade, up to
    /// a scalar factor
    /// </summary>
    /// <returns>The resulting i read only list.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IReadOnlyList<XGaFloat64Vector> BladeToVectors(IEnumerable<int> probeBasisVectorIndices)
    {
        var probeVectors =
            probeBasisVectorIndices
                .Select(index => Processor.VectorTerm(index))
                .ToImmutableArray();

        return BladeToVectors(probeVectors);
    }

    /// <summary>
    /// Computes the blade to vectors.
    /// </summary>
    /// <param name="probeVectors">The probe vectors.</param>
    /// <returns>The resulting i read only list.</returns>
    public IReadOnlyList<XGaFloat64Vector> BladeToVectors(IReadOnlyList<XGaFloat64Vector> probeVectors)
    {
        if (IsZero || Grade == 0)
            return [];

        if (this is XGaFloat64Vector vectorBlade)
            return [vectorBlade];

        var vectorList = new List<XGaFloat64Vector>(Grade);

        // All computations are done assuming Euclidean space,
        // independent of the actual metric

        // Normalize the current blade
        XGaFloat64KVector oldBlade = DivideByEMagnitude();

        var remainingProbes = probeVectors.ToList();

        // Repeat until the current blade is a single vector
        while (oldBlade.Grade > 1)
        {
            // The contraction of a probe vector into the current blade is the orthogonal
            // complement, inside the blade, of the projection of the probe vector. Probes
            // that are nearly orthogonal to the blade are skipped, because the direction
            // of their projection is not well-defined
            var newBlades =
                remainingProbes
                    .Select(probe => probe.ELcp(oldBlade))
                    .ToArray();

            var magnitudes =
                newBlades
                    .Select((blade, i) => blade.EMagnitude() / remainingProbes[i].EMagnitude())
                    .ToArray();

            var maxMagnitude = magnitudes.DefaultIfEmpty(0d).Max();

            if (!(maxMagnitude > Float64Utils.DefaultTolerance))
                throw new InvalidOperationException("The probe vectors do not span this blade");

            var probeIndex = Array.FindIndex(magnitudes, m => m >= 0.1d * maxMagnitude);

            remainingProbes.RemoveAt(probeIndex);

            // This is the new smaller blade for the next iteration
            XGaFloat64KVector newBlade = newBlades[probeIndex].DivideByEMagnitude();

            // Get the Un-Dual of the new blade inside the current blade
            // This is one vector of the required vectors
            var vector = newBlade.ELcp(oldBlade.EVersorInverse()).GetVectorPart().DivideByEMagnitude();

            vectorList.Add(vector);

            oldBlade = newBlade;
        }

        // Add the current blade, which is a single vector
        vectorList.Add(
            oldBlade.GetVectorPart().DivideByEMagnitude()
        );

        return vectorList;
    }


    /// <summary>
    /// Determines whether this object is near blade.
    /// </summary>
    /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearBlade(double tolerance = Float64Utils.DefaultTolerance)
    {
        if (Grade <= 1 || IsZero)
            return true;

        var unitBlade = DivideByEMagnitude();

        // A k-vector A with largest scalar at e_I is a blade if, and only if, it is equal,
        // up to scale, to the outer product of its contractions by the k basis (k-1)-blades
        // that divide e_I. Testing A * reverse(A) alone is not enough: e123 + e456, for
        // example, has a scalar square but is not a blade.
        var (maxId, _) = unitBlade.IdScalarPairs.MaxBy(p => Math.Abs(p.Value));

        XGaFloat64KVector blade = Processor.ScalarOne;

        foreach (var index in maxId)
        {
            var id = maxId.Remove(index);

            var vector =
                Processor
                    .KVectorTerm(id)
                    .ELcp(unitBlade)
                    .GetVectorPart();

            blade = blade.Op(vector.DivideByEMagnitude());
        }

        if (blade.IsZero) return false;

        blade = blade.DivideByEMagnitude();

        if (blade[maxId] * unitBlade[maxId] < 0)
            blade = blade.Negative();

        return (blade - unitBlade).EMagnitude() <= tolerance;
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVector GetPart(Func<IndexSet, bool> filterFunc)
    {
        return this switch
        {
            XGaFloat64Scalar s => s.GetPart(filterFunc),
            XGaFloat64Vector v => v.GetPart(filterFunc),
            XGaFloat64Bivector bv => bv.GetPart(filterFunc),
            XGaFloat64HigherKVector kv => kv.GetPart(filterFunc),
            _ => throw new InvalidOperationException()
        };
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVector GetPart(Func<double, bool> filterFunc)
    {
        return this switch
        {
            XGaFloat64Scalar s => s.GetPart(filterFunc),
            XGaFloat64Vector v => v.GetPart(filterFunc),
            XGaFloat64Bivector bv => bv.GetPart(filterFunc),
            XGaFloat64HigherKVector kv => kv.GetPart(filterFunc),
            _ => throw new InvalidOperationException()
        };
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVector GetPart(Func<IndexSet, double, bool> filterFunc)
    {
        return this switch
        {
            XGaFloat64Scalar s => s.GetPart(filterFunc),
            XGaFloat64Vector v => v.GetPart(filterFunc),
            XGaFloat64Bivector bv => bv.GetPart(filterFunc),
            XGaFloat64HigherKVector kv => kv.GetPart(filterFunc),
            _ => throw new InvalidOperationException()
        };
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64KVector RemoveSmallTerms(double tolerance = Float64Utils.DefaultTolerance)
    {
        return this switch
        {
            XGaFloat64Scalar s => s.RemoveSmallTerms(tolerance),
            XGaFloat64Vector v => v.RemoveSmallTerms(tolerance),
            XGaFloat64Bivector bv => bv.RemoveSmallTerms(tolerance),
            XGaFloat64HigherKVector kv => kv.RemoveSmallTerms(tolerance),
            _ => throw new InvalidOperationException()
        };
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
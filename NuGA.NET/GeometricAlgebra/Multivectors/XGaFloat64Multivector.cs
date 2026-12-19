using System.Collections;
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Text;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

/// <summary>
/// Abstract base of all sparse multivectors with <c>double</c> coefficients. A multivector is stored as a set of
/// (basis blade id, scalar) terms where the id is the <c>IndexSet</c> of the basis vectors of the blade;
/// only non-zero terms are stored, so the dimension of the underlying vector space is unbounded.
/// Concrete subclasses are the k-vectors (scalar, vector, bivector, higher k-vector), the graded
/// multivector (one k-vector per grade) and the uniform multivector (one dictionary of terms).
/// Instances are immutable; use the processor and the composers to create and combine them.
/// </summary>
public abstract partial class XGaFloat64Multivector :
    IReadOnlyCollection<KeyValuePair<IndexSet, double>>,
    IXGaFloat64Element
{
    /// <summary>
    /// Gets the multivector class name.
    /// </summary>
    public abstract string MultivectorClassName { get; }

    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public XGaFloat64Processor Processor { get; }

    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric
        => Processor;

    /// <summary>
    /// Gets a value indicating whether this object is Euclidean.
    /// </summary>
    public bool IsEuclidean
        => Metric.IsEuclidean;

    /// <summary>
    /// Gets a value indicating whether this object is non Euclidean.
    /// </summary>
    public bool IsNonEuclidean
        => Metric.IsNonEuclidean;

    /// <summary>
    /// The dimensions of the base vector space, dynamically determined from
    /// stored terms
    /// </summary>
    public int VSpaceDimensions
        => IsZero ? 0 : Ids.Max(id => id.VSpaceDimensions());

    /// <summary>
    /// The number of stored terms in this multivector
    /// </summary>
    public abstract int Count { get; }

    /// <summary>
    /// True if this is a zero multivector
    /// </summary>
    public abstract bool IsZero { get; }

    /// <summary>
    /// Get basis blades of all stored terms
    /// </summary>
    /// <value></value>
    public abstract IEnumerable<XGaBasisBlade> BasisBlades { get; }

    /// <summary>
    /// Get basis blade IDs of all stored terms
    /// </summary>
    public abstract IEnumerable<IndexSet> Ids { get; }

    /// <summary>
    /// Get scalars of all stored terms
    /// </summary>
    /// <value></value>
    public abstract IEnumerable<double> Scalars { get; }

    /// <summary>
    /// Get all stored terms as pairs of (BasisBlade ID, Scalar)
    /// </summary>
    /// <value></value>
    public abstract IEnumerable<KeyValuePair<IndexSet, double>> IdScalarPairs { get; }

    /// <summary>
    /// Get all stored terms as tuples of (BasisBlade ID, Scalar)
    /// </summary>
    /// <value></value>
    public IEnumerable<Tuple<IndexSet, double>> IdScalarTuples
        => IdScalarPairs.Select(p =>
            new Tuple<IndexSet, double>(p.Key, p.Value)
        );

    /// <summary>
    /// Get all stored terms as pairs of (BasisBlade, Scalar)
    /// </summary>
    /// <value></value>
    public abstract IEnumerable<KeyValuePair<XGaBasisBlade, double>> BasisScalarPairs { get; }

    /// <summary>
    /// The stored k-vector grades in this multivector
    /// </summary>
    public abstract IEnumerable<int> KVectorGrades { get; }

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    public double this[int index]
        => Scalar(index);

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    public double this[int index1, int index2]
        => Scalar(index1, index2);

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <param name="index3">The zero-based index of the third basis vector.</param>
    public double this[int index1, int index2, int index3]
        => Scalar(index1, index2, index3);

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    public double this[params int[] indexList]
        => Scalar(indexList);

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    public double this[IReadOnlyList<int> indexList]
        => Scalar(indexList);

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    public double this[IXGaSignedBasisBlade basisBlade]
        => Scalar(basisBlade);


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64Multivector</c> type.
    /// </summary>
    /// <param name="processor">The geometric algebra processor (defines the metric).</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    protected XGaFloat64Multivector(XGaFloat64Processor processor)
    {
        Processor = processor;
    }

    
    /// <summary>
    /// Compare ratio between number of stored terms and total number of
    /// GA terms for this multivector with given ratio
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsMultivectorSparsityLessThan(double sparsityRatio)
    {
        if (sparsityRatio is < 0 or > 1)
            throw new ArgumentOutOfRangeException(nameof(sparsityRatio));

        return Math.Log2(Count) - VSpaceDimensions < Math.Log2(sparsityRatio);
    }
    
    /// <summary>
    /// Compare ratio between number of stored terms and total number of
    /// GA terms for this multivector with given ratio
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsMultivectorSparsityMoreThan(double sparsityRatio)
    {
        if (sparsityRatio is < 0 or > 1)
            throw new ArgumentOutOfRangeException(nameof(sparsityRatio));

        return Math.Log2(Count) - VSpaceDimensions > Math.Log2(sparsityRatio);
    }


    /// <summary>
    /// Determines whether all coefficients of this element are zero within the given tolerance.
    /// </summary>
    /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsNearZero(double tolerance = Float64Utils.DefaultTolerance)
    {
        return IsZero ||
               Scalars.All(s => s.IsNearZero(tolerance));
    }

    /// <summary>
    /// Determines whether this object has same metric.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool HasSameMetric(XGaFloat64Multivector mv)
    {
        return Processor.HasSameSignature(mv.Processor);
    }

    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool IsValid();
    
    /// <summary>
    /// Determines whether this element only has a scalar (grade 0) part.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool IsScalar();

    /// <summary>
    /// Determines whether this object is vector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool IsVector();

    /// <summary>
    /// Determines whether this object is bivector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool IsBivector();

    /// <summary>
    /// Determines whether this object is trivector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool IsTrivector();

    /// <summary>
    /// Determines whether this object is k-vector.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool IsKVector(int grade);

    /// <summary>
    /// Determines whether this object is odd.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool IsOdd();

    /// <summary>
    /// Determines whether this object is odd.
    /// </summary>
    /// <param name="maxGrade">The max grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool IsOdd(int maxGrade);

    /// <summary>
    /// Determines whether this object is even.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool IsEven();

    /// <summary>
    /// Determines whether this object is even.
    /// </summary>
    /// <param name="maxGrade">The max grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool IsEven(int maxGrade);

    
    /// <summary>
    /// Check if multivector is in canonical form, where no two terms contain common
    /// basis vectors (multivector is decoupled into Euclidean-orthogonal subspaces).
    /// </summary>
    /// <returns>True if in canonical form</returns>
    public bool IsCanonical()
    {
        // Any single-term multivector is canonical
        if (Count <= 1)
            return true;

        // Check if all term subspaces are mutually orthogonal (no shared indices)
        var usedIndices = new HashSet<int>();
        foreach (var id in Ids)
        {
            // If any index was already used, planes are not orthogonal
            if (id.SetOverlaps(usedIndices))
                return false;

            foreach (var i in id)
                usedIndices.Add(i);
        }

        return true;
    }

    /// <summary>
    /// Check if multivector is in canonical form, where no two terms contain common
    /// basis vectors (multivector is decoupled into Euclidean-orthogonal subspaces).
    /// </summary>
    /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
    /// <returns>True if in canonical form</returns>
    public bool IsNearCanonical(double tolerance = Float64Utils.DefaultTolerance)
    {
        // Any single-term multivector is canonical
        if (Count <= 1)
            return true;

        // Check if all term subspaces are mutually orthogonal (no shared indices)
        var usedIndices = new HashSet<int>();
        foreach (var (id, scalar) in IdScalarPairs)
        {
            // Ignore near-zero terms
            if (scalar.IsNearZero(tolerance)) continue;

            // If any index was already used, planes are not orthogonal
            if (id.SetOverlaps(usedIndices))
                return false;

            foreach (var i in id)
                usedIndices.Add(i);
        }

        return true;
    }


    /// <summary>
    /// Gets the min grade.
    /// </summary>
    /// <returns>The min grade.</returns>
    public abstract int GetMinGrade();

    /// <summary>
    /// Gets the max grade.
    /// </summary>
    /// <returns>The max grade.</returns>
    public abstract int GetMaxGrade();

    /// <summary>
    /// Determines whether this object contains key.
    /// </summary>
    /// <param name="key">The key.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool ContainsKey(IndexSet key);

    /// <summary>
    /// Tries to the get value.
    /// </summary>
    /// <param name="key">The key.</param>
    /// <param name="value">The value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetValue(IndexSet key, out double value)
    {
        return TryGetBasisBladeScalarValue(key, out value);
    }

    /// <summary>
    /// The number of stored k-vectors in this multivector
    /// </summary>
    public abstract int GetKVectorCount();


    /// <summary>
    /// Get the scalar coefficient associated with the basis scalar term
    /// </summary>
    /// <returns>The resulting double.</returns>
    public abstract double Scalar();

    /// <summary>
    /// Computes the scalar.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting double.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double Scalar(int index)
    {
        return Scalar(
            Metric.BasisVector(index)
        );
    }

    /// <summary>
    /// Computes the scalar.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The resulting double.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double Scalar(int index1, int index2)
    {
        return Scalar(
            Metric.Op(index1, index2)
        );
    }

    /// <summary>
    /// Computes the scalar.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <param name="index3">The zero-based index of the third basis vector.</param>
    /// <returns>The resulting double.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double Scalar(int index1, int index2, int index3)
    {
        return Scalar(
            Metric.Op(index1, index2, index3)
        );
    }

    /// <summary>
    /// Computes the scalar.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <returns>The resulting double.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double Scalar(params int[] indexList)
    {
        return Scalar(
            Metric.Op(indexList)
        );
    }

    /// <summary>
    /// Computes the scalar.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <returns>The resulting double.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double Scalar(IReadOnlyList<int> indexList)
    {
        return Scalar(
            Metric.Op(indexList)
        );
    }

    /// <summary>
    /// Computes the scalar.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns>The resulting double.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double Scalar(IXGaSignedBasisBlade basisBlade)
    {
        return basisBlade.IsZero
            ? 0d
            : basisBlade.IsPositive
                ? GetBasisBladeScalar(basisBlade.Id)
                : -GetBasisBladeScalar(basisBlade.Id);
    }


    /// <summary>
    /// Tries to the get basis blade scalar value.
    /// </summary>
    /// <param name="basisBlade">The basis blade.</param>
    /// <param name="scalar">The scalar value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool TryGetBasisBladeScalarValue(IndexSet basisBlade, out double scalar);

    /// <summary>
    /// Tries to the get scalar value.
    /// </summary>
    /// <param name="scalar">The scalar value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool TryGetScalarValue(out double scalar);

    /// <summary>
    /// Tries to the get scalar value.
    /// </summary>
    /// <param name="scalar">The scalar value.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetScalarValue(out double scalar, int index)
    {
        return TryGetScalarValue(
            out scalar,
            Metric.BasisVector(index)
        );
    }

    /// <summary>
    /// Tries to the get scalar value.
    /// </summary>
    /// <param name="scalar">The scalar value.</param>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetScalarValue(out double scalar, int index1, int index2)
    {
        return TryGetScalarValue(
            out scalar,
            Metric.Op(index1, index2)
        );
    }

    /// <summary>
    /// Tries to the get scalar value.
    /// </summary>
    /// <param name="scalar">The scalar value.</param>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <param name="index3">The zero-based index of the third basis vector.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetScalarValue(out double scalar, int index1, int index2, int index3)
    {
        return TryGetScalarValue(
            out scalar,
            Metric.Op(index1, index2, index3)
        );
    }

    /// <summary>
    /// Tries to the get scalar value.
    /// </summary>
    /// <param name="scalar">The scalar value.</param>
    /// <param name="indexList">The index list.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetScalarValue(out double scalar, params int[] indexList)
    {
        return TryGetScalarValue(
            out scalar,
            Metric.Op(indexList)
        );
    }

    /// <summary>
    /// Tries to the get scalar value.
    /// </summary>
    /// <param name="scalar">The scalar value.</param>
    /// <param name="indexList">The index list.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetScalarValue(out double scalar, IReadOnlyList<int> indexList)
    {
        return TryGetScalarValue(
            out scalar,
            Metric.Op(indexList)
        );
    }

    /// <summary>
    /// Tries to the get scalar value.
    /// </summary>
    /// <param name="scalar">The scalar value.</param>
    /// <param name="basisBlade">The basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetScalarValue(out double scalar, IXGaSignedBasisBlade basisBlade)
    {
        if (!basisBlade.IsZero && TryGetBasisBladeScalarValue(basisBlade.Id, out scalar))
        {
            if (basisBlade.IsNegative)
                scalar = -scalar;

            return true;
        }

        scalar = 0d;
        return false;
    }


    /// <summary>
    /// Get all stored terms as (Id, Scalar) records for constructing a column
    /// vector array for this multivector
    /// </summary>
    /// <returns>The multivector array items.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerable<KeyValuePair<ulong, double>> GetMultivectorArrayItems()
    {
        return IdScalarPairs
            .OrderBy(p => p.Key.Count)
            .ThenBy(p => p.Key)
            .Select(term =>
                new KeyValuePair<ulong, double>(
                    term.Key.ToUInt64(),
                    term.Value
                )
            );
    }


    /// <summary>
    /// Get the scalar coefficient associated with a basis blade term
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The basis blade scalar.</returns>
    public abstract double GetBasisBladeScalar(IndexSet basisBladeId);
    

    /// <summary>
    /// The span of a multivector.
    /// See: 'Computation of Minimal Polynomials and Multivector Inverses in
    /// non-Degenerate Clifford Algebras'
    /// </summary>
    /// <returns>The basis span.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IndexSet GetBasisSpan()
    {
        return IndexSet.Create(
            Ids.SelectMany(id => id), 
            false
        );
    }

    /// <summary>
    /// Gets the stored k-vector grades.
    /// </summary>
    /// <returns>The stored k-vector grades.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IndexSet GetStoredKVectorGrades()
    {
        return IndexSet.Create(KVectorGrades, false);
    }


    /// <summary>
    /// Determines whether this object contains scalar part.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool ContainsScalarPart();

    /// <summary>
    /// Determines whether this object contains vector part.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool ContainsVectorPart();

    /// <summary>
    /// Determines whether this object contains bivector part.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool ContainsBivectorPart();

    /// <summary>
    /// Determines whether this object contains k-vector part.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool ContainsKVectorPart(int grade);

    /// <summary>
    /// Determines whether this object contains odd part.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool ContainsOddPart();

    /// <summary>
    /// Determines whether this object contains odd part.
    /// </summary>
    /// <param name="maxGrade">The max grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool ContainsOddPart(int maxGrade);

    /// <summary>
    /// Determines whether this object contains even part.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool ContainsEvenPart();

    /// <summary>
    /// Determines whether this object contains even part.
    /// </summary>
    /// <param name="maxGrade">The max grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool ContainsEvenPart(int maxGrade);


    /// <summary>
    /// Gets the scalar part of this element.
    /// </summary>
    /// <returns>The scalar part.</returns>
    public abstract XGaFloat64Scalar GetScalarPart();

    /// <summary>
    /// Gets the vector part of this element.
    /// </summary>
    /// <returns>The vector part.</returns>
    public abstract XGaFloat64Vector GetVectorPart();

    /// <summary>
    /// Gets the vector part of this element.
    /// </summary>
    /// <param name="filterFunc">A predicate selecting the pairs of basis blades that contribute to the result.</param>
    /// <returns>The vector part.</returns>
    public abstract XGaFloat64Vector GetVectorPart(Func<int, bool> filterFunc);

    /// <summary>
    /// Gets the vector part of this element.
    /// </summary>
    /// <param name="filterFunc">A predicate selecting the pairs of basis blades that contribute to the result.</param>
    /// <returns>The vector part.</returns>
    public abstract XGaFloat64Vector GetVectorPart(Func<double, bool> filterFunc);

    /// <summary>
    /// Gets the vector part of this element.
    /// </summary>
    /// <param name="filterFunc">A predicate selecting the pairs of basis blades that contribute to the result.</param>
    /// <returns>The vector part.</returns>
    public abstract XGaFloat64Vector GetVectorPart(Func<int, double, bool> filterFunc);

    /// <summary>
    /// Gets the bivector part of this element.
    /// </summary>
    /// <returns>The bivector part.</returns>
    public abstract XGaFloat64Bivector GetBivectorPart();

    /// <summary>
    /// Gets the higher k-vector part of this element.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The higher k-vector part.</returns>
    public abstract XGaFloat64HigherKVector GetHigherKVectorPart(int grade);

    /// <summary>
    /// Gets the k-vector part of this element.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The k-vector part.</returns>
    public abstract XGaFloat64KVector GetKVectorPart(int grade);

    /// <summary>
    /// Gets the first k-vector part of this element.
    /// </summary>
    /// <returns>The first k-vector part.</returns>
    public abstract XGaFloat64KVector GetFirstKVectorPart();

    /// <summary>
    /// Gets the even part of this element.
    /// </summary>
    /// <returns>The even part.</returns>
    public abstract XGaFloat64Multivector GetEvenPart();

    /// <summary>
    /// Gets the even part of this element.
    /// </summary>
    /// <param name="maxGrade">The max grade.</param>
    /// <returns>The even part.</returns>
    public abstract XGaFloat64Multivector GetEvenPart(int maxGrade);

    /// <summary>
    /// Gets the odd part of this element.
    /// </summary>
    /// <returns>The odd part.</returns>
    public abstract XGaFloat64Multivector GetOddPart();

    /// <summary>
    /// Gets the odd part of this element.
    /// </summary>
    /// <param name="maxGrade">The max grade.</param>
    /// <returns>The odd part.</returns>
    public abstract XGaFloat64Multivector GetOddPart(int maxGrade);

    /// <summary>
    /// Gets the k-vector parts.
    /// </summary>
    /// <returns>The k-vector parts.</returns>
    public abstract IEnumerable<XGaFloat64KVector> GetKVectorParts();


    /// <summary>
    /// Gets the part of this element.
    /// </summary>
    /// <param name="filterFunc">A predicate selecting the pairs of basis blades that contribute to the result.</param>
    /// <returns>The part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public abstract XGaFloat64Multivector GetPart(Func<IndexSet, bool> filterFunc);
    //{
    //    return this switch
    //    {
    //        XGaFloat64Scalar s => s.GetPart(filterFunc),
    //        XGaFloat64Vector v => v.GetPart(filterFunc),
    //        XGaFloat64Bivector bv => bv.GetPart(filterFunc),
    //        XGaFloat64HigherKVector kv => kv.GetPart(filterFunc),
    //        XGaFloat64GradedMultivector mv1 => mv1.GetPart(filterFunc),
    //        XGaFloat64UniformMultivector mv1 => mv1.GetPart(filterFunc),
    //        _ => throw new InvalidOperationException()
    //    };
    //}

    /// <summary>
    /// Gets the part of this element.
    /// </summary>
    /// <param name="filterFunc">A predicate selecting the pairs of basis blades that contribute to the result.</param>
    /// <returns>The part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public abstract XGaFloat64Multivector GetPart(Func<double, bool> filterFunc);
    //{
    //    return this switch
    //    {
    //        XGaFloat64Scalar s => s.GetPart(filterFunc),
    //        XGaFloat64Vector v => v.GetPart(filterFunc),
    //        XGaFloat64Bivector bv => bv.GetPart(filterFunc),
    //        XGaFloat64HigherKVector kv => kv.GetPart(filterFunc),
    //        XGaFloat64GradedMultivector mv1 => mv1.GetPart(filterFunc),
    //        XGaFloat64UniformMultivector mv1 => mv1.GetPart(filterFunc),
    //        _ => throw new InvalidOperationException()
    //    };
    //}

    /// <summary>
    /// Gets the part of this element.
    /// </summary>
    /// <param name="filterFunc">A predicate selecting the pairs of basis blades that contribute to the result.</param>
    /// <returns>The part.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public abstract XGaFloat64Multivector GetPart(Func<IndexSet, double, bool> filterFunc);
    //{
    //    return this switch
    //    {
    //        XGaFloat64Scalar s => s.GetPart(filterFunc),
    //        XGaFloat64Vector v => v.GetPart(filterFunc),
    //        XGaFloat64Bivector bv => bv.GetPart(filterFunc),
    //        XGaFloat64HigherKVector kv => kv.GetPart(filterFunc),
    //        XGaFloat64GradedMultivector mv1 => mv1.GetPart(filterFunc),
    //        XGaFloat64UniformMultivector mv1 => mv1.GetPart(filterFunc),
    //        _ => throw new InvalidOperationException()
    //    };
    //}

    /// <summary>
    /// Gets the scalar bivector parts.
    /// </summary>
    /// <returns>The scalar bivector parts.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Tuple<XGaFloat64Scalar, XGaFloat64Bivector> GetScalarBivectorParts()
    {
        return new Tuple<XGaFloat64Scalar, XGaFloat64Bivector>(
            GetScalarPart(),
            GetBivectorPart()
        );
    }

    /// <summary>
    /// Gets the even odd parts.
    /// </summary>
    /// <returns>The even odd parts.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Tuple<XGaFloat64Multivector, XGaFloat64Multivector> GetEvenOddParts()
    {
        return new Tuple<XGaFloat64Multivector, XGaFloat64Multivector>(
            GetEvenPart(),
            GetOddPart()
        );
    }

    /// <summary>
    /// Gets the even odd parts.
    /// </summary>
    /// <param name="maxGrade">The max grade.</param>
    /// <returns>The even odd parts.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Tuple<XGaFloat64Multivector, XGaFloat64Multivector> GetEvenOddParts(int maxGrade)
    {
        return new Tuple<XGaFloat64Multivector, XGaFloat64Multivector>(
            GetEvenPart(maxGrade),
            GetOddPart(maxGrade)
        );
    }


    /// <summary>
    /// Gets the min scalar magnitude id scalar.
    /// </summary>
    /// <returns>The min scalar magnitude id scalar.</returns>
    public Tuple<IndexSet, double> GetMinScalarMagnitudeIdScalar()
    {
        if (IsZero)
            throw new InvalidOperationException();

        var (minValueId, minValue) = IdScalarPairs.First();
        minValue = minValue.Abs();

        foreach (var (id, scalar) in IdScalarPairs)
        {
            var absNumber = scalar.Abs();

            if (absNumber >= minValue) continue;

            minValue = absNumber;
            minValueId = id;
        }

        return new Tuple<IndexSet, double>(minValueId, minValue);
    }

    

    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IEnumerator<KeyValuePair<IndexSet, double>> GetEnumerator()
    {
        return IdScalarPairs.GetEnumerator();
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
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
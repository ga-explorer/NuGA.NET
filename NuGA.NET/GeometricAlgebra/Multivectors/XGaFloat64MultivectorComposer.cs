using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Text;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

/// <summary>
/// A mutable builder that accumulates terms and produces a multivector. Composers are the low-level engine behind all products and sums.
/// </summary>
public abstract class XGaFloat64MultivectorComposer(XGaFloat64Processor processor) :
    IXGaFloat64Element
{
    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric
        => Processor;

    /// <summary>
    /// Gets the geometric algebra processor that created this object (defines the metric and term storage).
    /// </summary>
    public XGaFloat64Processor Processor { get; } = processor;

    /// <summary>
    /// Gets the ids of the basis blades of the stored terms.
    /// </summary>
    public abstract IEnumerable<IndexSet> Ids { get; }
    
    /// <summary>
    /// Gets the scalar coefficients of the stored terms.
    /// </summary>
    public abstract IEnumerable<double> Scalars { get; }

    /// <summary>
    /// Gets the stored (basis blade id, scalar) terms.
    /// </summary>
    public abstract IEnumerable<KeyValuePair<IndexSet, double>> IdScalarPairs { get; }
    
    /// <summary>
    /// Gets the basis scalar pairs.
    /// </summary>
    public IEnumerable<KeyValuePair<XGaBasisBlade, double>> BasisScalarPairs
        => IdScalarPairs.Select(p =>
            new KeyValuePair<XGaBasisBlade, double>(
                Metric.BasisBlade(p.Key),
                p.Value
            )
        );
    
    /// <summary>
    /// Gets the k-vector grades.
    /// </summary>
    public abstract IEnumerable<int> KVectorGrades { get; }

    /// <summary>
    /// Gets a value indicating whether this object is exactly zero (has no stored terms).
    /// </summary>
    public abstract bool IsZero { get; }

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    public double this[params int[] indexList]
    {
        get => GetTermScalarValue(indexList);
        set => SetTerm(indexList, value);
    }

    /// <summary>
    /// Gets the item at the given key.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    public double this[IndexSet id]
    {
        get => GetTermScalarValue(id);
        set => SetTerm(id, value);
    }


    /// <summary>
    /// Determines whether this object is in a valid state (all scalars finite and structural invariants hold).
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public abstract bool IsValid();

    
    /// <summary>
    /// Gets the basis span.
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
        return IndexSet.Create(
            KVectorGrades, 
            false
        );
    }


    /// <summary>
    /// Removes the vector term.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64MultivectorComposer RemoveVectorTerm(int index)
    {
        var id = index.ToUnitIndexSet();

        return RemoveTerm(id);
    }

    /// <summary>
    /// Removes the bivector term.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64MultivectorComposer RemoveBivectorTerm(int index1, int index2)
    {
        return index1.TryGetBasisBivectorIdSign(index2, out var id, out _) 
            ? RemoveTerm(id)
            : this;
    }

    /// <summary>
    /// Removes the term.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public virtual XGaFloat64MultivectorComposer RemoveTerm(params int[] indexList)
    {
        return indexList.TryGetBasisBladeIdSign(out var id, out _) 
            ? RemoveTerm(id)
            : this;
    }

    /// <summary>
    /// Removes the term.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public abstract XGaFloat64MultivectorComposer RemoveTerm(IndexSet id);


    /// <summary>
    /// Gets the scalar term scalar value.
    /// </summary>
    /// <returns>The scalar term scalar value.</returns>
    public abstract double GetScalarTermScalarValue();

    /// <summary>
    /// Gets the vector term scalar value.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The vector term scalar value.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetVectorTermScalarValue(int index)
    {
        var id = index.ToUnitIndexSet();

        return GetTermScalarValue(id);
    }

    /// <summary>
    /// Gets the bivector term scalar value.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The bivector term scalar value.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetBivectorTermScalarValue(int index1, int index2)
    {
        return index1.TryGetBasisBivectorIdSign(index2, out var id, out var sign) 
            ? sign * GetTermScalarValue(id) : 0d;
    }

    /// <summary>
    /// Gets the term scalar value.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <returns>The term scalar value.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public double GetTermScalarValue(params int[] indexList)
    {
        return indexList.TryGetBasisBladeIdSign(out var id, out var sign) 
            ? sign * GetTermScalarValue(id) : 0d;
    }
    
    /// <summary>
    /// Gets the term scalar value.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The term scalar value.</returns>
    public abstract double GetTermScalarValue(IndexSet id);

    
    /// <summary>
    /// Sets the scalar term.
    /// </summary>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public abstract XGaFloat64MultivectorComposer SetScalarTerm(double scalarValue);

    /// <summary>
    /// Sets the vector term.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public virtual XGaFloat64MultivectorComposer SetVectorTerm(int index, double scalarValue)
    {
        var id = index.ToUnitIndexSet();

        return SetTerm(id, scalarValue);
    }

    /// <summary>
    /// Sets the bivector term.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public virtual XGaFloat64MultivectorComposer SetBivectorTerm(int index1, int index2, double scalarValue)
    {
        return index1.TryGetBasisBivectorIdSign(index2, out var id, out var sign) 
            ? SetTerm(id, scalarValue * sign) 
            : this;
    }

    /// <summary>
    /// Sets the term.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public virtual XGaFloat64MultivectorComposer SetTerm(int[] indexList, double scalarValue)
    {
        return indexList.TryGetBasisBladeIdSign(out var id, out var sign) 
            ? SetTerm(id, scalarValue * sign) 
            : this;
    }
    
    /// <summary>
    /// Sets the term.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public abstract XGaFloat64MultivectorComposer SetTerm(IndexSet id, double scalarValue);


    /// <summary>
    /// Adds the scalar term.
    /// </summary>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public abstract XGaFloat64MultivectorComposer AddScalarTerm(double scalarValue);

    /// <summary>
    /// Adds the vector term.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public virtual XGaFloat64MultivectorComposer AddVectorTerm(int index, double scalarValue)
    {
        var id = index.ToUnitIndexSet();

        return AddTerm(id, scalarValue);
    }

    /// <summary>
    /// Adds the bivector term.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public virtual XGaFloat64MultivectorComposer AddBivectorTerm(int index1, int index2, double scalarValue)
    {
        return index1.TryGetBasisBivectorIdSign(index2, out var id, out var sign) 
            ? AddTerm(id, scalarValue * sign) 
            : this;
    }

    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public virtual XGaFloat64MultivectorComposer AddTerm(int[] indexList, double scalarValue)
    {
        return indexList.TryGetBasisBladeIdSign(out var id, out var sign) 
            ? AddTerm(id, scalarValue * sign) 
            : this;
    }
    
    /// <summary>
    /// Adds the term.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public abstract XGaFloat64MultivectorComposer AddTerm(IndexSet id, double scalarValue);

    
    /// <summary>
    /// Subtracts the scalar term.
    /// </summary>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public abstract XGaFloat64MultivectorComposer SubtractScalarTerm(double scalarValue);

    /// <summary>
    /// Subtracts the vector term.
    /// </summary>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public virtual XGaFloat64MultivectorComposer SubtractVectorTerm(int index, double scalarValue)
    {
        var id = index.ToUnitIndexSet();

        return SubtractTerm(id, scalarValue);
    }

    /// <summary>
    /// Subtracts the bivector term.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public virtual XGaFloat64MultivectorComposer SubtractBivectorTerm(int index1, int index2, double scalarValue)
    {
        return index1.TryGetBasisBivectorIdSign(index2, out var id, out var sign) 
            ? SubtractTerm(id, scalarValue * sign) 
            : this;
    }

    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public virtual XGaFloat64MultivectorComposer SubtractTerm(int[] indexList, double scalarValue)
    {
        return indexList.TryGetBasisBladeIdSign(out var id, out var sign) 
            ? SubtractTerm(id, scalarValue * sign) 
            : this;
    }
    
    /// <summary>
    /// Subtracts the term.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="scalarValue">The scalar value.</param>
    /// <returns>This composer, to allow call chaining.</returns>
    public abstract XGaFloat64MultivectorComposer SubtractTerm(IndexSet id, double scalarValue);
    
    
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
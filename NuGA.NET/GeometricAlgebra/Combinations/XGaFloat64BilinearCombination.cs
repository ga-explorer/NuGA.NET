using System.Collections;
using System.Collections.Immutable;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Combinations;

/// <summary>
/// Represents a bilinear combination.
/// </summary>
public class XGaFloat64BilinearCombination : 
    IReadOnlyCollection<XGaFloat64BilinearCombinationTerm>, 
    IXGaLinearCombination
{
    private readonly Dictionary<Triplet<IndexSet>, XGaFloat64BilinearCombinationTerm> _termList;


    /// <summary>
    /// Gets a value indicating whether this object assume equal inputs.
    /// </summary>
    public bool AssumeEqualInputs { get; }

    /// <summary>
    /// Gets the number of stored (non-zero) terms.
    /// </summary>
    public int Count
        => _termList.Count;

    /// <summary>
    /// Gets a value indicating whether this object is empty.
    /// </summary>
    public bool IsEmpty
        => _termList.Count == 0;


    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64BilinearCombination</c> type.
    /// </summary>
    /// <param name="assumeEqualInputs">The assume equal inputs.</param>
    public XGaFloat64BilinearCombination(bool assumeEqualInputs)
    {
        AssumeEqualInputs = assumeEqualInputs;
        _termList = new Dictionary<Triplet<IndexSet>, XGaFloat64BilinearCombinationTerm>();
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64BilinearCombination</c> type.
    /// </summary>
    /// <param name="assumeEqualInputs">The assume equal inputs.</param>
    /// <param name="termList">The term list.</param>
    public XGaFloat64BilinearCombination(bool assumeEqualInputs, Dictionary<Triplet<IndexSet>, XGaFloat64BilinearCombinationTerm> termList)
    {
        AssumeEqualInputs = assumeEqualInputs;
        _termList = termList;
    }

    
    /// <summary>
    /// Determines whether this object is output scalar.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public bool IsOutputScalar()
    {
        return !IsEmpty && 
               _termList.Values.All(
                   term => term.OutputBasisBladeGrade == 0
               );
    }
    
    /// <summary>
    /// Determines whether this object is output vector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public bool IsOutputVector()
    {
        return !IsEmpty && 
               _termList.Values.All(
                   term => term.OutputBasisBladeGrade == 1
               );
    }
    
    /// <summary>
    /// Determines whether this object is output bivector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public bool IsOutputBivector()
    {
        return !IsEmpty && 
               _termList.Values.All(
                   term => term.OutputBasisBladeGrade == 2
               );
    }

    /// <summary>
    /// Determines whether this object is output k-vector.
    /// </summary>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public bool IsOutputKVector()
    {
        if (IsEmpty) return false;

        var grade = 
            _termList.Values.First().OutputBasisBladeGrade;

        return _termList.Values.All(
            term => term.OutputBasisBladeGrade == grade
        );
    }

    /// <summary>
    /// Determines whether this object is output k-vector.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    public bool IsOutputKVector(int grade)
    {
        return !IsEmpty && 
               _termList.Values.All(
                   term => term.OutputBasisBladeGrade == grade
               );
    }

    /// <summary>
    /// Sets the given operand.
    /// </summary>
    /// <param name="term">The (basis blade id, scalar) term.</param>
    /// <returns>The resulting bilinear combination.</returns>
    public XGaFloat64BilinearCombination Set(XGaFloat64BilinearCombinationTerm term)
    {
        var key = 
            term.GetUniqueKey(AssumeEqualInputs);

        if (term.IsInputScalarZero)
            _termList.Remove(key);

        else if (_termList.TryGetValue(key, out var oldTerm))
            oldTerm.InputScalar = term.InputScalar;

        else
            _termList.Add(key, term);

        return this;
    }

    /// <summary>
    /// Adds the given operand to this element.
    /// </summary>
    /// <param name="term">The (basis blade id, scalar) term.</param>
    /// <returns>The resulting bilinear combination.</returns>
    public XGaFloat64BilinearCombination Add(XGaFloat64BilinearCombinationTerm term)
    {
        if (term.IsInputScalarZero)
            return this;

        var key = 
            term.GetUniqueKey(AssumeEqualInputs);

        if (_termList.TryGetValue(key, out var oldTerm))
        {
            oldTerm.InputScalar += term.InputScalar;

            if (oldTerm.IsInputScalarZero)
                _termList.Remove(key);
        }
        else
        {
            _termList.Add(key, term);
        }

        return this;
    }

    /// <summary>
    /// Adds the given operand to this element.
    /// </summary>
    /// <param name="termList">The term list.</param>
    /// <returns>The resulting bilinear combination.</returns>
    public XGaFloat64BilinearCombination Add(IEnumerable<XGaFloat64BilinearCombinationTerm> termList)
    {
        foreach (var term in termList)
            Add(term);

        return this;
    }

    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="inputScalar">The input scalar.</param>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="input1BasisBladeId">The input 1 basis blade id.</param>
    /// <param name="input2BasisBladeId">The input 2 basis blade id.</param>
    /// <param name="outputBasisBladeId">The output basis blade id.</param>
    /// <returns>The resulting bilinear combination.</returns>
    public XGaFloat64BilinearCombination Add(Float64Scalar inputScalar, XGaMetric metric, IndexSet input1BasisBladeId, IndexSet input2BasisBladeId, IndexSet outputBasisBladeId)
    {
        var term = XGaFloat64BilinearCombinationTerm.Create(
            inputScalar,
            metric,
            input1BasisBladeId,
            input2BasisBladeId,
            outputBasisBladeId
        );

        return Add(term);
    }

    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="input1BasisBlade">The input 1 basis blade.</param>
    /// <param name="input2BasisBlade">The input 2 basis blade.</param>
    /// <param name="outputBasisBlade">The output basis blade.</param>
    /// <returns>The resulting bilinear combination.</returns>
    public XGaFloat64BilinearCombination Add(XGaBasisBlade input1BasisBlade, XGaBasisBlade input2BasisBlade, IXGaSignedBasisBlade outputBasisBlade)
    {
        var term = XGaFloat64BilinearCombinationTerm.Create(
            input1BasisBlade,
            input2BasisBlade,
            outputBasisBlade
        );

        return Add(term);
    }

    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="inputScalar">The input scalar.</param>
    /// <param name="input1BasisBlade">The input 1 basis blade.</param>
    /// <param name="input2BasisBlade">The input 2 basis blade.</param>
    /// <param name="outputBasisBlade">The output basis blade.</param>
    /// <returns>The resulting bilinear combination.</returns>
    public XGaFloat64BilinearCombination Add(Float64Scalar inputScalar, XGaBasisBlade input1BasisBlade, XGaBasisBlade input2BasisBlade, XGaBasisBlade outputBasisBlade)
    {
        var term = XGaFloat64BilinearCombinationTerm.Create(
            inputScalar,
            input1BasisBlade,
            input2BasisBlade,
            outputBasisBlade
        );

        return Add(term);
    }

    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="input1BasisBlade">The input 1 basis blade.</param>
    /// <param name="input2BasisBlade">The input 2 basis blade.</param>
    /// <param name="outputMultivector">The output multivector.</param>
    /// <returns>The resulting bilinear combination.</returns>
    public XGaFloat64BilinearCombination Add(XGaBasisBlade input1BasisBlade, XGaBasisBlade input2BasisBlade, XGaFloat64Multivector outputMultivector)
    {
        foreach (var (id, scalar) in outputMultivector)
        {
            var term = XGaFloat64BilinearCombinationTerm.Create(
                scalar,
                input1BasisBlade.Metric,
                input1BasisBlade.Id,
                input2BasisBlade.Id,
                id
            );

            Add(term);
        }

        return this;
    }

    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="input1BasisBladeList">The input 1 basis blade list.</param>
    /// <param name="input2BasisBladeList">The input 2 basis blade list.</param>
    /// <param name="basisMapFunc">The basis map func.</param>
    /// <returns>The resulting bilinear combination.</returns>
    public XGaFloat64BilinearCombination Add(IEnumerable<XGaBasisBlade> input1BasisBladeList, IReadOnlyCollection<XGaBasisBlade> input2BasisBladeList, Func<XGaBasisBlade, XGaBasisBlade, IXGaSignedBasisBlade> basisMapFunc)
    {
        foreach (var input1BasisBlade in input1BasisBladeList)
            foreach (var input2BasisBlade in input2BasisBladeList)
            {
                Add(
                    input1BasisBlade,
                    input2BasisBlade,
                    basisMapFunc(input1BasisBlade, input2BasisBlade)
                );
            }

        return this;
    }

    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="input1BasisBladeList">The input 1 basis blade list.</param>
    /// <param name="input2BasisBladeList">The input 2 basis blade list.</param>
    /// <param name="basisMapFunc">The basis map func.</param>
    /// <returns>The resulting bilinear combination.</returns>
    public XGaFloat64BilinearCombination Add(IEnumerable<XGaBasisBlade> input1BasisBladeList, IReadOnlyCollection<XGaBasisBlade> input2BasisBladeList, Func<XGaBasisBlade, XGaBasisBlade, XGaFloat64Multivector> basisMapFunc)
    {
        foreach (var input1BasisBlade in input1BasisBladeList)
            foreach (var input2BasisBlade in input2BasisBladeList)
            {
                Add(
                    input1BasisBlade,
                    input2BasisBlade,
                    basisMapFunc(input1BasisBlade, input2BasisBlade)
                );
            }

        return this;
    }

    /// <summary>
    /// Gets the input basis blade IDs.
    /// </summary>
    /// <returns>The input basis blade IDs.</returns>
    public ImmutableSortedSet<IndexSet> GetInputBasisBladeIDs()
    {
        return _termList
            .Values
            .Select(term => term.Input1BasisBladeId)
            .Concat(_termList.Values.Select(term => term.Input2BasisBladeId))
            .ToImmutableSortedSet();
    }

    /// <summary>
    /// Gets the input 1 basis blade IDs.
    /// </summary>
    /// <returns>The input 1 basis blade IDs.</returns>
    public ImmutableSortedSet<IndexSet> GetInput1BasisBladeIDs()
    {
        if (AssumeEqualInputs)
            return GetInputBasisBladeIDs();

        return _termList
            .Values
            .Select(term => term.Input1BasisBladeId)
            .ToImmutableSortedSet();
    }

    /// <summary>
    /// Gets the input 2 basis blade IDs.
    /// </summary>
    /// <returns>The input 2 basis blade IDs.</returns>
    public ImmutableSortedSet<IndexSet> GetInput2BasisBladeIDs()
    {
        if (AssumeEqualInputs)
            return GetInputBasisBladeIDs();

        return _termList
            .Values
            .Select(term => term.Input2BasisBladeId)
            .ToImmutableSortedSet();
    }

    /// <summary>
    /// Gets the output basis blade IDs.
    /// </summary>
    /// <returns>The output basis blade IDs.</returns>
    public ImmutableSortedSet<IndexSet> GetOutputBasisBladeIDs()
    {
        return _termList
            .Values
            .Select(term => term.OutputBasisBladeId)
            .ToImmutableSortedSet();
    }

    /// <summary>
    /// Gets the input basis blade grades.
    /// </summary>
    /// <returns>The input basis blade grades.</returns>
    public IndexSet GetInputBasisBladeGrades()
    {
        return _termList
            .Values
            .Select(term => term.Input1BasisBladeGrade)
            .Concat(_termList.Values.Select(term => term.Input2BasisBladeGrade))
            .ToIndexSet(false);
    }

    /// <summary>
    /// Gets the input 1 basis blade grades.
    /// </summary>
    /// <returns>The input 1 basis blade grades.</returns>
    public IndexSet GetInput1BasisBladeGrades()
    {
        if (AssumeEqualInputs)
            return GetInputBasisBladeGrades();

        return _termList
            .Values
            .Select(term => term.Input1BasisBladeGrade)
            .ToIndexSet(false);
    }

    /// <summary>
    /// Gets the input 2 basis blade grades.
    /// </summary>
    /// <returns>The input 2 basis blade grades.</returns>
    public IndexSet GetInput2BasisBladeGrades()
    {
        if (AssumeEqualInputs)
            return GetInputBasisBladeGrades();

        return _termList
            .Values
            .Select(term => term.Input2BasisBladeGrade)
            .ToIndexSet(false);
    }

    /// <summary>
    /// Gets the output basis blade grades.
    /// </summary>
    /// <returns>The output basis blade grades.</returns>
    public IndexSet GetOutputBasisBladeGrades()
    {
        return _termList
            .Values
            .Select(term => term.OutputBasisBladeGrade)
            .ToIndexSet(false);
    }

    /// <summary>
    /// Gets the sub combination with output id.
    /// </summary>
    /// <param name="outputBasisBladeId">The output basis blade id.</param>
    /// <returns>The sub combination with output id.</returns>
    public XGaFloat64BilinearCombination GetSubCombinationWithOutputId(IndexSet outputBasisBladeId)
    {
        var termList =
            _termList
                .Where(p => p.Value.OutputBasisBladeId.Equals(outputBasisBladeId))
                .ToDictionary(
                    p => p.Key,
                    p => p.Value
                );

        return new XGaFloat64BilinearCombination(AssumeEqualInputs, termList);
    }

    /// <summary>
    /// Gets the sub combination.
    /// </summary>
    /// <param name="termFilter">The term filter.</param>
    /// <returns>The sub combination.</returns>
    public XGaFloat64BilinearCombination GetSubCombination(Func<XGaFloat64BilinearCombinationTerm, bool> termFilter)
    {
        var termList =
            _termList
                .Where(p => termFilter(p.Value))
                .ToDictionary(
                    p => p.Key,
                    p => p.Value
                );

        return new XGaFloat64BilinearCombination(AssumeEqualInputs, termList);
    }

    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    public IEnumerator<XGaFloat64BilinearCombinationTerm> GetEnumerator()
    {
        return _termList
            .Values
            .GetEnumerator();
    }

    IEnumerator IEnumerable.GetEnumerator()
    {
        return GetEnumerator();
    }
}
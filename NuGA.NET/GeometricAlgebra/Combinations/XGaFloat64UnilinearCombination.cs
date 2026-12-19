using System.Collections;
using System.Collections.Immutable;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.Float64.LinearMaps.SpaceND;
using NuGA.NET.LinearAlgebra.Float64.Vectors.SpaceND;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Combinations;

/// <summary>
/// Represents an unilinear combination.
/// </summary>
public class XGaFloat64UnilinearCombination : 
    IReadOnlyCollection<XGaFloat64UnilinearCombinationTerm>,
    IXGaLinearCombination
{
    private readonly Dictionary<Pair<IndexSet>, XGaFloat64UnilinearCombinationTerm> _termList;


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
    /// Initializes a new instance of the <c>XGaFloat64UnilinearCombination</c> type.
    /// </summary>
    public XGaFloat64UnilinearCombination()
    {
        _termList = new Dictionary<Pair<IndexSet>, XGaFloat64UnilinearCombinationTerm>();
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64UnilinearCombination</c> type.
    /// </summary>
    /// <param name="termList">The term list.</param>
    public XGaFloat64UnilinearCombination(Dictionary<Pair<IndexSet>, XGaFloat64UnilinearCombinationTerm> termList)
    {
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
    /// <returns>The resulting unilinear combination.</returns>
    public XGaFloat64UnilinearCombination Set(XGaFloat64UnilinearCombinationTerm term)
    {
        var key = new Pair<IndexSet>(
            term.InputBasisBladeId,
            term.OutputBasisBladeId
        );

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
    /// <returns>The resulting unilinear combination.</returns>
    public XGaFloat64UnilinearCombination Add(XGaFloat64UnilinearCombinationTerm term)
    {
        if (term.IsInputScalarZero)
            return this;

        var key = new Pair<IndexSet>(
            term.InputBasisBladeId,
            term.OutputBasisBladeId
        );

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
    /// <returns>The resulting unilinear combination.</returns>
    public XGaFloat64UnilinearCombination Add(IEnumerable<XGaFloat64UnilinearCombinationTerm> termList)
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
    /// <param name="inputBasisBladeId">The input basis blade id.</param>
    /// <param name="outputBasisBladeId">The output basis blade id.</param>
    /// <returns>The resulting unilinear combination.</returns>
    public XGaFloat64UnilinearCombination Add(Float64Scalar inputScalar, XGaMetric metric, IndexSet inputBasisBladeId, IndexSet outputBasisBladeId)
    {
        var term = XGaFloat64UnilinearCombinationTerm.Create(
            inputScalar,
            metric,
            inputBasisBladeId,
            outputBasisBladeId
        );

        return Add(term);
    }

    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="inputBasisBlade">The input basis blade.</param>
    /// <param name="outputBasisBlade">The output basis blade.</param>
    /// <returns>The resulting unilinear combination.</returns>
    public XGaFloat64UnilinearCombination Add(XGaBasisBlade inputBasisBlade, IXGaSignedBasisBlade outputBasisBlade)
    {
        var term = XGaFloat64UnilinearCombinationTerm.Create(
            inputBasisBlade,
            outputBasisBlade
        );

        return Add(term);
    }

    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="inputScalar">The input scalar.</param>
    /// <param name="inputBasisBlade">The input basis blade.</param>
    /// <param name="outputBasisBlade">The output basis blade.</param>
    /// <returns>The resulting unilinear combination.</returns>
    public XGaFloat64UnilinearCombination Add(Float64Scalar inputScalar, XGaBasisBlade inputBasisBlade, XGaBasisBlade outputBasisBlade)
    {
        var term = XGaFloat64UnilinearCombinationTerm.Create(
            inputScalar,
            inputBasisBlade,
            outputBasisBlade
        );

        return Add(term);
    }
    
    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="inputBasisBladeId">The input basis blade id.</param>
    /// <param name="outputMultivector">The output multivector.</param>
    /// <returns>The resulting unilinear combination.</returns>
    public XGaFloat64UnilinearCombination Add(IndexSet inputBasisBladeId, XGaFloat64Multivector outputMultivector)
    {
        var metric = outputMultivector.Processor;

        foreach (var (id, scalar) in outputMultivector)
        {
            var term = XGaFloat64UnilinearCombinationTerm.Create(
                scalar,
                metric,
                inputBasisBladeId,
                id
            );

            Add(term);
        }

        return this;
    }

    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="inputBasisBlade">The input basis blade.</param>
    /// <param name="outputMultivector">The output multivector.</param>
    /// <returns>The resulting unilinear combination.</returns>
    public XGaFloat64UnilinearCombination Add(XGaBasisBlade inputBasisBlade, XGaFloat64Multivector outputMultivector)
    {
        foreach (var (id, scalar) in outputMultivector)
        {
            var term = XGaFloat64UnilinearCombinationTerm.Create(
                scalar,
                inputBasisBlade.Metric,
                inputBasisBlade.Id,
                id
            );

            Add(term);
        }

        return this;
    }

    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="inputBasisBladeList">The input basis blade list.</param>
    /// <param name="basisMapFunc">The basis map func.</param>
    /// <returns>The resulting unilinear combination.</returns>
    public XGaFloat64UnilinearCombination Add(IEnumerable<XGaBasisBlade> inputBasisBladeList, Func<XGaBasisBlade, IXGaSignedBasisBlade> basisMapFunc)
    {
        foreach (var inputBasisBlade in inputBasisBladeList)
        {
            Add(
                inputBasisBlade,
                basisMapFunc(inputBasisBlade)
            );
        }

        return this;
    }

    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="inputBasisBladeList">The input basis blade list.</param>
    /// <param name="basisMapFunc">The basis map func.</param>
    /// <returns>The resulting unilinear combination.</returns>
    public XGaFloat64UnilinearCombination Add(IEnumerable<XGaBasisBlade> inputBasisBladeList, Func<XGaBasisBlade, XGaFloat64Multivector> basisMapFunc)
    {
        foreach (var inputBasisBlade in inputBasisBladeList)
        {
            Add(
                inputBasisBlade,
                basisMapFunc(inputBasisBlade)
            );
        }

        return this;
    }
    
    /// <summary>
    /// Adds the outermorphism.
    /// </summary>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="vectorMapArray">The vector map array.</param>
    /// <returns>The resulting unilinear combination.</returns>
    public XGaFloat64UnilinearCombination AddOutermorphism(XGaFloat64Processor metric, Matrix<double> vectorMapArray)
    {
        var outerMorphism =
            LinFloat64VectorComposerUtils.ColumnsToLinVectors(vectorMapArray)
                .ToLinUnilinearMap()
                .ToOutermorphism(metric);

        var vSpaceDimensions = 
            vectorMapArray.RowCount;

        var idMultivectorPairs =
            outerMorphism.GetMappedBasisBlades(vSpaceDimensions);

        foreach (var (id, mv) in idMultivectorPairs)
            Add(id, mv);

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
            .Select(term => term.InputBasisBladeId)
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
            .Select(term => term.InputBasisBladeGrade)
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
    public XGaFloat64UnilinearCombination GetSubCombinationWithOutputId(IndexSet outputBasisBladeId)
    {
        var termList =
            _termList
                .Where(p => p.Value.OutputBasisBladeId.Equals(outputBasisBladeId))
                .ToDictionary(
                    p => p.Key,
                    p => p.Value
                );

        return new XGaFloat64UnilinearCombination(termList);
    }

    /// <summary>
    /// Gets the sub combination.
    /// </summary>
    /// <param name="termFilter">The term filter.</param>
    /// <returns>The sub combination.</returns>
    public XGaFloat64UnilinearCombination GetSubCombination(Func<XGaFloat64UnilinearCombinationTerm, bool> termFilter)
    {
        var termList =
            _termList
                .Where(p => termFilter(p.Value))
                .ToDictionary(
                    p => p.Key,
                    p => p.Value
                );

        return new XGaFloat64UnilinearCombination(termList);
    }

    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    public IEnumerator<XGaFloat64UnilinearCombinationTerm> GetEnumerator()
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
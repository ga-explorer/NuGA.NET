using System.Collections;
using System.Collections.Immutable;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Combinations;

/// <summary>
/// Represents a trilinear combination.
/// </summary>
public class XGaFloat64TrilinearCombination : 
    IReadOnlyCollection<XGaFloat64TrilinearCombinationTerm>, 
    IXGaLinearCombination
{
    private readonly Dictionary<Quad<IndexSet>, XGaFloat64TrilinearCombinationTerm> _termList;


    /// <summary>
    /// Gets the inputs kind.
    /// </summary>
    public XGaFloat64TrilinearCombinationTerm.InputsKind InputsKind { get; }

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
    /// Initializes a new instance of the <c>XGaFloat64TrilinearCombination</c> type.
    /// </summary>
    /// <param name="inputsKind">The inputs kind.</param>
    public XGaFloat64TrilinearCombination(XGaFloat64TrilinearCombinationTerm.InputsKind inputsKind)
    {
        InputsKind = inputsKind;
        _termList = new Dictionary<Quad<IndexSet>, XGaFloat64TrilinearCombinationTerm>();
    }

    /// <summary>
    /// Initializes a new instance of the <c>XGaFloat64TrilinearCombination</c> type.
    /// </summary>
    /// <param name="inputsKind">The inputs kind.</param>
    /// <param name="termList">The term list.</param>
    public XGaFloat64TrilinearCombination(XGaFloat64TrilinearCombinationTerm.InputsKind inputsKind, Dictionary<Quad<IndexSet>, XGaFloat64TrilinearCombinationTerm> termList)
    {
        InputsKind = inputsKind;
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
    /// <returns>The resulting trilinear combination.</returns>
    public XGaFloat64TrilinearCombination Set(XGaFloat64TrilinearCombinationTerm term)
    {
        var key = 
            term.GetUniqueKey(InputsKind);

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
    /// <returns>The resulting trilinear combination.</returns>
    public XGaFloat64TrilinearCombination Add(XGaFloat64TrilinearCombinationTerm term)
    {
        if (term.IsInputScalarZero)
            return this;

        var key = 
            term.GetUniqueKey(InputsKind);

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
    /// <returns>The resulting trilinear combination.</returns>
    public XGaFloat64TrilinearCombination Add(IEnumerable<XGaFloat64TrilinearCombinationTerm> termList)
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
    /// <param name="input3BasisBladeId">The input 3 basis blade id.</param>
    /// <param name="outputBasisBladeId">The output basis blade id.</param>
    /// <returns>The resulting trilinear combination.</returns>
    public XGaFloat64TrilinearCombination Add(Float64Scalar inputScalar, XGaMetric metric, IndexSet input1BasisBladeId, IndexSet input2BasisBladeId, IndexSet input3BasisBladeId, IndexSet outputBasisBladeId)
    {
        var term = XGaFloat64TrilinearCombinationTerm.Create(
            inputScalar,
            metric,
            input1BasisBladeId,
            input2BasisBladeId,
            input3BasisBladeId,
            outputBasisBladeId
        );

        return Add(term);
    }

    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="input1BasisBlade">The input 1 basis blade.</param>
    /// <param name="input2BasisBlade">The input 2 basis blade.</param>
    /// <param name="input3BasisBlade">The input 3 basis blade.</param>
    /// <param name="outputBasisBlade">The output basis blade.</param>
    /// <returns>The resulting trilinear combination.</returns>
    public XGaFloat64TrilinearCombination Add(XGaBasisBlade input1BasisBlade, XGaBasisBlade input2BasisBlade, XGaBasisBlade input3BasisBlade, IXGaSignedBasisBlade outputBasisBlade)
    {
        var term = XGaFloat64TrilinearCombinationTerm.Create(
            input1BasisBlade,
            input2BasisBlade,
            input3BasisBlade,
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
    /// <param name="input3BasisBlade">The input 3 basis blade.</param>
    /// <param name="outputBasisBlade">The output basis blade.</param>
    /// <returns>The resulting trilinear combination.</returns>
    public XGaFloat64TrilinearCombination Add(Float64Scalar inputScalar, XGaBasisBlade input1BasisBlade, XGaBasisBlade input2BasisBlade, XGaBasisBlade input3BasisBlade, XGaBasisBlade outputBasisBlade)
    {
        var term = XGaFloat64TrilinearCombinationTerm.Create(
            inputScalar,
            input1BasisBlade,
            input2BasisBlade,
            input3BasisBlade,
            outputBasisBlade
        );

        return Add(term);
    }

    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="input1BasisBlade">The input 1 basis blade.</param>
    /// <param name="input2BasisBlade">The input 2 basis blade.</param>
    /// <param name="input3BasisBlade">The input 3 basis blade.</param>
    /// <param name="outputMultivector">The output multivector.</param>
    /// <returns>The resulting trilinear combination.</returns>
    public XGaFloat64TrilinearCombination Add(XGaBasisBlade input1BasisBlade, XGaBasisBlade input2BasisBlade, XGaBasisBlade input3BasisBlade, XGaFloat64Multivector outputMultivector)
    {
        foreach (var (id, scalar) in outputMultivector)
        {
            var term = XGaFloat64TrilinearCombinationTerm.Create(
                scalar,
                input1BasisBlade.Metric,
                input1BasisBlade.Id,
                input2BasisBlade.Id,
                input3BasisBlade.Id,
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
    /// <param name="input3BasisBladeList">The input 3 basis blade list.</param>
    /// <param name="basisMapFunc">The basis map func.</param>
    /// <returns>The resulting trilinear combination.</returns>
    public XGaFloat64TrilinearCombination Add(IEnumerable<XGaBasisBlade> input1BasisBladeList, IReadOnlyCollection<XGaBasisBlade> input2BasisBladeList, IReadOnlyCollection<XGaBasisBlade> input3BasisBladeList, Func<XGaBasisBlade, XGaBasisBlade, XGaBasisBlade, IXGaSignedBasisBlade> basisMapFunc)
    {
        foreach (var input1BasisBlade in input1BasisBladeList)
        foreach (var input2BasisBlade in input2BasisBladeList)
        foreach (var input3BasisBlade in input3BasisBladeList)
        {
            var outputBasisBlade = basisMapFunc(
                input1BasisBlade, 
                input2BasisBlade, 
                input3BasisBlade
            );

            Add(
                input1BasisBlade,
                input2BasisBlade,
                input3BasisBlade,
                outputBasisBlade
            );
        }

        return this;
    }

    /// <summary>
    /// Adds the given operand.
    /// </summary>
    /// <param name="input1BasisBladeList">The input 1 basis blade list.</param>
    /// <param name="input2BasisBladeList">The input 2 basis blade list.</param>
    /// <param name="input3BasisBladeList">The input 3 basis blade list.</param>
    /// <param name="basisMapFunc">The basis map func.</param>
    /// <returns>The resulting trilinear combination.</returns>
    public XGaFloat64TrilinearCombination Add(IEnumerable<XGaBasisBlade> input1BasisBladeList, IReadOnlyCollection<XGaBasisBlade> input2BasisBladeList, IReadOnlyCollection<XGaBasisBlade> input3BasisBladeList, Func<XGaBasisBlade, XGaBasisBlade, XGaBasisBlade, XGaFloat64Multivector> basisMapFunc)
    {
        foreach (var input1BasisBlade in input1BasisBladeList)
        foreach (var input2BasisBlade in input2BasisBladeList)
        foreach (var input3BasisBlade in input3BasisBladeList)
        {
            var outputMultivector = basisMapFunc(
                input1BasisBlade, 
                input2BasisBlade, 
                input3BasisBlade
            );

            Add(
                input1BasisBlade,
                input2BasisBlade,
                input3BasisBlade,
                outputMultivector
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
            .Concat(_termList.Values.Select(term => term.Input3BasisBladeId))
            .ToImmutableSortedSet();
    }
    
    /// <summary>
    /// Gets the input 12 basis blade IDs.
    /// </summary>
    /// <returns>The input 12 basis blade IDs.</returns>
    public ImmutableSortedSet<IndexSet> GetInput12BasisBladeIDs()
    {
        return InputsKind switch
        {
            XGaFloat64TrilinearCombinationTerm.InputsKind.Equal => 
                GetInputBasisBladeIDs(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstThird => 
                GetInputBasisBladeIDs(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualSecondThird => 
                GetInputBasisBladeIDs(),

            _ => _termList
                .Values
                .Select(term => term.Input1BasisBladeId)
                .Concat(_termList.Values.Select(term => term.Input2BasisBladeId))
                .ToImmutableSortedSet()
        };
    }
    
    /// <summary>
    /// Gets the input 13 basis blade IDs.
    /// </summary>
    /// <returns>The input 13 basis blade IDs.</returns>
    public ImmutableSortedSet<IndexSet> GetInput13BasisBladeIDs()
    {
        return InputsKind switch
        {
            XGaFloat64TrilinearCombinationTerm.InputsKind.Equal => 
                GetInputBasisBladeIDs(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstSecond => 
                GetInputBasisBladeIDs(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualSecondThird => 
                GetInputBasisBladeIDs(),

            _ => _termList
                .Values
                .Select(term => term.Input1BasisBladeId)
                .Concat(_termList.Values.Select(term => term.Input3BasisBladeId))
                .ToImmutableSortedSet()
        };
    }
    
    /// <summary>
    /// Gets the input 23 basis blade IDs.
    /// </summary>
    /// <returns>The input 23 basis blade IDs.</returns>
    public ImmutableSortedSet<IndexSet> GetInput23BasisBladeIDs()
    {
        return InputsKind switch
        {
            XGaFloat64TrilinearCombinationTerm.InputsKind.Equal => 
                GetInputBasisBladeIDs(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstSecond => 
                GetInputBasisBladeIDs(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstThird => 
                GetInputBasisBladeIDs(),

            _ => _termList
                .Values
                .Select(term => term.Input2BasisBladeId)
                .Concat(_termList.Values.Select(term => term.Input3BasisBladeId))
                .ToImmutableSortedSet()
        };
    }

    /// <summary>
    /// Gets the input 1 basis blade IDs.
    /// </summary>
    /// <returns>The input 1 basis blade IDs.</returns>
    public ImmutableSortedSet<IndexSet> GetInput1BasisBladeIDs()
    {
        return InputsKind switch
        {
            XGaFloat64TrilinearCombinationTerm.InputsKind.Equal => 
                GetInputBasisBladeIDs(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstSecond => 
                GetInput12BasisBladeIDs(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstThird => 
                GetInput13BasisBladeIDs(),
                
            _ => _termList
                .Values
                .Select(term => term.Input1BasisBladeId)
                .ToImmutableSortedSet()
        };
    }
    
    /// <summary>
    /// Gets the input 2 basis blade IDs.
    /// </summary>
    /// <returns>The input 2 basis blade IDs.</returns>
    public ImmutableSortedSet<IndexSet> GetInput2BasisBladeIDs()
    {
        return InputsKind switch
        {
            XGaFloat64TrilinearCombinationTerm.InputsKind.Equal => 
                GetInputBasisBladeIDs(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstSecond => 
                GetInput12BasisBladeIDs(),
                
            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualSecondThird => 
                GetInput23BasisBladeIDs(),

            _ => _termList
                .Values
                .Select(term => term.Input2BasisBladeId)
                .ToImmutableSortedSet()
        };
    }
    
    /// <summary>
    /// Gets the input 3 basis blade IDs.
    /// </summary>
    /// <returns>The input 3 basis blade IDs.</returns>
    public ImmutableSortedSet<IndexSet> GetInput3BasisBladeIDs()
    {
        return InputsKind switch
        {
            XGaFloat64TrilinearCombinationTerm.InputsKind.Equal => 
                GetInputBasisBladeIDs(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstThird => 
                GetInput13BasisBladeIDs(),
                
            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualSecondThird => 
                GetInput23BasisBladeIDs(),

            _ => _termList
                .Values
                .Select(term => term.Input3BasisBladeId)
                .ToImmutableSortedSet()
        };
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
            .Concat(_termList.Values.Select(term => term.Input3BasisBladeGrade))
            .ToIndexSet(false);
    }
    
    /// <summary>
    /// Gets the input 12 basis blade grades.
    /// </summary>
    /// <returns>The input 12 basis blade grades.</returns>
    public IndexSet GetInput12BasisBladeGrades()
    {
        return InputsKind switch
        {
            XGaFloat64TrilinearCombinationTerm.InputsKind.Equal => 
                GetInputBasisBladeGrades(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstThird => 
                GetInputBasisBladeGrades(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualSecondThird => 
                GetInputBasisBladeGrades(),

            _ => _termList
                .Values
                .Select(term => term.Input1BasisBladeGrade)
                .Concat(_termList.Values.Select(term => term.Input2BasisBladeGrade))
                .ToIndexSet(false)
        };
    }
    
    /// <summary>
    /// Gets the input 13 basis blade grades.
    /// </summary>
    /// <returns>The input 13 basis blade grades.</returns>
    public IndexSet GetInput13BasisBladeGrades()
    {
        return InputsKind switch
        {
            XGaFloat64TrilinearCombinationTerm.InputsKind.Equal => 
                GetInputBasisBladeGrades(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstSecond => 
                GetInputBasisBladeGrades(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualSecondThird => 
                GetInputBasisBladeGrades(),

            _ => _termList
                .Values
                .Select(term => term.Input1BasisBladeGrade)
                .Concat(_termList.Values.Select(term => term.Input3BasisBladeGrade))
                .ToIndexSet(false)
        };
    }
    
    /// <summary>
    /// Gets the input 23 basis blade grades.
    /// </summary>
    /// <returns>The input 23 basis blade grades.</returns>
    public IndexSet GetInput23BasisBladeGrades()
    {
        return InputsKind switch
        {
            XGaFloat64TrilinearCombinationTerm.InputsKind.Equal => 
                GetInputBasisBladeGrades(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstSecond => 
                GetInputBasisBladeGrades(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstThird => 
                GetInputBasisBladeGrades(),

            _ => _termList
                .Values
                .Select(term => term.Input2BasisBladeGrade)
                .Concat(_termList.Values.Select(term => term.Input3BasisBladeGrade))
                .ToIndexSet(false)
        };
    }

    /// <summary>
    /// Gets the input 1 basis blade grades.
    /// </summary>
    /// <returns>The input 1 basis blade grades.</returns>
    public IndexSet GetInput1BasisBladeGrades()
    {
        return InputsKind switch
        {
            XGaFloat64TrilinearCombinationTerm.InputsKind.Equal => 
                GetInputBasisBladeGrades(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstSecond => 
                GetInput12BasisBladeGrades(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstThird => 
                GetInput13BasisBladeGrades(),
                
            _ => _termList
                .Values
                .Select(term => term.Input1BasisBladeGrade)
                .ToIndexSet(false)
        };
    }
    
    /// <summary>
    /// Gets the input 2 basis blade grades.
    /// </summary>
    /// <returns>The input 2 basis blade grades.</returns>
    public IndexSet GetInput2BasisBladeGrades()
    {
        return InputsKind switch
        {
            XGaFloat64TrilinearCombinationTerm.InputsKind.Equal => 
                GetInputBasisBladeGrades(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstSecond => 
                GetInput12BasisBladeGrades(),
                
            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualSecondThird => 
                GetInput23BasisBladeGrades(),

            _ => _termList
                .Values
                .Select(term => term.Input2BasisBladeGrade)
                .ToIndexSet(false)
        };
    }
    
    /// <summary>
    /// Gets the input 3 basis blade grades.
    /// </summary>
    /// <returns>The input 3 basis blade grades.</returns>
    public IndexSet GetInput3BasisBladeGrades()
    {
        return InputsKind switch
        {
            XGaFloat64TrilinearCombinationTerm.InputsKind.Equal => 
                GetInputBasisBladeGrades(),

            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualFirstThird => 
                GetInput13BasisBladeGrades(),
                
            XGaFloat64TrilinearCombinationTerm.InputsKind.EqualSecondThird => 
                GetInput23BasisBladeGrades(),

            _ => _termList
                .Values
                .Select(term => term.Input3BasisBladeGrade)
                .ToIndexSet(false)
        };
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
    public XGaFloat64TrilinearCombination GetSubCombinationWithOutputId(IndexSet outputBasisBladeId)
    {
        var termList =
            _termList
                .Where(p => p.Value.OutputBasisBladeId.Equals(outputBasisBladeId))
                .ToDictionary(
                    p => p.Key,
                    p => p.Value
                );

        return new XGaFloat64TrilinearCombination(InputsKind, termList);
    }

    /// <summary>
    /// Gets the sub combination.
    /// </summary>
    /// <param name="termFilter">The term filter.</param>
    /// <returns>The sub combination.</returns>
    public XGaFloat64TrilinearCombination GetSubCombination(Func<XGaFloat64TrilinearCombinationTerm, bool> termFilter)
    {
        var termList =
            _termList
                .Where(p => termFilter(p.Value))
                .ToDictionary(
                    p => p.Key,
                    p => p.Value
                );

        return new XGaFloat64TrilinearCombination(InputsKind, termList);
    }

    /// <summary>
    /// Returns an enumerator over the items of this object.
    /// </summary>
    /// <returns>The enumerator.</returns>
    public IEnumerator<XGaFloat64TrilinearCombinationTerm> GetEnumerator()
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
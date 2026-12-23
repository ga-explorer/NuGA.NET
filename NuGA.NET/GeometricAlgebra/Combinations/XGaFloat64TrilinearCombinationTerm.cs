using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Combinations;

/// <summary>
/// Represents a trilinear combination term.
/// </summary>
public sealed class XGaFloat64TrilinearCombinationTerm
{
    /// <summary>
    /// Enumerates the possible inputs kind values.
    /// </summary>
    public enum InputsKind
    {
        /// <summary>
        /// The distinct value.
        /// </summary>
        Distinct,
        /// <summary>
        /// The equal first second value.
        /// </summary>
        EqualFirstSecond,
        /// <summary>
        /// The equal first third value.
        /// </summary>
        EqualFirstThird,
        /// <summary>
        /// The equal second third value.
        /// </summary>
        EqualSecondThird,
        /// <summary>
        /// The equal value.
        /// </summary>
        Equal
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="input1BasisBlade">The input 1 basis blade.</param>
    /// <param name="input2BasisBlade">The input 2 basis blade.</param>
    /// <param name="input3BasisBlade">The input 3 basis blade.</param>
    /// <param name="outputBasisBlade">The output basis blade.</param>
    /// <returns>The resulting trilinear combination term.</returns>
    public static XGaFloat64TrilinearCombinationTerm Create(XGaBasisBlade input1BasisBlade, XGaBasisBlade input2BasisBlade, XGaBasisBlade input3BasisBlade, IXGaSignedBasisBlade outputBasisBlade)
    {
        return new XGaFloat64TrilinearCombinationTerm(
            outputBasisBlade.Sign.ToFloat64(),
            input1BasisBlade.Metric,
            input1BasisBlade.Id,
            input2BasisBlade.Id,
            input3BasisBlade.Id,
            outputBasisBlade.Id
        );
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="inputScalar">The input scalar.</param>
    /// <param name="input1BasisBlade">The input 1 basis blade.</param>
    /// <param name="input2BasisBlade">The input 2 basis blade.</param>
    /// <param name="input3BasisBlade">The input 3 basis blade.</param>
    /// <param name="outputBasisBlade">The output basis blade.</param>
    /// <returns>The resulting trilinear combination term.</returns>
    public static XGaFloat64TrilinearCombinationTerm Create(Float64Scalar inputScalar, XGaBasisBlade input1BasisBlade, XGaBasisBlade input2BasisBlade, XGaBasisBlade input3BasisBlade, XGaBasisBlade outputBasisBlade)
    {
        return new XGaFloat64TrilinearCombinationTerm(
            inputScalar,
            input1BasisBlade.Metric,
            input1BasisBlade.Id,
            input2BasisBlade.Id,
            input3BasisBlade.Id,
            outputBasisBlade.Id
        );
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="inputScalar">The input scalar.</param>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="input1BasisBladeId">The input 1 basis blade id.</param>
    /// <param name="input2BasisBladeId">The input 2 basis blade id.</param>
    /// <param name="input3BasisBladeId">The input 3 basis blade id.</param>
    /// <param name="outputBasisBladeId">The output basis blade id.</param>
    /// <returns>The resulting trilinear combination term.</returns>
    public static XGaFloat64TrilinearCombinationTerm Create(Float64Scalar inputScalar, XGaMetric metric, IndexSet input1BasisBladeId, IndexSet input2BasisBladeId, IndexSet input3BasisBladeId, IndexSet outputBasisBladeId)
    {
        return new XGaFloat64TrilinearCombinationTerm(
            inputScalar,
            metric,
            input1BasisBladeId,
            input2BasisBladeId,
            input3BasisBladeId,
            outputBasisBladeId
        );
    }


    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric { get; }

    /// <summary>
    /// Gets the input 1 basis blade id.
    /// </summary>
    public IndexSet Input1BasisBladeId { get; }

    /// <summary>
    /// Gets the input 2 basis blade id.
    /// </summary>
    public IndexSet Input2BasisBladeId { get; }
    
    /// <summary>
    /// Gets the input 3 basis blade id.
    /// </summary>
    public IndexSet Input3BasisBladeId { get; }

    /// <summary>
    /// Gets the output basis blade id.
    /// </summary>
    public IndexSet OutputBasisBladeId { get; }

    /// <summary>
    /// Gets or sets the input scalar.
    /// </summary>
    public Float64Scalar InputScalar { get; internal set; }

    /// <summary>
    /// Gets the input scalar sign.
    /// </summary>
    public IntegerSign InputScalarSign
        => InputScalar.Sign();

    /// <summary>
    /// Gets the input scalar magnitude.
    /// </summary>
    public Float64Scalar InputScalarMagnitude
        => InputScalar.Abs();

    /// <summary>
    /// Gets the input 1 basis blade.
    /// </summary>
    public XGaBasisBlade Input1BasisBlade
        => Metric.BasisBlade(Input1BasisBladeId);
    
    /// <summary>
    /// Gets the input 2 basis blade.
    /// </summary>
    public XGaBasisBlade Input2BasisBlade
        => Metric.BasisBlade(Input2BasisBladeId);

    /// <summary>
    /// Gets the input 3 basis blade.
    /// </summary>
    public XGaBasisBlade Input3BasisBlade
        => Metric.BasisBlade(Input3BasisBladeId);

    /// <summary>
    /// Gets the output basis blade.
    /// </summary>
    public XGaBasisBlade OutputBasisBlade
        => Metric.BasisBlade(OutputBasisBladeId);

    /// <summary>
    /// Gets the input 1 basis blade grade.
    /// </summary>
    public int Input1BasisBladeGrade
        => Input1BasisBladeId.Grade();

    /// <summary>
    /// Gets the input 2 basis blade grade.
    /// </summary>
    public int Input2BasisBladeGrade
        => Input2BasisBladeId.Grade();
    
    /// <summary>
    /// Gets the input 3 basis blade grade.
    /// </summary>
    public int Input3BasisBladeGrade
        => Input3BasisBladeId.Grade();

    /// <summary>
    /// Gets the output basis blade grade.
    /// </summary>
    public int OutputBasisBladeGrade
        => OutputBasisBladeId.Grade();
    
    /// <summary>
    /// Gets a value indicating whether this object is positive identity.
    /// </summary>
    public bool IsPositiveIdentity
        => OutputBasisBladeId.Equals(Input1BasisBladeId) &&
           OutputBasisBladeId.Equals(Input2BasisBladeId) &&
           OutputBasisBladeId.Equals(Input3BasisBladeId) &&
           InputScalar.IsOne();

    /// <summary>
    /// Gets a value indicating whether this object is negative identity.
    /// </summary>
    public bool IsNegativeIdentity
        => OutputBasisBladeId.Equals(Input1BasisBladeId) &&
           OutputBasisBladeId.Equals(Input2BasisBladeId) &&
           OutputBasisBladeId.Equals(Input3BasisBladeId) &&
           InputScalar.IsNegativeOne();

    /// <summary>
    /// Gets a value indicating whether this object is grade preserving.
    /// </summary>
    public bool IsGradePreserving
        => OutputBasisBladeGrade == Input1BasisBladeGrade &&
           OutputBasisBladeGrade == Input2BasisBladeGrade &&
           OutputBasisBladeGrade == Input3BasisBladeGrade &&
           !InputScalar.IsZero();

    /// <summary>
    /// Gets a value indicating whether this object is input scalar zero.
    /// </summary>
    public bool IsInputScalarZero
        => InputScalar.IsZero();

    /// <summary>
    /// Gets a value indicating whether this object is input scalar positive.
    /// </summary>
    public bool IsInputScalarPositive
        => InputScalar.IsPositive();

    /// <summary>
    /// Gets a value indicating whether this object is input scalar negative.
    /// </summary>
    public bool IsInputScalarNegative
        => InputScalar.IsNegative();


    private XGaFloat64TrilinearCombinationTerm(Float64Scalar inputScalar, XGaMetric metric, IndexSet input1BasisBladeId, IndexSet input2BasisBladeId, IndexSet input3BasisBladeId, IndexSet outputBasisBladeId)
    {
        Metric = metric;
        InputScalar = inputScalar;
        Input1BasisBladeId = input1BasisBladeId;
        Input2BasisBladeId = input2BasisBladeId;
        Input3BasisBladeId = input3BasisBladeId;
        OutputBasisBladeId = outputBasisBladeId;
    }

    
    /// <summary>
    /// Gets the unique key.
    /// </summary>
    /// <param name="inputsKind">The inputs kind.</param>
    /// <returns>The unique key.</returns>
    public Quad<IndexSet> GetUniqueKey(InputsKind inputsKind)
    {
        if (inputsKind == InputsKind.Equal)
        {
            var (id1, id2, id3) = IndexSetUtils.Sort(
                Input1BasisBladeId, 
                Input2BasisBladeId, 
                Input3BasisBladeId
            );

            return new Quad<IndexSet>(
                id1, 
                id2, 
                id3,
                OutputBasisBladeId
            );
        }
        
        if (inputsKind == InputsKind.EqualFirstSecond)
        {
            var (id1, id2) = IndexSetUtils.Sort(
                Input1BasisBladeId, 
                Input2BasisBladeId
            );

            return new Quad<IndexSet>(
                id1,
                id2,
                Input3BasisBladeId, 
                OutputBasisBladeId
            );
        }

        if (inputsKind == InputsKind.EqualFirstThird)
        {
            var (id1, id3) = IndexSetUtils.Sort(
                Input1BasisBladeId, 
                Input3BasisBladeId
            );

            return new Quad<IndexSet>(
                id1,
                Input2BasisBladeId, 
                id3,
                OutputBasisBladeId
            );
        }

        if (inputsKind == InputsKind.EqualSecondThird)
        {
            var (id2, id3) = IndexSetUtils.Sort(
                Input2BasisBladeId, 
                Input3BasisBladeId
            );

            return new Quad<IndexSet>(
                Input1BasisBladeId, 
                id2, 
                id3,
                OutputBasisBladeId
            );
        }

        return new Quad<IndexSet>(
            Input1BasisBladeId, 
            Input2BasisBladeId, 
            Input3BasisBladeId,
            OutputBasisBladeId
        );
    }
}
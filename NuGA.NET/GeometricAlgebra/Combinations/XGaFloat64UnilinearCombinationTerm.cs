using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Combinations;

/// <summary>
/// Represents an unilinear combination term.
/// </summary>
public sealed class XGaFloat64UnilinearCombinationTerm
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="inputBasisBlade">The input basis blade.</param>
    /// <param name="outputBasisBlade">The output basis blade.</param>
    /// <returns>The resulting unilinear combination term.</returns>
    public static XGaFloat64UnilinearCombinationTerm Create(XGaBasisBlade inputBasisBlade, IXGaSignedBasisBlade outputBasisBlade)
    {
        return new XGaFloat64UnilinearCombinationTerm(
            outputBasisBlade.Sign.ToFloat64(),
            inputBasisBlade.Metric,
            inputBasisBlade.Id,
            outputBasisBlade.Id
        );
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="inputScalar">The input scalar.</param>
    /// <param name="inputBasisBlade">The input basis blade.</param>
    /// <param name="outputBasisBlade">The output basis blade.</param>
    /// <returns>The resulting unilinear combination term.</returns>
    public static XGaFloat64UnilinearCombinationTerm Create(Float64Scalar inputScalar, XGaBasisBlade inputBasisBlade, XGaBasisBlade outputBasisBlade)
    {
        return new XGaFloat64UnilinearCombinationTerm(
            inputScalar,
            inputBasisBlade.Metric,
            inputBasisBlade.Id,
            outputBasisBlade.Id
        );
    }

    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="inputScalar">The input scalar.</param>
    /// <param name="metric">The metric of the geometric algebra.</param>
    /// <param name="inputBasisBladeId">The input basis blade id.</param>
    /// <param name="outputBasisBladeId">The output basis blade id.</param>
    /// <returns>The resulting unilinear combination term.</returns>
    public static XGaFloat64UnilinearCombinationTerm Create(Float64Scalar inputScalar, XGaMetric metric, IndexSet inputBasisBladeId, IndexSet outputBasisBladeId)
    {
        return new XGaFloat64UnilinearCombinationTerm(
            inputScalar,
            metric,
            inputBasisBladeId,
            outputBasisBladeId
        );
    }


    /// <summary>
    /// Gets the metric (signature) of the geometric algebra this object belongs to.
    /// </summary>
    public XGaMetric Metric { get; }

    /// <summary>
    /// Gets the input basis blade id.
    /// </summary>
    public IndexSet InputBasisBladeId { get; }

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
    /// Gets the input basis blade.
    /// </summary>
    public XGaBasisBlade InputBasisBlade
        => Metric.BasisBlade(InputBasisBladeId);

    /// <summary>
    /// Gets the output basis blade.
    /// </summary>
    public XGaBasisBlade OutputBasisBlade
        => Metric.BasisBlade(OutputBasisBladeId);

    /// <summary>
    /// Gets the input basis blade grade.
    /// </summary>
    public int InputBasisBladeGrade
        => InputBasisBladeId.Grade();

    /// <summary>
    /// Gets the output basis blade grade.
    /// </summary>
    public int OutputBasisBladeGrade
        => OutputBasisBladeId.Grade();
    
    /// <summary>
    /// Gets a value indicating whether this object is positive identity.
    /// </summary>
    public bool IsPositiveIdentity
        => OutputBasisBladeId.Equals(InputBasisBladeId) &&
           InputScalar.IsOne();

    /// <summary>
    /// Gets a value indicating whether this object is negative identity.
    /// </summary>
    public bool IsNegativeIdentity
        => OutputBasisBladeId.Equals(InputBasisBladeId) &&
           InputScalar.IsNegativeOne();

    /// <summary>
    /// Gets a value indicating whether this object is grade preserving.
    /// </summary>
    public bool IsGradePreserving
        => OutputBasisBladeGrade == InputBasisBladeGrade &&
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


    private XGaFloat64UnilinearCombinationTerm(Float64Scalar inputScalar, XGaMetric metric, IndexSet inputBasisBladeId, IndexSet outputBasisBladeId)
    {
        Metric = metric;
        InputScalar = inputScalar;
        InputBasisBladeId = inputBasisBladeId;
        OutputBasisBladeId = outputBasisBladeId;
    }


}
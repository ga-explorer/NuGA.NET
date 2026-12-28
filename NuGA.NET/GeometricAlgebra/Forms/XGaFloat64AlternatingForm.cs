using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.QuadraticSpaces.Forms;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace NuGA.NET.GeometricAlgebra.Forms;

/// <summary>A number ω(v₁, …, v_k) that is linear in k vectors and changes its sign when two of them change places.</summary>
/// <remarks>
/// A form of degree 1 is a linear form, and one of degree 0 is a number. The components are the values for the basis vectors,
/// ω(eᵢ, eⱼ, …). They are stored as the coefficients of a k-vector, but the values do not depend on a metric. So the forms work in every
/// algebra, including the degenerate ones of PGA. Only the methods for vectors, inner products and the Hodge dual need the metric.
/// </remarks>
public sealed class XGaFloat64AlternatingForm
{
    /// <summary>The form with the coefficients of a k-vector as its components.</summary>
    /// <param name="components">The values for the basis vectors, as the coefficients of a k-vector.</param>
    /// <param name="vSpaceDimensions">The number of dimensions n of the space.</param>
    public XGaFloat64AlternatingForm(XGaFloat64KVector components, int vSpaceDimensions)
    {
        if (components.Grade > vSpaceDimensions || components.Ids.Any(id => id.Any(i => i >= vSpaceDimensions)))
            throw new ArgumentException("The components do not fit the number of dimensions.", nameof(components));

        Components = components;
        VSpaceDimensions = vSpaceDimensions;
    }

    /// <summary>The values for the basis vectors, as the coefficients of a k-vector.</summary>
    public XGaFloat64KVector Components { get; }

    /// <summary>The number of vectors.</summary>
    public int Degree => Components.Grade;

    /// <summary>The number of dimensions of the space.</summary>
    public int VSpaceDimensions { get; }

    /// <summary>The geometric algebra.</summary>
    public XGaFloat64Processor Processor => Components.Processor;

    private XGaFloat64AlternatingForm With(XGaFloat64KVector components) => new(components, VSpaceDimensions);

    // ------------------------------------------------------------------------------------------------------ factories

    /// <summary>The linear form v ↦ Σ cᵢ vⁱ.</summary>
    public static XGaFloat64AlternatingForm Linear(XGaFloat64Processor processor, params double[] coefficients)
        => new(processor.Vector(coefficients), coefficients.Length);

    /// <summary>dxⁱ ∧ dxʲ ∧ …, which is 1 for the basis vectors eᵢ, eⱼ, ….</summary>
    public static XGaFloat64AlternatingForm Coordinate(XGaFloat64Processor processor, int vSpaceDimensions, params int[] indices)
        => new(XGaFloat64FormUtils.Blade(processor, indices), vSpaceDimensions);

    /// <summary>The signed volume of n vectors.</summary>
    public static XGaFloat64AlternatingForm Volume(XGaFloat64Processor processor, int vSpaceDimensions)
        => Coordinate(processor, vSpaceDimensions, Enumerable.Range(0, vSpaceDimensions).ToArray());

    /// <summary>
    /// The form with the inner products as its values. A vector a gives v ↦ a·v, and a blade a ∧ b ∧ … gives the determinant of the inner
    /// products, which is x̃ ∗ (v₁ ∧ … ∧ v_k).
    /// </summary>
    public static XGaFloat64AlternatingForm FromKVector(XGaFloat64KVector x, int vSpaceDimensions)
        => new(XGaFloat64FormUtils.Lower(x).GetKVectorPart(x.Grade), vSpaceDimensions);

    /// <summary>The skew part of a bilinear form, in the basis of a geometric algebra.</summary>
    public static XGaFloat64AlternatingForm FromBilinear<TSpace>(BilinearForm<TSpace> form, XGaFloat64Processor processor)
        where TSpace : QuadraticSpaceBase
    {
        var n = form.Space.Dimensions;
        var b = form.GetMatrix();
        XGaFloat64KVector sum = processor.BivectorZero;
        for (var i = 0; i < n; i++)
            for (var j = i + 1; j < n; j++)
                sum = sum.Add(XGaFloat64FormUtils.Blade(processor, [i, j]).Times(0.5 * (b[i, j] - b[j, i]))).GetKVectorPart(2);

        return new XGaFloat64AlternatingForm(sum, n);
    }

    // ---------------------------------------------------------------------------------------------- values and products

    /// <summary>ω(v₁, …, v_k).</summary>
    public double Evaluate(params XGaFloat64Vector[] vectors)
    {
        if (vectors.Length != Degree)
            throw new ArgumentException($"Expected {Degree} vectors.", nameof(vectors));

        return Evaluate(vectors.Aggregate((XGaFloat64KVector)Processor.ScalarOne, (b, v) => b.Op((XGaFloat64KVector)v)));
    }

    /// <summary>ω(v₁, …, v_k) for the k-vector v₁ ∧ … ∧ v_k.</summary>
    public double Evaluate(XGaFloat64KVector blade) => blade.Grade == Degree || blade.IsZero
        ? Components.Reverse().ESp(blade)
        : throw new ArgumentException($"Expected a {Degree}-vector.", nameof(blade));

    /// <summary>The component ω(eᵢ, eⱼ, …).</summary>
    public double this[params int[] indices] => indices.Distinct().Count() < indices.Length
        ? 0
        : Evaluate(XGaFloat64FormUtils.Blade(Processor, indices));

    /// <summary>α ∧ β. For two linear forms (α ∧ β)(u, v) = α(u) β(v) − α(v) β(u).</summary>
    public XGaFloat64AlternatingForm Wedge(XGaFloat64AlternatingForm other)
        => Degree + other.Degree <= VSpaceDimensions
            ? With(Components.Op(other.Components))
            : throw new ArgumentException("The product is zero, because its degree is larger than the dimension.", nameof(other));

    /// <summary>The form (v₂, …, v_k) ↦ ω(v, v₂, …, v_k).</summary>
    public XGaFloat64AlternatingForm InteriorProduct(XGaFloat64Vector v) => Degree > 0
        ? With(((XGaFloat64Multivector)v).ELcp(Components).GetKVectorPart(Degree - 1))
        : throw new InvalidOperationException("A form of degree 0 has no interior product.");

    /// <summary>(f*ω)(v₁, …) = ω(f(v₁), …) for the linear map with the given matrix.</summary>
    /// <remarks>The pullback uses the transpose of the matrix, not the adjoint, so it works in degenerate metrics.</remarks>
    /// <param name="matrix">The matrix of the map. It has a row for each dimension of the space of this form.</param>
    /// <param name="processor">The geometric algebra of the columns, or null for the same one.</param>
    public XGaFloat64AlternatingForm PullBack(Matrix<double> matrix, XGaFloat64Processor? processor = null)
    {
        if (matrix.RowCount != VSpaceDimensions)
            throw new ArgumentException($"Expected a matrix with {VSpaceDimensions} rows.", nameof(matrix));

        if (Degree > matrix.ColumnCount)
            throw new ArgumentException("The pullback is zero, because the degree is larger than the number of columns.", nameof(matrix));

        var target = processor ?? Processor;
        var rows = matrix.EnumerateRows()
            .Select(r => XGaFloat64FormUtils.Constant(target.Vector(r.ToArray()))).ToArray();

        return new XGaFloat64AlternatingForm(
            XGaFloat64FormUtils.Map(rows, XGaFloat64FormUtils.Constant(Components), target).Value.GetKVectorPart(Degree), matrix.ColumnCount);
    }

    /// <summary>(f*ω)(v₁, …) = ω(f(v₁), …) for an outermorphism into the space of this form.</summary>
    public XGaFloat64AlternatingForm PullBack<TInSpace, TOutSpace>(
        QuadraticSpaces.Outermorphisms.Outermorphism<TInSpace, TOutSpace> map, XGaFloat64Processor? processor = null)
        where TInSpace : QuadraticSpaceBase
        where TOutSpace : QuadraticSpaceBase
        => PullBack(map.GetMatrix(), processor);

    // ------------------------------------------------------------------------------------------------------- arithmetic

    private XGaFloat64KVector Check(XGaFloat64AlternatingForm other)
        => other.Degree == Degree && other.VSpaceDimensions == VSpaceDimensions
            ? other.Components
            : throw new ArgumentException("The forms have different degrees or dimensions.");

    /// <summary>The sum.</summary>
    public static XGaFloat64AlternatingForm operator +(XGaFloat64AlternatingForm a, XGaFloat64AlternatingForm b)
        => a.With(((XGaFloat64Multivector)a.Components).Add(a.Check(b)).GetKVectorPart(a.Degree));

    /// <summary>The difference.</summary>
    public static XGaFloat64AlternatingForm operator -(XGaFloat64AlternatingForm a, XGaFloat64AlternatingForm b) => a + -b;

    /// <summary>The negative.</summary>
    public static XGaFloat64AlternatingForm operator -(XGaFloat64AlternatingForm a) => a.With(a.Components.Negative());

    /// <summary>The product with a number.</summary>
    public static XGaFloat64AlternatingForm operator *(XGaFloat64AlternatingForm a, double factor) => a.With(a.Components.Times(factor));

    /// <summary>The product with a number.</summary>
    public static XGaFloat64AlternatingForm operator *(double factor, XGaFloat64AlternatingForm a) => a * factor;

    // ----------------------------------------------------------------------------------------------------------- metric

    /// <summary>
    /// The k-vector x with x̃ ∗ (v₁ ∧ … ∧ v_k) = ω(v₁, …, v_k). For a linear form it is the vector a with a·v = ω(v).
    /// </summary>
    /// <exception cref="InvalidOperationException">The metric is degenerate.</exception>
    public XGaFloat64KVector ToKVector()
        => XGaFloat64FormUtils.Raise(Components, VSpaceDimensions).GetKVectorPart(Degree);

    /// <summary>A form of degree 2 as a <see cref="BilinearForm{TSpace}"/> of a space.</summary>
    public BilinearForm<TSpace> ToBilinear<TSpace>(TSpace space) where TSpace : QuadraticSpaceBase
    {
        if (Degree != 2 || space.Dimensions != VSpaceDimensions)
            throw new InvalidOperationException("Only a form of degree 2 is a bilinear form, on a space with the same dimension.");

        return BilinearForm.FromMatrix(space, Matrix<double>.Build.Dense(VSpaceDimensions, VSpaceDimensions, (i, j) => this[i, j]));
    }

    /// <summary>⟨α, β⟩, the inner product of the k-vectors of both forms.</summary>
    public double InnerProduct(XGaFloat64AlternatingForm other)
    {
        Check(other);

        return Evaluate(other.ToKVector());
    }

    /// <summary>The form ⋆ω of degree n − k with α ∧ ⋆ω = ⟨α, ω⟩ vol for every α of degree k.</summary>
    public XGaFloat64AlternatingForm HodgeDual()
        => With(XGaFloat64FormUtils.Hodge(Components, VSpaceDimensions).GetKVectorPart(VSpaceDimensions - Degree));

    /// <inheritdoc />
    public override string ToString() => $"AlternatingForm({Degree}, {Components})";
}

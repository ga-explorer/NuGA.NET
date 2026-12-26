using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using Jet = XGaFloat64MultivectorJet;

/// <summary>A curved surface of any dimension in the vectors of a geometric algebra.</summary>
/// <remarks>
/// The definitions are those of Hestenes and Sobczyk, Clifford Algebra to Geometric Calculus, chapters 4 and 5. A surface is given
/// by a parametrisation or by equations. The method <c>At</c> returns the geometry at one point. The functions work on numbers and
/// multivectors that carry derivatives, so the results are exact up to rounding. The metric can be indefinite, but the tangent
/// space must not contain a null vector that is orthogonal to it. The cost grows as 2ⁿ, because fields are multivectors.
/// </remarks>
public abstract class XGaFloat64VectorManifold
{
    private protected XGaFloat64VectorManifold(XGaFloat64Processor processor, int vSpaceDimensions)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(vSpaceDimensions);
        Processor = processor;
        VSpaceDimensions = vSpaceDimensions;
    }

    /// <summary>The geometric algebra.</summary>
    public XGaFloat64Processor Processor { get; }

    /// <summary>The number of dimensions of the space that contains the surface.</summary>
    public int VSpaceDimensions { get; }

    /// <summary>The dimension of the surface.</summary>
    public abstract int Dimension { get; }

    /// <summary>The surface of the vectors x = f(u₁, …, u_m).</summary>
    /// <param name="processor">The geometric algebra.</param>
    /// <param name="vSpaceDimensions">The number of dimensions n of the space.</param>
    /// <param name="dimension">The dimension m of the surface.</param>
    /// <param name="f">The parametrisation. Its argument holds the m coordinates.</param>
    public static XGaFloat64ParametricManifold FromParametrization(
        XGaFloat64Processor processor, int vSpaceDimensions, int dimension, Func<IReadOnlyList<Float64ScalarJet>, Jet> f)
        => new(processor, vSpaceDimensions, dimension, f);

    /// <summary>The surface on which each of the functions is constant.</summary>
    /// <param name="processor">The geometric algebra.</param>
    /// <param name="vSpaceDimensions">The number of dimensions n of the space.</param>
    /// <param name="equations">The functions. Each lowers the dimension of the surface by one, and their gradients must be
    /// independent.</param>
    public static XGaFloat64ImplicitManifold FromEquations(
        XGaFloat64Processor processor, int vSpaceDimensions, params Func<Jet, Float64ScalarJet>[] equations)
        => new(processor, vSpaceDimensions, equations);

    private protected RealMatrix GetMetric()
        => DenseMatrix.CreateDiagonal(VSpaceDimensions, VSpaceDimensions, i => Processor.VectorTerm(i).Sp(Processor.VectorTerm(i)));

    private protected static double Coefficient(Float64ScalarJet jet, int k) => k < jet.Coefficients.Count ? jet.Derivative(k) : 0;

    internal static bool IsSingular(RealMatrix a)
    {
        var s = a.Svd(false).S;
        return s.Count > 0 && !(s[^1] > 1e-12 * s[0]);
    }
}

/// <summary>A surface that is given by a parametrisation.</summary>
public sealed class XGaFloat64ParametricManifold : XGaFloat64VectorManifold
{
    private readonly Func<IReadOnlyList<Float64ScalarJet>, Jet> _f;

    internal XGaFloat64ParametricManifold(
        XGaFloat64Processor processor, int vSpaceDimensions, int dimension, Func<IReadOnlyList<Float64ScalarJet>, Jet> f)
        : base(processor, vSpaceDimensions)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(dimension);
        Dimension = dimension;
        _f = f;
    }

    /// <inheritdoc/>
    public override int Dimension { get; }

    /// <summary>The geometry at the point with the given coordinates.</summary>
    public XGaFloat64ManifoldPoint At(params double[] coordinates)
    {
        var (n, m) = (VSpaceDimensions, Dimension);
        if (coordinates.Length != m) throw new ArgumentException($"Expected {m} coordinates.", nameof(coordinates));
        var truncation = JetTruncation.Multilinear(2);
        var tangents = DenseMatrix.Create(n, m, 0);
        var curves = new RealMatrix[n];
        for (var k = 0; k < n; k++) curves[k] = DenseMatrix.Create(m, m, 0);
        XGaFloat64Vector position = null!;

        for (var i = 0; i < m; i++)
        for (var j = i; j < m; j++)
        {
            var u = coordinates
                .Select((c, k) => new Float64ScalarJet(truncation, c, k == i ? 1 : 0, k == j ? 1 : 0, 0))
                .ToArray();
            var x = _f(u);
            if (i == 0 && j == 0)
            {
                if (!(x.Value - x.Value.GetVectorPart()).IsZero) throw new ArgumentException("The points of a surface are vectors.");
                position = x.Value.GetVectorPart();
            }

            if (i == j) tangents.SetColumn(i, GetArray(x, 1));
            var second = GetArray(x, 3);
            for (var k = 0; k < n; k++) curves[k][i, j] = curves[k][j, i] = second[k];
        }

        return new XGaFloat64ManifoldPoint(position, GetMetric(), tangents, curves, [.. coordinates]);
    }

    private double[] GetArray(Jet x, int k)
        => k < x.Coefficients.Count ? x.Derivative(k).GetVectorPart().VectorToArray1D(VSpaceDimensions) : new double[VSpaceDimensions];
}

/// <summary>A surface that is given by equations.</summary>
public sealed class XGaFloat64ImplicitManifold : XGaFloat64VectorManifold
{
    private readonly Func<Jet, Float64ScalarJet>[] _equations;

    internal XGaFloat64ImplicitManifold(XGaFloat64Processor processor, int vSpaceDimensions, Func<Jet, Float64ScalarJet>[] equations)
        : base(processor, vSpaceDimensions)
    {
        if (equations.Length == 0) throw new ArgumentException("The surface needs at least one equation.", nameof(equations));
        if (equations.Length >= vSpaceDimensions)
            throw new ArgumentException("There are too many equations for a surface.", nameof(equations));
        _equations = [.. equations];
    }

    /// <inheritdoc/>
    public override int Dimension => VSpaceDimensions - _equations.Length;

    /// <summary>The geometry at the point x. The surface goes through x, so each function has the constant value that it has
    /// there.</summary>
    public XGaFloat64ManifoldPoint At(XGaFloat64Vector x)
    {
        var (n, m, count) = (VSpaceDimensions, Dimension, _equations.Length);
        var metric = GetMetric();
        var jet = Jet.FromDirections(x, Enumerable.Range(0, n).Select(i => Processor.VectorTerm(i)));
        var slopes = DenseMatrix.Create(count, n, 0);
        for (var c = 0; c < count; c++)
        {
            var value = _equations[c](jet);
            for (var k = 0; k < n; k++) slopes[c, k] = Coefficient(value, k + 1);
        }

        var scale = slopes.RowNorms(2);
        if (scale.Any(s => !(s > 0)) || IsSingular(slopes.NormalizeRows(2)))
            throw new InvalidOperationException(
                "The gradients of the equations are zero or dependent, so the surface has no tangent space at this point.");
        if (IsSingular(metric)) throw new InvalidOperationException("The curvature of a surface needs a metric that is not degenerate.");

        var normals = metric.Inverse() * slopes.Transpose();
        var tangents = slopes.Transpose().QR(MathNet.Numerics.LinearAlgebra.Factorization.QRMethod.Full).Q.SubMatrix(0, n, count, m);
        if (normals.Append(tangents).Determinant() < 0) tangents.SetColumn(m - 1, -tangents.Column(m - 1));

        // A curve in the surface has f'' = 0, so the normal part of its acceleration follows from the second derivatives.
        var gram = slopes * normals;
        if (IsSingular(DenseMatrix.Create(count, count, (i, j) => gram[i, j] / (scale[i] * scale[j]))))
            throw new InvalidOperationException("The tangent space contains a null vector that is orthogonal to it.");
        var solver = normals * gram.Inverse();
        var truncation = JetTruncation.Multilinear(2);
        var curves = new RealMatrix[n];
        for (var k = 0; k < n; k++) curves[k] = DenseMatrix.Create(m, m, 0);
        var vectors = tangents.EnumerateColumns().Select(c => Processor.Vector(c.ToArray())).ToArray();
        for (var i = 0; i < m; i++)
        for (var j = i; j < m; j++)
        {
            var pair = new Jet(truncation, x, vectors[i], vectors[j], Processor.VectorZero);
            for (var c = 0; c < count; c++)
            {
                var second = Coefficient(_equations[c](pair), 3);
                for (var k = 0; k < n; k++)
                {
                    curves[k][i, j] -= solver[k, c] * second;
                    if (i != j) curves[k][j, i] = curves[k][i, j];
                }
            }
        }

        return new XGaFloat64ManifoldPoint(x, metric, tangents, curves, null);
    }
}

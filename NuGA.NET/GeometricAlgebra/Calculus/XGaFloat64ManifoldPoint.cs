using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Calculus;

using RealMatrix = Matrix<double>;
using RealVector = Vector<double>;
using Jet = XGaFloat64MultivectorJet;
using Field = Func<XGaFloat64MultivectorJet, XGaFloat64MultivectorJet>;
using ScalarField = Func<XGaFloat64MultivectorJet, Float64ScalarJet>;
using CoordinateField = Func<IReadOnlyList<Float64ScalarJet>, XGaFloat64MultivectorJet>;
using ScalarCoordinateField = Func<IReadOnlyList<Float64ScalarJet>, Float64ScalarJet>;

/// <summary>A principal curvature of a hypersurface and the unit vector of its direction.</summary>
public sealed record XGaFloat64PrincipalCurvature(double Value, XGaFloat64Vector Direction);

/// <summary>The tangent space and the curvature of a surface at one point.</summary>
/// <remarks>
/// Arguments that are vectors are projected onto the tangent space first. A field is a function of the position vector x. On a
/// surface with a parametrisation it can also be a function of the coordinates; the names of those methods have <c>InCoordinates</c>.
/// </remarks>
public sealed class XGaFloat64ManifoldPoint
{
    private readonly int _n, _m;
    private readonly RealMatrix _metric, _t, _gram, _inverse, _reciprocal;
    private readonly RealMatrix[] _curves, _christoffel, _second;
    private readonly double[]? _coordinates;
    private readonly double _volume;
    private readonly XGaFloat64KVector _bladeInverse;

    /// <param name="position">The point.</param>
    /// <param name="metric">The metric of the space.</param>
    /// <param name="tangents">The tangent vectors x_i in the columns.</param>
    /// <param name="curves">Entry (i, j) of matrix k is component k of the second derivative x_ij.</param>
    /// <param name="coordinates">The coordinates of the point, if there are any.</param>
    internal XGaFloat64ManifoldPoint(
        XGaFloat64Vector position, RealMatrix metric, RealMatrix tangents, RealMatrix[] curves, double[]? coordinates)
    {
        (Position, _metric, _t, _curves, _coordinates) = (position, metric, tangents, curves, coordinates);
        (_n, _m) = (tangents.RowCount, tangents.ColumnCount);
        var gram = tangents.Transpose() * metric * tangents;
        var size = tangents.ColumnNorms(2);
        if (size.Any(s => !(s > 0)) || XGaFloat64VectorManifold.IsSingular(tangents.NormalizeColumns(2)))
            throw new InvalidOperationException(
                "The tangent vectors are dependent at this point, so the surface has no tangent space there.");
        if (XGaFloat64VectorManifold.IsSingular(DenseMatrix.Create(_m, _m, (i, j) => gram[i, j] / (size[i] * size[j]))))
            throw new InvalidOperationException("The tangent space contains a null vector that is orthogonal to it.");
        _gram = 0.5 * (gram + gram.Transpose());
        var inverse = _gram.Inverse();
        _inverse = 0.5 * (inverse + inverse.Transpose());
        _reciprocal = tangents * _inverse;

        // The tangent parts of the accelerations are the Christoffel symbols, the normal parts the second fundamental form.
        _christoffel = Combine((metric * _reciprocal).Transpose(), curves);
        var tangentParts = Combine(tangents, _christoffel);
        _second = curves.Select((c, k) => c - tangentParts[k]).ToArray();
        _volume = Math.Sqrt(Math.Abs(_gram.Determinant()));
        TangentBlade = GetBlade(tangents).Divide(_volume);
        _bladeInverse = TangentBlade.Reverse().Divide(TangentBlade.Sp(TangentBlade.Reverse()));
    }

    /// <summary>Σ_k a_ik b_k for matrices b_k.</summary>
    private static RealMatrix[] Combine(RealMatrix a, RealMatrix[] b)
        => Enumerable.Range(0, a.RowCount)
            .Select(i => b.Select((x, k) => a[i, k] * x).Aggregate((x, y) => x + y))
            .ToArray();

    private XGaFloat64KVector GetBlade(RealMatrix columns)
        => columns.EnumerateColumns().Select(c => (XGaFloat64KVector)ToVector(c)).Aggregate((x, y) => x.Op(y));

    private XGaFloat64Vector ToVector(RealVector x) => Processor.Vector(x.ToArray());

    /// <summary>The components of the tangent part of a vector in the basis of the tangent vectors.</summary>
    private RealVector GetComponents(XGaFloat64Vector a) => _reciprocal.TransposeThisAndMultiply(_metric * ToArray(a));

    private RealVector ToArray(XGaFloat64Vector a)
    {
        if (a.VSpaceDimensions > _n) throw new ArgumentException("The vector is outside the space of the surface.");
        return DenseVector.OfArray(a.VectorToArray1D(_n));
    }

    // -------------------------------------------------------------------------------------------------- tangent space

    /// <summary>The geometric algebra.</summary>
    public XGaFloat64Processor Processor => Position.Processor;

    /// <summary>The point.</summary>
    public XGaFloat64Vector Position { get; }

    /// <summary>The dimension of the surface.</summary>
    public int Dimension => _m;

    /// <summary>The unit blade of the tangent space, with the orientation of the coordinates. For equations it has the orientation
    /// in which the gradients and the tangent blade together give the orientation of the space.</summary>
    public XGaFloat64KVector TangentBlade { get; }

    /// <summary>A basis of the tangent space: the derivatives by the coordinates, or for equations an orthonormal basis in the
    /// Euclidean metric.</summary>
    public IReadOnlyList<XGaFloat64Vector> TangentVectors => _t.EnumerateColumns().Select(ToVector).ToArray();

    /// <summary>The reciprocal vectors of <see cref="TangentVectors"/>.</summary>
    public IReadOnlyList<XGaFloat64Vector> ReciprocalVectors => _reciprocal.EnumerateColumns().Select(ToVector).ToArray();

    /// <summary>The metric of the surface in the basis <see cref="TangentVectors"/>.</summary>
    public RealMatrix GramMatrix => _gram.Clone();

    /// <summary>The unit normal N of a hypersurface. N ∧ <see cref="TangentBlade"/> has the orientation of the space.</summary>
    public XGaFloat64Vector GetNormal()
    {
        if (_m != _n - 1) throw new InvalidOperationException("Only a hypersurface has one normal.");
        // The Euclidean complement of the tangent vectors is M N.
        var q = _t.QR(MathNet.Numerics.LinearAlgebra.Factorization.QRMethod.Full).Q.Column(_n - 1);
        var v = _metric.Inverse() * q;
        v /= Math.Sqrt(Math.Abs(v * (_metric * v)));
        if (v.ToColumnMatrix().Append(_t).Determinant() < 0) v = -v;
        return ToVector(v);
    }

    /// <summary>The projection of a multivector onto the tangent space.</summary>
    public XGaFloat64Multivector Project(XGaFloat64Multivector a) => a.Lcp(TangentBlade).Gp(_bladeInverse);

    // ------------------------------------------------------------------------------------------- derivatives of fields

    private XGaFloat64Multivector Scalar(double value) => Processor.Scalar(value);

    private static Field Lift(ScalarField field) => x => Jet.FromScalar(x.Processor, field(x));

    private CoordinateField Lift(ScalarCoordinateField field) => u => Jet.FromScalar(Processor, field(u));

    /// <summary>The field on a curve or surface in the manifold.</summary>
    /// <param name="field">The field.</param>
    /// <param name="truncation">The derivatives to keep.</param>
    /// <param name="first">The coefficients that get the tangent vector with the same place.</param>
    /// <param name="mixed">The place of the second derivative of the position, or nothing.</param>
    private Jet Evaluate(Field field, JetTruncation truncation, IReadOnlyList<(int Index, int Vector)> first, (int I, int J)? mixed)
    {
        var c = new XGaFloat64Multivector[truncation.Size];
        Array.Fill(c, Processor.VectorZero);
        c[0] = Position;
        foreach (var (index, i) in first) c[index] = ToVector(_t.Column(i));
        if (mixed is var (p, q)) c[3] = ToVector(DenseVector.Create(_n, k => _curves[k][p, q]));
        return field(new Jet(truncation, c));
    }

    private Jet Evaluate(CoordinateField field, JetTruncation truncation, IReadOnlyList<(int Index, int Vector)> first)
    {
        if (_coordinates is null) throw new InvalidOperationException("A surface given by equations has no coordinates.");
        return field(_coordinates.Select((u, k) =>
        {
            var c = new double[truncation.Size];
            c[0] = u;
            foreach (var (index, i) in first) c[index] = i == k ? 1 : 0;
            return new Float64ScalarJet(truncation, c);
        }).ToArray());
    }

    private XGaFloat64Multivector Coefficient(Jet x, int k) => k < x.Coefficients.Count ? x.Derivative(k) : Scalar(0);

    /// <summary>The derivatives along the tangent vectors.</summary>
    private XGaFloat64Multivector[] GetRates(Func<JetTruncation, IReadOnlyList<(int, int)>, Jet> evaluate)
    {
        var value = evaluate(JetTruncation.Directions(_m), Enumerable.Range(0, _m).Select(i => (i + 1, i)).ToArray());
        return Enumerable.Range(1, _m).Select(k => Coefficient(value, k)).ToArray();
    }

    private XGaFloat64Multivector[] GetRates(Field field) => GetRates((t, first) => Evaluate(field, t, first, null));

    private XGaFloat64Multivector[] GetRates(CoordinateField field) => GetRates((t, first) => Evaluate(field, t, first));

    private XGaFloat64Multivector Sum(
        XGaFloat64Multivector[] rates, Func<XGaFloat64Vector, XGaFloat64Multivector, XGaFloat64Multivector> product)
        => ReciprocalVectors.Zip(rates, product).Aggregate((x, y) => x + y);

    private static XGaFloat64Multivector Gp(XGaFloat64Vector a, XGaFloat64Multivector b) => a.Gp(b);

    private static XGaFloat64Multivector Lcp(XGaFloat64Vector a, XGaFloat64Multivector b) => a.Lcp(b);

    private static XGaFloat64Multivector Op(XGaFloat64Vector a, XGaFloat64Multivector b) => a.Op(b);

    private XGaFloat64Multivector Directional(XGaFloat64Multivector[] rates, XGaFloat64Vector a)
        => GetComponents(a).Zip(rates, (c, d) => d.Times(c)).Aggregate((x, y) => x + y);

    /// <summary>a·∂F, the derivative of a field along a tangent vector.</summary>
    public XGaFloat64Multivector DirectionalDerivative(Field field, XGaFloat64Vector a) => Directional(GetRates(field), a);

    /// <inheritdoc cref="DirectionalDerivative(Field, XGaFloat64Vector)"/>
    public double DirectionalDerivative(ScalarField field, XGaFloat64Vector a) => DirectionalDerivative(Lift(field), a).Scalar();

    /// <summary>The projection of a·∂F onto the tangent space: the derivative of a field in the surface along a tangent
    /// vector.</summary>
    public XGaFloat64Multivector CovariantDerivative(Field field, XGaFloat64Vector a) => Project(DirectionalDerivative(field, a));

    /// <summary>∂F = Σ xⁱ ∂_i F for the tangent vectors x_i of the surface and their reciprocal vectors xⁱ.</summary>
    public XGaFloat64Multivector VectorDerivative(Field field) => Sum(GetRates(field), Gp);

    /// <summary>∇F, the projection of ∂F onto the tangent space.</summary>
    public XGaFloat64Multivector CovariantVectorDerivative(Field field) => Project(VectorDerivative(field));

    /// <summary>The gradient of a function with real values, a tangent vector.</summary>
    public XGaFloat64Vector Gradient(ScalarField field) => Sum(GetRates(Lift(field)), Gp).GetVectorPart();

    /// <summary>∇·F, the covariant divergence of a field in the surface.</summary>
    public XGaFloat64Multivector Divergence(Field field) => Project(Sum(GetRates(field), Lcp));

    /// <summary>∇∧F, the covariant curl of a field in the surface.</summary>
    public XGaFloat64Multivector Curl(Field field) => Project(Sum(GetRates(field), Op));

    /// <summary>∇·∇F, the Laplacian of the covariant derivative. The multivectors of the field must belong to the surface.</summary>
    public XGaFloat64Multivector Laplacian(Field field) => GetLaplacian((t, i, j) => Evaluate(field, t, [(1, i), (2, j)], (i, j)));

    /// <summary>The Laplace-Beltrami operator of a function with real values.</summary>
    public double Laplacian(ScalarField field) => Laplacian(Lift(field)).Scalar();

    /// <inheritdoc cref="DirectionalDerivative(Field, XGaFloat64Vector)"/>
    public XGaFloat64Multivector DirectionalDerivativeInCoordinates(CoordinateField field, XGaFloat64Vector a)
        => Directional(GetRates(field), a);

    /// <inheritdoc cref="CovariantDerivative"/>
    public XGaFloat64Multivector CovariantDerivativeInCoordinates(CoordinateField field, XGaFloat64Vector a)
        => Project(DirectionalDerivativeInCoordinates(field, a));

    /// <inheritdoc cref="VectorDerivative"/>
    public XGaFloat64Multivector VectorDerivativeInCoordinates(CoordinateField field) => Sum(GetRates(field), Gp);

    /// <inheritdoc cref="Gradient"/>
    public XGaFloat64Vector GradientInCoordinates(ScalarCoordinateField field) => Sum(GetRates(Lift(field)), Gp).GetVectorPart();

    /// <inheritdoc cref="Divergence"/>
    public XGaFloat64Multivector DivergenceInCoordinates(CoordinateField field) => Project(Sum(GetRates(field), Lcp));

    /// <inheritdoc cref="Curl"/>
    public XGaFloat64Multivector CurlInCoordinates(CoordinateField field) => Project(Sum(GetRates(field), Op));

    /// <inheritdoc cref="Laplacian(Field)"/>
    public XGaFloat64Multivector LaplacianInCoordinates(CoordinateField field)
        => GetLaplacian((t, i, j) => Evaluate(field, t, [(1, i), (2, j)]));

    /// <inheritdoc cref="Laplacian(ScalarField)"/>
    public double LaplacianInCoordinates(ScalarCoordinateField field) => LaplacianInCoordinates(Lift(field)).Scalar();

    private XGaFloat64Multivector GetLaplacian(Func<JetTruncation, int, int, Jet> evaluate)
    {
        var truncation = JetTruncation.Multilinear(2);
        var first = new XGaFloat64Multivector[_m];
        var total = Scalar(0);
        for (var i = 0; i < _m; i++)
        for (var j = i; j < _m; j++)
        {
            var value = evaluate(truncation, i, j);
            if (i == j) first[i] = Coefficient(value, 1);
            total += Coefficient(value, 3).Times((i == j ? 1 : 2) * _inverse[i, j]);
        }

        for (var k = 0; k < _m; k++) total -= first[k].Times(_christoffel[k].PointwiseMultiply(_inverse).RowSums().Sum());

        // The projection turns with the tangent space: P ∂_i (P ∂_j F) = P ∂_i ∂_j F + P (∂_i P) ∂_j F.
        var square = TangentBlade.Sp(TangentBlade.Reverse());
        for (var i = 0; i < _m; i++)
        {
            var up = first.Select((d, j) => d.Times(_inverse[i, j])).Aggregate((x, y) => x + y);
            var rate = GetBladeRate(DenseVector.Create(_m, k => k == i ? 1 : 0));
            total += up.Lcp(rate).Gp(_bladeInverse) + up.Lcp(TangentBlade).Gp(rate.Reverse().Divide(square));
        }

        return Project(total);
    }

    /// <summary>The derivative of the unit tangent blade along the tangent vector with components a.</summary>
    private XGaFloat64Multivector GetBladeRate(RealVector a)
    {
        var turned = Turn(a);
        var total = Scalar(0);
        for (var j = 0; j < _m; j++)
        {
            var columns = _t.Clone();
            columns.SetColumn(j, turned.Column(j));
            total += GetBlade(columns);
        }

        return total.Divide(_volume);
    }

    // ------------------------------------------------------------------------------------------------------ curvature

    /// <summary>The second fundamental form of the tangent vector with components a and each vector of the basis.</summary>
    private RealMatrix Turn(RealVector a) => DenseMatrix.OfRowVectors(_second.Select(s => s * a));

    private RealVector GetForm(RealVector a, RealVector b) => DenseVector.Create(_n, k => a * (_second[k] * b));

    /// <summary>The inner products of a normal vector and the second fundamental form.</summary>
    private RealMatrix GetForm(XGaFloat64Vector normal) => Combine((_metric * ToArray(normal)).ToRowMatrix(), _second)[0];

    /// <summary>The normal part of the derivative along a of a tangent field with the value b. It is symmetric.</summary>
    public XGaFloat64Vector SecondFundamentalForm(XGaFloat64Vector a, XGaFloat64Vector b)
        => ToVector(GetForm(GetComponents(a), GetComponents(b)));

    /// <summary>S(a) = I⁻¹ a·∂I for the unit tangent blade I: the angular velocity of the tangent space along a. The second
    /// fundamental form of a and b is b·S(a).</summary>
    public XGaFloat64Bivector ShapeBivector(XGaFloat64Vector a) => _bladeInverse.Gp(GetBladeRate(GetComponents(a))).GetBivectorPart();

    /// <summary>The tangent part of −a·∂N for a field N of normal vectors.</summary>
    /// <param name="a">A tangent vector.</param>
    /// <param name="normal">The value of N. The default is the unit normal of a hypersurface.</param>
    /// <remarks>The inner product of the result with a tangent vector b is N·<see cref="SecondFundamentalForm"/>(a, b).</remarks>
    public XGaFloat64Vector ShapeOperator(XGaFloat64Vector a, XGaFloat64Vector? normal = null)
        => ToVector(_reciprocal * (GetForm(normal ?? GetNormal()) * GetComponents(a)));

    /// <summary>The eigenvalues and eigenvectors of the shape operator, from the largest to the smallest value. The metric of the
    /// surface must be positive definite.</summary>
    /// <param name="normal">The normal vector. The default is the unit normal of a hypersurface.</param>
    public IReadOnlyList<XGaFloat64PrincipalCurvature> PrincipalCurvatures(XGaFloat64Vector? normal = null)
    {
        var form = GetForm(normal ?? GetNormal());
        if (!(_gram.Evd(Symmetricity.Symmetric).EigenValues.Min(x => x.Real) > 0))
            throw new InvalidOperationException("The principal curvatures need a surface with a positive definite metric.");
        var factor = _inverse.Cholesky().Factor;
        var scaled = factor.Transpose() * form * factor;
        var evd = (0.5 * (scaled + scaled.Transpose())).Evd(Symmetricity.Symmetric);
        var axes = _t * (factor * evd.EigenVectors);
        return Enumerable.Range(0, _m)
            .Select(i => new XGaFloat64PrincipalCurvature(evd.EigenValues[i].Real, ToVector(axes.Column(i))))
            .OrderByDescending(c => c.Value)
            .ToArray();
    }

    /// <summary>The mean of the second fundamental form, a normal vector. It is zero on a minimal surface.</summary>
    public XGaFloat64Vector MeanCurvatureVector() => ToVector(GetTrace() / _m);

    private RealVector GetTrace() => DenseVector.Create(_n, k => _second[k].PointwiseMultiply(_inverse).RowSums().Sum());

    /// <summary>The mean of the principal curvatures.</summary>
    /// <param name="normal">The normal vector. The default is the unit normal of a hypersurface.</param>
    public double MeanCurvature(XGaFloat64Vector? normal = null) => MeanCurvatureVector().Sp(normal ?? GetNormal());

    /// <summary>The Riemann curvature as a linear map Ω of bivectors: (∇_a ∇_b − ∇_b ∇_a) c = Ω(a∧b)·c for constant coordinates. On
    /// a sphere with the radius r it is a∧b / r².</summary>
    public XGaFloat64Bivector CurvatureBivector(XGaFloat64Vector a, XGaFloat64Vector b)
    {
        var w = Turn(GetComponents(a)).Transpose() * _metric * Turn(GetComponents(b));
        w = _reciprocal * (w - w.Transpose()) * _reciprocal.Transpose();
        return Processor.MatrixToBivector(w, 0);
    }

    /// <summary>The curvature of the surface in the plane of two tangent vectors. For a surface of dimension 2 it is the Gaussian
    /// curvature.</summary>
    public double SectionalCurvature(XGaFloat64Vector a, XGaFloat64Vector b)
    {
        var (x, y) = (GetComponents(a), GetComponents(b));
        var (xx, xy, yy) = (GetForm(x, x), GetForm(x, y), GetForm(y, y));
        var mixed = x * (_gram * y);
        var area = x * (_gram * x) * (y * (_gram * y)) - mixed * mixed;
        var size = _gram.Enumerate().Max(Math.Abs);
        if (!(Math.Abs(area) > 1e-12 * (x * x) * (y * y) * size * size))
            throw new ArgumentException("The sectional curvature needs two vectors that span a plane that is not degenerate.");
        return (xx * (_metric * yy) - xy * (_metric * xy)) / area;
    }

    /// <summary>The Ricci curvature Ric(a, b).</summary>
    /// <param name="a">A tangent vector.</param>
    /// <param name="b">A tangent vector. The default is <paramref name="a"/>.</param>
    public double RicciCurvature(XGaFloat64Vector a, XGaFloat64Vector? b = null)
    {
        var x = GetComponents(a);
        return x * (GetRicci() * (b is null ? x : GetComponents(b)));
    }

    /// <summary>The trace of the Ricci curvature. For a surface of dimension 2 it is twice the Gaussian curvature.</summary>
    public double ScalarCurvature() => GetRicci().PointwiseMultiply(_inverse).RowSums().Sum();

    private RealMatrix GetRicci()
    {
        var total = Combine((_metric * GetTrace()).ToRowMatrix(), _second)[0];
        for (var p = 0; p < _n; p++)
        for (var q = 0; q < _n; q++)
            if (_metric[p, q] != 0) total -= _metric[p, q] * (_second[p] * _inverse * _second[q]);
        return total;
    }
}

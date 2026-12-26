using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.Scalars;
using static NuGA.NET.QuadraticSpaces.Calculus.CalculusMatrices;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>A blade w·q₁ ∧ … ∧ q_k of a quadratic space and its rates.</summary>
/// <remarks>
/// A rate has the relative rate ρ of the weight and an n×k matrix N with QᵀN = 0. <see cref="QuadraticSubspaceRate"/>
/// describes both.
/// </remarks>
public sealed partial class SubspaceTangent<TSubspace, TBivector, TSimilitude>
    : QuadraticTangent<TSubspace, TBivector, TSimilitude>, IQuadraticTangent<QuadraticSubspaceRate>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    internal SubspaceTangent(SpaceFamily<TSubspace, TBivector, TSimilitude> space, TSubspace value, double[] weightRates, RealMatrix[] basisRates)
        : base(space, weightRates.Length)
    {
        Value = value;
        Q = space.Basis(value);
        W = space.Weight(value);
        Rho = weightRates;
        N = basisRates;
    }

    /// <summary>The blade.</summary>
    public TSubspace Value { get; }

    /// <summary>The grade of the blade.</summary>
    public int Grade => Q.ColumnCount;

    private RealMatrix Q { get; }

    private double W { get; }

    internal double[] Rho { get; }

    internal RealMatrix[] N { get; }

    /// <summary>The weight. Its sign depends on the orientation of the stored basis.</summary>
    public Float64ScalarJet Weight => Number(W, p => W * Rho[p]);

    /// <inheritdoc />
    public QuadraticSubspaceRate Derivative(int k = 1) => new(Value, Q, W, Rho[k - 1], N[k - 1]);

    /// <inheritdoc />
    public RealVector GetCoordinates(int k = 1) => Derivative(k).ToCoordinates();

    /// <inheritdoc />
    public QuadraticSubspaceRate FromCoordinates(RealVector coordinates)
        => throw new NotSupportedException("The rates of a blade at different points cannot be compared.");

    // ------------------------------------------------------------------------------------------------ construction

    /// <summary>weight·x₁ ∧ … ∧ x_k.</summary>
    /// <param name="vectors">The vectors, at least one. Use the method Constant for the ones without rates.</param>
    /// <param name="weight">The weight, a number with rates.</param>
    public static SubspaceTangent<TSubspace, TBivector, TSimilitude> FromVectors(
        IReadOnlyList<VectorTangent<TSubspace, TBivector, TSimilitude>> vectors, Float64ScalarJet weight)
    {
        if (vectors.Count == 0) throw new ArgumentException("At least one vector is needed.", nameof(vectors));
        var first = vectors[0];
        foreach (var v in vectors) first.Check(v);
        var a = DenseMatrix.OfColumnVectors(vectors.Select(v => v.Value));
        var da = first.Map(p => (RealMatrix)DenseMatrix.OfColumnVectors(vectors.Select(v => v.D[p])));

        return FromFrame(first.Space, first.Space.Subspace(a, weight.Value), weight.Value, a, da, first.Relative(weight));
    }

    /// <summary>x₁ ∧ … ∧ x_k.</summary>
    /// <param name="vectors">The vectors, at least one. Use the method Constant for the ones without rates.</param>
    public static SubspaceTangent<TSubspace, TBivector, TSimilitude> FromVectors(params VectorTangent<TSubspace, TBivector, TSimilitude>[] vectors)
        => FromVectors(vectors, vectors.Length == 0 ? Float64ScalarJet.Variable(1, 0) : vectors[0].Constant(1));

    private SubspaceTangent<TSubspace, TBivector, TSimilitude> FromScalar(Float64ScalarJet value)
        => new(Space, Space.Scalar(value.Value), Relative(value), Map(_ => (RealMatrix)Zeros(Space.Dimensions, 0)));

    /// <summary>The rates of c·a₁ ∧ … ∧ a_k from the rates da of the columns and the relative rates ρ of the number c.</summary>
    /// <remarks>
    /// The rates N and ρ are relative to the weight w of the blade. For nearly dependent columns w has a large relative error,
    /// so the adjugate is divided by the stored weight instead of a new determinant. This keeps w·N and w·ρ accurate.
    /// </remarks>
    internal static SubspaceTangent<TSubspace, TBivector, TSimilitude> FromFrame(
        SpaceFamily<TSubspace, TBivector, TSimilitude> space, TSubspace value, double c, RealMatrix a, RealMatrix[] da, double[] rho)
    {
        var (q, w) = (space.Basis(value), space.Weight(value));
        var k = a.ColumnCount;
        if (q.ColumnCount != k || w == 0) throw ZeroBlade();
        if (k == 0) return new SubspaceTangent<TSubspace, TBivector, TSimilitude>(space, value, rho, da);

        // The columns of X = dA·(QᵀA)⁻¹ are the rates of the columns of Q, up to a constant change of basis. The columns are
        // scaled to length 1, so that the products of their lengths cannot overflow.
        var sizes = Enumerable.Range(0, k).Select(j => a.Column(j).L2Norm()).ToArray();
        var cross = q.TransposeThisAndMultiply(a);
        for (var j = 0; j < k; j++) cross.SetColumn(j, cross.Column(j) / sizes[j]);
        var (adjugate, determinant) = AdjugateAndDeterminant(cross);
        var factor = sizes.Aggregate(c, (x, y) => x * y) / w;
        for (var j = 0; j < k; j++) adjugate.SetRow(j, adjugate.Row(j) * (factor / sizes[j]));

        var weightRates = new double[rho.Length];
        var basisRates = new RealMatrix[rho.Length];
        for (var p = 0; p < rho.Length; p++)
        {
            var x = da[p] * adjugate;
            var inside = q.TransposeThisAndMultiply(x);
            weightRates[p] = rho[p] * determinant * factor + inside.Trace();
            basisRates[p] = x - q * inside;
        }

        return new SubspaceTangent<TSubspace, TBivector, TSimilitude>(space, value, weightRates, basisRates);
    }

    private SubspaceTangent<TSubspace, TBivector, TSimilitude> New(TSubspace value, Func<int, double> rho, Func<int, RealMatrix> n)
        => new(Space, value, Map(rho), Map(n));

    /// <summary>The same rates for a blade that differs by a constant factor.</summary>
    private SubspaceTangent<TSubspace, TBivector, TSimilitude> With(TSubspace value) => new(Space, value, Rho, N);

    /// <summary>The same rates for the same blade with a different orthonormal basis.</summary>
    private SubspaceTangent<TSubspace, TBivector, TSimilitude> Rebase(TSubspace value)
    {
        var turn = Q.TransposeThisAndMultiply(Space.Basis(value));

        return New(value, p => Rho[p], p => N[p] * turn);
    }

    private double[] Sum(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
        => Map(p => Rho[p] + other.Rho[p]);

    private void Require(TSubspace value, int k)
    {
        if (Space.Basis(value).ColumnCount != k || Space.Weight(value) == 0) throw ZeroBlade();
    }

    // -------------------------------------------------------------------------------------- weight and involutions

    /// <summary>The product with a number that has rates.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Times(Float64ScalarJet s)
    {
        var d = Relative(s);

        return New(Space.WithWeight(Value, W * s.Value), p => Rho[p] + d[p], p => N[p]);
    }

    /// <summary>The product with a constant number.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Times(double s) => With(Space.WithWeight(Value, W * s));

    /// <summary>The quotient by a number that has rates.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Divide(Float64ScalarJet s) => Times(1 / s);

    /// <summary>The quotient by a constant number.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Divide(double s) => With(Space.WithWeight(Value, W / s));

    /// <summary>The product with a constant number.</summary>
    public static SubspaceTangent<TSubspace, TBivector, TSimilitude> operator *(
        SubspaceTangent<TSubspace, TBivector, TSimilitude> a, double s) => a.Times(s);

    /// <summary>The product with a constant number.</summary>
    public static SubspaceTangent<TSubspace, TBivector, TSimilitude> operator *(
        double s, SubspaceTangent<TSubspace, TBivector, TSimilitude> a) => a.Times(s);

    /// <summary>The product with a number that has rates.</summary>
    public static SubspaceTangent<TSubspace, TBivector, TSimilitude> operator *(
        SubspaceTangent<TSubspace, TBivector, TSimilitude> a, Float64ScalarJet s) => a.Times(s);

    /// <summary>The product with a number that has rates.</summary>
    public static SubspaceTangent<TSubspace, TBivector, TSimilitude> operator *(
        Float64ScalarJet s, SubspaceTangent<TSubspace, TBivector, TSimilitude> a) => a.Times(s);

    /// <summary>The quotient by a constant number.</summary>
    public static SubspaceTangent<TSubspace, TBivector, TSimilitude> operator /(
        SubspaceTangent<TSubspace, TBivector, TSimilitude> a, double s) => a.Divide(s);

    /// <summary>The quotient by a number that has rates.</summary>
    public static SubspaceTangent<TSubspace, TBivector, TSimilitude> operator /(
        SubspaceTangent<TSubspace, TBivector, TSimilitude> a, Float64ScalarJet s) => a.Divide(s);

    /// <summary>The negative.</summary>
    public static SubspaceTangent<TSubspace, TBivector, TSimilitude> operator -(
        SubspaceTangent<TSubspace, TBivector, TSimilitude> a) => a.Times(-1);

    /// <summary>The negative.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Negative() => -this;

    /// <summary>The same span with a new weight.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> WithWeight(Float64ScalarJet w)
    {
        var d = Relative(w);

        return New(Space.WithWeight(Value, w.Value), p => d[p], p => N[p]);
    }

    /// <summary>The same span with a new constant weight.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> WithWeight(double w) => WithWeight(Constant(w));

    /// <summary>The reverse.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> GaReverse() => With(Space.Reverse(Value));

    /// <summary>The grade involution.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> GaGradeInvolution() => With(Space.GradeInvolution(Value));

    /// <summary>The Clifford conjugate.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> GaCliffordConjugate() => With(Space.CliffordConjugate(Value));

    /// <summary>The inverse. A null blade has none, and the library throws.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> GaInverse()
    {
        var value = Space.Inverse(Value);
        if (Grade == 0) return New(value, p => -Rho[p], p => N[p]);
        var mq = Metric * Q;
        var g = Q.TransposeThisAndMultiply(mq).Inverse();

        // The relative rate of the squared magnitude is 2ρ + 2 tr(G⁻¹QᵀMN).
        return New(value, p => -Rho[p] - 2 * TraceOfProduct(g, mq.TransposeThisAndMultiply(N[p])), p => N[p]);
    }

    // ----------------------------------------------------------------------------------------------------- numbers

    /// <summary>K = Q_AᵀMQ_B and its rates.</summary>
    private (RealMatrix K, RealMatrix[] Rates) Cross(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
    {
        var (ma, mb) = (Metric * Q, Metric * other.Q);

        return (Q.TransposeThisAndMultiply(mb),
            Map(p => N[p].TransposeThisAndMultiply(mb) + ma.TransposeThisAndMultiply(other.N[p])));
    }

    /// <summary>The scalar product of two blades. It has a derivative at zero as well.</summary>
    public Float64ScalarJet InnerProduct(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
    {
        Check(other);
        var k = Grade;
        if (k != other.Grade) return Constant(0);
        var value = Space.InnerProduct(Value, other.Value);
        var w = (k & 2) == 0 ? W * other.W : -W * other.W; // the reverse of a blade of grade k has the sign (−1)^(k(k−1)/2)
        if (k == 0) return Number(value, p => w * (Rho[p] + other.Rho[p]));

        var (cross, rates) = Cross(other);
        var (adjugate, determinant) = AdjugateAndDeterminant(cross);

        return Number(value, p => w * ((Rho[p] + other.Rho[p]) * determinant + TraceOfProduct(adjugate, rates[p])));
    }

    /// <summary>The scalar product with a constant blade.</summary>
    public Float64ScalarJet InnerProduct(TSubspace other) => InnerProduct(Constant(other));

    private Float64ScalarJet WithValue(Float64ScalarJet s, double value, double sign = 1) => Number(value, p => sign * s.Coefficients[p + 1]);

    /// <summary>The scalar product with the reverse.</summary>
    public Float64ScalarJet MagnitudeSquared()
        => WithValue(InnerProduct(this), Space.MagnitudeSquared(Value), (Grade & 2) == 0 ? 1 : -1);

    /// <summary>The square root of the absolute value of <see cref="MagnitudeSquared"/>.</summary>
    public Float64ScalarJet Magnitude() => MagnitudeSquared().Abs().Sqrt();

    /// <summary>The blade with magnitude 1.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> DivideByMagnitude() => Divide(Magnitude());

    /// <summary>The number A².</summary>
    public Float64ScalarJet Squared() => WithValue(InnerProduct(this), Space.Squared(Value));

    /// <summary>The vector of a blade of grade 1.</summary>
    public VectorTangent<TSubspace, TBivector, TSimilitude> ToVector()
    {
        var v = Space.ToVector(Value);

        return new VectorTangent<TSubspace, TBivector, TSimilitude>(Space, v, Map(p => Rho[p] * v + W * N[p].Column(0)));
    }

    /// <summary>The number of a blade of grade 0.</summary>
    public Float64ScalarJet ToScalar()
        => Grade == 0 ? Weight : throw new InvalidOperationException("The blade is not a scalar.");

    /// <summary>The bivector of a blade of grade 2.</summary>
    public BivectorTangent<TSubspace, TBivector, TSimilitude> ToBivector()
    {
        var value = Space.ToBivector(Value);
        var c = Space.Coefficients(value);

        return new BivectorTangent<TSubspace, TBivector, TSimilitude>(Space, value, Map(p =>
        {
            var half = N[p].Column(0).OuterProduct(Q.Column(1)) + Q.Column(0).OuterProduct(N[p].Column(1));

            return Rho[p] * c + W * (half - half.Transpose());
        }));
    }

    // ---------------------------------------------------------------------------------------------------- products

    /// <summary>The outer product.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> GaOp(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
    {
        Check(other);
        var value = Space.Op(Value, other.Value);
        if (Grade == 0) return new(Space, value, Sum(other), other.N);
        if (other.Grade == 0) return new(Space, value, Sum(other), N);
        if (Grade + other.Grade > Space.Dimensions) return Constant(value);

        return FromFrame(Space, value, W * other.W, Q.Append(other.Q), Map(p => N[p].Append(other.N[p])), Sum(other));
    }

    /// <summary>The outer product with a constant blade.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> GaOp(TSubspace other) => GaOp(Constant(other));

    /// <summary>The outer product with a vector.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> GaOp(VectorTangent<TSubspace, TBivector, TSimilitude> other) => GaOp(Check(other).ToSubspace());

    /// <summary>The left contraction A ⌋ B.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> LeftContraction(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
    {
        Check(other);
        var value = Space.LeftContraction(Value, other.Value);
        if (Grade > other.Grade) return Constant(value);
        if (Grade == 0) return new(Space, value, Sum(other), other.N);
        if (Grade == other.Grade) return FromScalar(InnerProduct(other));
        Require(value, other.Grade - Grade);
        var (cross, rates) = Cross(other);
        var inverse = PseudoInverse(cross);
        var y = other.Q.TransposeThisAndMultiply(Space.Basis(value));

        return New(value, p => Rho[p] + other.Rho[p] + TraceOfProduct(inverse, rates[p]),
            p => other.N[p] * y - other.Q * (inverse * (rates[p] * y)));
    }

    /// <summary>The left contraction A ⌋ B with a constant blade B.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> LeftContraction(TSubspace other) => LeftContraction(Constant(other));

    /// <summary>The right contraction A ⌊ B.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> RightContraction(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
    {
        Check(other);
        var value = Space.RightContraction(Value, other.Value);
        if (Grade < other.Grade) return Constant(value);
        if (other.Grade == 0) return new(Space, value, Sum(other), N);
        if (Grade == other.Grade) return FromScalar(InnerProduct(other));
        Require(value, Grade - other.Grade);
        var (cross, rates) = Cross(other);
        var inverse = PseudoInverse(cross);
        var y = Q.TransposeThisAndMultiply(Space.Basis(value));

        return New(value, p => Rho[p] + other.Rho[p] + TraceOfProduct(inverse, rates[p]),
            p => N[p] * y - Q * inverse.TransposeThisAndMultiply(rates[p].TransposeThisAndMultiply(y)));
    }

    /// <summary>The right contraction A ⌊ B with a constant blade B.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> RightContraction(TSubspace other) => RightContraction(Constant(other));

    /// <summary>The left contraction v ⌋ A with a vector.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> VectorLeftContraction(VectorTangent<TSubspace, TBivector, TSimilitude> vector)
        => Grade == 0
            ? Constant(Space.ScalarZero())
            : Check(vector).ToSubspace().LeftContraction(this).Rebase(Space.VectorLeftContraction(Value, vector.Value));

    /// <summary>The left contraction v ⌋ A with a constant vector.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> VectorLeftContraction(RealVector vector) => VectorLeftContraction(Constant(vector));

    /// <summary>The right contraction A ⌊ v with a vector.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> VectorRightContraction(VectorTangent<TSubspace, TBivector, TSimilitude> vector)
        => Grade == 0
            ? Constant(Space.ScalarZero())
            : RightContraction(Check(vector).ToSubspace()).Rebase(Space.VectorRightContraction(Value, vector.Value));

    /// <summary>The right contraction A ⌊ v with a constant vector.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> VectorRightContraction(RealVector vector) => VectorRightContraction(Constant(vector));

    // ------------------------------------------------------------------------------------------------------- duals

    /// <summary>The rates of the Euclidean complement of the blade with the basis q and the basis rates n.</summary>
    private SubspaceTangent<TSubspace, TBivector, TSimilitude> Hodge(TSubspace value, RealMatrix q, RealMatrix[] n, double[] rho)
    {
        var v = Space.Basis(value);

        return new(Space, value, rho, q.ColumnCount == 0 || v.ColumnCount == 0
            ? Map(_ => (RealMatrix)Zeros(v.RowCount, v.ColumnCount))
            : Map(p => -q * n[p].TransposeThisAndMultiply(v)));
    }

    /// <summary>The image under the metric matrix.</summary>
    private SubspaceTangent<TSubspace, TBivector, TSimilitude> MetricImage()
    {
        if (Space.IsEuclidean || Grade == 0) return this;
        var a = Metric * Q;

        return FromFrame(Space, Space.Subspace(a, W), W, a, Map(p => (RealMatrix)(Metric * N[p])), Rho);
    }

    private SubspaceTangent<TSubspace, TBivector, TSimilitude> MetricHodge(TSubspace value, bool isUnit = false)
    {
        var image = MetricImage();

        return Hodge(value, image.Q, image.N, isUnit ? ZeroRates : image.Rho);
    }

    /// <summary>The metric undual.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> GaUndual() => MetricHodge(Space.Undual(Value));

    /// <summary>The metric dual. It needs a metric that is not degenerate.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> GaDual() => MetricHodge(Space.Dual(Value));

    /// <summary>The Hodge dual.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> HodgeDual() => Hodge(Space.HodgeDual(Value), Q, N, Rho);

    /// <summary>The inverse of the Hodge dual.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> HodgeUndual() => Hodge(Space.HodgeUndual(Value), Q, N, Rho);

    /// <summary>The metric complement with weight 1.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Complement() => MetricHodge(Space.Complement(Value), true);

    // -------------------------------------------------------------------------------------------------------- maps

    /// <summary>The image under a constant matrix.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> MapUsing(RealMatrix matrix)
        => Grade == 0
            ? With(Space.Map(Value, matrix))
            : FromFrame(Space, Space.Map(Value, matrix), W, matrix * Q, Map(p => matrix * N[p]), Rho);

    /// <summary>The image under a similitude.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> MapUsing(SimilitudeTangent<TSubspace, TBivector, TSimilitude> similitude)
        => similitude.MapSubspace(this);

    // ------------------------------------------------------------------------------------------------- projections

    /// <summary>The metric projection of the columns of x and its rates.</summary>
    private (RealMatrix Y, RealMatrix[] Rates) ProjectColumns(RealMatrix x, RealMatrix[] dx)
    {
        var (n, k) = (Q.RowCount, Grade);
        if (k == 0 || x.ColumnCount == 0) return (Zeros(n, x.ColumnCount), Map(_ => (RealMatrix)Zeros(n, x.ColumnCount)));
        if (k == n) return (x, dx);
        RealMatrix c, y;
        if (Space.IsEuclidean)
        {
            c = Q.TransposeThisAndMultiply(x);
            y = Q * c;
            var rest = x - y;

            return (y, Map(p => N[p] * c + Q * (N[p].TransposeThisAndMultiply(rest) + Q.TransposeThisAndMultiply(dx[p]))));
        }

        var mq = Metric * Q;
        var dg = Map(p =>
        {
            var half = mq.TransposeThisAndMultiply(N[p]);

            return half + half.Transpose();
        });
        var g = Q.TransposeThisAndMultiply(mq);
        var (inverse, rates, nullSpace) = SymmetricPseudoInverse(
            g, dg, Space.Tolerances.Rank * Math.Max(MaxAbs(Metric), MaxAbs(g)));
        var mx = mq.TransposeThisAndMultiply(x);
        c = inverse * mx;
        y = Q * c;
        if (nullSpace.ColumnCount > 0)
        {
            CheckNullPart(mq, dg, nullSpace);
            var full = Metric * x;

            return (y, Map(p => N[p] * c + Q * (rates[p] * mx
                + inverse * (N[p].TransposeThisAndMultiply(full) + mq.TransposeThisAndMultiply(dx[p])))));
        }

        // With an orthonormal basis W of the image M·Q the projection is Q·(WᵀQ)⁻¹·Wᵀ. The condition number of WᵀQ is smaller
        // than that of the Gram matrix QᵀMQ.
        var image = MetricImage();
        var cross = image.Q.TransposeThisAndMultiply(Q).LU();
        c = cross.Solve(image.Q.TransposeThisAndMultiply(x));
        y = Q * c;
        var residual = x - y;

        return (y, Map(p => N[p] * c + Q * cross.Solve(
            image.N[p].TransposeThisAndMultiply(residual) + image.Q.TransposeThisAndMultiply(dx[p] - N[p] * c))));
    }

    /// <summary>A projection onto a null blade has a derivative only along blades that stay null.</summary>
    private void CheckNullPart(RealMatrix mq, RealMatrix[] dg, RealMatrix nullSpace)
    {
        var inverse = PseudoInverse(mq, 1e-12);
        for (var p = 0; p < Count; p++)
        {
            var moved = Metric * N[p] * nullSpace;
            var rest = MaxAbs(moved - mq * (inverse * moved));
            var inner = MaxAbs(nullSpace.TransposeThisAndMultiply(dg[p]) * nullSpace);
            if (Math.Max(rest, inner) > Compatibility * MaxAbs(Metric) * MaxAbs(N[p]))
                throw new ArgumentException(
                    "The projection onto a null blade has no derivative in a direction that leaves the null blades.");
        }
    }

    /// <summary>The projection of a vector onto the blade.</summary>
    public VectorTangent<TSubspace, TBivector, TSimilitude> ProjectVector(VectorTangent<TSubspace, TBivector, TSimilitude> vector)
    {
        Check(vector);
        var (_, d) = ProjectColumns(vector.Value.ToColumnMatrix(), Map(p => vector.D[p].ToColumnMatrix()));

        return new VectorTangent<TSubspace, TBivector, TSimilitude>(Space, Space.ProjectVector(Value, vector.Value), Map(p => d[p].Column(0)));
    }

    /// <summary>The projection of a constant vector onto the blade.</summary>
    public VectorTangent<TSubspace, TBivector, TSimilitude> ProjectVector(RealVector vector) => ProjectVector(Constant(vector));

    /// <summary>The rejection of a vector from the blade.</summary>
    public VectorTangent<TSubspace, TBivector, TSimilitude> RejectVector(VectorTangent<TSubspace, TBivector, TSimilitude> vector) => vector - ProjectVector(vector);

    /// <summary>The rejection of a constant vector from the blade.</summary>
    public VectorTangent<TSubspace, TBivector, TSimilitude> RejectVector(RealVector vector) => RejectVector(Constant(vector));

    /// <summary>The reflection of a vector in the blade.</summary>
    public VectorTangent<TSubspace, TBivector, TSimilitude> ReflectVector(VectorTangent<TSubspace, TBivector, TSimilitude> vector) => 2d * ProjectVector(vector) - vector;

    /// <summary>The reflection of a constant vector in the blade.</summary>
    public VectorTangent<TSubspace, TBivector, TSimilitude> ReflectVector(RealVector vector) => ReflectVector(Constant(vector));

    /// <summary>The image of a blade under inside·P + outside·1, where P is the projection onto this blade.</summary>
    private SubspaceTangent<TSubspace, TBivector, TSimilitude> MapBasis(SubspaceTangent<TSubspace, TBivector, TSimilitude> other, TSubspace value, double inside, double outside)
    {
        if (other.Grade == 0) return other.With(value);
        var (y, dy) = ProjectColumns(other.Q, other.N);

        return FromFrame(Space, value, other.W, inside * y + outside * other.Q, Map(p => inside * dy[p] + outside * other.N[p]), other.Rho);
    }

    /// <summary>The projection of another blade onto this one.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> ProjectSubspace(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
        => MapBasis(Check(other), Space.ProjectSubspace(Value, other.Value), 1, 0);

    /// <summary>The projection of a constant blade onto this one.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> ProjectSubspace(TSubspace other) => ProjectSubspace(Constant(other));

    /// <summary>The rejection of another blade from this one.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> RejectSubspace(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
        => MapBasis(Check(other), Space.RejectSubspace(Value, other.Value), -1, 1);

    /// <summary>The rejection of a constant blade from this one.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> RejectSubspace(TSubspace other) => RejectSubspace(Constant(other));

    /// <summary>The reflection of another blade in this one.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> ReflectSubspace(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
        => MapBasis(Check(other), Space.ReflectSubspace(Value, other.Value), 2, -1);

    /// <summary>The reflection of a constant blade in this one.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> ReflectSubspace(TSubspace other) => ReflectSubspace(Constant(other));

    private SubspaceTangent<TSubspace, TBivector, TSimilitude> SignedReflection(SubspaceTangent<TSubspace, TBivector, TSimilitude> mirror, int grade)
        => (grade & 1) == 0 ? mirror.ReflectSubspace(this) : -mirror.ReflectSubspace(this);

    /// <summary>The reflection of this direct (OPNS) blade in a direct mirror.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> OpnsReflectInOpnsSubspace(SubspaceTangent<TSubspace, TBivector, TSimilitude> mirror) => SignedReflection(mirror, 0);

    /// <summary>The reflection of this direct (OPNS) blade in a dual (IPNS) mirror.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> OpnsReflectInIpnsSubspace(SubspaceTangent<TSubspace, TBivector, TSimilitude> mirror) => SignedReflection(mirror, Grade);

    /// <summary>The reflection of this dual (IPNS) blade in a direct mirror.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> IpnsReflectInOpnsSubspace(SubspaceTangent<TSubspace, TBivector, TSimilitude> mirror)
        => SignedReflection(mirror, mirror.Grade + Space.Dimensions);

    /// <summary>The reflection of this dual (IPNS) blade in a dual mirror.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> IpnsReflectInIpnsSubspace(SubspaceTangent<TSubspace, TBivector, TSimilitude> mirror)
        => SignedReflection(mirror, mirror.Grade + Grade);

    private SubspaceTangent<TSubspace, TBivector, TSimilitude> SubtractNormal(VectorTangent<TSubspace, TBivector, TSimilitude> normal, double factor, TSubspace value)
    {
        if (Grade == 0) return With(value);
        var size = normal.Value.L2Norm();
        var x = normal.Value / size;
        var mx = Metric * x;
        var square = x.DotProduct(mx);
        var c = Q.TransposeThisAndMultiply(mx) / square;

        return FromFrame(Space, value, W, Q - factor * x.OuterProduct(c), Map(p =>
        {
            var dx = normal.D[p] / size;
            var dc = (Q.TransposeThisAndMultiply(Metric * dx) + N[p].TransposeThisAndMultiply(mx) - 2 * dx.DotProduct(mx) * c) / square;

            return N[p] - factor * (dx.OuterProduct(c) + x.OuterProduct(dc));
        }), Rho);
    }

    /// <summary>The reflection in the hyperplane with a given normal. The library throws for a null normal.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> ReflectInHyperPlane(VectorTangent<TSubspace, TBivector, TSimilitude> normal)
        => SubtractNormal(Check(normal), 2, Space.ReflectInHyperPlane(Value, normal.Value));

    /// <summary>The reflection in the hyperplane with a given constant normal.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> ReflectInHyperPlane(RealVector normal) => ReflectInHyperPlane(Constant(normal));

    /// <summary>The projection onto the hyperplane with a given normal. The library throws for a null normal.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> ProjectOnHyperPlane(VectorTangent<TSubspace, TBivector, TSimilitude> normal)
        => SubtractNormal(Check(normal), 1, Space.ProjectOnHyperPlane(Value, normal.Value));

    /// <summary>The projection onto the hyperplane with a given constant normal.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> ProjectOnHyperPlane(RealVector normal) => ProjectOnHyperPlane(Constant(normal));

    // ---------------------------------------------------------------------------------------------------- addition

    /// <summary>The sum of two blades of the same grade.</summary>
    /// <remarks>
    /// The sum of two blades is a blade for the grades 0, 1, n−1 and n. For the other grades both blades must have the same
    /// span, and must keep it.
    /// </remarks>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> AddSubspace(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
        => Add(Check(other), 1, Space.Add(Value, other.Value));

    /// <summary>The sum with a constant blade.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> AddSubspace(TSubspace other) => AddSubspace(Constant(other));

    /// <summary>The difference of two blades of the same grade, with the conditions of <see cref="AddSubspace(SubspaceTangent{TSubspace, TBivector, TSimilitude})"/>.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> SubtractSubspace(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
        => Add(Check(other), -1, Space.Subtract(Value, other.Value));

    /// <summary>The difference with a constant blade.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> SubtractSubspace(TSubspace other) => SubtractSubspace(Constant(other));

    private SubspaceTangent<TSubspace, TBivector, TSimilitude> Add(SubspaceTangent<TSubspace, TBivector, TSimilitude> other, double sign, TSubspace value)
    {
        if (W == 0) return other.Times(sign);
        if (other.W == 0) return this;
        var (k, n) = (Grade, Space.Dimensions);
        Require(value, k);
        if (k == 1)
        {
            var v = ToVector() + sign * other.ToVector();

            return FromFrame(Space, value, 1, v.Value.ToColumnMatrix(), Map(p => v.D[p].ToColumnMatrix()), ZeroRates);
        }

        if (k == n - 1 && k > 1)
        {
            var line = (HodgeDual().ToVector() + sign * other.HodgeDual().ToVector()).ToSubspace();

            return line.Hodge(value, line.Q, line.N, line.Rho);
        }

        var q = Space.Basis(value);
        double wa = W, wb = sign * other.W;
        var rates = N;
        if (k > 0)
        {
            var (turnA, turnB) = (Q.TransposeThisAndMultiply(q), other.Q.TransposeThisAndMultiply(q));
            wa *= Math.Sign(turnA.Determinant());
            wb *= Math.Sign(turnB.Determinant());
            rates = Map(p => N[p] * turnA);
            for (var p = 0; p < Count && k < n; p++)
                if (MaxAbs(rates[p] - other.N[p] * turnB) > Compatibility * Math.Max(MaxAbs(N[p]), MaxAbs(other.N[p])))
                    throw new ArgumentException("The sum does not stay a blade, because the two spans move apart.");
        }

        return new(Space, value, Map(p => (wa * Rho[p] + wb * other.Rho[p]) / Space.Weight(value)), rates);
    }

    // ----------------------------------------------------------------------------------------------- join and meet

    /// <summary>The rates of an orthonormal basis q of the span of two subspaces with given bases and rates.</summary>
    private RealMatrix[] SpanRates(RealMatrix q, RealMatrix a, RealMatrix[] da, RealMatrix b, RealMatrix[] db)
    {
        var f = q.TransposeThisAndMultiply(a).Append(q.TransposeThisAndMultiply(b));
        var inverse = PseudoInverse(f);

        return Map(p =>
        {
            var d = da[p].Append(db[p]);
            d -= q * q.TransposeThisAndMultiply(d);
            var n = d * inverse;
            if (MaxAbs(n * f - d) > Compatibility * Math.Max(MaxAbs(da[p]), MaxAbs(db[p])))
                throw new ArgumentException(
                    "The dimension of the join or the meet changes in this direction, so it has no derivative.");

            return n;
        });
    }

    /// <summary>The span of two subspaces, with weight 1. Its dimension must stay the same along the directions.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Join(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
    {
        Check(other);
        var value = Space.Join(Value, other.Value);
        if (Grade == 0 || other.Grade == 0) return new(Space, value, ZeroRates, other.Grade == 0 ? N : other.N);

        return new(Space, value, ZeroRates, SpanRates(Space.Basis(value), Q, N, other.Q, other.N));
    }

    /// <summary>The span of this subspace and a constant one.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Join(TSubspace other) => Join(Constant(other));

    /// <summary>The intersection of two subspaces, with weight 1. Its dimension must stay the same along the directions.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Meet(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
    {
        Check(other);
        var value = Space.Meet(Value, other.Value);
        var q = Space.Basis(value);
        if (q.ColumnCount == 0 || q.ColumnCount == Space.Dimensions) return Constant(value);

        // The complement of the meet is the join of the complements.
        var (a, b) = (CalculusMatrices.Complement(Q), CalculusMatrices.Complement(other.Q));
        if (a.ColumnCount == 0) return new(Space, value, ZeroRates, Turned(other, q));
        if (b.ColumnCount == 0) return new(Space, value, ZeroRates, Turned(this, q));
        var v = CalculusMatrices.Complement(q);
        var dv = SpanRates(v, a, Map(p => -Q * N[p].TransposeThisAndMultiply(a)),
            b, Map(p => -other.Q * other.N[p].TransposeThisAndMultiply(b)));

        return new(Space, value, ZeroRates, Map(p => -v * dv[p].TransposeThisAndMultiply(q)));
    }

    /// <summary>The intersection with a constant subspace.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Meet(TSubspace other) => Meet(Constant(other));

    private RealMatrix[] Turned(SubspaceTangent<TSubspace, TBivector, TSimilitude> t, RealMatrix q)
    {
        var turn = t.Q.TransposeThisAndMultiply(q);

        return Map(p => t.N[p] * turn);
    }

    // --------------------------------------------------------------------------------------------- principal angles

    /// <summary>The metric principal angles, in the order of the method of the library.</summary>
    /// <remarks>
    /// Angles that are zero for every pair of subspaces of these dimensions keep the rate zero.
    /// </remarks>
    /// <exception cref="ArgumentException">
    /// The metric is not definite, or an angle is zero, a right angle or equal to another one. A single angle has no
    /// derivative there.
    /// </exception>
    public IReadOnlyList<Float64ScalarJet> GetPrincipalAngles(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
    {
        Check(other);
        var values = Space.PrincipalAngles(Value, other.Value);
        if (Grade == 0 || other.Grade == 0) return values.Select(Constant).ToArray();
        var (a, b) = EuclideanPair(other);
        var svd = a.Q.TransposeThisAndMultiply(b.Q).SafeSvd();
        var count = values.Length;
        var isFixed = Math.Max(0, Grade + other.Grade - Space.Dimensions);
        var ascending = values.Order().ToArray();
        var result = new Float64ScalarJet[count];
        for (var i = 0; i < count; i++) // from the smallest angle to the largest
        {
            var index = count > 1 && values[0] > values[^1] ? count - 1 - i : i;
            if (i < isFixed)
            {
                result[index] = Constant(values[index]);
                continue;
            }

            var (u, v) = (svd.U.Column(i), svd.VT.Row(i));
            var (x, y) = (a.Q * u, b.Q * v);
            var e = y - a.Q * a.Q.TransposeThisAndMultiply(y);
            var f = x - b.Q * b.Q.TransposeThisAndMultiply(x);
            var sine = e.L2Norm();
            if (sine <= 1e-10 || svd.S[i] <= 1e-10 || i > 0 && ascending[i] - ascending[i - 1] <= 1e-10
                || i + 1 < count && ascending[i + 1] - ascending[i] <= 1e-10)
                throw new ArgumentException(
                    "A principal angle has no derivative at zero, at a right angle, or where two angles coincide.");

            e /= sine;
            f /= f.L2Norm();
            result[index] = Number(values[index], p => -((a.N[p] * u).DotProduct(e) + (b.N[p] * v).DotProduct(f)));
        }

        return result;
    }

    /// <summary>The metric principal angles with a constant blade.</summary>
    public IReadOnlyList<Float64ScalarJet> GetPrincipalAngles(TSubspace other) => GetPrincipalAngles(Constant(other));

    /// <summary>Both blades in coordinates with the metric 1 or −1.</summary>
    private (SubspaceTangent<TSubspace, TBivector, TSimilitude>, SubspaceTangent<TSubspace, TBivector, TSimilitude>) EuclideanPair(
        SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
    {
        if (Space.IsEuclidean) return (this, other);
        var sign = Space.IsPositiveDefinite ? 1d : Space.IsNegativeDefinite ? -1d
            : throw new ArgumentException("The derivatives of principal angles are available for definite metrics only.");
        var factor = (sign * Metric).Cholesky().Factor.Transpose();

        return (EuclideanImage(factor), other.EuclideanImage(factor));
    }

    /// <summary>The blade in the coordinates factor·x, where the metric is Euclidean.</summary>
    private SubspaceTangent<TSubspace, TBivector, TSimilitude> EuclideanImage(RealMatrix factor)
    {
        var a = factor * Q;

        return FromFrame(Space, Space.Subspace(a, 1), 1, a, Map(p => factor * N[p]), ZeroRates);
    }

    /// <inheritdoc />
    public override string ToString() => $"SubspaceTangent({Value}, directions = {Count})";
}

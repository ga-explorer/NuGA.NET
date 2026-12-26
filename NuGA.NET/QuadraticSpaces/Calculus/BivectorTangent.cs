using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices.MatrixFunctions;
using NuGA.NET.Scalars;
using static NuGA.NET.QuadraticSpaces.Calculus.CalculusMatrices;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>A bivector of a quadratic space and the rates of its coefficient matrix.</summary>
public sealed class BivectorTangent<TSubspace, TBivector, TSimilitude>
    : QuadraticTangent<TSubspace, TBivector, TSimilitude>, IQuadraticTangent<TBivector>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    internal BivectorTangent(SpaceFamily<TSubspace, TBivector, TSimilitude> space, TBivector value, RealMatrix[] rates)
        : base(space, rates.Length)
    {
        Value = value;
        C = space.Coefficients(value);
        if (rates.Any(r => r.RowCount != space.Dimensions || r.ColumnCount != space.Dimensions))
            throw new ArgumentException("Each rate needs the shape of the coefficient matrix.");
        D = rates.Select(r => (RealMatrix)MatrixFunctionDerivatives.SkewPart(r)).ToArray();
    }

    /// <summary>The bivector.</summary>
    public TBivector Value { get; }

    private RealMatrix C { get; }

    internal RealMatrix[] D { get; }

    /// <inheritdoc />
    public TBivector Derivative(int k = 1) => Space.Bivector(D[k - 1]);

    /// <inheritdoc />
    public RealVector GetCoordinates(int k = 1) => DenseVector.OfArray(UpperEntries(D[k - 1]));

    /// <inheritdoc />
    public TBivector FromCoordinates(RealVector coordinates)
        => Space.Bivector(FromUpperEntries(coordinates.ToArray(), Space.Dimensions));

    /// <summary>The coefficient of eᵢ ∧ eⱼ.</summary>
    public Float64ScalarJet this[int i, int j] => Number(C[i, j], p => D[p][i, j]);

    private BivectorTangent<TSubspace, TBivector, TSimilitude> New(TBivector value, Func<int, RealMatrix> rate)
        => new(Space, value, Map(rate));

    /// <summary>The sum.</summary>
    public static BivectorTangent<TSubspace, TBivector, TSimilitude> operator +(
        BivectorTangent<TSubspace, TBivector, TSimilitude> a, BivectorTangent<TSubspace, TBivector, TSimilitude> b)
    {
        a.Check(b);

        return a.New(a.Space.Bivector(a.C + b.C), p => a.D[p] + b.D[p]);
    }

    /// <summary>The sum with a constant bivector.</summary>
    public static BivectorTangent<TSubspace, TBivector, TSimilitude> operator +(
        BivectorTangent<TSubspace, TBivector, TSimilitude> a, TBivector b) => a + a.Constant(b);

    /// <summary>The sum with a constant bivector.</summary>
    public static BivectorTangent<TSubspace, TBivector, TSimilitude> operator +(
        TBivector a, BivectorTangent<TSubspace, TBivector, TSimilitude> b) => b + a;

    /// <summary>The negative.</summary>
    public static BivectorTangent<TSubspace, TBivector, TSimilitude> operator -(
        BivectorTangent<TSubspace, TBivector, TSimilitude> a) => a * -1d;

    /// <summary>The difference.</summary>
    public static BivectorTangent<TSubspace, TBivector, TSimilitude> operator -(
        BivectorTangent<TSubspace, TBivector, TSimilitude> a, BivectorTangent<TSubspace, TBivector, TSimilitude> b) => a + -b;

    /// <summary>The difference with a constant bivector.</summary>
    public static BivectorTangent<TSubspace, TBivector, TSimilitude> operator -(
        BivectorTangent<TSubspace, TBivector, TSimilitude> a, TBivector b) => a - a.Constant(b);

    /// <summary>The difference with a constant bivector.</summary>
    public static BivectorTangent<TSubspace, TBivector, TSimilitude> operator -(
        TBivector a, BivectorTangent<TSubspace, TBivector, TSimilitude> b) => b.Constant(a) - b;

    /// <summary>The product with a constant number.</summary>
    public static BivectorTangent<TSubspace, TBivector, TSimilitude> operator *(
        BivectorTangent<TSubspace, TBivector, TSimilitude> a, double s) => a.New(a.Space.Bivector(a.C * s), p => a.D[p] * s);

    /// <summary>The product with a constant number.</summary>
    public static BivectorTangent<TSubspace, TBivector, TSimilitude> operator *(
        double s, BivectorTangent<TSubspace, TBivector, TSimilitude> a) => a * s;

    /// <summary>The product with a number that has rates.</summary>
    public static BivectorTangent<TSubspace, TBivector, TSimilitude> operator *(
        BivectorTangent<TSubspace, TBivector, TSimilitude> a, Float64ScalarJet s)
    {
        var d = a.Rates(s);

        return a.New(a.Space.Bivector(a.C * s.Value), p => a.D[p] * s.Value + a.C * d[p]);
    }

    /// <summary>The product with a number that has rates.</summary>
    public static BivectorTangent<TSubspace, TBivector, TSimilitude> operator *(
        Float64ScalarJet s, BivectorTangent<TSubspace, TBivector, TSimilitude> a) => a * s;

    /// <summary>The quotient by a constant number.</summary>
    public static BivectorTangent<TSubspace, TBivector, TSimilitude> operator /(
        BivectorTangent<TSubspace, TBivector, TSimilitude> a, double s) => a.New(a.Space.Bivector(a.C / s), p => a.D[p] / s);

    /// <summary>The quotient by a number that has rates.</summary>
    public static BivectorTangent<TSubspace, TBivector, TSimilitude> operator /(
        BivectorTangent<TSubspace, TBivector, TSimilitude> a, Float64ScalarJet s) => a * (1 / s);

    /// <summary>A·C·Aᵀ for a constant matrix A.</summary>
    public BivectorTangent<TSubspace, TBivector, TSimilitude> MapUsing(RealMatrix matrix)
        => New(Space.Map(Value, matrix), p => (matrix * D[p]).TransposeAndMultiply(matrix));

    /// <summary>The image under a similitude.</summary>
    public BivectorTangent<TSubspace, TBivector, TSimilitude> MapUsing(SimilitudeTangent<TSubspace, TBivector, TSimilitude> similitude)
        => similitude.MapBivector(this);

    /// <summary>The commutator product, with the sign convention of the method of the library with the same name.</summary>
    public BivectorTangent<TSubspace, TBivector, TSimilitude> Commutator(BivectorTangent<TSubspace, TBivector, TSimilitude> other)
    {
        Check(other);

        return New(Space.Commutator(Value, other.Value), p =>
        {
            var half = D[p] * Metric * other.C + C * Metric * other.D[p];

            return half - half.Transpose();
        });
    }

    /// <summary>The commutator product with a constant bivector.</summary>
    public BivectorTangent<TSubspace, TBivector, TSimilitude> Commutator(TBivector other) => Commutator(Constant(other));

    /// <summary>The metric inner product.</summary>
    public Float64ScalarJet InnerProduct(BivectorTangent<TSubspace, TBivector, TSimilitude> other)
    {
        Check(other);
        var (left, right) = (Metric * C * Metric, Metric * other.C * Metric);

        return Number(Space.InnerProduct(Value, other.Value),
            p => -0.5 * (TraceOfProduct(D[p], right) + TraceOfProduct(other.D[p], left)));
    }

    /// <summary>The metric inner product with a constant bivector.</summary>
    public Float64ScalarJet InnerProduct(TBivector other) => InnerProduct(Constant(other));

    /// <summary>The inner product with itself.</summary>
    public Float64ScalarJet NormSquared()
    {
        var mcm = Metric * C * Metric;

        return Number(Space.NormSquared(Value), p => -TraceOfProduct(D[p], mcm));
    }

    /// <summary>The square root of the absolute value of <see cref="NormSquared"/>.</summary>
    public Float64ScalarJet Magnitude() => NormSquared().Abs().Sqrt();

    /// <summary>C·M·x.</summary>
    public VectorTangent<TSubspace, TBivector, TSimilitude> ApplyMatrix(VectorTangent<TSubspace, TBivector, TSimilitude> vector)
    {
        Check(vector);
        var mx = Metric * vector.Value;

        return new VectorTangent<TSubspace, TBivector, TSimilitude>(Space, Space.ApplyMatrix(Value, vector.Value),
            Map(p => D[p] * mx + C * (Metric * vector.D[p])));
    }

    /// <summary>C·M·x for a constant vector x.</summary>
    public VectorTangent<TSubspace, TBivector, TSimilitude> ApplyMatrix(RealVector vector) => ApplyMatrix(Constant(vector));

    /// <summary>x ⌋ B.</summary>
    public VectorTangent<TSubspace, TBivector, TSimilitude> LeftContractionWithVector(
        VectorTangent<TSubspace, TBivector, TSimilitude> vector) => -ApplyMatrix(vector);

    /// <summary>B ⌊ x.</summary>
    public VectorTangent<TSubspace, TBivector, TSimilitude> RightContractionWithVector(
        VectorTangent<TSubspace, TBivector, TSimilitude> vector) => ApplyMatrix(vector);

    /// <summary>The exponential, a similitude with scaling factor 1.</summary>
    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Exp()
        => new(Space, Space.Exp(Value), ZeroRates, (C * Metric).SkewExponentialRates(D));

    /// <summary>The similitude with the matrix (1 + L)⁻¹(1 − L), as in the method GetCayleyTransformRotor of the bivector.</summary>
    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Cayley()
    {
        var value = Space.SimilitudeFromIsometry(Space.CayleyRotor(Value));
        var z = (Identity(Space.Dimensions) + C * Metric).Inverse();

        return new SimilitudeTangent<TSubspace, TBivector, TSimilitude>(Space, value, ZeroRates,
            Map(p => -2 * (z * D[p]).TransposeAndMultiply(z)));
    }

    /// <summary>The invariant planes of a bivector of a Euclidean space.</summary>
    /// <exception cref="ArgumentException">
    /// The space is not Euclidean, or two angular velocities are equal. In that case every pair of planes in their sum is
    /// invariant, and a single plane has no derivative.
    /// </exception>
    public IReadOnlyList<SubspaceTangent<TSubspace, TBivector, TSimilitude>> GetInvariantSubspaces()
    {
        if (!Space.IsEuclidean)
            throw new ArgumentException("The derivatives of invariant planes are available in Euclidean spaces only.");

        var planes = Space.InvariantSubspaces(Value).Select(a => (Value: a, Q: Space.Basis(a), W: Space.Weight(a))).ToArray();
        var size = planes.Length == 0 ? 0 : planes.Max(a => Math.Abs(a.W));
        var turn = DenseMatrix.OfArray(new[,] { { 0d, 1d }, { -1d, 0d } });

        return planes.Select(a =>
        {
            var ta = a.W * turn;
            var n = Map(p =>
            {
                RealMatrix d = -(D[p] * a.Q), sum = Zeros(Space.Dimensions, 2);
                var rest = d;
                foreach (var b in planes)
                {
                    var db = b.Q.TransposeThisAndMultiply(d);
                    rest -= b.Q * db;
                    if (ReferenceEquals(a.Value, b.Value)) continue;
                    var gap = (Math.Abs(a.W) - Math.Abs(b.W)) * (Math.Abs(a.W) + Math.Abs(b.W));
                    if (Math.Abs(gap) <= 1e-10 * size * size)
                        throw new ArgumentException("An invariant plane has no derivative where two angular velocities coincide.");

                    // A Z − Z T = D with A² = −ω_b² and T² = −ω_a² gives (ω_a² − ω_b²) Z = A D + D T.
                    sum += b.Q * (b.W * turn * db + db * ta) / gap;
                }

                return sum + rest * ta / (a.W * a.W);
            });

            return new SubspaceTangent<TSubspace, TBivector, TSimilitude>(Space, a.Value,
                Map(p => a.Q.Column(0).DotProduct(D[p] * a.Q.Column(1)) / a.W), n);
        }).ToArray();
    }

    /// <inheritdoc />
    public override string ToString() => $"BivectorTangent({Value}, directions = {Count})";
}

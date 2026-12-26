using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices.MatrixFunctions;
using NuGA.NET.Scalars;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>A similitude S = s·R of a quadratic space and its rates: S′ = (σ + W·M)·S.</summary>
/// <remarks>
/// A rate has the relative rate σ of the scaling factor and a skew-symmetric matrix W. <see cref="QuadraticSimilitudeRate"/>
/// describes both.
/// </remarks>
public sealed class SimilitudeTangent<TSubspace, TBivector, TSimilitude>
    : QuadraticTangent<TSubspace, TBivector, TSimilitude>, IQuadraticTangent<QuadraticSimilitudeRate>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    private readonly Lazy<RealMatrix> _isometry;

    internal SimilitudeTangent(SpaceFamily<TSubspace, TBivector, TSimilitude> space, TSimilitude value, double[] scaleRates, RealMatrix[] bivectorRates)
        : base(space, scaleRates.Length)
    {
        Value = value;
        Sigma = scaleRates;
        W = bivectorRates.Select(w => (RealMatrix)MatrixFunctionDerivatives.SkewPart(w)).ToArray();
        _isometry = new Lazy<RealMatrix>(() => space.Isometry(value));
    }

    /// <summary>The similitude.</summary>
    public TSimilitude Value { get; }

    internal double[] Sigma { get; }

    internal RealMatrix[] W { get; }

    private RealMatrix R => _isometry.Value;

    private double Scale => Space.Scale(Value);

    /// <summary>The scaling factor.</summary>
    public Float64ScalarJet ScalingFactor => Number(Scale, p => Scale * Sigma[p]);

    /// <inheritdoc />
    public QuadraticSimilitudeRate Derivative(int k = 1) => new(Value, Sigma[k - 1], W[k - 1]);

    /// <inheritdoc />
    public RealVector GetCoordinates(int k = 1) => Derivative(k).ToCoordinates();

    /// <inheritdoc />
    public QuadraticSimilitudeRate FromCoordinates(RealVector coordinates)
        => throw new NotSupportedException("The rates of a similitude at different points cannot be compared.");

    /// <summary>The product of the reflections with the given normals, times a scaling factor.</summary>
    /// <param name="normals">The normals, at least one. Use the method Constant for the ones without rates.</param>
    /// <param name="scalingFactor">The scaling factor, a number with rates that is not zero.</param>
    public static SimilitudeTangent<TSubspace, TBivector, TSimilitude> FromNormals(
        IReadOnlyList<VectorTangent<TSubspace, TBivector, TSimilitude>> normals, Float64ScalarJet scalingFactor)
    {
        if (normals.Count == 0) throw new ArgumentException("At least one normal is needed.", nameof(normals));
        var first = normals[0];
        foreach (var v in normals) first.Check(v);
        var (space, n) = (first.Space, first.Space.Dimensions);
        var sigma = first.NonZeroRelative(scalingFactor);
        var value = space.Similitude(DenseMatrix.OfColumnVectors(normals.Select(v => v.Value)), scalingFactor.Value);
        var w = first.Map(_ => (RealMatrix)new DenseMatrix(n, n));

        // The velocity of H·S is W_H + H·W_S·Hᵀ, so the last normal comes first. A skew W has mᵀ·W·m = 0, and for H = I − f·x·mᵀ
        // this leaves H·W·Hᵀ = W + f·(x·aᵀ − a·xᵀ) with a = W·m. No term has f², which would lose digits for a nearly null normal.
        foreach (var v in normals.Reverse())
        {
            // The scale is a power of two, so x has no rounding error. The method of the space keeps the square of a nearly null
            // vector accurate.
            var size = Math.ScaleB(1, Math.ILogB(v.Value.InfinityNorm()));
            var x = v.Value / size;
            var mx = space.Metric * x;
            var factor = 2 / space.NormSquared(x);
            for (var p = 0; p < w.Length; p++)
            {
                var half = (v.D[p] / size - w[p] * mx).OuterProduct(x * factor);
                w[p] += half - half.Transpose();
            }
        }

        return new SimilitudeTangent<TSubspace, TBivector, TSimilitude>(space, value, sigma, w);
    }

    /// <summary>The product of the reflections with the given normals.</summary>
    /// <param name="normals">The normals, at least one. Use the method Constant for the ones without rates.</param>
    public static SimilitudeTangent<TSubspace, TBivector, TSimilitude> FromNormals(params VectorTangent<TSubspace, TBivector, TSimilitude>[] normals)
        => FromNormals(normals, normals.Length == 0 ? Float64ScalarJet.Variable(1, 0) : normals[0].Constant(1));

    private SimilitudeTangent<TSubspace, TBivector, TSimilitude> New(TSimilitude value, Func<int, double> sigma, Func<int, RealMatrix> w)
        => new(Space, value, Map(sigma), Map(w));

    private static RealMatrix Turn(RealMatrix r, RealMatrix w) => (r * w).TransposeAndMultiply(r);

    /// <summary>The composition S₁·S₂, which applies S₂ first.</summary>
    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Compose(SimilitudeTangent<TSubspace, TBivector, TSimilitude> other)
    {
        Check(other);

        return New(Space.Compose(Value, other.Value), p => Sigma[p] + other.Sigma[p], p => W[p] + Turn(R, other.W[p]));
    }

    /// <summary>The composition with a constant similitude, which is applied first.</summary>
    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Compose(TSimilitude other) => Compose(Constant(other));

    /// <summary>The composition S₁·S₂, which applies S₂ first.</summary>
    public static SimilitudeTangent<TSubspace, TBivector, TSimilitude> operator *(
        SimilitudeTangent<TSubspace, TBivector, TSimilitude> a, SimilitudeTangent<TSubspace, TBivector, TSimilitude> b) => a.Compose(b);

    /// <summary>The composition S₁·S₂ with a constant similitude S₂.</summary>
    public static SimilitudeTangent<TSubspace, TBivector, TSimilitude> operator *(
        SimilitudeTangent<TSubspace, TBivector, TSimilitude> a, TSimilitude b) => a.Compose(b);

    /// <summary>The composition S₁·S₂ with a constant similitude S₁.</summary>
    public static SimilitudeTangent<TSubspace, TBivector, TSimilitude> operator *(
        TSimilitude a, SimilitudeTangent<TSubspace, TBivector, TSimilitude> b) => b.Constant(a).Compose(b);

    /// <summary>The inverse.</summary>
    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> GetInverse()
    {
        var value = Space.Inverse(Value);
        var r = Space.Isometry(value);

        return New(value, p => -Sigma[p], p => -Turn(r, W[p]));
    }

    /// <summary>The same isometry with a new scaling factor.</summary>
    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> WithScalingFactor(Float64ScalarJet s)
    {
        var d = NonZeroRelative(s);

        return New(Space.WithScalingFactor(Value, s.Value), p => d[p], p => W[p]);
    }

    /// <summary>The same isometry with a new constant scaling factor.</summary>
    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> WithScalingFactor(double s) => WithScalingFactor(Constant(s));

    /// <summary>S·T·S⁻¹.</summary>
    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> MapSimilitude(SimilitudeTangent<TSubspace, TBivector, TSimilitude> transformation)
    {
        Check(transformation);
        var value = Space.MapSimilitude(Value, transformation.Value);
        var r = Space.Isometry(value);

        return New(value, p => transformation.Sigma[p], p => W[p] + Turn(R, transformation.W[p]) - Turn(r, W[p]));
    }

    /// <summary>S·T·S⁻¹ for a constant similitude T.</summary>
    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> MapSimilitude(TSimilitude transformation)
        => MapSimilitude(Constant(transformation));

    /// <summary>The bivector B with exp(B) = R, for a similitude in the image of the exponential.</summary>
    /// <exception cref="ArgumentException">The isometry has a half turn, where the logarithm jumps.</exception>
    public BivectorTangent<TSubspace, TBivector, TSimilitude> GetLogarithmBivector()
    {
        var value = Space.Logarithm(Value);

        var generator = Space.Coefficients(value) * Metric;

        // In a dense metric the stored logarithm can have an error of some tens of eps. One Newton step removes it from the rates.
        // For a boost with a large R the residual has no accurate digits, so the step is left out.
        if (!Space.IsEuclidean && R.InfinityNorm() < 10)
            generator += generator.FrechetDerivativeOfLog(R - generator.ExpViaPade().Result);

        return new(Space, value, generator.SkewLogarithmRates(W));
    }

    /// <summary>(σ + W·M)·A.</summary>
    private RealMatrix Velocity(int p, RealMatrix a) => Sigma[p] * a + W[p] * (Metric * a);

    /// <summary>The image of a vector.</summary>
    public VectorTangent<TSubspace, TBivector, TSimilitude> MapVector(VectorTangent<TSubspace, TBivector, TSimilitude> vector)
    {
        Check(vector);
        var y = Space.MapVector(Value, vector.Value);
        var my = Metric * y;

        return new(Space, y, Map(p => Sigma[p] * y + W[p] * my + Scale * (R * vector.D[p])));
    }

    /// <summary>The image of a constant vector.</summary>
    public VectorTangent<TSubspace, TBivector, TSimilitude> MapVector(RealVector vector) => MapVector(Constant(vector));

    /// <summary>The image of a blade.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> MapSubspace(SubspaceTangent<TSubspace, TBivector, TSimilitude> subspace)
    {
        Check(subspace);
        var value = Space.MapSubspace(Value, subspace.Value);
        if (subspace.Grade == 0) return new(Space, value, subspace.Rho, subspace.N);
        var a = Space.MapColumns(Value, Space.Basis(subspace.Value));

        return SubspaceTangent<TSubspace, TBivector, TSimilitude>.FromFrame(Space, value, Space.Weight(subspace.Value), a,
            Map(p => Velocity(p, a) + Scale * (R * subspace.N[p])), subspace.Rho);
    }

    /// <summary>The image of a constant blade.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> MapSubspace(TSubspace subspace) => MapSubspace(Constant(subspace));

    /// <summary>The image of a bivector.</summary>
    public BivectorTangent<TSubspace, TBivector, TSimilitude> MapBivector(BivectorTangent<TSubspace, TBivector, TSimilitude> bivector)
    {
        Check(bivector);
        var value = Space.MapBivector(Value, bivector.Value);
        var c = Space.Coefficients(value);

        return new(Space, value, Map(p =>
        {
            var half = Velocity(p, c);

            return Scale * Scale * Turn(R, bivector.D[p]) + half - half.Transpose();
        }));
    }

    /// <summary>The image of a constant bivector.</summary>
    public BivectorTangent<TSubspace, TBivector, TSimilitude> MapBivector(TBivector bivector) => MapBivector(Constant(bivector));

    /// <inheritdoc />
    public override string ToString() => $"SimilitudeTangent({Value}, directions = {Count})";
}

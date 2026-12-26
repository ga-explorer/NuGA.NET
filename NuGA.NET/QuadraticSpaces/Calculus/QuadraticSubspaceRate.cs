using MathNet.Numerics.LinearAlgebra.Double;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The derivative of a blade w·q₁ ∧ … ∧ q_k along a curve of blades.</summary>
/// <remarks>
/// <see cref="RelativeWeightRate"/> is ρ = w′/w, and <see cref="BasisRate"/> is an n×k matrix N with QᵀN = 0. The derivative of
/// the blade is ρw·q₁ ∧ … ∧ q_k + w·Σ_j q₁ ∧ … ∧ n_j ∧ … ∧ q_k. These are k(n−k)+1 independent numbers. Create a rate with
/// the methods of <see cref="QuadraticSpaceCalculus{TSubspace,TBivector,TSimilitude}"/>.
/// </remarks>
public sealed class QuadraticSubspaceRate
{
    private readonly RealMatrix _n;

    internal QuadraticSubspaceRate(object point, RealMatrix basis, double weight, double relativeWeightRate, RealMatrix basisRate)
    {
        Point = point;
        Basis = basis;
        Weight = weight;
        RelativeWeightRate = relativeWeightRate;
        _n = basisRate;
    }

    /// <summary>The blade at which the rate was taken.</summary>
    internal object Point { get; }

    internal RealMatrix Basis { get; }

    /// <summary>The weight w of the blade.</summary>
    public double Weight { get; }

    /// <summary>ρ = w′/w.</summary>
    public double RelativeWeightRate { get; }

    /// <summary>w′, the derivative of the weight.</summary>
    public double WeightRate => Weight * RelativeWeightRate;

    /// <summary>A copy of the matrix N.</summary>
    public RealMatrix BasisRate => _n.Clone();

    internal RealMatrix N => _n;

    private void Check(QuadraticSubspaceRate other)
    {
        if (!ReferenceEquals(Point, other.Point))
            throw new ArgumentException("The rates belong to different blades.");
    }

    private QuadraticSubspaceRate With(double rho, RealMatrix n) => new(Point, Basis, Weight, rho, n);

    /// <summary>The sum of two rates of the same blade.</summary>
    public static QuadraticSubspaceRate operator +(QuadraticSubspaceRate a, QuadraticSubspaceRate b)
    {
        a.Check(b);

        return a.With(a.RelativeWeightRate + b.RelativeWeightRate, a._n + b._n);
    }

    /// <summary>The difference of two rates of the same blade.</summary>
    public static QuadraticSubspaceRate operator -(QuadraticSubspaceRate a, QuadraticSubspaceRate b) => a + -1d * b;

    /// <summary>The negative.</summary>
    public static QuadraticSubspaceRate operator -(QuadraticSubspaceRate a) => -1d * a;

    /// <summary>The rate for a parameter that runs s times as fast.</summary>
    public static QuadraticSubspaceRate operator *(double s, QuadraticSubspaceRate a) => a.With(a.RelativeWeightRate * s, a._n * s);

    /// <summary>The rate for a parameter that runs s times as fast.</summary>
    public static QuadraticSubspaceRate operator *(QuadraticSubspaceRate a, double s) => s * a;

    /// <summary>ρ₁ρ₂ + tr(N₁ᵀN₂). It does not depend on the orthonormal basis of the blade.</summary>
    public double InnerProduct(QuadraticSubspaceRate other)
    {
        Check(other);

        return RelativeWeightRate * other.RelativeWeightRate + _n.PointwiseMultiply(other._n).RowSums().Sum();
    }

    /// <summary>The square root of the inner product with itself.</summary>
    public double Norm() => Math.Sqrt(InnerProduct(this));

    /// <summary>The independent numbers: ρ, and N in an orthonormal basis of the orthogonal complement, column by column.</summary>
    public RealVector ToCoordinates()
    {
        var v = CalculusMatrices.Complement(Basis);

        return DenseVector.OfArray([RelativeWeightRate, .. v.TransposeThisAndMultiply(_n).ToColumnMajorArray()]);
    }

    /// <inheritdoc />
    public override string ToString() => $"ρ = {RelativeWeightRate:G6}, |N| = {_n.FrobeniusNorm():G6}";
}

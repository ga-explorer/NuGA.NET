using MathNet.Numerics.LinearAlgebra.Double;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The derivative of a similitude S = s·R along a curve of similitudes: S′ = (σ + W·M)·S.</summary>
/// <remarks>
/// <see cref="RelativeScaleRate"/> is σ = s′/s, <see cref="BivectorRate"/> is the skew-symmetric coefficient matrix W of the
/// angular velocity, and M is the metric matrix. These are n(n−1)/2+1 independent numbers. Create a rate with the methods of
/// <see cref="QuadraticSpaceCalculus{TSubspace,TBivector,TSimilitude}"/>.
/// </remarks>
public sealed class QuadraticSimilitudeRate
{
    internal QuadraticSimilitudeRate(object point, double relativeScaleRate, RealMatrix bivectorRate)
    {
        Point = point;
        RelativeScaleRate = relativeScaleRate;
        W = bivectorRate;
    }

    /// <summary>The similitude at which the rate was taken.</summary>
    internal object Point { get; }

    internal RealMatrix W { get; }

    /// <summary>σ = s′/s.</summary>
    public double RelativeScaleRate { get; }

    /// <summary>A copy of the matrix W.</summary>
    public RealMatrix BivectorRate => W.Clone();

    private void Check(QuadraticSimilitudeRate other)
    {
        if (!ReferenceEquals(Point, other.Point))
            throw new ArgumentException("The rates belong to different similitudes.");
    }

    /// <summary>The sum of two rates of the same similitude.</summary>
    public static QuadraticSimilitudeRate operator +(QuadraticSimilitudeRate a, QuadraticSimilitudeRate b)
    {
        a.Check(b);

        return new QuadraticSimilitudeRate(a.Point, a.RelativeScaleRate + b.RelativeScaleRate, a.W + b.W);
    }

    /// <summary>The difference of two rates of the same similitude.</summary>
    public static QuadraticSimilitudeRate operator -(QuadraticSimilitudeRate a, QuadraticSimilitudeRate b) => a + -1d * b;

    /// <summary>The negative.</summary>
    public static QuadraticSimilitudeRate operator -(QuadraticSimilitudeRate a) => -1d * a;

    /// <summary>The rate for a parameter that runs s times as fast.</summary>
    public static QuadraticSimilitudeRate operator *(double s, QuadraticSimilitudeRate a)
        => new(a.Point, a.RelativeScaleRate * s, a.W * s);

    /// <summary>The rate for a parameter that runs s times as fast.</summary>
    public static QuadraticSimilitudeRate operator *(QuadraticSimilitudeRate a, double s) => s * a;

    /// <summary>σ₁σ₂ + Σ_{i&lt;j} W₁[i, j]·W₂[i, j].</summary>
    public double InnerProduct(QuadraticSimilitudeRate other)
    {
        Check(other);

        return RelativeScaleRate * other.RelativeScaleRate + 0.5 * W.PointwiseMultiply(other.W).RowSums().Sum();
    }

    /// <summary>The square root of the inner product with itself.</summary>
    public double Norm() => Math.Sqrt(InnerProduct(this));

    /// <summary>The independent numbers: σ, then W[i, j] for i &lt; j, row by row.</summary>
    public RealVector ToCoordinates()
        => DenseVector.OfArray([RelativeScaleRate, .. CalculusMatrices.UpperEntries(W)]);

    /// <inheritdoc />
    public override string ToString() => $"σ = {RelativeScaleRate:G6}, |W| = {W.FrobeniusNorm():G6}";
}

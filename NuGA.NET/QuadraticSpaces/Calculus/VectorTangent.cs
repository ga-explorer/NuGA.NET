using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Scalars;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>A vector of a quadratic space and its rates.</summary>
public sealed class VectorTangent<TSubspace, TBivector, TSimilitude>
    : QuadraticTangent<TSubspace, TBivector, TSimilitude>, IQuadraticTangent<RealVector>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    internal VectorTangent(SpaceFamily<TSubspace, TBivector, TSimilitude> space, RealVector value, RealVector[] rates)
        : base(space, rates.Length)
    {
        if (value.Count != space.Dimensions || rates.Any(r => r.Count != space.Dimensions))
            throw new ArgumentException("A vector and its rates need one entry per dimension.");

        Value = value;
        D = rates;
    }

    /// <summary>The vector.</summary>
    public RealVector Value { get; }

    internal RealVector[] D { get; }

    /// <summary>The number of components.</summary>
    public int Dimensions => Value.Count;

    /// <inheritdoc />
    public RealVector Derivative(int k = 1) => D[k - 1].Clone();

    /// <inheritdoc />
    public RealVector GetCoordinates(int k = 1) => Derivative(k);

    /// <inheritdoc />
    public RealVector FromCoordinates(RealVector coordinates) => coordinates.Clone();

    /// <summary>A component with its rates.</summary>
    public Float64ScalarJet this[int i] => Number(Value[i], p => D[p][i]);

    private VectorTangent<TSubspace, TBivector, TSimilitude> New(RealVector value, Func<int, RealVector> rate)
        => new(Space, value, Map(rate));

    /// <summary>The sum.</summary>
    public static VectorTangent<TSubspace, TBivector, TSimilitude> operator +(
        VectorTangent<TSubspace, TBivector, TSimilitude> a, VectorTangent<TSubspace, TBivector, TSimilitude> b)
    {
        a.Check(b);

        return a.New(a.Value + b.Value, p => a.D[p] + b.D[p]);
    }

    /// <summary>The sum with a constant vector.</summary>
    public static VectorTangent<TSubspace, TBivector, TSimilitude> operator +(
        VectorTangent<TSubspace, TBivector, TSimilitude> a, RealVector b) => new(a.Space, a.Value + b, a.D);

    /// <summary>The sum with a constant vector.</summary>
    public static VectorTangent<TSubspace, TBivector, TSimilitude> operator +(
        RealVector a, VectorTangent<TSubspace, TBivector, TSimilitude> b) => b + a;

    /// <summary>The negative.</summary>
    public static VectorTangent<TSubspace, TBivector, TSimilitude> operator -(
        VectorTangent<TSubspace, TBivector, TSimilitude> a) => a.New(-a.Value, p => -a.D[p]);

    /// <summary>The difference.</summary>
    public static VectorTangent<TSubspace, TBivector, TSimilitude> operator -(
        VectorTangent<TSubspace, TBivector, TSimilitude> a, VectorTangent<TSubspace, TBivector, TSimilitude> b) => a + -b;

    /// <summary>The difference with a constant vector.</summary>
    public static VectorTangent<TSubspace, TBivector, TSimilitude> operator -(
        VectorTangent<TSubspace, TBivector, TSimilitude> a, RealVector b) => a + -b;

    /// <summary>The difference with a constant vector.</summary>
    public static VectorTangent<TSubspace, TBivector, TSimilitude> operator -(
        RealVector a, VectorTangent<TSubspace, TBivector, TSimilitude> b) => -b + a;

    /// <summary>The product with a constant number.</summary>
    public static VectorTangent<TSubspace, TBivector, TSimilitude> operator *(
        VectorTangent<TSubspace, TBivector, TSimilitude> a, double s) => a.New(a.Value * s, p => a.D[p] * s);

    /// <summary>The product with a constant number.</summary>
    public static VectorTangent<TSubspace, TBivector, TSimilitude> operator *(
        double s, VectorTangent<TSubspace, TBivector, TSimilitude> a) => a * s;

    /// <summary>The product with a number that has rates.</summary>
    public static VectorTangent<TSubspace, TBivector, TSimilitude> operator *(
        VectorTangent<TSubspace, TBivector, TSimilitude> a, Float64ScalarJet s)
    {
        var d = a.Rates(s);

        return a.New(a.Value * s.Value, p => a.D[p] * s.Value + a.Value * d[p]);
    }

    /// <summary>The product with a number that has rates.</summary>
    public static VectorTangent<TSubspace, TBivector, TSimilitude> operator *(
        Float64ScalarJet s, VectorTangent<TSubspace, TBivector, TSimilitude> a) => a * s;

    /// <summary>The quotient by a constant number.</summary>
    public static VectorTangent<TSubspace, TBivector, TSimilitude> operator /(
        VectorTangent<TSubspace, TBivector, TSimilitude> a, double s) => a.New(a.Value / s, p => a.D[p] / s);

    /// <summary>The quotient by a number that has rates.</summary>
    public static VectorTangent<TSubspace, TBivector, TSimilitude> operator /(
        VectorTangent<TSubspace, TBivector, TSimilitude> a, Float64ScalarJet s) => a * (1 / s);

    /// <summary>The image A·x under a constant matrix.</summary>
    public static VectorTangent<TSubspace, TBivector, TSimilitude> operator *(
        RealMatrix matrix, VectorTangent<TSubspace, TBivector, TSimilitude> x) => x.New(matrix * x.Value, p => matrix * x.D[p]);

    /// <summary>The metric inner product.</summary>
    public Float64ScalarJet InnerProduct(VectorTangent<TSubspace, TBivector, TSimilitude> other)
    {
        Check(other);
        var (ma, mb) = (Metric * Value, Metric * other.Value);

        return Number(Space.InnerProduct(Value, other.Value), p => D[p].DotProduct(mb) + other.D[p].DotProduct(ma));
    }

    /// <summary>The metric inner product with a constant vector.</summary>
    public Float64ScalarJet InnerProduct(RealVector other) => InnerProduct(Constant(other));

    /// <summary>x·x.</summary>
    public Float64ScalarJet NormSquared()
    {
        var mx = Metric * Value;

        return Number(Space.NormSquared(Value), p => 2 * D[p].DotProduct(mx));
    }

    /// <summary>√|x·x|.</summary>
    public Float64ScalarJet Norm() => NormSquared().Abs().Sqrt();

    /// <summary>The Euclidean dot product of the components.</summary>
    public Float64ScalarJet DotProduct(VectorTangent<TSubspace, TBivector, TSimilitude> other)
    {
        Check(other);

        return Number(Value.DotProduct(other.Value), p => D[p].DotProduct(other.Value) + other.D[p].DotProduct(Value));
    }

    /// <summary>The Euclidean dot product with a constant vector.</summary>
    public Float64ScalarJet DotProduct(RealVector other) => DotProduct(Constant(other));

    /// <summary>x ∧ y as a bivector.</summary>
    public BivectorTangent<TSubspace, TBivector, TSimilitude> OuterProduct(VectorTangent<TSubspace, TBivector, TSimilitude> other)
    {
        Check(other);

        return new BivectorTangent<TSubspace, TBivector, TSimilitude>(Space, Space.OuterProduct(Value, other.Value), Map(p =>
        {
            var half = D[p].OuterProduct(other.Value) + Value.OuterProduct(other.D[p]);

            return half - half.Transpose();
        }));
    }

    /// <summary>x ∧ y as a bivector, for a constant vector y.</summary>
    public BivectorTangent<TSubspace, TBivector, TSimilitude> OuterProduct(RealVector other) => OuterProduct(Constant(other));

    /// <summary>The vector as a blade of grade 1.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> ToSubspace()
        => SubspaceTangent<TSubspace, TBivector, TSimilitude>.FromVectors([this], Constant(1));

    /// <inheritdoc />
    public override string ToString() => $"VectorTangent({Value.ToVectorString()}, directions = {Count})";
}

using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Scalars;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>A result with its first derivatives along one or more directions.</summary>
/// <typeparam name="TRate">The type of a derivative: a number, a vector, a bivector, or the rate of a blade or a similitude.</typeparam>
public interface IQuadraticTangent<out TRate>
{
    /// <summary>The number of directions.</summary>
    int Count { get; }

    /// <summary>The derivative along direction k, counted from 1.</summary>
    TRate Derivative(int k = 1);

    /// <summary>The independent numbers of the derivative along direction k, counted from 1.</summary>
    RealVector GetCoordinates(int k = 1);

    /// <summary>
    /// The derivative with the given coordinates, for a result that is an element of a linear space. A blade or a similitude
    /// throws <see cref="NotSupportedException"/>, because its rates at different points cannot be compared.
    /// </summary>
    TRate FromCoordinates(RealVector coordinates);
}

/// <summary>The common part of the vectors, bivectors, blades and similitudes with their first derivatives.</summary>
/// <remarks>
/// A tangent holds an object of the library and its rates along one or more directions. Its methods have the names of the
/// methods of the library objects. The value always comes from the library, and the rates follow from exact rules. Arguments
/// that are plain library objects, vectors or numbers count as constants.
/// </remarks>
public abstract class QuadraticTangent<TSubspace, TBivector, TSimilitude>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    internal QuadraticTangent(SpaceFamily<TSubspace, TBivector, TSimilitude> space, int count)
    {
        Space = space;
        Count = count;
    }

    internal SpaceFamily<TSubspace, TBivector, TSimilitude> Space { get; }

    /// <summary>The number of directions.</summary>
    public int Count { get; }

    internal DenseMatrix Metric => Space.Metric;

    internal double[] ZeroRates => new double[Count];

    internal T Check<T>(T other) where T : QuadraticTangent<TSubspace, TBivector, TSimilitude>
    {
        ArgumentNullException.ThrowIfNull(other);
        if (other.Count != Count)
            throw new ArgumentException("The operands have rates for different numbers of directions.");
        if (!ReferenceEquals(other.Space, Space) && !other.Metric.Equals(Metric))
            throw new ArgumentException("The operands belong to spaces with different metrics.");

        return other;
    }

    /// <summary>The rates of a number, after a check of the number of directions.</summary>
    internal double[] Rates(Float64ScalarJet s)
    {
        if (s.Truncation != JetTruncation.Directions(Count) && !(Count == 1 && s.Truncation == JetTruncation.Taylor(1)))
            throw new ArgumentException("The number has rates for a different number of directions.");

        return s.Coefficients.Skip(1).ToArray();
    }

    /// <summary>The rates of a number divided by its value.</summary>
    internal double[] Relative(Float64ScalarJet s)
    {
        var d = Rates(s);
        if (s.Value == 0 && d.Any(x => x != 0))
            throw new ArgumentException("The derivative of a zero blade has no factored form.");

        return s.Value == 0 ? d : d.Select(x => x / s.Value).ToArray();
    }

    internal double[] NonZeroRelative(Float64ScalarJet s)
        => s.Value == 0 ? throw new ArgumentException("A similitude needs a scaling factor other than zero.") : Relative(s);

    internal T[] Map<T>(Func<int, T> rate)
    {
        var result = new T[Count];
        for (var p = 0; p < Count; p++) result[p] = rate(p);

        return result;
    }

    internal Float64ScalarJet Number(double value, Func<int, double> rate) => Float64ScalarJet.FromRates(value, Map(rate));

    /// <summary>A number whose derivatives are zero.</summary>
    public Float64ScalarJet Constant(double value) => Number(value, _ => 0);

    /// <summary>
    /// A constant vector in the same calculation as this object. Use the methods with the name Constant to call a method on a
    /// constant object with a tangent as the argument.
    /// </summary>
    public VectorTangent<TSubspace, TBivector, TSimilitude> Constant(RealVector x)
        => new(Space, x, Map(_ => (RealVector)new DenseVector(x.Count)));

    /// <summary>A constant bivector in the same calculation as this object.</summary>
    public BivectorTangent<TSubspace, TBivector, TSimilitude> Constant(TBivector b)
        => new(Space, b, Map(_ => (RealMatrix)new DenseMatrix(Space.Dimensions, Space.Dimensions)));

    /// <summary>A constant blade in the same calculation as this object.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Constant(TSubspace a)
        => new(Space, a, ZeroRates, Map(_ => (RealMatrix)new DenseMatrix(Space.Dimensions, Space.Basis(a).ColumnCount)));

    /// <summary>A constant similitude in the same calculation as this object.</summary>
    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Constant(TSimilitude s)
        => new(Space, s, ZeroRates, Map(_ => (RealMatrix)new DenseMatrix(Space.Dimensions, Space.Dimensions)));
}

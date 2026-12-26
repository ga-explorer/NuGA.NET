using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.Scalars;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;
using EuclideanVectorTangent = VectorTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;

/// <summary>A kind of state that a filter can estimate, with coordinates for its small changes.</summary>
/// <remarks>
/// The covariance of a <see cref="Gaussian{TValue,TTangent}"/> belongs to these coordinates. For vectors a change is added. For
/// versors it is the exponential of a bivector. For subspaces it is a geodesic with a tangent bivector as direction.
/// </remarks>
/// <typeparam name="TValue">The type of a state.</typeparam>
/// <typeparam name="TTangent">The type of a state with its rates, as the calculus of the space uses it.</typeparam>
public abstract class StateSpace<TValue, TTangent>
{
    /// <summary>The number of coordinates of a change.</summary>
    public abstract int Dimension { get; }

    /// <summary>The state after a change.</summary>
    public abstract TValue Move(TValue x, RealVector change);

    /// <summary>The change from x to y.</summary>
    /// <exception cref="InvalidOperationException">The change is not unique.</exception>
    public abstract RealVector Difference(TValue x, TValue y);

    /// <summary>The state with its rates. Each column of <paramref name="rates"/> has the coordinates of one direction.</summary>
    public abstract TTangent WithRates(TValue x, RealMatrix rates);

    /// <summary>The state and the coordinates of its rates, the inverse of <see cref="WithRates"/>.</summary>
    public abstract (TValue Value, RealMatrix Rates) ReadRates(TTangent x);

    /// <summary>The matrix J with Move(x, change + ε) = Move(Move(x, change), J·ε) to first order.</summary>
    public abstract RealMatrix GetMoveDerivative(TValue x, RealVector change);

    /// <summary>
    /// The matrix of <see cref="GetMoveDerivative"/> with the coordinates of the result at another object for the same state. The
    /// coordinates of a subspace belong to the blade object.
    /// </summary>
    internal virtual RealMatrix GetMoveDerivativeAt(TValue x, RealVector change, TValue end) => GetMoveDerivative(x, change);

    /// <summary>The derivative of Difference(x, y) when x moves and y stays, at y = Move(x, change).</summary>
    public abstract RealMatrix GetStartDerivative(TValue x, RealVector change);

    /// <summary>The state in the form that the other methods expect.</summary>
    /// <exception cref="ArgumentException">The object is not a state of this space.</exception>
    public virtual TValue Check(TValue x) => x;

    /// <summary>An uncertain state of this kind.</summary>
    /// <param name="mean">The estimate.</param>
    /// <param name="covariance">The covariance of the coordinates of its changes, or null for an exact state.</param>
    public Gaussian<TValue, TTangent> CreateGaussian(TValue mean, Covariance? covariance = null) => new(this, mean, covariance);

    internal virtual bool IsLinear => false;
}

/// <summary>Vectors, whose changes are added.</summary>
public sealed class VectorStates(int dimension) : StateSpace<RealVector, EuclideanVectorTangent>
{
    private readonly SpaceFamily<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>? _space
        = dimension > 0 ? EuclideanQuadraticSpace.Euclidean(dimension).GetCalculus().Space : null;

    /// <inheritdoc />
    public override int Dimension => dimension;

    internal override bool IsLinear => true;

    /// <inheritdoc />
    public override RealVector Check(RealVector x)
        => x.Count == dimension ? x.Clone() : throw new ArgumentException($"Expected {dimension} numbers.");

    /// <inheritdoc />
    public override RealVector Move(RealVector x, RealVector change) => x + change;

    /// <inheritdoc />
    public override RealVector Difference(RealVector x, RealVector y) => y - x;

    /// <inheritdoc />
    public override EuclideanVectorTangent WithRates(RealVector x, RealMatrix rates)
        => new(_space ?? throw new InvalidOperationException("A vector without components has no rates."), x, rates.EnumerateColumns().ToArray());

    /// <inheritdoc />
    public override (RealVector Value, RealMatrix Rates) ReadRates(EuclideanVectorTangent x)
        => (x.Value, DenseMatrix.OfColumns(x.D));

    /// <inheritdoc />
    public override RealMatrix GetMoveDerivative(RealVector x, RealVector change) => DenseMatrix.CreateIdentity(dimension);

    /// <inheritdoc />
    public override RealMatrix GetStartDerivative(RealVector x, RealVector change) => -DenseMatrix.CreateIdentity(dimension);
}

/// <summary>The numbers of a function and their derivatives, with one column for each coordinate of a change of the state.</summary>
/// <param name="Value">The numbers.</param>
/// <param name="Rates">Their derivative matrix.</param>
public readonly record struct NumbersWithRates(RealVector Value, RealMatrix Rates)
{
    /// <summary>The components of a vector.</summary>
    public static NumbersWithRates Of<TSubspace, TBivector, TSimilitude>(params VectorTangent<TSubspace, TBivector, TSimilitude>[] vectors)
        where TSubspace : class where TBivector : class where TSimilitude : class
        => Of(vectors.SelectMany(v => Enumerable.Range(0, v.Dimensions).Select(i => v[i])).ToArray());

    /// <summary>Single numbers.</summary>
    public static NumbersWithRates Of(params Float64ScalarJet[] numbers) => new(
        DenseVector.Create(numbers.Length, i => numbers[i].Value),
        DenseMatrix.Create(numbers.Length, numbers[0].Truncation.Size - 1, (i, j) => numbers[i].Derivative(j + 1)));
}

/// <summary>Two states together. Pairs can contain pairs.</summary>
public sealed class ProductStates<TFirst, TFirstTangent, TSecond, TSecondTangent>(
    StateSpace<TFirst, TFirstTangent> first, StateSpace<TSecond, TSecondTangent> second)
    : StateSpace<(TFirst First, TSecond Second), (TFirstTangent First, TSecondTangent Second)>
{
    private readonly int _n = first.Dimension;

    /// <summary>The kind of the first state.</summary>
    public StateSpace<TFirst, TFirstTangent> First => first;

    /// <summary>The kind of the second state.</summary>
    public StateSpace<TSecond, TSecondTangent> Second => second;

    /// <inheritdoc />
    public override int Dimension => first.Dimension + second.Dimension;

    internal override bool IsLinear => first.IsLinear && second.IsLinear;

    private (RealVector, RealVector) Split(RealVector d) => (d.SubVector(0, _n), d.SubVector(_n, second.Dimension));

    /// <inheritdoc />
    public override (TFirst First, TSecond Second) Check((TFirst First, TSecond Second) x) => (first.Check(x.First), second.Check(x.Second));

    /// <inheritdoc />
    public override (TFirst First, TSecond Second) Move((TFirst First, TSecond Second) x, RealVector change)
    {
        var (a, b) = Split(change);

        return (first.Move(x.First, a), second.Move(x.Second, b));
    }

    /// <inheritdoc />
    public override RealVector Difference((TFirst First, TSecond Second) x, (TFirst First, TSecond Second) y)
        => DenseVector.OfEnumerable(first.Difference(x.First, y.First).Concat(second.Difference(x.Second, y.Second)));

    /// <inheritdoc />
    public override (TFirstTangent First, TSecondTangent Second) WithRates((TFirst First, TSecond Second) x, RealMatrix rates)
        => (first.WithRates(x.First, rates.SubMatrix(0, _n, 0, rates.ColumnCount)),
            second.WithRates(x.Second, rates.SubMatrix(_n, second.Dimension, 0, rates.ColumnCount)));

    /// <inheritdoc />
    public override ((TFirst First, TSecond Second) Value, RealMatrix Rates) ReadRates((TFirstTangent First, TSecondTangent Second) x)
    {
        var (a, da) = first.ReadRates(x.First);
        var (b, db) = second.ReadRates(x.Second);

        return ((a, b), da.Stack(db));
    }

    /// <inheritdoc />
    public override RealMatrix GetMoveDerivative((TFirst First, TSecond Second) x, RealVector change)
    {
        var (a, b) = Split(change);

        return FilterMatrices.BlockDiagonal([first.GetMoveDerivative(x.First, a), second.GetMoveDerivative(x.Second, b)]);
    }

    internal override RealMatrix GetMoveDerivativeAt((TFirst First, TSecond Second) x, RealVector change, (TFirst First, TSecond Second) end)
    {
        var (a, b) = Split(change);

        return FilterMatrices.BlockDiagonal([first.GetMoveDerivativeAt(x.First, a, end.First), second.GetMoveDerivativeAt(x.Second, b, end.Second)]);
    }

    /// <inheritdoc />
    public override RealMatrix GetStartDerivative((TFirst First, TSecond Second) x, RealVector change)
    {
        var (a, b) = Split(change);

        return FilterMatrices.BlockDiagonal([first.GetStartDerivative(x.First, a), second.GetStartDerivative(x.Second, b)]);
    }
}

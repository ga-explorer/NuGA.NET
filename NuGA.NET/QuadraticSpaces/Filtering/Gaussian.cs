using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Calculus;
using static NuGA.NET.QuadraticSpaces.Filtering.FilterMatrices;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>A state together with the covariance of its small changes.</summary>
/// <remarks>
/// The state is Move(Mean, δ) with a normal distribution of the coordinates δ. The operations keep the terms of first order in δ.
/// </remarks>
public sealed class Gaussian<TValue, TTangent>
{
    /// <summary>An uncertain state.</summary>
    /// <param name="states">The kind of the state.</param>
    /// <param name="mean">The estimate.</param>
    /// <param name="covariance">The covariance of the coordinates of its changes, or null for an exact state.</param>
    public Gaussian(StateSpace<TValue, TTangent> states, TValue mean, Covariance? covariance = null)
    {
        (States, Mean, Covariance) = (states, states.Check(mean), covariance ?? Covariance.Zero(states.Dimension));
        if (Covariance.Dimension != states.Dimension)
            throw new ArgumentException($"Expected a covariance of {states.Dimension} coordinates, not of {Covariance.Dimension}.");
    }

    /// <summary>The kind of the state.</summary>
    public StateSpace<TValue, TTangent> States { get; }

    /// <summary>The estimate.</summary>
    public TValue Mean { get; }

    /// <summary>The covariance.</summary>
    public Covariance Covariance { get; }

    /// <summary>The number of coordinates of a change.</summary>
    public int Dimension => States.Dimension;

    // --------------------------------------------------------------------------------------------------- distances

    /// <summary>
    /// The number δᵀ·P⁻¹·δ for the change δ from the mean to a state. For a correct covariance and the true state it is a sample
    /// of the χ² distribution with <see cref="Dimension"/> degrees of freedom.
    /// </summary>
    public double GetNormalizedErrorSquared(TValue state) => Covariance.NormalizedSquare(States.Difference(Mean, States.Check(state)));

    /// <summary>The distance of a state from the mean in standard deviations.</summary>
    public double GetDistance(TValue state) => Math.Sqrt(GetNormalizedErrorSquared(state));

    /// <summary>The logarithm of the density of the coordinates δ of a state.</summary>
    public double GetLogDensity(TValue state)
    {
        var c = new Conditioning(Covariance, Identity(Dimension), Covariance.Zero(Dimension));
        var d = States.Difference(Mean, States.Check(state));

        return c.GetLogLikelihood(c.Whiten(d, d.PointwiseAbs()));
    }

    // -------------------------------------------------------------------------------------------------------- maps

    /// <summary>The image under a function to the states of a space.</summary>
    /// <param name="function">The function. It gets the mean with its rates.</param>
    /// <param name="to">The kind of the result.</param>
    /// <param name="noise">The covariance of an independent error of the result, or null.</param>
    public Gaussian<TResult, TResultTangent> Map<TResult, TResultTangent>(
        Func<TTangent, TResultTangent> function, StateSpace<TResult, TResultTangent> to, Covariance? noise = null)
    {
        var (value, f) = to.ReadRates(function(States.WithRates(Mean, Identity(Dimension))));

        return new(to, value, Add(Covariance.Map(f), noise));
    }

    /// <summary>The image under a function that returns numbers.</summary>
    public LinearEstimate Map(Func<TTangent, NumbersWithRates> function, Covariance? noise = null)
    {
        var (value, f) = function(States.WithRates(Mean, Identity(Dimension)));

        return new(value, Add(Covariance.Map(f), noise));
    }

    private static Covariance Add(Covariance p, Covariance? noise) => noise is null ? p : p.Plus(noise);

    /// <summary>The mean after a change. The covariance goes along with the exact derivative of the move.</summary>
    public Gaussian<TValue, TTangent> Moved(RealVector change)
        => new(States, States.Move(Mean, change), Covariance.Map(States.GetMoveDerivative(Mean, change)));

    /// <summary>The combination of two independent estimates of the same state.</summary>
    public Gaussian<TValue, TTangent> Fuse(Gaussian<TValue, TTangent> other)
    {
        var filter = new KalmanFilter<TValue, TTangent>(this, keepsHistory: false);
        filter.Update(StateMeasurement.OfState(other));

        return filter.Estimate;
    }

    /// <summary>A random state.</summary>
    public TValue Sample(Random random)
    {
        if (!Covariance.IsFinite) throw new InvalidOperationException("A state with unknown directions has no samples.");

        var s = Covariance.Root;

        return States.Move(Mean, Times(s, DenseVector.Create(s.ColumnCount, _ => MathNet.Numerics.Distributions.Normal.Sample(random, 0, 1))));
    }

    // --------------------------------------------------------------------------------------------------- unscented

    /// <summary>States that have the mean and the covariance of this distribution, with their weights and coordinates.</summary>
    /// <remarks>
    /// The points are ±√(n/(1 − w₀)) standard deviations away from the mean, which has the weight w₀. All weights are positive or
    /// zero, so each covariance that is computed from the points has a square root.
    /// </remarks>
    public IReadOnlyList<(TValue State, double Weight, RealVector Change)> GetSigmaPoints(double centerWeight = 0)
    {
        if (!Covariance.IsFinite) throw new InvalidOperationException("A state with unknown directions has no sigma points.");
        if (!(centerWeight >= 0 && centerWeight < 1)) throw new ArgumentOutOfRangeException(nameof(centerWeight));

        var s = Compress(Covariance.Root);
        var k = s.ColumnCount;
        var result = new List<(TValue, double, RealVector)>();
        if (k == 0 || centerWeight > 0) result.Add((Mean, k == 0 ? 1 : centerWeight, new DenseVector(Dimension)));
        foreach (var sign in new[] { 1, -1 })
            for (var j = 0; j < k; j++)
            {
                var d = sign * Math.Sqrt(k / (1 - centerWeight)) * s.Column(j);
                result.Add((States.Move(Mean, d), 0.5 * (1 - centerWeight) / k, d));
            }

        return result;
    }

    /// <summary>The image under a function of plain states, from sigma points. The function needs no derivative.</summary>
    public Gaussian<TResult, TResultTangent> MapUnscented<TResult, TResultTangent>(
        Func<TValue, TResult> function, StateSpace<TResult, TResultTangent> to, Covariance? noise = null, double centerWeight = 0)
    {
        var points = GetSigmaPoints(centerWeight);
        var (mean, deviations) = SigmaPoints.GetMean(to, points.Select(p => function(p.State)).ToArray(), points.Select(p => p.Weight).ToArray());

        return new(to, mean, Add(new Covariance(Compress(deviations)), noise));
    }

    // -------------------------------------------------------------------------------------------------- quadrature

    /// <summary>The points of Gauss's rule with some points in each direction, with their weights and coordinates.</summary>
    /// <remarks>
    /// <para>
    /// Means of polynomials in the coordinates are exact up to the degree 2·order − 1. The number of points is the order to the
    /// power of the dimension, so the rule is for a few dimensions. Order 2 is similar to <see cref="GetSigmaPoints"/>.
    /// </para>
    /// <para>
    /// The root of the covariance is symmetric. If the covariance has a symmetry that changes the order and the signs of the
    /// coordinates, such as the multiplication of complex numbers by i, then the points have it too.
    /// </para>
    /// </remarks>
    public IReadOnlyList<(TValue State, double Weight, RealVector Change)> GetQuadraturePoints(int order = 5)
    {
        if (!Covariance.IsFinite) throw new InvalidOperationException("A state with unknown directions has no quadrature points.");

        var n = Dimension;
        var svd = Covariance.Root.ColumnCount == 0 ? null : Covariance.Root.SafeSvd();
        var s = svd?.S.Where(x => x > 1e-14 * svd.S[0]).ToArray() ?? [];
        var k = s.Length;
        if (order < 1 || Math.Pow(order, k) > 1e6)
            throw new ArgumentOutOfRangeException(nameof(order), "The order must be positive, and the rule can have a million points at most.");
        if (k == 0) return [(Mean, 1, new DenseVector(n))];

        var u = svd!.U.SubMatrix(0, n, 0, k);
        var root = u * DenseMatrix.CreateDiagonal(k, k, i => s[i]);
        if (k == n) root = root.TransposeAndMultiply(u);
        var (nodes, weights) = SigmaPoints.GetGaussRule(order);
        var result = new (TValue, double, RealVector)[(int)Math.Round(Math.Pow(order, k))];
        for (var i = 0; i < result.Length; i++)
        {
            var (rest, weight, x) = (i, 1.0, new DenseVector(k));
            for (var j = k - 1; j >= 0; j--)
            {
                (x[j], weight) = (nodes[rest % order], weight * weights[rest % order]);
                rest /= order;
            }

            var d = root * x;
            result[i] = (States.Move(Mean, d), weight, d);
        }

        return result;
    }

    /// <summary>The image under a function of plain states, from <see cref="GetQuadraturePoints"/>.</summary>
    public Gaussian<TResult, TResultTangent> MapQuadrature<TResult, TResultTangent>(
        Func<TValue, TResult> function, StateSpace<TResult, TResultTangent> to, Covariance? noise = null, int order = 5)
    {
        var part = GetBestLinearPart(function, to, order);

        return new(to, part.Mean, Add(part.Covariance, noise));
    }

    /// <summary>The linear function of the coordinates that is nearest to a function in the mean square.</summary>
    /// <remarks>
    /// For a memoryless amplifier with a Gaussian input, the matrix is Bussgang's gain, and the rest is the distortion. If the
    /// function commutes with the phase of complex numbers and the input has no preferred phase, the matrix does so exactly.
    /// </remarks>
    /// <param name="function">The function of plain states.</param>
    /// <param name="to">The kind of the values.</param>
    /// <param name="order">The number of points in each direction, see <see cref="GetQuadraturePoints"/>.</param>
    public LinearPart<TResult> GetBestLinearPart<TResult, TResultTangent>(
        Func<TValue, TResult> function, StateSpace<TResult, TResultTangent> to, int order = 5)
    {
        var points = GetQuadraturePoints(order);
        var (mean, deviations) = SigmaPoints.GetMean(to, points.Select(p => function(p.State)).ToArray(), points.Select(p => p.Weight).ToArray());
        // The points are orthogonal in the coordinates in which the covariance is diagonal.
        var inputs = DenseMatrix.OfColumns(points.Select(p => p.Change * Math.Sqrt(p.Weight)));
        var axes = Covariance.Root.ColumnCount == 0 ? null : Covariance.Root.SafeSvd();
        var k = axes?.S.Count(x => x > 1e-14 * axes.S[0]) ?? 0;
        if (k == 0 || order == 1)
            return new(mean, new DenseMatrix(to.Dimension, Dimension), new Covariance(Compress(deviations)), new Covariance(Compress(deviations)));

        var turned = axes!.U.SubMatrix(0, Dimension, 0, k);
        var numbers = DenseMatrix.CreateDiagonal(k, k, i => 1 / axes.S[i]) * turned.TransposeThisAndMultiply(inputs);
        var along = deviations.TransposeAndMultiply(numbers);
        var gain = along * DenseMatrix.CreateDiagonal(k, k, i => 1 / axes.S[i]) * turned.Transpose();

        return new(mean, gain, new Covariance(Compress(deviations - along * numbers)), new Covariance(Compress(deviations)));
    }

    /// <inheritdoc />
    public override string ToString() => $"Gaussian({Mean}, {Covariance})";
}

/// <summary>
/// A function of an uncertain state as Move(Mean, G·δ + e), where e is not correlated with the coordinates δ.
/// </summary>
/// <param name="Mean">The mean of the values.</param>
/// <param name="Gain">The matrix G.</param>
/// <param name="Distortion">The covariance of e.</param>
/// <param name="Covariance">The covariance of the values, G·P·Gᵀ plus the one of e.</param>
public sealed record LinearPart<TValue>(TValue Mean, RealMatrix Gain, Covariance Distortion, Covariance Covariance)
{
    /// <summary>The part of the total variance that the linear function explains, between 0 and 1.</summary>
    public double LinearShare => Covariance.Matrix.Trace() is var total and > 0 ? 1 - Distortion.Matrix.Trace() / total : 1;
}

internal static class SigmaPoints
{
    /// <summary>The nodes and the weights of Gauss's rule for the normal distribution with the variance 1.</summary>
    public static (double[] Nodes, double[] Weights) GetGaussRule(int order)
    {
        // The nodes are the eigenvalues of the matrix of the recurrence of the Hermite polynomials.
        var evd = DenseMatrix.Create(order, order, (i, j) => Math.Abs(i - j) == 1 ? Math.Sqrt(Math.Max(i, j)) : 0)
            .Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Symmetric);
        var pairs = Enumerable.Range(0, order).Select(i => (Node: evd.EigenValues[i].Real, Weight: evd.EigenVectors[0, i] * evd.EigenVectors[0, i]))
            .OrderBy(p => p.Node).ToArray();

        // The rule is symmetric without rounding errors.
        return (pairs.Select((p, i) => 0.5 * (p.Node - pairs[order - 1 - i].Node)).ToArray(),
            pairs.Select((p, i) => 0.5 * (p.Weight + pairs[order - 1 - i].Weight)).ToArray());
    }

    /// <summary>The mean of states, and a root of their covariance with one column for each state.</summary>
    public static (TValue Mean, RealMatrix Deviations) GetMean<TValue, TTangent>(StateSpace<TValue, TTangent> states, TValue[] points, double[] weights)
    {
        var mean = points[Array.IndexOf(weights, weights.Max())];
        for (var iteration = 0;; iteration++)
        {
            var changes = DenseMatrix.OfColumns(points.Select(y => states.Difference(mean, y)));
            RealVector step = changes * DenseVector.OfArray(weights);
            var isLast = step.InfinityNorm() <= 1e-13 * CalculusMatrices.MaxAbs(changes) || iteration == 49;
            if (isLast || states.IsLinear)
            {
                if (!isLast) mean = states.Move(mean, step);

                return (mean, DenseMatrix.Create(changes.RowCount, changes.ColumnCount,
                    (i, j) => (changes[i, j] - (isLast ? 0 : step[i])) * Math.Sqrt(weights[j])));
            }

            mean = states.Move(mean, step);
        }
    }
}

/// <summary>Creates uncertain vectors, and the operations of uncertain versors.</summary>
public static class Gaussian
{
    /// <summary>An uncertain vector.</summary>
    public static Gaussian<RealVector, VectorTangent<Subspaces.EuclideanSubspace, Bivectors.EuclideanBivector, Similitudes.EuclideanSimilitude>> OfVector(
        RealVector mean, Covariance? covariance = null) => new(new VectorStates(mean.Count), mean, covariance);

    private static VersorStates<TSubspace, TBivector, TSimilitude> GetVersors<TSubspace, TBivector, TSimilitude>(
        Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> x)
        where TSubspace : class where TBivector : class where TSimilitude : class => (VersorStates<TSubspace, TBivector, TSimilitude>)x.States;

    /// <summary>The same uncertain versor with its error on the given side. The conversion is exact.</summary>
    public static Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> WithSide<TSubspace, TBivector, TSimilitude>(
        this Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> x, ErrorSide side)
        where TSubspace : class where TBivector : class where TSimilitude : class => GetVersors(x).WithSide(x, side);

    /// <summary>The product X₁·X₂ of two independent uncertain versors, which applies X₂ first.</summary>
    public static Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> Compose<TSubspace, TBivector, TSimilitude>(
        this Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> second,
        Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> first)
        where TSubspace : class where TBivector : class where TSimilitude : class
    {
        var s = GetVersors(second);
        var b = first.WithSide(s.Side);
        var p = s.Side == ErrorSide.Body
            ? second.Covariance.Map(s.GetAdjoint(s.Space.Inverse(b.Mean))).Plus(b.Covariance)
            : second.Covariance.Plus(b.Covariance.Map(s.GetAdjoint(second.Mean)));

        return new(s, s.Space.Compose(second.Mean, b.Mean), p);
    }

    /// <summary>The inverse of an uncertain versor, with the error on the same side.</summary>
    public static Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> Inverse<TSubspace, TBivector, TSimilitude>(
        this Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> x)
        where TSubspace : class where TBivector : class where TSimilitude : class
    {
        var s = GetVersors(x);
        var inverse = s.Space.Inverse(x.Mean);

        return new(s, inverse, x.Covariance.Map(s.GetAdjoint(s.Side == ErrorSide.Body ? x.Mean : inverse)));
    }
}

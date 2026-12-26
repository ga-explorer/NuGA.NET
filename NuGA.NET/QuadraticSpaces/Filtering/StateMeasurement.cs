using MathNet.Numerics.LinearAlgebra.Double;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>Creates measurements for a <see cref="KalmanFilter{TValue,TTangent}"/>.</summary>
public static class StateMeasurement
{
    /// <summary>Measured numbers.</summary>
    /// <param name="function">The function of the state that is measured. It gets the state with its rates.</param>
    /// <param name="measured">The measured numbers. The values that are NaN are missing.</param>
    /// <param name="noise">The covariance of their errors.</param>
    /// <param name="invariantSide">
    /// The side of the versor error for which the derivative does not depend on the estimate, if there is one.
    /// </param>
    /// <param name="groupSize">
    /// The number of measured numbers in a row that belong to one object. A robust loss gives each object its own weight. All numbers belong
    /// together if it is null.
    /// </param>
    public static StateMeasurement<TValue, TTangent> OfNumbers<TValue, TTangent>(
        Func<TTangent, NumbersWithRates> function, RealVector measured, Covariance noise, ErrorSide? invariantSide = null, int? groupSize = null)
        => new NumbersMeasurement<TValue, TTangent>(function, null, measured, noise, invariantSide, groupSize);

    /// <summary>Measured numbers for the unscented update, with a function that has no derivative.</summary>
    public static StateMeasurement<TValue, TTangent> OfNumbers<TValue, TTangent>(
        StateSpace<TValue, TTangent> states, Func<TValue, RealVector> function, RealVector measured, Covariance noise, int? groupSize = null)
    {
        ArgumentNullException.ThrowIfNull(states);

        return new NumbersMeasurement<TValue, TTangent>(null, function, measured, noise, null, groupSize);
    }

    /// <summary>The measurement z = H·x + v of a vector.</summary>
    public static StateMeasurement<RealVector, Calculus.VectorTangent<Subspaces.EuclideanSubspace, Bivectors.EuclideanBivector, Similitudes.EuclideanSimilitude>>
        Linear(RealMatrix matrix, RealVector measured, Covariance noise, int? groupSize = null)
        => OfNumbers<RealVector, Calculus.VectorTangent<Subspaces.EuclideanSubspace, Bivectors.EuclideanBivector, Similitudes.EuclideanSimilitude>>(
            x => new NumbersWithRates(matrix * x.Value, matrix * DenseMatrix.OfColumns(x.D)), measured, noise, null, groupSize);

    /// <summary>
    /// A measured versor or blade that is a function of the state. The curvature of the space of the measurement is included,
    /// because the derivative of the difference is exact.
    /// </summary>
    /// <param name="function">The function of the state with its rates.</param>
    /// <param name="measured">The measured object with its uncertainty.</param>
    public static StateMeasurement<TValue, TTangent> OfObject<TValue, TTangent, TMeasured, TMeasuredTangent>(
        Func<TTangent, TMeasuredTangent> function, Gaussian<TMeasured, TMeasuredTangent> measured)
        => new ObjectMeasurement<TValue, TTangent, TMeasured, TMeasuredTangent>(function, measured);

    /// <summary>A measurement of the state itself.</summary>
    public static StateMeasurement<TValue, TTangent> OfState<TValue, TTangent>(Gaussian<TValue, TTangent> measured)
        => new ObjectMeasurement<TValue, TTangent, TValue, TTangent>(x => x, measured);

    /// <summary>A measurement of the first part of a pair.</summary>
    public static StateMeasurement<(TFirst First, TSecond Second), (TFirstTangent First, TSecondTangent Second)> OfFirst<TFirst, TFirstTangent, TSecond, TSecondTangent>(
        this StateMeasurement<TFirst, TFirstTangent> measurement, StateSpace<TSecond, TSecondTangent> second)
        => new PartMeasurement<TFirst, TFirstTangent, TSecond, TSecondTangent>(measurement, second);
}

/// <summary>A measured value of a function of the state.</summary>
public abstract class StateMeasurement<TValue, TTangent>
{
    /// <summary>The covariance of the error of the measurement.</summary>
    public abstract Covariance Noise { get; }

    /// <summary>The side of the versor error for which the derivative does not depend on the estimate, if there is one.</summary>
    public virtual ErrorSide? InvariantSide => null;

    /// <summary>
    /// A number for each measured number. Those with the same one belong together, such as the coordinates of one point, and a robust loss
    /// gives them a common weight. If it is null, all numbers belong together.
    /// </summary>
    public virtual IReadOnlyList<int>? Groups => null;

    /// <summary>False if the function has no derivative.</summary>
    internal virtual bool HasDerivative => true;

    /// <summary>
    /// The measured value minus the predicted value, and the derivative of the prediction by the coordinates of a change of the
    /// state.
    /// </summary>
    public abstract (RealVector Residual, RealMatrix Derivative) Linearize(StateSpace<TValue, TTangent> states, TValue x);

    /// <summary>
    /// The mean of the predictions at sample points, as the residual from it to the measured value, the deviations of the
    /// predictions as columns, and the noise in the same coordinates.
    /// </summary>
    internal abstract (RealVector Residual, RealMatrix Deviations, Covariance Noise) Sample(
        StateSpace<TValue, TTangent> states, TValue[] points, double[] weights);
}

internal sealed class NumbersMeasurement<TValue, TTangent> : StateMeasurement<TValue, TTangent>
{
    private readonly Func<TTangent, NumbersWithRates>? _function;
    private readonly Func<TValue, RealVector>? _plain;
    private readonly RealVector _measured;
    private readonly int[]? _present;

    public NumbersMeasurement(
        Func<TTangent, NumbersWithRates>? function, Func<TValue, RealVector>? plain, RealVector measured, Covariance noise, ErrorSide? side,
        int? groupSize = null)
    {
        noise = noise.For(measured.Count);
        if (noise.Dimension != measured.Count) throw new ArgumentException("The noise needs one coordinate for each measured number.");

        (_function, _plain, _measured, Noise, InvariantSide) = (function, plain, measured, noise, side);
        var groups = GroupWhitening.GetLabels(measured.Count, groupSize);
        Groups = groups;
        var present = Enumerable.Range(0, measured.Count).Where(i => !double.IsNaN(measured[i])).ToArray();
        if (present.Length == measured.Count) return;

        (_present, _measured, Noise) = (present, Choose(measured, present), noise.Rows(present));
        Groups = groups is null ? null : present.Select(i => groups[i]).ToArray();
    }

    private static RealVector Choose(RealVector x, int[] rows) => DenseVector.Create(rows.Length, i => x[rows[i]]);

    public override Covariance Noise { get; }

    public override ErrorSide? InvariantSide { get; }

    public override IReadOnlyList<int>? Groups { get; }

    internal override bool HasDerivative => _function is not null;

    /// <summary>
    /// False if the numbers belong to a basis that can jump from one state to the next. Such a measurement has no unscented update.
    /// </summary>
    public bool HasUnscentedUpdate { get; init; } = true;

    public override (RealVector Residual, RealMatrix Derivative) Linearize(StateSpace<TValue, TTangent> states, TValue x)
    {
        if (_function is null) throw new InvalidOperationException("This measurement has no derivative. Use the unscented update.");

        var (y, h) = _function(states.WithRates(x, DenseMatrix.CreateIdentity(states.Dimension)));
        if (_present is not null)
            (y, h) = (Choose(y, _present), DenseMatrix.Create(_present.Length, h.ColumnCount, (i, j) => h[_present[i], j]));

        return (_measured - y, h);
    }

    internal override (RealVector Residual, RealMatrix Deviations, Covariance Noise) Sample(
        StateSpace<TValue, TTangent> states, TValue[] points, double[] weights)
    {
        if (!HasUnscentedUpdate) throw new InvalidOperationException("This measurement has no unscented update.");

        var images = points.Select(x =>
        {
            var y = _plain is not null ? _plain(x) : _function!(states.WithRates(x, new DenseMatrix(states.Dimension, 1))).Value;

            return _present is null ? y : Choose(y, _present);
        }).ToArray();
        var (mean, deviations) = SigmaPoints.GetMean(new VectorStates(_measured.Count), images, weights);

        return (_measured - mean, deviations, Noise);
    }
}

internal sealed class ObjectMeasurement<TValue, TTangent, TMeasured, TMeasuredTangent>(
    Func<TTangent, TMeasuredTangent> function, Gaussian<TMeasured, TMeasuredTangent> measured) : StateMeasurement<TValue, TTangent>
{
    public override Covariance Noise => measured.Covariance;

    public override (RealVector Residual, RealMatrix Derivative) Linearize(StateSpace<TValue, TTangent> states, TValue x)
    {
        var to = measured.States;
        var (y, h) = to.ReadRates(function(states.WithRates(x, DenseMatrix.CreateIdentity(states.Dimension))));
        var d = to.Difference(measured.Mean, y);

        return (-d, to.IsLinear ? h : to.GetMoveDerivativeAt(measured.Mean, d, y).Solve(h));
    }

    internal override (RealVector Residual, RealMatrix Deviations, Covariance Noise) Sample(
        StateSpace<TValue, TTangent> states, TValue[] points, double[] weights)
    {
        var to = measured.States;
        var images = points.Select(x => to.ReadRates(function(states.WithRates(x, new DenseMatrix(states.Dimension, 1)))).Value).ToArray();
        var (mean, deviations) = SigmaPoints.GetMean(to, images, weights);
        var r = to.Difference(mean, measured.Mean);

        return (r, deviations, to.IsLinear ? Noise : Noise.Map(to.GetMoveDerivativeAt(mean, r, measured.Mean).Inverse()));
    }
}

internal sealed class PartMeasurement<TFirst, TFirstTangent, TSecond, TSecondTangent>(
    StateMeasurement<TFirst, TFirstTangent> inner, StateSpace<TSecond, TSecondTangent> second)
    : StateMeasurement<(TFirst First, TSecond Second), (TFirstTangent First, TSecondTangent Second)>
{
    public override Covariance Noise => inner.Noise;

    public override IReadOnlyList<int>? Groups => inner.Groups;

    internal override bool HasDerivative => inner.HasDerivative;

    private static StateSpace<TFirst, TFirstTangent> GetFirst(
        StateSpace<(TFirst First, TSecond Second), (TFirstTangent First, TSecondTangent Second)> states)
        => ((ProductStates<TFirst, TFirstTangent, TSecond, TSecondTangent>)states).First;

    public override (RealVector Residual, RealMatrix Derivative) Linearize(
        StateSpace<(TFirst First, TSecond Second), (TFirstTangent First, TSecondTangent Second)> states, (TFirst First, TSecond Second) x)
    {
        var (r, h) = inner.Linearize(GetFirst(states), x.First);

        return (r, h.Append(new DenseMatrix(h.RowCount, second.Dimension)));
    }

    internal override (RealVector Residual, RealMatrix Deviations, Covariance Noise) Sample(
        StateSpace<(TFirst First, TSecond Second), (TFirstTangent First, TSecondTangent Second)> states,
        (TFirst First, TSecond Second)[] points, double[] weights)
        => inner.Sample(GetFirst(states), points.Select(p => p.First).ToArray(), weights);
}

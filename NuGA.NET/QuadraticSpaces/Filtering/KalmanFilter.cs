using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using static NuGA.NET.QuadraticSpaces.Filtering.FilterMatrices;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>How a measurement changes the estimate.</summary>
public enum UpdateMode
{
    /// <summary>The measurement is linearised at the new estimate, so the estimate is the most probable state.</summary>
    Iterated,

    /// <summary>The measurement is linearised once, at the prediction.</summary>
    SingleStep,

    /// <summary>
    /// The invariant extended Kalman filter. The measurement is linearised once, with the versor error on the side where the
    /// derivative does not depend on the estimate, and the coordinates of the covariance stay as they are. If they were moved, the
    /// side would make no difference, and the result would be the one of <see cref="SingleStep"/>.
    /// </summary>
    Invariant,

    /// <summary>The function is evaluated at sample points. It needs no derivative.</summary>
    Unscented,

    /// <summary>
    /// The function is evaluated at the points of Gauss's rule. This is more accurate for functions that are far from linear, but the
    /// number of points grows exponentially with the dimension of the state.
    /// </summary>
    Quadrature
}

/// <summary>The next state of a step in time.</summary>
/// <param name="State">The next state.</param>
/// <param name="Derivative">The matrix of the change of the next state for a change of the state.</param>
/// <param name="Noise">The covariance of the noise in the coordinates of the next state.</param>
public readonly record struct Prediction<TValue>(TValue State, RealMatrix Derivative, Covariance Noise);

/// <summary>The Kalman filter for the states of a <see cref="StateSpace{TValue,TTangent}"/>.</summary>
/// <remarks>A noise can be a <see cref="NoiseEstimate"/>, which the filter then improves with each measurement.</remarks>
public class KalmanFilter<TValue, TTangent> : ILikelihoodFilter
{
    private Gaussian<TValue, TTangent> _start;
    private readonly List<Step>? _steps;
    private readonly List<List<(StateMeasurement<TValue, TTangent> Measurement, RobustLoss? Loss)>> _measurements = [[]];
    private bool _hasPlainFunctions;

    /// <summary>A filter with a first estimate.</summary>
    /// <param name="start">The uncertain first state.</param>
    /// <param name="mode">The update mode for all measurements that do not name one.</param>
    /// <param name="gate">The probability of the outlier test, such as 0.999, or null for no test.</param>
    /// <param name="keepsHistory">False if the smoother is not needed.</param>
    /// <param name="loss">The loss that lowers the influence of wrong measurements, or null for normal errors.</param>
    public KalmanFilter(
        Gaussian<TValue, TTangent> start, UpdateMode mode = UpdateMode.Iterated, double? gate = null, bool keepsHistory = true, RobustLoss? loss = null)
    {
        UpdateResult.CheckChoice(gate, loss);
        (_start, Estimate, Mode, Gate, Loss) = (start, start, mode, gate, loss);
        _steps = keepsHistory ? [] : null;
    }

    /// <summary>Begins a new history with another state.</summary>
    private protected void Restart(Gaussian<TValue, TTangent> start)
    {
        (_start, Estimate, _hasPlainFunctions) = (start, start, false);
        _steps?.Clear();
        _measurements.Clear();
        _measurements.Add([]);
        NoiseLearner?.Restart(start.States.Dimension);
    }

    /// <summary>The estimate with its covariance.</summary>
    public Gaussian<TValue, TTangent> Estimate { get; private set; }

    /// <summary>The estimated state.</summary>
    public TValue Mean => Estimate.Mean;

    /// <summary>The covariance of the estimate.</summary>
    public Covariance Covariance => Estimate.Covariance;

    /// <summary>The kind of the state.</summary>
    public StateSpace<TValue, TTangent> States => _start.States;

    /// <summary>The default update mode.</summary>
    public UpdateMode Mode { get; }

    /// <summary>The number of points in each direction for <see cref="UpdateMode.Quadrature"/>.</summary>
    public int QuadratureOrder { get; set; } = 5;

    /// <summary>The default probability of the outlier test.</summary>
    public double? Gate { get; }

    /// <summary>The default loss, or null for normal errors.</summary>
    public RobustLoss? Loss { get; }

    /// <summary>The sum of the logarithms of the densities of all measurements.</summary>
    public double LogLikelihood { get; private set; }

    /// <inheritdoc />
    public NoiseLearner? NoiseLearner { get; private set; }

    // ------------------------------------------------------------------------------------------------- prediction

    /// <summary>One step in time.</summary>
    /// <param name="function">The next state as a function of the state with its rates.</param>
    /// <param name="noise">The covariance of the coordinates of the next state, or null for zero.</param>
    public void Predict(Func<TTangent, TTangent> function, Covariance? noise = null)
    {
        var q = noise?.For(States.Dimension) ?? Covariance.Zero(States.Dimension);
        Predict(x =>
        {
            var (y, f) = States.ReadRates(function(States.WithRates(x, Identity(States.Dimension))));

            return new Prediction<TValue>(y, f, q);
        });
    }

    /// <summary>One step in time with a derivative in closed form.</summary>
    public void Predict(Func<TValue, Prediction<TValue>> evaluate)
    {
        var (y, f, q) = evaluate(Mean);
        LearnStep(() => f, q);
        Advance(new Step(evaluate, Estimate, new Gaussian<TValue, TTangent>(States, y, Covariance.Map(f).Plus(q.Fixed)), null, null, q.Fixed));
    }

    private void LearnStep(Func<RealMatrix> matrix, Covariance noise)
    {
        NoiseLearner = NoiseLearner.For(NoiseLearner, noise, States.Dimension);
        NoiseLearner?.Predict(matrix(), noise);
    }

    /// <summary>One step in time with sample points. The function gets plain states and needs no derivative.</summary>
    public void PredictUnscented(Func<TValue, TValue> function, Covariance? noise = null)
        => PredictWithPoints(function, Estimate.GetSigmaPoints(), noise);

    /// <summary>One step in time with the points of Gauss's rule. The function gets plain states and needs no derivative.</summary>
    /// <param name="function">The next state.</param>
    /// <param name="noise">The covariance of the coordinates of the next state, or null for zero.</param>
    /// <param name="order">The number of points in each direction, or null for <see cref="QuadratureOrder"/>.</param>
    public void PredictQuadrature(Func<TValue, TValue> function, Covariance? noise = null, int? order = null)
        => PredictWithPoints(function, Estimate.GetQuadraturePoints(order ?? QuadratureOrder), noise);

    private void PredictWithPoints(
        Func<TValue, TValue> function, IReadOnlyList<(TValue State, double Weight, RealVector Change)> points, Covariance? noise)
    {
        var q = noise?.For(States.Dimension) ?? Covariance.Zero(States.Dimension);
        var (mean, there) = SigmaPoints.GetMean(States, points.Select(p => function(p.State)).ToArray(), points.Select(p => p.Weight).ToArray());
        var after = new Gaussian<TValue, TTangent>(States, mean, new Covariance(Compress(there)).Plus(q.Fixed));
        var here = GetDeviations(points);
        LearnStep(() => there * here.PseudoInverse(), q);
        Advance(new Step(null, Estimate, after, here, there, q.Fixed));
    }

    private static RealMatrix GetDeviations(IReadOnlyList<(TValue State, double Weight, RealVector Change)> points)
        => DenseMatrix.OfColumns(points.Select(p => p.Change * Math.Sqrt(p.Weight)));

    private void Advance(Step step)
    {
        Estimate = step.After;
        if (_steps is null) return;

        _steps.Add(step);
        _measurements.Add([]);
    }

    // ----------------------------------------------------------------------------------------------------- update

    /// <summary>Uses a measurement.</summary>
    /// <param name="measurement">The measurement.</param>
    /// <param name="mode">The update mode, or null for the default of the filter.</param>
    /// <param name="gate">The probability of the outlier test. Without a gate and a loss, the defaults of the filter are used.</param>
    /// <param name="loss">
    /// The loss that lowers the influence of wrong measurements. Each object of the measurement gets its own weight.
    /// </param>
    public UpdateResult Update(StateMeasurement<TValue, TTangent> measurement, UpdateMode? mode = null, double? gate = null, RobustLoss? loss = null)
    {
        UpdateResult.CheckChoice(gate, loss);
        if (gate is null && loss is null) (gate, loss) = (Gate, Loss);
        var used = mode ?? Mode;
        var (estimate, result, learn) = used switch
        {
            UpdateMode.Iterated => StateUpdates.UpdateIterated(Estimate, measurement, loss),
            UpdateMode.SingleStep => StateUpdates.UpdateOnce(Estimate, measurement, loss, true),
            UpdateMode.Unscented => StateUpdates.UpdateWithPoints(Estimate, measurement, Estimate.GetSigmaPoints(), loss),
            UpdateMode.Quadrature => StateUpdates.UpdateWithPoints(Estimate, measurement, Estimate.GetQuadraturePoints(QuadratureOrder), loss),
            _ => UpdateInvariant(Estimate, measurement, loss)
        };
        if (result.IsOutlier(gate)) return result with { IsAccepted = false };

        NoiseLearner = NoiseLearner.For(NoiseLearner, measurement.Noise, States.Dimension);
        if (NoiseLearner is not null) learn(NoiseLearner);
        Estimate = estimate;
        LogLikelihood += result.LogLikelihood;
        if (_steps is not null) _measurements[^1].Add((measurement, loss));
        _hasPlainFunctions |= !measurement.HasDerivative;

        return result;
    }

    private protected virtual (Gaussian<TValue, TTangent>, UpdateResult, Action<NoiseLearner>) UpdateInvariant(
        Gaussian<TValue, TTangent> prior, StateMeasurement<TValue, TTangent> measurement, RobustLoss? loss)
        => throw new InvalidOperationException("This state has no invariant update.");

    // --------------------------------------------------------------------------------------------------- smoother

    /// <summary>The estimates at the start and after each step in time, given all measurements up to now.</summary>
    /// <remarks>
    /// A backward pass over the filter comes first. Then all steps and measurements are linearised again at the new path, until
    /// the path is the most probable one.
    /// </remarks>
    /// <param name="maxIterations">The largest number of iterations. 0 keeps the result of the backward pass.</param>
    /// <param name="tolerance">The iteration stops when all changes are below this number of standard deviations.</param>
    public IReadOnlyList<Gaussian<TValue, TTangent>> Smooth(int maxIterations = 50, double tolerance = 1e-9)
    {
        if (_steps is null) throw new InvalidOperationException("The filter was made without a history.");

        var path = SmoothBackward();
        if (_hasPlainFunctions || _steps.Any(s => s.Evaluate is null)) return path;

        var states = path.Select(g => g.Mean).ToArray();
        for (var iteration = 0; iteration < maxIterations; iteration++)
        {
            // The noise of a step can depend on the state, so each linearisation needs its own weights.
            var weights = GetTerms(states).Select(t => TermWeight.Create(t.Covariance, Positive(RowNorms(t.Covariance.Root)), t.Loss, t.Groups)).ToArray();
            var cost = GetCost(states, weights);
            var changes = Solve(states);
            var size = changes.Max(c => Math.Sqrt(c.Mean.Zip(Positive(RowNorms(c.Covariance.Root)), (d, u) => d / u * (d / u)).Sum()));
            var factor = 1d;
            while (true)
            {
                var newCost = double.PositiveInfinity;
                try
                {
                    newCost = GetCost(states.Select((x, k) => States.Move(x, factor * changes[k].Mean)).ToArray(), weights);
                }
                catch (Exception e) when (e is ArgumentException or InvalidOperationException or ArithmeticException)
                {
                    // The step leaves the domain of a function.
                }

                if (newCost <= cost * (1 + 1e-12) + 1e-12 || factor < 1e-6) break;
                factor *= 0.5;
            }

            path = states.Select((x, k) => new Gaussian<TValue, TTangent>(States, x, changes[k].Covariance).Moved(factor * changes[k].Mean)).ToList();
            states = path.Select(g => g.Mean).ToArray();
            if (factor * size <= tolerance) break;
        }

        return path;
    }

    private List<Gaussian<TValue, TTangent>> SmoothBackward()
    {
        var result = new List<Gaussian<TValue, TTangent>> { Estimate };
        foreach (var step in Enumerable.Reverse(_steps!))
        {
            var later = result[^1];
            var d = States.Difference(step.After.Mean, later.Mean);
            var back = later.Covariance.Map(States.GetMoveDerivativeAt(step.After.Mean, d, later.Mean).Inverse());
            var c = step.Evaluate is null
                ? new Conditioning(new Covariance(step.Here!), new DenseMatrix(States.Dimension, States.Dimension), step.Noise, step.There)
                : new Conditioning(step.Before.Covariance, step.Evaluate(step.Before.Mean).Derivative, step.Noise);
            var k = c.GetGain();
            result.Add(new Gaussian<TValue, TTangent>(States, step.Before.Mean, back.Map(k).Plus(c.Posterior)).Moved(k * d));
        }

        result.Reverse();

        return result;
    }

    /// <summary>The residuals of all steps and measurements with their covariances, losses and groups.</summary>
    private IEnumerable<(RealVector Residual, Covariance Covariance, RobustLoss? Loss, IReadOnlyList<int>? Groups)> GetTerms(TValue[] path)
    {
        yield return (States.Difference(_start.Mean, path[0]), _start.Covariance, null, null);
        for (var k = 0; k < path.Length; k++)
        {
            foreach (var (m, loss) in _measurements[k])
                yield return (m.Linearize(States, path[k]).Residual, m.Noise, m.Noise.Dimension > 0 ? loss : null, m.Groups);
            if (k == path.Length - 1) yield break;

            var next = _steps![k].Evaluate!(path[k]);
            yield return (States.Difference(next.State, path[k + 1]), next.Noise, null, null);
        }
    }

    /// <summary>The sum of the squared residuals in standard deviations. An exact condition gets a small deviation.</summary>
    private double GetCost(TValue[] path, TermWeight[] weights) => GetTerms(path).Zip(weights, (t, w) => w.GetCost(t.Residual)).Sum();

    /// <summary>The change of each state in the problem that is linearised at the path, and its covariance there.</summary>
    private IReadOnlyList<LinearEstimate> Solve(TValue[] path)
    {
        var d = States.Difference(_start.Mean, path[0]);
        var j = States.GetMoveDerivativeAt(_start.Mean, d, path[0]);
        var filter = new LinearKalmanFilter(-j * d, _start.Covariance.Map(j));
        for (var k = 0; k < path.Length; k++)
        {
            foreach (var (m, loss) in _measurements[k])
            {
                var (r, h) = m.Linearize(States, path[k]);
                var noise = m.Noise.Fixed;
                if (loss is not null && r.Count > 0)
                {
                    var units = new GroupWhitening(noise, m.Groups);
                    noise = units.Divide(noise, loss.GetWeights(units.GetSquares(r), units.Sizes));
                }

                filter.Update(r, h, noise);
            }

            if (k == path.Length - 1) break;

            var (image, f, q) = _steps![k].Evaluate!(path[k]);
            d = States.Difference(image, path[k + 1]);
            j = States.GetMoveDerivativeAt(image, d, path[k + 1]);
            filter.Predict(-j * States.GetStartDerivative(image, d) * f, q.Fixed.Map(j), -j * d);
        }

        return filter.Smooth();
    }

    private sealed record Step(
        Func<TValue, Prediction<TValue>>? Evaluate, Gaussian<TValue, TTangent> Before, Gaussian<TValue, TTangent> After,
        RealMatrix? Here, RealMatrix? There, Covariance Noise);
}

/// <summary>The cost of a residual.</summary>
internal sealed record TermWeight(RealMatrix? Factor, GroupWhitening? Units, RobustLoss? Loss)
{
    /// <summary>The cost of normal errors, in which exact parts get a small deviation, or the one of a robust loss.</summary>
    public static TermWeight Create(Covariance noise, double[] size, RobustLoss? loss, IReadOnlyList<int>? groups) => loss is null
        ? new TermWeight(FlooredFactor(noise, size.Select(x => 1e-6 * x).ToArray()), null, null)
        : new TermWeight(null, new GroupWhitening(noise, groups), loss);

    public double GetCost(RealVector residual)
    {
        if (Units is not null) return Loss!.GetTotal(Units.GetSquares(residual), Units.Sizes);

        var r = Factor! * residual;

        return r.DotProduct(r);
    }
}

/// <summary>
/// The updates of an estimate with one measurement. The results are the new estimate, what the measurement said, and an action that tells a
/// <see cref="NoiseLearner"/> about the update.
/// </summary>
internal static class StateUpdates
{
    public static (Gaussian<TValue, TTangent>, UpdateResult, Action<NoiseLearner>) UpdateOnce<TValue, TTangent>(
        Gaussian<TValue, TTangent> prior, StateMeasurement<TValue, TTangent> m, RobustLoss? loss, bool movesCovariance)
    {
        var (r, h) = m.Linearize(prior.States, prior.Mean);
        var (c, noise, result, solution) = UpdateResult.Create(
            q => new Conditioning(prior.Covariance, h, q), r, r.PointwiseAbs(), m.Noise, loss, m.Groups, prior.Covariance.IsFinite);
        var change = c.Shift(r, result.NormalizedInnovation);
        var estimate = movesCovariance
            ? new Gaussian<TValue, TTangent>(prior.States, prior.Mean, c.Posterior).Moved(change)
            : new Gaussian<TValue, TTangent>(prior.States, prior.States.Move(prior.Mean, change), c.Posterior);

        return (estimate, result, learner =>
        {
            learner.Update(c, h, noise, r, solution);
            if (movesCovariance) learner.Map(prior.States.GetMoveDerivative(prior.Mean, change));
        });
    }

    /// <summary>Gauss–Newton steps from the prediction. A step that does not reduce the sum of the squares is halved.</summary>
    public static (Gaussian<TValue, TTangent>, UpdateResult, Action<NoiseLearner>) UpdateIterated<TValue, TTangent>(
        Gaussian<TValue, TTangent> prior, StateMeasurement<TValue, TTangent> m, RobustLoss? loss)
    {
        if (m.Noise.Dimension == 0) loss = null;
        var (s, x, p, noise) = (prior.States, prior.Mean, prior.Covariance, m.Noise);
        var (r, h) = m.Linearize(s, x);
        var innovation = r;
        var units = Positive(RowNorms(Beside(p.Root, p.Unknown)));
        // Exact parts get a small deviation in the sum of the squares. The steps use the true noise.
        var size = Positive(RowNorms(Beside(Times(h, p.Root), Times(h, p.Unknown), noise.Root)));
        var softened = noise.Plus(Covariance.FromDeviations(size.Select(v => 1e-6 * v)));
        var priorWeight = FlooredFactor(p, units.Select(u => 1e-12 * u).ToArray());
        var noiseWeight = TermWeight.Create(noise, size, loss, m.Groups);
        var groups = noiseWeight.Units;

        double GetCost(RealVector d, RealVector residual)
        {
            var a = priorWeight * d;

            return a.DotProduct(a) + noiseWeight.GetCost(residual);
        }

        RealVector change = new DenseVector(s.Dimension);
        var (isConverged, cost) = (false, GetCost(change, r));
        var history = new List<(RealVector Change, RealVector Way, double Length)>();
        Conditioning c;
        RealVector y, e;
        Covariance used;
        double[]? influence = null;
        for (var iteration = 0;; iteration++)
        {
            used = noise;
            if (groups is not null)
            {
                // With unknown directions the first residual says nothing yet, so all groups start with the same weight.
                influence = iteration > 0 || p.IsFinite ? loss!.GetWeights(groups.GetSquares(r), groups.Sizes)
                    : Enumerable.Repeat(1d, groups.Sizes.Length).ToArray();
                used = groups.Divide(noise, influence);
            }

            c = new Conditioning(p, h, used);
            e = r + h * change;
            var rounding = r.PointwiseAbs() + h.PointwiseAbs() * change.PointwiseAbs();
            var isContradiction = !c.TryWhiten(e, rounding, out y);
            if (isContradiction)
            {
                // Exact conditions can contradict each other in the linear problem and agree at the solution.
                c = new Conditioning(p, h, softened);
                y = c.Whiten(e, rounding);
            }

            var way = c.Shift(e, y) - change;
            var length = Math.Sqrt(way.Zip(units, (a, u) => a / u * (a / u)).Sum());
            if (length <= 1e-9)
            {
                if (isContradiction) throw Conditioning.Contradiction();

                (change, isConverged) = (change + way, true);
                break;
            }

            if (iteration == (loss is null ? 100 : 500)) break;

            history.Add((change, way, length));
            // Large residuals make the steps converge slowly or not at all. Then the last steps give a better one.
            var candidates = new List<RealVector>();
            if (iteration > 0 && length > 0.1 * history[^2].Length) candidates.Add(Accelerate(history, units));
            for (var factor = 1d; factor > 1e-6; factor *= 0.5) candidates.Add(factor * way);

            var isFound = false;
            foreach (var step in candidates)
            {
                var trial = change + step;
                try
                {
                    var (r2, h2) = m.Linearize(s, s.Move(x, trial));
                    var newCost = GetCost(trial, r2);
                    if (!(newCost <= cost * (1 + 1e-10) || length <= 1e-6 && double.IsFinite(newCost))) continue;

                    (change, cost, r, h, isFound) = (trial, newCost, r2, h2 * s.GetMoveDerivative(x, trial), true);
                    break;
                }
                catch (Exception error) when (error is ArgumentException or InvalidOperationException or ArithmeticException)
                {
                    // The step leaves the domain of the function.
                }
            }

            if (!isFound) break;
        }

        var solution = groups is null ? null : new RobustSolution(c, used, influence!, groups.GetSquares(r), loss!, groups, isConverged);
        var result = new UpdateResult(innovation, y, c.GetLogLikelihood(y) + (solution?.Correction ?? 0), IsConverged: isConverged) { Weights = influence };

        return (new Gaussian<TValue, TTangent>(s, x, c.Posterior).Moved(change), result, learner =>
        {
            learner.Update(c, h, used, e, solution);
            learner.Map(s.GetMoveDerivative(x, change));
        });
    }

    /// <summary>The step to the point where the way to the next estimate is zero, if it is a linear function of the estimate.</summary>
    private static RealVector Accelerate(List<(RealVector Change, RealVector Way, double Length)> history, double[] units)
    {
        var last = history.TakeLast(6).ToArray();
        var scale = 1 / DenseVector.OfArray(units);
        var changes = DenseMatrix.OfColumns(last.Zip(last.Skip(1), (a, b) => (b.Change - a.Change).PointwiseMultiply(scale)));
        var ways = DenseMatrix.OfColumns(last.Zip(last.Skip(1), (a, b) => (b.Way - a.Way).PointwiseMultiply(scale)));
        var way = last[^1].Way.PointwiseMultiply(scale);
        var svd = ways.SafeSvd();
        var projected = svd.U.TransposeThisAndMultiply(way);
        var factors = svd.VT.TransposeThisAndMultiply(DenseVector.Create(ways.ColumnCount,
            i => i < svd.S.Count && svd.S[i] > 1e-10 * svd.S[0] ? projected[i] / svd.S[i] : 0));

        return (way - (changes + ways) * factors).PointwiseDivide(scale);
    }

    public static (Gaussian<TValue, TTangent>, UpdateResult, Action<NoiseLearner>) UpdateWithPoints<TValue, TTangent>(
        Gaussian<TValue, TTangent> prior, StateMeasurement<TValue, TTangent> m,
        IReadOnlyList<(TValue State, double Weight, RealVector Change)> points, RobustLoss? loss)
    {
        var (r, deviations, noise) = m.Sample(prior.States, points.Select(q => q.State).ToArray(), points.Select(q => q.Weight).ToArray());
        var here = new Covariance(DenseMatrix.OfColumns(points.Select(q => q.Change * Math.Sqrt(q.Weight))));
        var zero = new DenseMatrix(r.Count, prior.Dimension);
        var (c, used, result, solution) = UpdateResult.Create(
            q => new Conditioning(here, zero, q, deviations), r, r.PointwiseAbs(), noise, loss, m.Groups, true);
        var change = c.Shift(r, result.NormalizedInnovation);

        return (new Gaussian<TValue, TTangent>(prior.States, prior.Mean, c.Posterior).Moved(change), result, learner =>
        {
            learner.Update(c, deviations * here.Root.PseudoInverse(), used, r, solution);
            learner.Map(prior.States.GetMoveDerivative(prior.Mean, change));
        });
    }
}

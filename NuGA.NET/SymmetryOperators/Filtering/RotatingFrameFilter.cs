using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Filtering;
using static NuGA.NET.QuadraticSpaces.Filtering.FilterMatrices;

namespace NuGA.NET.SymmetryOperators.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// A Kalman filter for a system whose matrices are constant in a frame that turns by the same rotation in each step.
/// </summary>
/// <remarks>
/// In the frame, x′ = F·x + c + w and z = H·x + v with constant matrices. The state in the frame that stands still is Tᵏ·x and the
/// measurement is Tₘᵏ·z in the step k. The filter works in the frame, so it needs no matrices that depend on time, and it has a steady
/// state even if the system seen from outside has none.
/// </remarks>
public sealed class RotatingFrameFilter
{
    private readonly RealMatrix _rotation;
    private readonly RealMatrix _measurementRotation;
    private readonly List<RealMatrix>? _path;
    private readonly SteadyState? _steady;
    private readonly LinearKalmanFilter _filter;
    private RealMatrix _turn;
    private RealMatrix _measurementTurn;
    private int _count;

    /// <summary>A filter with a first estimate.</summary>
    /// <param name="step">The matrices F and H and the covariances of w and v in the frame.</param>
    /// <param name="rotation">The orthogonal matrix T of the state, for example from <see cref="GetFrameRotation"/>.</param>
    /// <param name="measurementRotation">The orthogonal matrix Tₘ of the measurement.</param>
    /// <param name="mean">The first estimate.</param>
    /// <param name="covariance">Its covariance. It is not used with a steady gain.</param>
    /// <param name="usesSteadyGain">
    /// True to use the gain of the steady state from the beginning. Then only the mean changes, which is as cheap as a fixed controller,
    /// but the start is not optimal.
    /// </param>
    /// <param name="keepsHistory">False if the smoother is not needed.</param>
    public RotatingFrameFilter(
        FilterStep step, RealMatrix rotation, RealMatrix measurementRotation, RealVector mean, Covariance covariance,
        bool usesSteadyGain = false, bool keepsHistory = true)
    {
        var (n, m) = (step.Dimension, step.MeasurementMatrix.RowCount);
        foreach (var (t, size) in new[] { (rotation, n), (measurementRotation, m) })
            if (t.RowCount != size || t.ColumnCount != size || (t.TransposeAndMultiply(t) - Identity(size)).Enumerate().Any(x => Math.Abs(x) > 1e-12))
                throw new ArgumentException("A rotation must be an orthogonal matrix with the size of the state or of the measurement.");

        (Step, _rotation, _measurementRotation) = (step, rotation, measurementRotation);
        (_turn, _measurementTurn) = (Identity(n), Identity(m));
        _path = keepsHistory && !usesSteadyGain ? [_turn] : null;
        if (usesSteadyGain)
        {
            _steady = step.GetSteadyState();
            if (!_steady.IsStable) throw new ArgumentException("The filter has no stable steady state.");

            covariance = _steady.Estimate;
        }

        _filter = new LinearKalmanFilter(mean, covariance, _path is not null);
    }

    /// <summary>The system in the frame. Its steady state is the one of the filter.</summary>
    public FilterStep Step { get; }

    /// <summary>The sum of the logarithms of the densities of all measurements.</summary>
    public double LogLikelihood => _filter.LogLikelihood;

    /// <summary>The estimate in the turning frame.</summary>
    public LinearEstimate FrameEstimate => new(_filter.Mean, _filter.Covariance);

    /// <summary>The rotation from the turning frame to the one that stands still, at the present step.</summary>
    public RealMatrix Frame => _turn.Clone();

    /// <summary>The estimate in the frame that stands still.</summary>
    public LinearEstimate Estimate => Turn(FrameEstimate, _turn);

    private static LinearEstimate Turn(LinearEstimate e, RealMatrix turn)
        => new(turn * e.Mean, new Covariance(Times(turn, e.Covariance.Root), Times(turn, e.Covariance.Unknown)));

    /// <summary>One step in time.</summary>
    /// <param name="offset">The vector c in the frame, for example a known input, or null for zero.</param>
    public void Predict(RealVector? offset = null)
    {
        if (_steady is null) _filter.Predict(Step.Matrix, Step.Noise, offset);
        else
        {
            var mean = Step.Matrix * _filter.Mean;
            _filter.Restore(offset is null ? mean : mean + offset, _steady.Prediction, _filter.LogLikelihood);
        }

        (_turn, _measurementTurn) = (_rotation * _turn, _measurementRotation * _measurementTurn);
        // One Newton step removes the rounding errors that would make the products lose their orthogonality.
        if (++_count % 64 == 0) (_turn, _measurementTurn) = (Polish(_turn), Polish(_measurementTurn));
        _path?.Add(_turn);

        static RealMatrix Polish(RealMatrix t) => 1.5 * t - 0.5 * t * t.TransposeThisAndMultiply(t);
    }

    /// <summary>Uses a measurement in the frame that stands still.</summary>
    /// <remarks>The innovation of the result belongs to the turning frame.</remarks>
    /// <param name="measured">The values. The ones that are NaN are missing, which a filter with a steady gain does not allow.</param>
    /// <param name="gate">The probability of the outlier test, such as 0.999, or null for no test.</param>
    /// <param name="loss">
    /// The loss that gives all values of a wrong measurement a small common weight, or null for normal errors. It changes the gain, so a
    /// filter with a steady gain has none.
    /// </param>
    public UpdateResult Update(RealVector measured, double? gate = null, RobustLoss? loss = null)
    {
        if (loss is not null && _steady is not null) throw new ArgumentException("A filter with a steady gain has no robust update.");
        if (measured.Count != _measurementTurn.RowCount) throw new ArgumentException("The measurement has the wrong number of values.");

        var present = Enumerable.Range(0, measured.Count).Where(i => !double.IsNaN(measured[i])).ToArray();
        if (present.Length < measured.Count)
        {
            if (_steady is not null) throw new ArgumentException("A filter with a steady gain needs all values.");

            // The numbers that are present are combinations of the numbers in the frame.
            var rows = DenseMatrix.Create(present.Length, measured.Count, (i, j) => _measurementTurn[present[i], j]);

            return _filter.Update(DenseVector.Create(present.Length, i => measured[present[i]]), rows * Step.MeasurementMatrix, Step.MeasurementNoise.Map(rows),
                gate: gate, loss: loss);
        }

        var z = _measurementTurn.TransposeThisAndMultiply(measured);
        if (_steady is null) return _filter.Update(z, Step.MeasurementMatrix, Step.MeasurementNoise, gate: gate, loss: loss);

        _filter.Restore(_filter.Mean, _steady.Prediction, _filter.LogLikelihood);
        var result = _filter.Update(z, Step.MeasurementMatrix, Step.MeasurementNoise, gate: gate);
        if (result.IsAccepted) _filter.Restore(_filter.Mean, _steady.Estimate, _filter.LogLikelihood);

        return result;
    }

    /// <summary>The estimates at the start and after each step in time, given all measurements up to now.</summary>
    /// <param name="isInFrame">True for the estimates in the turning frame.</param>
    public IReadOnlyList<LinearEstimate> Smooth(bool isInFrame = false)
    {
        if (_path is null) throw new InvalidOperationException("The filter was made without a history.");

        var path = _filter.Smooth();

        return isInFrame ? path : path.Zip(_path, Turn).ToArray();
    }

    /// <summary>The rotation of (Re z, Im z) by e^{iφ} for some complex numbers, such as space vectors in a dq frame.</summary>
    public static RealMatrix GetFrameRotation(double angle, int copies = 1)
    {
        var (sin, cos) = Math.SinCos(angle);

        return cos * Identity(2 * copies) + sin * Signals.PhasorVector.J(copies);
    }

    /// <summary>
    /// The complex-linear part and the mirror part of a covariance of (Re z, Im z) in a turning frame (Theorem 5).
    /// </summary>
    /// <remarks>
    /// If the frame turns by e^{iφ} in each step, the first part is the mean covariance in the frame that stands still. The mirror part
    /// turns there twice as fast as the frame. It is zero if a complex filter is enough.
    /// </remarks>
    /// <param name="covariance">The covariance.</param>
    /// <param name="structure">The matrix of the multiplication by i, or null for the one of (Re z, Im z).</param>
    public static (RealMatrix Linear, RealMatrix Mirror) GetMirrorParts(Covariance covariance, RealMatrix? structure = null)
    {
        var p = covariance.Matrix;
        var j = structure ?? Signals.PhasorVector.J(p.RowCount / 2);
        var turned = j * p * j;

        return (0.5 * (p - turned), 0.5 * (p + turned));
    }
}

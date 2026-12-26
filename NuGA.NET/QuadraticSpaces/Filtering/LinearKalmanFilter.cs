using MathNet.Numerics.LinearAlgebra.Double;
using static NuGA.NET.QuadraticSpaces.Filtering.FilterMatrices;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>What a measurement said about the state.</summary>
/// <param name="Innovation">The measured values minus their prediction.</param>
/// <param name="NormalizedInnovation">The innovation as independent numbers with variance 1.</param>
/// <param name="LogLikelihood">
/// The logarithm of the density of the measurement. Directions that were unknown before add no infinite constant.
/// </param>
/// <param name="IsAccepted">False if the outlier test rejected the measurement.</param>
/// <param name="IsConverged">False if the iterated update did not converge.</param>
public sealed record UpdateResult(
    RealVector Innovation, RealVector NormalizedInnovation, double LogLikelihood, bool IsAccepted = true, bool IsConverged = true)
{
    /// <summary>
    /// With a robust loss, the weight of each group of numbers, or null. A small weight belongs to a wrong measurement.
    /// </summary>
    public IReadOnlyList<double>? Weights { get; init; }

    /// <summary>The number of independent numbers in the innovation.</summary>
    public int DegreesOfFreedom => NormalizedInnovation.Count;

    /// <summary>For a correct filter, a sample of the χ² distribution with <see cref="DegreesOfFreedom"/>.</summary>
    public double NormalizedInnovationSquared => NormalizedInnovation.DotProduct(NormalizedInnovation);

    internal bool IsOutlier(double? gate)
        => gate is { } p && DegreesOfFreedom > 0 && NormalizedInnovationSquared > Consistency.GetChiSquaredQuantile(p, DegreesOfFreedom);

    internal static void CheckChoice(double? gate, RobustLoss? loss)
    {
        if (gate is not null && loss is not null) throw new ArgumentException("Choose a gate or a robust loss, not both.");
    }

    /// <summary>The conditioning for a normal or a robust measurement, the noise that it used, and the result.</summary>
    internal static (Conditioning Conditioning, Covariance Noise, UpdateResult Result, RobustSolution? Solution) Create(
        Func<Covariance, Conditioning> create, RealVector innovation, RealVector size, Covariance noise, RobustLoss? loss, IReadOnlyList<int>? groups,
        bool isFinite, RealVector? residual = null)
    {
        if (loss is null || innovation.Count == 0)
        {
            var c = create(noise);
            var y = c.Whiten(innovation, size);

            return (c, noise, new UpdateResult(innovation, y, c.GetLogLikelihood(y)), null);
        }

        var s = RobustSolution.Find(create, innovation, noise, loss, groups, isFinite, residual);
        var whitened = s.Conditioning.Whiten(innovation, size);

        return (s.Conditioning, s.Noise, new UpdateResult(innovation, whitened, s.Conditioning.GetLogLikelihood(whitened) + s.Correction,
            IsConverged: s.IsConverged) { Weights = s.Weights }, s);
    }
}

/// <summary>The Kalman filter for x′ = F·x + c + w and z = H·x + v, with square roots.</summary>
/// <remarks>
/// The covariances can be singular. A start with unknown directions needs no large numbers, see
/// <see cref="Covariance.UnknownIn"/>. A noise can be a <see cref="NoiseEstimate"/>, which the filter then improves with each measurement.
/// </remarks>
public sealed class LinearKalmanFilter : ILikelihoodFilter
{
    private readonly List<LinearStep>? _history;

    /// <summary>A filter with a first estimate.</summary>
    /// <param name="mean">The estimate.</param>
    /// <param name="covariance">Its covariance.</param>
    /// <param name="keepsHistory">False if the smoother is not needed.</param>
    public LinearKalmanFilter(RealVector mean, Covariance covariance, bool keepsHistory = true)
    {
        if (covariance.Dimension != mean.Count) throw new ArgumentException("The covariance needs the dimension of the state.");

        (Mean, Covariance) = (mean.Clone(), covariance);
        _history = keepsHistory ? [] : null;
    }

    /// <summary>The estimate of the state.</summary>
    public RealVector Mean { get; private set; }

    /// <summary>The covariance of the estimate.</summary>
    public Covariance Covariance { get; private set; }

    /// <summary>The sum of the logarithms of the densities of all measurements.</summary>
    public double LogLikelihood { get; private set; }

    /// <inheritdoc />
    public NoiseLearner? NoiseLearner { get; internal set; }

    /// <summary>The number of coordinates of the state.</summary>
    public int Dimension => Mean.Count;

    /// <summary>One step in time, x′ = F·x + c + w.</summary>
    /// <param name="matrix">The matrix F.</param>
    /// <param name="noise">The covariance of w, or null for zero.</param>
    /// <param name="offset">The vector c, or null for zero.</param>
    /// <param name="noiseMatrix">A matrix G, if the noise is G·w.</param>
    public void Predict(RealMatrix matrix, Covariance? noise = null, RealVector? offset = null, RealMatrix? noiseMatrix = null)
    {
        if (matrix.ColumnCount != Dimension) throw new ArgumentException("The matrix needs one column for each coordinate of the state.");

        var q = noise?.For(noiseMatrix?.ColumnCount ?? matrix.RowCount) ?? Covariance.Zero(noiseMatrix?.ColumnCount ?? matrix.RowCount);
        if (noiseMatrix is not null) q = q.Map(noiseMatrix);
        if (q.Dimension != matrix.RowCount) throw new ArgumentException("The noise needs the dimension of the next state.");

        var step = new LinearStep(Mean, Covariance, matrix, offset ?? new DenseVector(matrix.RowCount), q.Fixed);
        _history?.Add(step);
        NoiseLearner = NoiseLearner.For(NoiseLearner, q, Dimension);
        NoiseLearner?.Predict(matrix, q);
        Mean = matrix * Mean + step.Offset;
        Covariance = Covariance.Map(matrix).Plus(q.Fixed);
    }

    /// <summary>The measurement z = H·x + c + v. The values that are NaN are missing.</summary>
    /// <param name="measured">The values z.</param>
    /// <param name="matrix">The matrix H.</param>
    /// <param name="noise">The covariance of v.</param>
    /// <param name="offset">The vector c, or null for zero.</param>
    /// <param name="gate">
    /// A probability such as 0.999, or null. A measurement is rejected if a correct one would be nearer to its prediction with
    /// this probability.
    /// </param>
    /// <param name="loss">
    /// The loss that lowers the influence of wrong values, or null for normal errors. It cannot be used together with a gate.
    /// </param>
    /// <param name="groupSize">
    /// With a loss, every group of this many numbers in a row gets its own weight. All numbers get a common one if it is null. Use 1 for
    /// independent sensors. The filter cannot recognise a wrong value before the state is known, and it does not change old weights.
    /// <see cref="KalmanFilter{TValue,TTangent}.Smooth"/> does.
    /// </param>
    public UpdateResult Update(RealVector measured, RealMatrix matrix, Covariance noise, RealVector? offset = null, double? gate = null,
        RobustLoss? loss = null, int? groupSize = null) => Update(measured, matrix, noise, offset, gate, loss, groupSize, null);

    /// <summary>The update. With a robust loss, the residual can be known from later measurements.</summary>
    internal UpdateResult Update(RealVector measured, RealMatrix matrix, Covariance noise, RealVector? offset, double? gate, RobustLoss? loss,
        int? groupSize, RealVector? residual)
    {
        UpdateResult.CheckChoice(gate, loss);
        noise = noise.For(measured.Count);
        if (matrix.RowCount != measured.Count || matrix.ColumnCount != Dimension || noise.Dimension != measured.Count)
            throw new ArgumentException("The sizes of the measurement, its matrix and its noise do not agree.");

        var (z, h, r) = (offset is null ? measured : measured - offset, matrix, noise);
        var groups = loss is null ? null : GroupWhitening.GetLabels(z.Count, groupSize);
        var present = Enumerable.Range(0, z.Count).Where(i => !double.IsNaN(z[i])).ToArray();
        if (present.Length < z.Count)
        {
            var all = z;
            z = DenseVector.Create(present.Length, i => all[present[i]]);
            h = DenseMatrix.Create(present.Length, Dimension, (i, j) => matrix[present[i], j]);
            r = noise.Rows(present);
            groups = groups is null ? null : present.Select(i => groups[i]).ToArray();
            if (residual is { } full) residual = DenseVector.Create(present.Length, i => full[present[i]]);
        }

        var e = z - h * Mean;
        var (c, used, result, solution) = UpdateResult.Create(
            q => new Conditioning(Covariance, h, q), e, z.PointwiseAbs() + h.PointwiseAbs() * Mean.PointwiseAbs(), r, loss, groups, Covariance.IsFinite,
            residual);
        if (result.IsOutlier(gate)) return result with { IsAccepted = false };

        NoiseLearner = NoiseLearner.For(NoiseLearner, used, Dimension);
        NoiseLearner?.Update(c, h, used, e, solution);
        Mean += c.Shift(e, result.NormalizedInnovation);
        Covariance = c.Posterior;
        LogLikelihood += result.LogLikelihood;

        return result;
    }

    internal void Restore(RealVector mean, Covariance covariance, double logLikelihood)
        => (Mean, Covariance, LogLikelihood) = (mean, covariance, logLikelihood);

    /// <summary>The update with a measurement as a projection. It does not change the filter.</summary>
    public UpdateGeometry AsBlade(RealVector measured, RealMatrix matrix, Covariance noise) => new(Mean, Covariance, measured, matrix, noise);

    /// <summary>The estimates at the start and after each step in time, given all measurements up to now.</summary>
    /// <remarks>
    /// Robust measurements keep the weights that they had in the filter. <see cref="KalmanFilter{TValue,TTangent}.Smooth"/> finds new ones.
    /// </remarks>
    public IReadOnlyList<LinearEstimate> Smooth()
    {
        if (_history is null) throw new InvalidOperationException("The filter was made without a history.");

        var result = new List<LinearEstimate> { new(Mean, Covariance) };
        foreach (var step in Enumerable.Reverse(_history))
        {
            // The next state acts as an exact measurement of this state with the noise of the step.
            var next = result[^1];
            var c = new Conditioning(step.Covariance, step.Matrix, step.Noise);
            var gain = c.GetGain();
            result.Add(new LinearEstimate(step.Mean + gain * (next.Mean - (step.Matrix * step.Mean + step.Offset)),
                next.Covariance.Map(gain).Plus(c.Posterior)));
        }

        result.Reverse();

        return result;
    }

    private sealed record LinearStep(RealVector Mean, Covariance Covariance, RealMatrix Matrix, RealVector Offset, Covariance Noise);
}

/// <summary>An estimated vector.</summary>
/// <param name="Mean">The estimate.</param>
/// <param name="Covariance">Its covariance.</param>
public sealed record LinearEstimate(RealVector Mean, Covariance Covariance);

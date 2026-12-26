using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.SymmetryOperators.Symmetry;
using Complex = System.Numerics.Complex;
using static NuGA.NET.QuadraticSpaces.Filtering.FilterMatrices;

namespace NuGA.NET.SymmetryOperators.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// One circle of a polyphase signal: z·e^{2πi·k·p/n} in the phase p, with a phasor z that turns at the harmonic times the frequency.
/// </summary>
/// <param name="Sequence">
/// The index k of the sequence. With the phase order abc of three phases, k = 0 is the zero sequence, k = 1 the negative and k = 2 the
/// positive one, as in <see cref="Transforms.SequenceTransform"/>.
/// </param>
/// <param name="Harmonic">The frequency as a multiple of the frequency of the tone.</param>
/// <param name="Tone">The index of the frequency, if the signal has several independent ones.</param>
public readonly record struct PolyphaseComponent(int Sequence, double Harmonic = 1, int Tone = 0);

/// <summary>The settings of a <see cref="PolyphaseTracker"/>.</summary>
/// <param name="SamplingRate">The number of samples in one second.</param>
/// <param name="Frequencies">
/// The frequency of each tone. Tones that are closer than the resolution of a Fourier transform can be separated, if the number of
/// components is right.
/// </param>
/// <param name="Noise">
/// The covariance of one sample of all phases. Its dimension is the number of phases. It can be a <see cref="NoiseEstimate"/>. If the
/// frequencies are unknown, only <see cref="NoiseFit"/> can change it.
/// </param>
/// <param name="AmplitudeNoise">
/// How fast the phasors change: the variance that Re z and Im z get in one second. A small value gives a smooth result, and a large one
/// follows sudden changes. If it is not known, use <see cref="AmplitudeNoiseEstimate"/>.
/// </param>
public sealed record PolyphaseModel(double SamplingRate, IReadOnlyList<double> Frequencies, Covariance Noise, double AmplitudeNoise)
{
    /// <summary>The components, or null for all sequences at the frequency of each tone.</summary>
    public IReadOnlyList<PolyphaseComponent>? Components { get; init; }

    /// <summary>
    /// An estimate that takes the place of <see cref="AmplitudeNoise"/>, for one number or for Re z and Im z of all components, or null.
    /// </summary>
    public NoiseEstimate? AmplitudeNoiseEstimate { get; init; }

    /// <summary>The loss that gives wrong samples a small weight, or null for normal errors.</summary>
    public RobustLoss? Loss { get; init; }

    /// <summary>1 to give each phase its own weight, or null to give a sample one weight for all phases.</summary>
    public int? GroupSize { get; init; }

    /// <summary>The value of <see cref="AmplitudeNoise"/> for each component, or null to use the same one.</summary>
    public IReadOnlyList<double>? ComponentNoises { get; init; }

    /// <summary>The standard deviation of the first frequencies, or null if they are known.</summary>
    public double? FrequencyDeviation { get; init; }

    /// <summary>The variance that unknown frequencies get in one second.</summary>
    public double FrequencyNoise { get; init; }

    /// <summary>The first phasors, or null if they are unknown.</summary>
    public IReadOnlyList<Complex>? StartPhasors { get; init; }

    /// <summary>
    /// The smallest number of states for which the tracker uses one filter for each mode of the shift of the phases. With fewer states,
    /// one filter for all of them is faster. The results are the same.
    /// </summary>
    public int ModeDimension { get; init; } = 12;

    /// <summary>The covariance of the first phasors, in the order Re z, Im z of each component.</summary>
    public Covariance? StartCovariance { get; init; }
}

/// <summary>The components of a signal at one time, with their covariance.</summary>
/// <remarks>
/// The state has the numbers Re z and Im z of each component, after the frequencies if these are unknown. All phasors are peak values of
/// one phase.
/// </remarks>
public sealed class PolyphaseEstimate
{
    private readonly PolyphaseTracker _tracker;

    internal PolyphaseEstimate(PolyphaseTracker tracker, double time, RealVector mean, Covariance covariance)
        => (_tracker, Time, Mean, Covariance) = (tracker, time, mean, covariance);

    /// <summary>The time since the first sample.</summary>
    public double Time { get; }

    /// <summary>The state.</summary>
    public RealVector Mean { get; }

    /// <summary>The covariance of the state.</summary>
    public Covariance Covariance { get; }

    /// <summary>The components of the signal.</summary>
    public IReadOnlyList<PolyphaseComponent> Components => _tracker.Components;

    /// <summary>The complex phasor z of each component. The signal of the phase p is the sum of Re(z·e^{2πi·k·p/n}).</summary>
    public Complex[] Phasors => Components.Select((_, i) => new Complex(Mean[_tracker.Unknown + 2 * i], Mean[_tracker.Unknown + 2 * i + 1])).ToArray();

    /// <summary>
    /// The phasors in frames that turn at the given or first frequency of each component since the first sample. They are constant for a
    /// steady signal of this frequency.
    /// </summary>
    public Complex[] SynchronousPhasors
        => Phasors.Zip(Components, (z, c) => z * Complex.FromPolarCoordinates(1, -2 * Math.PI * c.Harmonic * _tracker.Nominal[c.Tone] * Time)).ToArray();

    /// <summary>The amplitude of each component.</summary>
    public double[] Amplitudes => Phasors.Select(z => z.Magnitude).ToArray();

    /// <summary>
    /// The standard deviation of each amplitude, to first order. It is not useful for an amplitude that is not larger.
    /// </summary>
    public double[] AmplitudeDeviations => Phasors.Select((z, i) =>
    {
        var p = GetPhasorCovariance(i);
        if (!p.IsFinite) return double.PositiveInfinity;
        if (p.Root.ColumnCount == 0) return 0;

        return z == Complex.Zero ? p.Root.L2Norm() : p.Root.TransposeThisAndMultiply(DenseVector.OfArray([z.Real, z.Imaginary])).L2Norm() / z.Magnitude;
    }).ToArray();

    /// <summary>The covariance of (Re z, Im z) for one component.</summary>
    public Covariance GetPhasorCovariance(int index) => Covariance.Block(_tracker.Unknown + 2 * index, 2);

    /// <summary>The frequency of each tone.</summary>
    public double[] Frequencies => _tracker.Unknown == 0 ? _tracker.Nominal.ToArray() : Mean.Take(_tracker.Unknown).ToArray();

    /// <summary>The standard deviation of each frequency, zero for known ones.</summary>
    public double[] FrequencyDeviations => _tracker.Unknown == 0 ? new double[_tracker.Nominal.Length] : Covariance.Deviations[.._tracker.Unknown];

    /// <summary>The values of all phases without the noise.</summary>
    public RealVector Signal => _tracker.Matrix * Mean;

    /// <summary>The phasor of each phase at one frequency, and the covariance of (Re, Im) of these n numbers.</summary>
    /// <remarks>The phasors describe the ellipse of this frequency in the space of the phases.</remarks>
    public (Complex[] Phasors, Covariance Covariance) GetPhasePhasors(double harmonic = 1, int tone = 0)
    {
        var (m, n) = (_tracker.GetPhaseMatrix(harmonic, tone), _tracker.PhaseCount);
        var v = m * Mean;

        return (Enumerable.Range(0, n).Select(p => new Complex(v[p], v[n + p])).ToArray(), Covariance.Map(m));
    }
}

/// <summary>Follows the phasors of chosen sequences and harmonics of a polyphase signal, sample by sample.</summary>
/// <remarks>
/// The phasors turn at known frequencies, and their amplitude and phase change slowly by random steps. If the frequencies are known, this
/// is a linear filter, and its result is the best estimate. Otherwise the frequencies belong to the state. The tracker then solves the
/// problem again from the start after 4, 8, 16, … samples, until the errors are so small that the model is almost linear.
/// </remarks>
public sealed class PolyphaseTracker : ILikelihoodFilter
{
    private const int SymmetryCheckSteps = 50;
    private const int LastRestart = 1 << 14;

    // With a robust loss, the weights need more iterations, and wrong samples among the first ones can only be found with more data.
    private const int RobustIterations = 20;
    private const int RobustSamples = 64;
    private readonly double _step;
    private readonly double[] _speeds;
    private readonly Covariance _stepNoise;
    private readonly bool _hasEstimates;
    private readonly Covariance _noise;
    private readonly RealVector _startMean;
    private readonly Covariance _startCovariance;
    private readonly bool _keepsHistory;
    private List<RealVector>? _samples;
    private List<RealVector>? _path;
    private int _nextRestart;
    private readonly (RealMatrix Matrix, RealVector Offset)? _transition;
    private readonly ModeDecomposition? _modes;
    private LinearKalmanFilter? _full;
    private SymmetricKalmanFilter? _small;
    private bool _isComplete = true;
    private int _count;
    private int _stepsWithoutModes;

    /// <summary>A tracker before the first sample.</summary>
    /// <param name="model">The settings.</param>
    /// <param name="keepsHistory">False if the smoother is not needed.</param>
    public PolyphaseTracker(PolyphaseModel model, bool keepsHistory = true)
    {
        Model = model;
        Nominal = model.Frequencies.ToArray();
        PhaseCount = model.Noise.Dimension;
        var (n, tones) = (PhaseCount, Nominal.Length);
        Components = model.Components?.ToArray()
            ?? Enumerable.Range(0, tones).SelectMany(t => Enumerable.Range(0, n).Select(k => new PolyphaseComponent(k, 1, t))).ToArray();
        var count = Components.Count;
        if (Components.Any(c => c.Tone < 0 || c.Tone >= tones)) throw new ArgumentException("A component has a tone without a frequency.");
        if (Components.Select(c => c with { Sequence = LinearAlgebraKernels.Mod(c.Sequence, n) }).Distinct().Count() < count)
            throw new ArgumentException("A component occurs twice.");

        Unknown = model.FrequencyDeviation is null ? 0 : tones;
        _step = 1 / model.SamplingRate;
        _speeds = Components.Select(c => 2 * Math.PI * c.Harmonic * _step).ToArray();
        var noises = model.ComponentNoises ?? Enumerable.Repeat(model.AmplitudeNoise, count).ToArray();
        if (noises.Count != count) throw new ArgumentException("Each component needs one noise.");

        double GetDeviation(double q) => q >= 0 ? Math.Sqrt(q * _step) : -1;
        var slow = Covariance.FromDeviations(Enumerable.Repeat(GetDeviation(model.FrequencyNoise), Unknown));
        _stepNoise = model.AmplitudeNoiseEstimate is { } estimate
            ? Covariance.Join(slow, estimate.ToCovariance().For(2 * count).Map(Math.Sqrt(_step) * Identity(2 * count)))
            : Covariance.Join(slow, Covariance.FromDeviations(noises.SelectMany(q => new[] { GetDeviation(q), GetDeviation(q) })));
        if (_stepNoise.Dimension != Unknown + 2 * count) throw new ArgumentException("The estimate needs one number or two for each component.");

        var sources = _stepNoise.Sources.Concat(model.Noise.Sources).ToArray();
        _hasEstimates = sources.Length > 0;
        if (Unknown > 0 && sources.Any(s => !s.Estimate.IsFixed))
            throw new ArgumentException("With unknown frequencies, the noise can only be estimated by NoiseFit.");

        (_noise, Matrix) = (model.Noise, GetPhaseMatrix(null, 0).SubMatrix(0, n, 0, Unknown + 2 * count));

        var start = model.StartPhasors ?? new Complex[count];
        if (start.Count != count) throw new ArgumentException("Each component needs one first phasor.");

        var amplitudes = model.StartPhasors is null ? Covariance.UnknownIn(2 * count) : model.StartCovariance ?? Covariance.Zero(2 * count);
        if (amplitudes.Dimension != 2 * count) throw new ArgumentException("The first covariance needs two coordinates for each component.");

        _startMean = DenseVector.OfEnumerable((Unknown > 0 ? Nominal : []).Concat(start.SelectMany(z => new[] { z.Real, z.Imaginary })));
        _startCovariance = Unknown == 0 ? amplitudes : Covariance.Join(Covariance.FromDeviations(Enumerable.Repeat(model.FrequencyDeviation!.Value, tones)), amplitudes);
        _keepsHistory = keepsHistory;
        // With unknown frequencies, the samples are needed until the linear model at the estimate is good enough.
        _samples = keepsHistory || Unknown > 0 ? [] : null;
        if (Unknown > 0) (_path, _nextRestart) = ([], 4);
        if (Unknown == 0) _transition = Linearize(_startMean);
        if (Unknown == 0 && _startMean.Count >= model.ModeDimension && !_hasEstimates && model.Loss is null)
        {
            // One filter for each mode of the shift of the phases, if the noise has this symmetry.
            var turns = BlockDiagonal(Components.Select(c => GetTurn(2 * Math.PI * c.Sequence / n)));
            _modes = new ModeDecomposition(new FiniteMatrixGroup("shift of the phases", [turns]));
            try
            {
                _small = new SymmetricKalmanFilter(_modes, _startMean, _startCovariance, keepsHistory);
                _small.Prepare(_transition!.Value.Matrix, _stepNoise, Matrix, _noise);
            }
            catch (ArgumentException)
            {
                (_small, _modes) = (null, null);
            }
        }

        if (_small is null) _full = new LinearKalmanFilter(_startMean, _startCovariance, keepsHistory && Unknown == 0);
    }

    /// <summary>The settings.</summary>
    public PolyphaseModel Model { get; }

    /// <summary>The components of the signal.</summary>
    public IReadOnlyList<PolyphaseComponent> Components { get; }

    /// <summary>The number of phases.</summary>
    public int PhaseCount { get; }

    /// <summary>The sum of the logarithms of the densities of all samples.</summary>
    public double LogLikelihood => _small?.LogLikelihood ?? _full!.LogLikelihood;

    /// <inheritdoc />
    public NoiseLearner? NoiseLearner => _full?.NoiseLearner;

    /// <summary>The components at the time of the last sample. The first sample has the time 0.</summary>
    public PolyphaseEstimate Estimate => GetEstimate(Math.Max(_count - 1, 0), Mean, _small?.Covariance ?? _full!.Covariance);

    /// <summary>The number of frequencies at the start of the state, zero if they are known.</summary>
    public int UnknownFrequencyCount => Unknown;

    /// <summary>The matrix from the state to the values of the phases.</summary>
    public RealMatrix Matrix { get; }

    /// <summary>The covariance of the change of the state from one sample to the next.</summary>
    public Covariance StepNoise => _stepNoise.Current;

    /// <summary>True if the last sample was used by one filter for each mode of the shift of the phases.</summary>
    public bool UsesModes => _small is not null;

    internal double[] Nominal { get; }

    internal int Unknown { get; }

    private RealVector Mean => _small?.Mean ?? _full!.Mean;

    private PolyphaseEstimate GetEstimate(int step, RealVector mean, Covariance covariance) => new(this, step * _step, mean, covariance);

    /// <summary>
    /// The matrix from the state to the real and the imaginary parts of the phases, for one frequency or for all.
    /// </summary>
    internal RealMatrix GetPhaseMatrix(double? harmonic, int tone)
    {
        var result = new DenseMatrix(2 * PhaseCount, Unknown + 2 * Components.Count);
        for (var i = 0; i < Components.Count; i++)
        {
            var c = Components[i];
            if (harmonic is not null && (c.Harmonic != harmonic || c.Tone != tone)) continue;
            for (var p = 0; p < PhaseCount; p++)
            {
                var (sin, cos) = Math.SinCos(2 * Math.PI * c.Sequence * p / PhaseCount);
                var j = Unknown + 2 * i;
                (result[p, j], result[p, j + 1], result[PhaseCount + p, j], result[PhaseCount + p, j + 1]) = (cos, -sin, sin, cos);
            }
        }

        return result;
    }

    private static RealMatrix GetTurn(double angle)
    {
        var (sin, cos) = Math.SinCos(angle);

        return DenseMatrix.OfArray(new[,] { { cos, -sin }, { sin, cos } });
    }

    /// <summary>The matrix F and the vector c of x′ = F·x + c at a state.</summary>
    private (RealMatrix Matrix, RealVector Offset) Linearize(RealVector x)
    {
        var (f, c) = (DenseMatrix.CreateIdentity(x.Count), new DenseVector(x.Count));
        for (var i = 0; i < _speeds.Length; i++)
        {
            var (tone, j) = (Components[i].Tone, Unknown + 2 * i);
            var frequency = Unknown > 0 ? x[tone] : Nominal[tone];
            var turn = GetTurn(_speeds[i] * frequency);
            f.SetSubMatrix(j, j, turn);
            if (Unknown == 0) continue;

            var z = turn * x.SubVector(j, 2);
            (f[j, tone], f[j + 1, tone]) = (-_speeds[i] * z[1], _speeds[i] * z[0]);
            (c[j], c[j + 1]) = (-f[j, tone] * frequency, -f[j + 1, tone] * frequency);
        }

        return (f, c);
    }

    /// <summary>Uses the next sample of all phases. The values that are NaN are missing.</summary>
    /// <param name="sample">The values.</param>
    /// <param name="gate">The probability of the outlier test, such as 0.999, or null. A rejected sample counts as missing.</param>
    public UpdateResult Update(RealVector sample, double? gate = null)
    {
        if (sample.Count != PhaseCount) throw new ArgumentException("The sample needs one value for each phase.");

        var isMissing = sample.Any(double.IsNaN);
        if (_small is { } small && isMissing)
        {
            _full = new LinearKalmanFilter(small.Mean, small.Covariance, false);
            _full.Restore(small.Mean, small.Covariance, small.LogLikelihood);
            (_small, _isComplete) = (null, false);
        }
        else if (_small is null && _modes is not null && !isMissing && ++_stepsWithoutModes % SymmetryCheckSteps == 0) TryUseModes();

        if (_count > 0)
        {
            var (f, c) = _transition ?? Linearize(Mean);
            _small?.Predict(f, _stepNoise);
            _full?.Predict(f, _stepNoise, c);
        }

        _count++;
        var result = _small?.Update(sample, Matrix, _noise, gate: gate) ?? Update(_full!, sample, gate);
        _samples?.Add(result.IsAccepted ? sample.Clone() : DenseVector.Create(PhaseCount, double.NaN));
        _path?.Add(Mean);
        if (_count == _nextRestart) Restart();

        return result;
    }

    private UpdateResult Update(LinearKalmanFilter filter, RealVector sample, double? gate = null, RealVector? state = null, RobustLoss? loss = null)
        => filter.Update(sample, Matrix, _noise, null, gate, Model.Loss is null ? null : loss ?? Model.Loss, Model.GroupSize,
            state is null || Model.Loss is null ? null : sample - Matrix * state);

    /// <summary>Replaces the estimate by the most probable one.</summary>
    /// <remarks>
    /// The first estimates are bad, because the phasors and the frequencies are both uncertain. The linear model at them can lead the
    /// filter to a wrong frequency. The phasors for the present frequencies are a good start for a new solution with all samples.
    /// </remarks>
    private void Restart()
    {
        var start = Run(Enumerable.Repeat(Mean, _count).ToArray(), true).Path.Select(e => e.Mean).ToArray();
        // Huber's loss has one best path in the linear model. The result is a safe start for a loss that can have several.
        if (Model.Loss is not (null or HuberLoss)) start = Refine(start, RobustIterations, new HuberLoss()).Path.Select(e => e.Mean).ToArray();
        var (path, filter) = Refine(start, Model.Loss is null ? 6 : RobustIterations);
        _full = new LinearKalmanFilter(filter.Mean, filter.Covariance, false);
        _full.Restore(filter.Mean, filter.Covariance, filter.LogLikelihood);
        _full.NoiseLearner = filter.NoiseLearner;
        _path = path.Select(e => e.Mean).ToList();
        var isSure = _count >= LastRestart;
        if (!isSure && filter.Covariance.IsFinite && (Model.Loss is null || _count >= RobustSamples))
        {
            var (amplitudes, deviations) = (Estimate.Amplitudes, Estimate.AmplitudeDeviations);
            isSure = Enumerable.Range(0, Unknown).All(t =>
            {
                var own = Enumerable.Range(0, Components.Count).Where(i => Components[i].Tone == t).ToArray();

                return own.Select(i => deviations[i]).DefaultIfEmpty(0).Max() < 0.1 * Math.Sqrt(own.Sum(i => amplitudes[i] * amplitudes[i]));
            });
        }

        _nextRestart = isSure ? 0 : 2 * _count;
        if (isSure && !_keepsHistory) (_samples, _path) = (null, null);
    }

    /// <summary>The influence of a missing value decays, and the covariance gets its symmetry back.</summary>
    private void TryUseModes()
    {
        try
        {
            var filter = new SymmetricKalmanFilter(_modes!, _full!.Mean, _full.Covariance, false);
            filter.AddLogLikelihood(_full.LogLikelihood);
            (_small, _full) = (filter, null);
        }
        catch (ArgumentException)
        {
            // Not yet.
        }
    }

    /// <summary>Uses many samples, one in each row, and returns the estimate after each of them.</summary>
    public IReadOnlyList<PolyphaseEstimate> Track(RealMatrix samples, double? gate = null)
        => samples.EnumerateRows().Select(z =>
        {
            Update(z, gate);

            return Estimate;
        }).ToArray();

    /// <summary>The estimates at the times of all samples, given all samples up to now.</summary>
    /// <remarks>
    /// With unknown frequencies or a robust loss, the model is linearized again at the new path until the path is the most probable one.
    /// </remarks>
    /// <param name="maxIterations">The largest number of new paths.</param>
    public IReadOnlyList<PolyphaseEstimate> Smooth(int maxIterations = 10)
    {
        if (!_keepsHistory) throw new InvalidOperationException("The tracker was made without a history.");
        if (_count == 0) return [];

        var path = Unknown > 0 ? Refine(_path!, maxIterations + 1).Path : _isComplete ? _small?.Smooth() ?? _full!.Smooth() : Run(null).Path;
        if (Unknown == 0 && Model.Loss is not null) path = Refine(path.Select(e => e.Mean).ToArray(), maxIterations + 1).Path;

        return path.Select((e, k) => GetEstimate(k, e.Mean, e.Covariance)).ToArray();
    }

    /// <summary>Linearizes the model at the smoothed path again and again until the path does not change.</summary>
    private (IReadOnlyList<LinearEstimate> Path, LinearKalmanFilter Filter) Refine(
        IReadOnlyList<RealVector> path, int maxIterations, RobustLoss? loss = null)
    {
        for (var i = 1;; i++)
        {
            var result = Run(path, loss: loss);
            var change = path.Zip(result.Path, (x, e) =>
            {
                var deviations = e.Covariance.Deviations;

                return (x - e.Mean).Select((d, j) => Math.Pow(d / Math.Max(deviations[j], 1e-300), 2)).Sum();
            }).Max();
            if (i >= maxIterations || change < 1e-12) return result;

            path = result.Path.Select(e => e.Mean).ToArray();
        }
    }

    /// <summary>The smoothed estimates of one filter for all states, linearized at a path if there is one, and this filter.</summary>
    /// <remarks>With a robust loss, the weights are the ones at the path, except in the first run, which knows only the frequency.</remarks>
    private (IReadOnlyList<LinearEstimate> Path, LinearKalmanFilter Filter) Run(
        IReadOnlyList<RealVector>? path, bool isFrequencyKnown = false, RobustLoss? loss = null)
    {
        var (mean, covariance, noise) = (_startMean, _startCovariance, _stepNoise.Current);
        if (isFrequencyKnown)
        {
            mean = DenseVector.Create(mean.Count, i => i < Unknown ? path![0][i] : _startMean[i]);
            RealMatrix Keep(RealMatrix a) => DenseMatrix.Create(a.RowCount, a.ColumnCount, (i, j) => i < Unknown ? 0 : a[i, j]);
            (covariance, noise) = (new Covariance(Keep(covariance.Root), covariance.Unknown), new Covariance(Keep(noise.Root)));
        }

        var filter = new LinearKalmanFilter(mean, covariance);
        for (var k = 0; k < _count; k++)
        {
            if (k > 0)
            {
                var (f, c) = _transition ?? Linearize(path![k - 1]);
                filter.Predict(f, noise, c);
            }

            Update(filter, _samples![k], null, isFrequencyKnown ? null : path?[k], loss);
        }

        return (filter.Smooth(), filter);
    }
}

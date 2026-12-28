using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Subspaces;
using static NuGA.NET.QuadraticSpaces.Filtering.FilterMatrices;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using EuclideanVectorTangent = VectorTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;
using PoseTangent = SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>;
using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The Kalman filter for a body with sensors for its angular velocity and its acceleration.</summary>
/// <remarks>
/// The state is an extended pose (velocity, position, landmarks) and the six biases of the sensor. A zero covariance of the biases
/// means that they are known. The error on the body side follows a linear law exactly if the biases are known. With unknown biases
/// the law holds to first order.
/// </remarks>
public sealed class InertialFilter : KalmanFilter<(CanonicalSimilitude First, RealVector Second), (PoseTangent First, EuclideanVectorTangent Second)>
{
    private static readonly VectorStates Biases6 = new(6);
    private readonly RealVector _gravity;
    private ExtendedPoseStates _poses;
    private (RealVector AngularVelocity, RealVector Acceleration, double Time)? _lastStep;

    /// <summary>A filter with a first estimate.</summary>
    /// <param name="pose">The extended pose, with its error on the body side.</param>
    /// <param name="biases">
    /// The biases of the angular velocity (three numbers) and of the acceleration with their covariance, or null for zero.
    /// </param>
    /// <param name="gravity">The acceleration of gravity in the world, or null for (0, 0, −9.80665).</param>
    /// <param name="mode">The update mode for all measurements that do not name one.</param>
    /// <param name="gate">The probability of the outlier test, such as 0.999, or null for no test.</param>
    /// <param name="keepsHistory">False if the smoother is not needed.</param>
    /// <param name="loss">The loss that lowers the influence of wrong measurements, or null for normal errors.</param>
    /// <param name="hasConingCorrection">The value of <see cref="HasConingCorrection"/>.</param>
    public InertialFilter(Gaussian<CanonicalSimilitude, PoseTangent> pose, Gaussian<RealVector, EuclideanVectorTangent>? biases = null,
        RealVector? gravity = null, UpdateMode mode = UpdateMode.Iterated, double? gate = null, bool keepsHistory = true,
        RobustLoss? loss = null, bool hasConingCorrection = false)
        : base(Join(pose, biases ?? Gaussian.OfVector(new DenseVector(6))), mode, gate, keepsHistory, loss)
    {
        _poses = (ExtendedPoseStates)pose.States;
        _gravity = gravity ?? DenseVector.OfArray([0, 0, -9.80665]);
        HasConingCorrection = hasConingCorrection;
    }

    /// <summary>
    /// True if a step takes into account that the angular velocity and the acceleration change during the step.
    /// </summary>
    /// <remarks>Their slopes come from the difference to the step before, so this needs steps that follow each other without a gap.</remarks>
    public bool HasConingCorrection { get; }

    private static Gaussian<(CanonicalSimilitude First, RealVector Second), (PoseTangent First, EuclideanVectorTangent Second)> Join(
        Gaussian<CanonicalSimilitude, PoseTangent> pose, Gaussian<RealVector, EuclideanVectorTangent> biases)
    {
        if (pose.States is not ExtendedPoseStates { Count: >= 2, Side: ErrorSide.Body } states || biases.Dimension != 6)
            throw new ArgumentException("The state must be an extended pose with its error on the body side, and six biases.");

        return new(CreateStates(states), (pose.Mean, biases.Mean), Covariance.Join(pose.Covariance, biases.Covariance));
    }

    private static ProductStates<CanonicalSimilitude, PoseTangent, RealVector, EuclideanVectorTangent> CreateStates(ExtendedPoseStates poses)
        => new(poses, Biases6);

    // ------------------------------------------------------------------------------------------------ parts of the state

    /// <summary>The space of the extended pose. It changes with the number of landmarks.</summary>
    public ExtendedPoseStates Poses => _poses;

    /// <summary>Makes the measurements for <see cref="Update"/> with the landmarks that the state has now.</summary>
    public ExtendedPoseMeasurements Measurements => _poses.Measurements;

    private (RealMatrix Rotation, RealMatrix Vectors) Parts => _poses.Decode(Mean.First);

    /// <summary>The rotation from the body to the world.</summary>
    public RealMatrix Rotation => Parts.Rotation;

    /// <summary>The velocity in the world.</summary>
    public RealVector Velocity => Parts.Vectors.Column(0);

    /// <summary>The position in the world.</summary>
    public RealVector Position => Parts.Vectors.Column(1);

    /// <summary>The positions of the landmarks in the world.</summary>
    public IReadOnlyList<RealVector> Landmarks => Parts.Vectors.EnumerateColumns().Skip(2).ToArray();

    /// <summary>The biases of the angular velocity (three numbers) and of the acceleration.</summary>
    public RealVector Biases => Mean.Second;

    /// <summary>The extended pose alone.</summary>
    public Gaussian<CanonicalSimilitude, PoseTangent> Pose => new(_poses, Mean.First, Covariance.Block(0, _poses.Dimension));

    /// <summary>
    /// One vector of the state with its covariance in the world: 0 the velocity, 1 the position, then the landmarks.
    /// </summary>
    public LinearEstimate GetVector(int index)
        => new(Parts.Vectors.Column(index), Covariance.Block(_poses.GetOffset(index), 3).Map(Rotation));

    // ----------------------------------------------------------------------------------------------- steps and updates

    /// <summary>A step with the measured angular velocity and acceleration of the body.</summary>
    /// <param name="angularVelocity">The measured angular velocity, the mean over the step.</param>
    /// <param name="acceleration">The measured acceleration, the mean over the step.</param>
    /// <param name="time">The time of the step.</param>
    /// <param name="noise">The covariance of the six measured numbers, or null for zero.</param>
    /// <param name="biasNoise">The covariance of the change of the biases in the step, or null for zero.</param>
    public void PredictInertial(RealVector angularVelocity, RealVector acceleration, double time, Covariance? noise = null, Covariance? biasNoise = null)
    {
        var (q, change, s, n) = (noise?.For(6) ?? Covariance.Zero(6), biasNoise?.For(6) ?? Covariance.Zero(6), _poses, _poses.Dimension);
        (RealVector, RealVector)? slopes = null;
        if (HasConingCorrection)
        {
            if (_lastStep is var (w0, a0, time0))
                slopes = (2.0 / (time + time0) * (angularVelocity - w0), 2.0 / (time + time0) * (acceleration - a0));
            _lastStep = (angularVelocity.Clone(), acceleration.Clone(), time);
        }

        Predict(x =>
        {
            var (y, f, g) = s.GetInertialStep(x.First, angularVelocity - x.Second.SubVector(0, 3), acceleration - x.Second.SubVector(3, 3), time, _gravity, slopes);
            var full = DenseMatrix.CreateIdentity(n + 6);
            full.SetSubMatrix(0, 0, f);
            full.SetSubMatrix(0, n, -g);

            return new Prediction<(CanonicalSimilitude, RealVector)>((y, x.Second), full, Covariance.Join(q.Map(g), change));
        });
    }

    /// <summary>Uses a measurement of the extended pose.</summary>
    public UpdateResult Update(StateMeasurement<CanonicalSimilitude, PoseTangent> measurement, UpdateMode? mode = null, double? gate = null,
        RobustLoss? loss = null) => Update(measurement.OfFirst(Biases6), mode, gate, loss);

    // ------------------------------------------------------------------------------------------------------- landmarks

    /// <summary>Adds a landmark that the body sees at a place for the first time.</summary>
    /// <remarks>The smoother starts again here, because the state gets another dimension.</remarks>
    /// <param name="seen">The place in the body.</param>
    /// <param name="noise">
    /// The covariance of its error. It can have unknown directions, such as the distance of a landmark that only has a direction.
    /// </param>
    /// <returns>The index of the landmark.</returns>
    public int AddLandmark(RealVector seen, Covariance noise)
    {
        var rows = new DenseMatrix(3, States.Dimension);
        rows.SetSubMatrix(0, 0, -ExtendedPoseStates.Hat(seen));
        rows.SetSubMatrix(0, _poses.GetOffset(1), Identity(3));

        return Add(Position + Rotation * seen, rows, noise);
    }

    /// <summary>Adds a landmark with an independent estimate of its position in the world. The smoother starts again here.</summary>
    /// <returns>The index of the landmark.</returns>
    public int AddKnownLandmark(RealVector position, Covariance? covariance = null)
        => Add(position, new DenseMatrix(3, States.Dimension), (covariance ?? Covariance.Zero(3)).Map(Rotation.Transpose()));

    private int Add(RealVector position, RealMatrix rows, Covariance noise)
    {
        var (n, m) = (_poses.Dimension, States.Dimension);
        var f = new DenseMatrix(m + 3, m);
        for (var i = 0; i < m; i++) f[i < n ? i : i + 3, i] = 1;
        f.SetSubMatrix(n, 0, rows);
        var place = new DenseMatrix(m + 3, 3);
        place.SetSubMatrix(n, 0, Identity(3));
        Replace(Parts.Vectors.EnumerateColumns().Append(position), Covariance.Map(f).Plus(noise.For(3).Fixed.Map(place)));

        return _poses.Count - 3;
    }

    /// <summary>Removes a landmark. The later ones get the next lower index. The smoother starts again here.</summary>
    public void RemoveLandmark(int index)
    {
        if (index < 0 || index >= _poses.Count - 2)
            throw new ArgumentOutOfRangeException(nameof(index), "There is no landmark with this index.");

        var start = _poses.GetOffset(index + 2);
        var keep = Enumerable.Range(0, States.Dimension).Where(i => i < start || i >= start + 3).ToArray();
        Replace(Parts.Vectors.EnumerateColumns().Where((_, i) => i != index + 2),
            Covariance.Map(DenseMatrix.Create(keep.Length, States.Dimension, (i, j) => keep[i] == j ? 1 : 0)));
    }

    private void Replace(IEnumerable<RealVector> vectors, Covariance covariance)
    {
        var (list, rotation, biases) = (vectors.ToArray(), Rotation, Biases);
        _poses = new ExtendedPoseStates(list.Length);
        Restart(new(CreateStates(_poses), (_poses.Encode(rotation, list), biases), covariance));
    }
}

using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The frame in which something is measured.</summary>
public enum Frame
{
    /// <summary>The moving body.</summary>
    Body,

    /// <summary>The fixed world.</summary>
    World
}

/// <summary>The Kalman filter for a versor X that takes the coordinates of a body to those of the world.</summary>
public sealed class MotorFilter<TSubspace, TBivector, TSimilitude> : KalmanFilter<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    private readonly MotorStates<TSubspace, TBivector, TSimilitude> _states;

    internal MotorFilter(
        Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> start, UpdateMode mode, double? gate, bool keepsHistory,
        RobustLoss? loss) : base(start, mode, gate, keepsHistory, loss)
    {
        _states = start.States as MotorStates<TSubspace, TBivector, TSimilitude>
            ?? throw new ArgumentException("The state must be a versor of MotorStates.");
        Measurements = new MotorMeasurements<TSubspace, TBivector, TSimilitude>(_states);
    }

    /// <summary>Makes the measurements for <see cref="KalmanFilter{TValue,TTangent}.Update"/>.</summary>
    public MotorMeasurements<TSubspace, TBivector, TSimilitude> Measurements { get; }

    /// <summary>
    /// A motion with a constant velocity v: X·exp(t·v + w) for a velocity in the body, exp(t·v + w)·X in the world.
    /// </summary>
    /// <param name="velocity">The velocity.</param>
    /// <param name="time">The time t.</param>
    /// <param name="noise">The covariance of w, the error of the whole step, or null for zero.</param>
    /// <param name="frame">The frame of the velocity.</param>
    public void PredictVelocity(RigidVelocity velocity, double time, Covariance? noise = null, Frame frame = Frame.Body)
    {
        var change = _states.GetChange(velocity, time);
        var a = _states.GetCommutatorMatrix(change);
        var side = frame == Frame.Body ? ErrorSide.Body : ErrorSide.World;
        // The error of the step on its own body side, or on its own world side.
        var q = (noise?.For(_states.Dimension) ?? Covariance.Zero(_states.Dimension)).Map(FilterMatrices.Phi(side == ErrorSide.Body ? -a : a));
        PredictMotion(_states.Exp(change), q, frame, side);
    }

    /// <summary>A measured motion M with its uncertainty: X·M for a motion in the body, M·X in the world.</summary>
    public void PredictMotion(Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> motion, Frame frame = Frame.Body)
        => PredictMotion(motion.Mean, motion.Covariance.Current, frame, ((VersorStates<TSubspace, TBivector, TSimilitude>)motion.States).Side);

    private void PredictMotion(TSimilitude step, Covariance q, Frame frame, ErrorSide side)
    {
        var (s, space) = (_states, _states.Space);
        var isBody = s.Side == ErrorSide.Body;
        var back = s.GetAdjoint(space.Inverse(step));
        var one = FilterMatrices.Identity(s.Dimension);
        Predict(x =>
        {
            if (frame == Frame.Body)
            {
                var y = space.Compose(x, step);
                // A body-side error of the step is a body-side error of the result.
                var p = side == ErrorSide.Body ? q : q.Map(back);

                return new Prediction<TSimilitude>(y, isBody ? back : one, isBody ? p : p.Map(s.GetAdjoint(y)));
            }
            else
            {
                var y = space.Compose(step, x);
                var forward = s.GetAdjoint(step);
                var p = side == ErrorSide.World ? q : q.Map(forward);

                return new Prediction<TSimilitude>(y, isBody ? one : forward, isBody ? p.Map(s.GetAdjoint(space.Inverse(y))) : p);
            }
        });
    }

    private protected override (Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>>, UpdateResult, Action<NoiseLearner>)
        UpdateInvariant(
        Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> prior,
        StateMeasurement<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> measurement, RobustLoss? loss)
    {
        if (measurement.InvariantSide is not { } side) throw new InvalidOperationException("This measurement has no invariant update.");

        var (estimate, result, learn) = StateUpdates.UpdateOnce(prior.WithSide(side), measurement, loss, false);
        if (side == _states.Side) return (estimate, result, learn);

        var space = _states.Space;
        var isBody = _states.Side == ErrorSide.Body;

        return (estimate.WithSide(_states.Side), result, learner =>
        {
            learner.Map(_states.GetAdjoint(isBody ? prior.Mean : space.Inverse(prior.Mean)));
            learn(learner);
            learner.Map(_states.GetAdjoint(isBody ? space.Inverse(estimate.Mean) : estimate.Mean));
        });
    }
}

/// <summary>Creates filters for the pose of a moving body.</summary>
public static class MotorFilter
{
    /// <summary>A filter with a first estimate, whose kind is a <see cref="MotorStates{TSubspace,TBivector,TSimilitude}"/>.</summary>
    /// <param name="start">The uncertain first pose.</param>
    /// <param name="mode">The update mode for all measurements that do not name one.</param>
    /// <param name="gate">The probability of the outlier test, such as 0.999, or null for no test.</param>
    /// <param name="keepsHistory">False if the smoother is not needed.</param>
    /// <param name="loss">The loss that lowers the influence of wrong measurements, or null for normal errors.</param>
    public static MotorFilter<TSubspace, TBivector, TSimilitude> Create<TSubspace, TBivector, TSimilitude>(
        Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> start, UpdateMode mode = UpdateMode.Iterated,
        double? gate = null, bool keepsHistory = true, RobustLoss? loss = null)
        where TSubspace : class where TBivector : class where TSimilitude : class => new(start, mode, gate, keepsHistory, loss);
}

/// <summary>The ready measurements for a versor X that takes the coordinates of a body to those of the world.</summary>
/// <remarks>
/// The parameter seenFrom says where the sensor is. A sensor on the body measures known objects of the world, and a sensor in the
/// world measures known objects of the body. The noise is the covariance of the numbers of one object, or of all numbers, in the
/// order of the description. A robust loss gives each object its own weight.
/// </remarks>
public sealed class MotorMeasurements<TSubspace, TBivector, TSimilitude>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    private readonly MotorStates<TSubspace, TBivector, TSimilitude> _states;

    /// <summary>The measurements of the versors of a state space.</summary>
    public MotorMeasurements(MotorStates<TSubspace, TBivector, TSimilitude> states) => _states = states;

    /// <summary>The numbers of one object and their rates along the directions.</summary>
    private delegate (RealVector Value, RealVector[] Rates) ObjectFunction(EuclideanMotion map, VelocityField[] fields, int k);

    private StateMeasurement<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> Create(
        IReadOnlyList<RealVector> measured, Covariance noise, Frame seenFrom, ObjectFunction function, bool isInvariant = true)
    {
        var (count, numbers) = (measured.Count, measured[0].Count);
        var total = count * numbers;
        if (noise.Sources.Count > 0) noise = noise.Dimension < numbers ? noise.For(numbers) : noise;
        if (noise.Dimension != total)
            noise = noise.Dimension == numbers ? Covariance.Join(Enumerable.Repeat(noise, count))
                : throw new ArgumentException($"Expected a covariance of {numbers} or {total} numbers.");

        return StateMeasurement.OfNumbers<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>>(x =>
        {
            var (map, fields) = GetMap(x, seenFrom);
            var (value, rates) = (new DenseVector(total), new DenseMatrix(total, fields.Length));
            for (var k = 0; k < count; k++)
            {
                var (v, d) = function(map, fields, k);
                for (var i = 0; i < numbers; i++)
                {
                    value[k * numbers + i] = v[i];
                    for (var p = 0; p < d.Length; p++) rates[k * numbers + i, p] = d[p][i];
                }
            }

            return new NumbersWithRates(value, rates);
        }, DenseVector.OfEnumerable(measured.SelectMany(v => v)), noise, !isInvariant ? null : seenFrom == Frame.Body ? ErrorSide.World : ErrorSide.Body, numbers);
    }

    /// <summary>The map from the known objects to the sensor, and its velocity fields.</summary>
    private (EuclideanMotion Map, VelocityField[] Fields) GetMap(SimilitudeTangent<TSubspace, TBivector, TSimilitude> x, Frame seenFrom)
    {
        var map = _states.Decode(x.Value);
        var fields = _states.GetFields(x);
        if (seenFrom == Frame.World) return (map, fields);

        var (r, t, s) = map;

        // The velocity field of the inverse map.
        return (new EuclideanMotion(r.Transpose(), -r.TransposeThisAndMultiply(t) / s, 1 / s), fields.Select(f => VelocityField.OfAngular(
            -r.TransposeThisAndMultiply(f.Angular * r), -f.Scale) with
        {
            Linear = -r.TransposeThisAndMultiply(f.Linear + f.Angular * t + f.Scale * t) / s
        }).ToArray());
    }

    private RealVector[] Points(IReadOnlyList<RealVector> x, int? count = null)
        => x.Count > 0 && (count ?? x.Count) == x.Count && x.All(v => v.Count == _states.SpaceDimensions)
            ? x.ToArray() : throw new ArgumentException($"Expected the same number of vectors with {_states.SpaceDimensions} components.");

    private RealVector[] Units(IReadOnlyList<RealVector> x, int? count = null)
        => Points(x, count).Select(v => v.L2Norm() > 0 ? v / v.L2Norm() : throw new ArgumentException("A direction must not be zero.")).ToArray();

    private static RealVector Join(RealVector a, params double[] b) => DenseVector.OfEnumerable(a.Concat(b));

    private static double[] Numbers(IReadOnlyList<double> x, int count)
        => x.Count == count ? x.ToArray() : throw new ArgumentException("Expected one number for each object.");

    /// <summary>The measured positions of known points. NaN means that a number is missing.</summary>
    public StateMeasurement<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> Points(
        IReadOnlyList<RealVector> points, IReadOnlyList<RealVector> measured, Covariance noise, Frame seenFrom = Frame.Body)
    {
        var x = Points(points);

        return Create(Points(measured, x.Length), noise, seenFrom, (map, fields, k) =>
        {
            var y = map.MapPoint(x[k]);

            return (y, fields.Select(f => f.At(y)).ToArray());
        });
    }

    /// <summary>
    /// The measured directions of known directions, such as the vertical or a star. All are used as unit vectors, so for small
    /// errors the noise is the variance of the angle in radians.
    /// </summary>
    public StateMeasurement<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> Directions(
        IReadOnlyList<RealVector> directions, IReadOnlyList<RealVector> measured, Covariance noise, Frame seenFrom = Frame.Body)
    {
        var d = Units(directions);

        return Create(Units(measured, d.Length), noise, seenFrom, (map, fields, k) =>
        {
            var y = map.Rotation * d[k];

            return (y, fields.Select(f => f.Angular * y).ToArray());
        });
    }

    /// <summary>
    /// The measured planes n·x = δ of known planes. The numbers of an object are the unit normal and δ.
    /// </summary>
    public StateMeasurement<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> Planes(
        IReadOnlyList<RealVector> normals, IReadOnlyList<double> distances, IReadOnlyList<RealVector> measuredNormals,
        IReadOnlyList<double> measuredDistances, Covariance noise, Frame seenFrom = Frame.Body)
    {
        var (n, e) = (Units(normals), Units(measuredNormals, normals.Count));
        var a = Numbers(distances, n.Length).Select((x, k) => x / normals[k].L2Norm()).ToArray();
        var b = Numbers(measuredDistances, n.Length).Select((x, k) => x / measuredNormals[k].L2Norm());

        return Create(e.Zip(b, (v, x) => Join(v, x)).ToArray(), noise, seenFrom, (map, fields, k) =>
        {
            var y = map.Rotation * n[k];
            var d = map.ScalingFactor * a[k] + y.DotProduct(map.Translation);

            return (Join(y, d), fields.Select(f =>
            {
                // A plane moves along its normal with the velocity of its point δ·n.
                var turn = f.Angular * y;

                return Join(turn, f.At(d * y).DotProduct(y) + turn.DotProduct(d * y));
            }).ToArray());
        });
    }

    /// <summary>The measured lines of known lines.</summary>
    /// <remarks>
    /// The numbers of an object are the vector from the measured line to the point of the known line, and the difference of the unit
    /// directions. The point should be near the part of the line that the sensor sees.
    /// </remarks>
    public StateMeasurement<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> Lines(
        IReadOnlyList<RealVector> points, IReadOnlyList<RealVector> directions, IReadOnlyList<RealVector> measuredPoints,
        IReadOnlyList<RealVector> measuredDirections, Covariance noise, Frame seenFrom = Frame.Body)
    {
        var (x, d, p, e) = (Points(points), Units(directions, points.Count), Points(measuredPoints, points.Count), Units(measuredDirections, points.Count));

        RealVector Across(RealVector v, int k) => v - v.DotProduct(e[k]) * e[k];

        return Create(e.Select(v => DenseVector.OfEnumerable(new double[v.Count].Concat(v))).ToArray(), noise, seenFrom, (map, fields, k) =>
        {
            var (y, u) = (map.MapPoint(x[k]), map.Rotation * d[k]);

            return (Join(Across(y - p[k], k), u.ToArray()), fields.Select(f => Join(Across(f.At(y), k), (f.Angular * u).ToArray())).ToArray());
        });
    }

    /// <summary>The measured spheres of known spheres. The numbers of an object are the centre and the radius.</summary>
    public StateMeasurement<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> Spheres(
        IReadOnlyList<RealVector> centers, IReadOnlyList<double> radii, IReadOnlyList<RealVector> measuredCenters,
        IReadOnlyList<double> measuredRadii, Covariance noise, Frame seenFrom = Frame.Body)
    {
        var (x, rho, z) = (Points(centers), Numbers(radii, centers.Count), Numbers(measuredRadii, centers.Count));

        return Create(Points(measuredCenters, x.Length).Select((v, k) => Join(v, z[k])).ToArray(), noise, seenFrom, (map, fields, k) =>
        {
            var (y, radius) = (map.MapPoint(x[k]), map.ScalingFactor * rho[k]);

            return (Join(y, radius), fields.Select(f => Join(f.At(y), f.Scale * radius)).ToArray());
        });
    }

    /// <summary>
    /// Measured points that belong to known planes n·x = δ, such as the points of a laser scanner. The number of an object is the
    /// distance from the plane, and the noise is its variance.
    /// </summary>
    /// <param name="points">The points.</param>
    /// <param name="normals">The normals of the planes, of any length.</param>
    /// <param name="distances">The numbers δ.</param>
    /// <param name="noise">The variance of the distances.</param>
    /// <param name="pointsOf">The frame of the points. The planes belong to the other one.</param>
    public StateMeasurement<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> PointsOnPlanes(
        IReadOnlyList<RealVector> points, IReadOnlyList<RealVector> normals, IReadOnlyList<double> distances, Covariance noise,
        Frame pointsOf = Frame.Body)
    {
        var (x, n) = (Points(points), Units(normals, points.Count));
        var a = Numbers(distances, x.Length).Select((d, k) => d / normals[k].L2Norm()).ToArray();

        return Create(x.Select(_ => (RealVector)new DenseVector(1)).ToArray(), noise, pointsOf == Frame.Body ? Frame.World : Frame.Body,
            (map, fields, k) =>
            {
                var y = map.MapPoint(x[k]);

                return (DenseVector.OfArray([y.DotProduct(n[k]) - a[k]]), fields.Select(f => (RealVector)DenseVector.OfArray([f.At(y).DotProduct(n[k])])).ToArray());
            }, false);
    }

    private static (RealMatrix Linear, RealVector Constant) SplitCamera(PGaProjectiveMap camera, int dimensions, int? imageDimensions = null)
    {
        var p = camera.GetMatrix();
        if (p.ColumnCount != dimensions + 1 || (imageDimensions ?? p.RowCount - 1) != p.RowCount - 1)
            throw new ArgumentException($"Expected a camera that maps the points of {dimensions} dimensions.", nameof(camera));

        return (p.SubMatrix(0, p.RowCount, 0, dimensions), p.Column(dimensions));
    }

    /// <summary>The image points of known points, seen by a camera. NaN means that a number is missing.</summary>
    /// <remarks>
    /// The camera takes the coordinates of the sensor frame to the image. Leave out points behind the camera, because its matrix cannot
    /// tell them from the ones in front of it.
    /// </remarks>
    /// <param name="camera">The camera, from <see cref="PGaGeometricSpace.PinholeCamera"/>.</param>
    /// <param name="points">The known points.</param>
    /// <param name="measured">The measured image points.</param>
    /// <param name="noise">The covariance of an image point, or of all numbers.</param>
    /// <param name="seenFrom">The place of the camera.</param>
    public StateMeasurement<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> CameraPoints(
        PGaProjectiveMap camera, IReadOnlyList<RealVector> points, IReadOnlyList<RealVector> measured, Covariance noise, Frame seenFrom = Frame.Body)
    {
        var x = Points(points);
        var (a, b) = SplitCamera(camera, _states.SpaceDimensions);
        var m = a.RowCount - 1;
        if (measured.Count != x.Length || measured.Any(v => v.Count != m))
            throw new ArgumentException($"Expected one image point with {m} components for each point.", nameof(measured));

        return Create(measured, noise, seenFrom, (map, fields, k) =>
        {
            var y = map.MapPoint(x[k]);
            var h = a * y + b;
            var depth = h[m];
            if (depth == 0.0) throw new ArgumentException("A point has no image, because it is in the plane of the camera centre.");
            var u = h.SubVector(0, m) / depth;

            return (u, fields.Select(f =>
            {
                var rate = a * f.At(y);

                return (rate.SubVector(0, m) - u * rate[m]) / depth;
            }).ToArray());
        }, false);
    }

    /// <summary>The images of known lines of the three-dimensional space, seen by a camera.</summary>
    /// <remarks>
    /// A measured line is given by two of its points, such as the ends of a segment that a line detector found. They need not be the images
    /// of special points of the known line. The numbers of an object are the distances of the two points from the image of the known line.
    /// </remarks>
    /// <param name="camera">The camera, from <see cref="PGaGeometricSpace.PinholeCamera"/>.</param>
    /// <param name="points">A point of each known line.</param>
    /// <param name="directions">The directions of the known lines.</param>
    /// <param name="measuredStarts">The first measured image point of each line.</param>
    /// <param name="measuredEnds">The second measured image point of each line.</param>
    /// <param name="noise">The covariance of the two distances, or of all numbers.</param>
    /// <param name="seenFrom">The place of the camera.</param>
    public StateMeasurement<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> CameraLines(
        PGaProjectiveMap camera, IReadOnlyList<RealVector> points, IReadOnlyList<RealVector> directions,
        IReadOnlyList<RealVector> measuredStarts, IReadOnlyList<RealVector> measuredEnds, Covariance noise, Frame seenFrom = Frame.Body)
    {
        if (_states.SpaceDimensions != 3) throw new InvalidOperationException("CameraLines needs three dimensions.");
        var (x, d) = (Points(points), Units(directions, points.Count));
        var (a, b) = SplitCamera(camera, 3, 2);
        if (measuredStarts.Count != x.Length || measuredEnds.Count != x.Length || measuredStarts.Concat(measuredEnds).Any(v => v.Count != 2))
            throw new ArgumentException("Expected two image points for each line.", nameof(measuredStarts));

        static RealVector Cross(RealVector u, RealVector v)
            => DenseVector.OfArray([u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]);

        // l·(z, 1) for the two measured points.
        RealVector Ends(RealVector l, int k)
            => DenseVector.OfArray([.. new[] { measuredStarts[k], measuredEnds[k] }.Select(z => l[0] * z[0] + l[1] * z[1] + l[2])]);

        return Create(x.Select(_ => (RealVector)new DenseVector(2)).ToArray(), noise, seenFrom, (map, fields, k) =>
        {
            // The image of the blade x ∧ d of two homogeneous points is the outer product of their images.
            var (y, v) = (map.MapPoint(x[k]), map.Rotation * d[k]);
            var (p, q) = (a * y + b, a * v);
            var line = Cross(p, q);
            var size = Math.Sqrt(line[0] * line[0] + line[1] * line[1]);
            if (!(size > 1e-12 * p.L2Norm() * q.L2Norm()))
                throw new ArgumentException("A line has no image, because it goes through the camera centre or lies at infinity.");
            var distances = Ends(line, k) / size;

            return (distances, fields.Select(f =>
            {
                var rate = Cross(a * f.At(y), q) + Cross(p, a * (f.Angular * v));
                var growth = (line[0] * rate[0] + line[1] * rate[1]) / (size * size);

                return Ends(rate, k) / size - growth * distances;
            }).ToArray());
        }, false);
    }

    /// <summary>A measured pose with its own uncertainty.</summary>
    public StateMeasurement<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> Motor(
        Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> measured) => StateMeasurement.OfState(measured);
}

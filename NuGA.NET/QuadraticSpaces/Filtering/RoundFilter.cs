using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.Scalars;
using static NuGA.NET.QuadraticSpaces.Filtering.FilterMatrices;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using EuclideanSubspaceTangent = SubspaceTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;
using EuclideanVectorTangent = VectorTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;
using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>A sphere, a circle or a pair of points: the sphere around a centre in a plane of any dimension.</summary>
/// <param name="Center">The centre.</param>
/// <param name="Direction">The subspace of the directions of the plane, or null for a sphere of the whole space.</param>
/// <param name="Radius">The radius.</param>
public sealed record Round(RealVector Center, EuclideanSubspace? Direction, double Radius);

/// <summary>A round object with its rates.</summary>
/// <param name="Center">The centre.</param>
/// <param name="Direction">The direction, or null for a sphere of the whole space.</param>
/// <param name="Radius">The radius.</param>
public sealed record RoundTangent(EuclideanVectorTangent Center, EuclideanSubspaceTangent? Direction, Float64ScalarJet Radius);

/// <summary>The round objects of a Euclidean space.</summary>
/// <remarks>
/// The coordinates of a change are the change of the centre, the angles of the direction as in
/// <see cref="SubspaceStates{TSubspace,TBivector,TSimilitude}"/>, and the change of the logarithm of the radius.
/// </remarks>
public sealed class RoundStates : StateSpace<Round, RoundTangent>
{
    private readonly VectorStates _centers;
    private readonly SubspaceStates<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>? _directions;

    /// <summary>The round objects whose plane has a given dimension.</summary>
    /// <param name="space">The Euclidean space.</param>
    /// <param name="directionDimension">2 for a circle, 3 for a sphere of the space with three dimensions.</param>
    public RoundStates(EuclideanQuadraticSpace space, int directionDimension)
    {
        (Space, DirectionDimension) = (space, directionDimension);
        var n = space.Dimensions;
        if (!(directionDimension > 0 && directionDimension <= n))
            throw new ArgumentException("The direction must have a dimension between 1 and the dimension of the space.");

        _centers = new VectorStates(n);
        _directions = directionDimension < n ? SubspaceStates.Create(space, directionDimension) : null;
    }

    /// <summary>The Euclidean space.</summary>
    public EuclideanQuadraticSpace Space { get; }

    /// <summary>The dimension of the plane of an object.</summary>
    public int DirectionDimension { get; }

    internal int DirectionSize => _directions?.Dimension ?? 0;

    /// <inheritdoc />
    public override int Dimension => Space.Dimensions + DirectionSize + 1;

    /// <summary>Makes the measurements for a <see cref="RoundFilter"/>.</summary>
    public RoundMeasurements Measurements => new(this);

    /// <summary>Independent errors with one standard deviation for the centre, for the angles, and for the relative radius.</summary>
    public Covariance GetCovariance(double center, double angular, double relativeRadius) => Covariance.FromDeviations(
        Enumerable.Range(0, Dimension).Select(i => i < Space.Dimensions ? center : i < Dimension - 1 ? angular : relativeRadius));

    /// <inheritdoc />
    public override Round Check(Round x)
    {
        if (!(x.Radius > 0)) throw new ArgumentException("The radius must be positive.");
        if (x.Direction is null && _directions is not null) throw new ArgumentException("The object needs a direction.");

        return new Round(_centers.Check(x.Center), _directions?.Check(x.Direction!), x.Radius);
    }

    private (RealVector Center, RealVector Direction, double Radius) Split(RealVector d)
        => (d.SubVector(0, Space.Dimensions), _directions is null ? new DenseVector(1) : d.SubVector(Space.Dimensions, DirectionSize), d[Dimension - 1]);

    /// <inheritdoc />
    public override Round Move(Round x, RealVector change)
    {
        var (c, d, r) = Split(change);

        return new Round(x.Center + c, _directions?.Move(x.Direction!, d), x.Radius * Math.Exp(r));
    }

    /// <inheritdoc />
    public override RealVector Difference(Round x, Round y) => DenseVector.OfEnumerable((y.Center - x.Center)
        .Concat(_directions?.Difference(x.Direction!, y.Direction!) ?? Enumerable.Empty<double>()).Append(Math.Log(y.Radius / x.Radius)));

    /// <inheritdoc />
    public override RoundTangent WithRates(Round x, RealMatrix rates)
    {
        var (n, p) = (Space.Dimensions, rates.ColumnCount);

        return new RoundTangent(_centers.WithRates(x.Center, rates.SubMatrix(0, n, 0, p)),
            _directions?.WithRates(x.Direction!, rates.SubMatrix(n, DirectionSize, 0, p)),
            Float64ScalarJet.FromRates(x.Radius, rates.Row(Dimension - 1).Select(r => x.Radius * r)));
    }

    /// <inheritdoc />
    public override (Round Value, RealMatrix Rates) ReadRates(RoundTangent x)
    {
        var (c, rates) = _centers.ReadRates(x.Center);
        EuclideanSubspace? direction = null;
        if (_directions is not null)
        {
            (direction, var turn) = _directions.ReadRates(x.Direction!);
            rates = rates.Stack(turn);
        }

        var radius = x.Radius.Value;

        return (new Round(c, direction, radius), rates.Stack(DenseMatrix.Create(1, rates.ColumnCount, (_, p) => x.Radius.Derivative(p + 1) / radius)));
    }

    private RealMatrix Join(RealMatrix center, RealMatrix? direction, double radius)
    {
        var last = DenseMatrix.Create(1, 1, radius);

        return BlockDiagonal(direction is null ? [center, last] : [center, direction, last]);
    }

    /// <inheritdoc />
    public override RealMatrix GetMoveDerivative(Round x, RealVector change)
        => Join(Identity(Space.Dimensions), _directions?.GetMoveDerivative(x.Direction!, Split(change).Direction), 1);

    internal override RealMatrix GetMoveDerivativeAt(Round x, RealVector change, Round end)
        => Join(Identity(Space.Dimensions), _directions?.GetMoveDerivativeAt(x.Direction!, Split(change).Direction, end.Direction!), 1);

    /// <inheritdoc />
    public override RealMatrix GetStartDerivative(Round x, RealVector change)
        => Join(-Identity(Space.Dimensions), _directions?.GetStartDerivative(x.Direction!, Split(change).Direction), -1);

    /// <summary>Orthonormal bases of the direction and of its complement.</summary>
    internal (RealMatrix Q, RealMatrix Across) GetBases(Round x)
        => _directions?.GetBases(x.Direction!) ?? (Identity(Space.Dimensions), Empty(Space.Dimensions));

    /// <summary>The object with the orientation of another one.</summary>
    internal RoundTangent Align(RoundTangent x, Round reference)
        => _directions is null ? x : x with { Direction = _directions.Align(x.Direction!, reference.Direction!) };

    // --------------------------------------------------------------------------------------------- conformal blades

    private EuclideanSubspace GetAttitude(Round x) => x.Direction ?? Space.Subspace(Identity(Space.Dimensions));

    /// <summary>The outer-product blade of a conformal space.</summary>
    public CanonicalSubspace Encode(CanonicalCGaGeometricSpace geometry, Round x) => geometry.OpnsRound(x.Center, GetAttitude(x), x.Radius * x.Radius);

    /// <inheritdoc cref="Encode(CanonicalCGaGeometricSpace,Round)"/>
    public WittSubspace Encode(WittCGaGeometricSpace geometry, Round x) => geometry.OpnsRound(x.Center, GetAttitude(x), x.Radius * x.Radius);

    /// <summary>The round object of an outer-product blade.</summary>
    public Round Decode(CanonicalCGaGeometricSpace geometry, CanonicalSubspace blade)
    {
        var parts = geometry.DecodeOpnsRound(blade);

        return Decode(parts.Center, parts.GetVGaAttitude(), parts.SquaredRadius);
    }

    /// <inheritdoc cref="Decode(CanonicalCGaGeometricSpace,CanonicalSubspace)"/>
    public Round Decode(WittCGaGeometricSpace geometry, WittSubspace blade)
    {
        var parts = geometry.DecodeOpnsRound(blade);

        return Decode(parts.Center, parts.GetVGaAttitude(), parts.SquaredRadius);
    }

    private Round Decode(RealVector center, EuclideanSubspace attitude, double square) => square > 0
        ? Check(new Round(center, _directions is null ? null : attitude, Math.Sqrt(square)))
        : throw new ArgumentException("The blade is not a real round object.");
}

/// <summary>The ready measurements for a round object.</summary>
public sealed class RoundMeasurements
{
    private readonly RoundStates _states;

    internal RoundMeasurements(RoundStates states) => _states = states;

    /// <summary>A measured round object. The orientation of its direction does not count.</summary>
    public StateMeasurement<Round, RoundTangent> Round(Gaussian<Round, RoundTangent> measured)
        => StateMeasurement.OfObject<Round, RoundTangent, Round, RoundTangent>(x => _states.Align(x, measured.Mean), measured);

    /// <summary>Measured points of the object.</summary>
    /// <remarks>
    /// The numbers of a point are its distance from the plane and the difference of its distance from the centre and the radius. The
    /// place of the point along the object is not used. A circle has no unscented update of this kind.
    /// </remarks>
    /// <param name="points">The points.</param>
    /// <param name="variance">The variance of the error of a point along every unit direction.</param>
    public StateMeasurement<Round, RoundTangent> Points(IReadOnlyList<RealVector> points, double variance)
        => Points(points, Covariance.FromVariance(1, variance));

    /// <param name="points">The points.</param>
    /// <param name="variance">The estimate of the variance of the error of a point along every unit direction.</param>
    /// <inheritdoc cref="Points(IReadOnlyList{RealVector}, double)"/>
    public StateMeasurement<Round, RoundTangent> Points(IReadOnlyList<RealVector> points, NoiseEstimate variance)
        => Points(points, variance.Dimension == 1 ? variance.ToCovariance() : throw new ArgumentException("Expected one variance."));

    private NumbersMeasurement<Round, RoundTangent> Points(IReadOnlyList<RealVector> points, Covariance variance)
    {
        var (n, k) = (_states.Space.Dimensions, _states.DirectionDimension);
        if (points.Count == 0 || points.Any(p => p.Count != n)) throw new ArgumentException($"Expected vectors with {n} components.");

        var (m, size) = (n - k, points.Count * (n - k + 1));

        return new NumbersMeasurement<Round, RoundTangent>(tangent =>
        {
            var (x, rates) = _states.ReadRates(tangent);
            var (q, across) = _states.GetBases(x);
            var (y, h) = (new DenseVector(size), new DenseMatrix(size, _states.Dimension));
            for (var i = 0; i < points.Count; i++)
            {
                var d = points[i] - x.Center;
                var inside = q.TransposeThisAndMultiply(d);
                var length = inside.L2Norm();
                if (length == 0) throw new ArgumentException("A point at the centre has no direction to the object.");

                var (row, u) = (i * (m + 1), inside / length);
                for (var j = 0; j < m; j++)
                {
                    var outside = y[row + j] = across.Column(j).DotProduct(d);
                    for (var a = 0; a < n; a++) h[row + j, a] = -across[a, j];
                    for (var a = 0; a < k; a++)
                    {
                        h[row + j, n + j * k + a] = -inside[a];
                        h[row + m, n + j * k + a] = outside * u[a];
                    }
                }

                y[row + m] = length - x.Radius;
                h.SetRow(row + m, 0, n, -(q * u));
                h[row + m, _states.Dimension - 1] = -x.Radius;
            }

            return new NumbersWithRates(y, h * rates);
        }, null, new DenseVector(size), Covariance.Join(Enumerable.Repeat(variance, size)), null, m + 1) { HasUnscentedUpdate = m == 0 };
    }
}

/// <summary>The Kalman filter for a circle or a sphere that moves with known or uncertain motions.</summary>
public sealed class RoundFilter : KalmanFilter<Round, RoundTangent>
{
    private readonly RoundStates _states;

    /// <summary>A filter with a first estimate.</summary>
    /// <param name="start">The uncertain first object.</param>
    /// <param name="mode">The update mode for all measurements that do not name one.</param>
    /// <param name="gate">The probability of the outlier test, such as 0.999, or null for no test.</param>
    /// <param name="keepsHistory">False if the smoother is not needed.</param>
    /// <param name="loss">The loss that lowers the influence of wrong measurements, or null for normal errors.</param>
    public RoundFilter(
        Gaussian<Round, RoundTangent> start, UpdateMode mode = UpdateMode.Iterated, double? gate = null, bool keepsHistory = true, RobustLoss? loss = null)
        : base(start, mode, gate, keepsHistory, loss) => _states = (RoundStates)start.States;

    /// <summary>Makes the measurements for <see cref="KalmanFilter{TValue,TTangent}.Update"/>.</summary>
    public RoundMeasurements Measurements => _states.Measurements;

    /// <summary>The object moves with a rigid motion or a similarity with an uncertainty, a versor of PGA or CGA.</summary>
    /// <param name="motion">The motion.</param>
    /// <param name="noise">The covariance of more changes of the object, or null for zero.</param>
    public void PredictMotion<TSubspace, TBivector, TSimilitude>(
        Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> motion, Covariance? noise = null)
        where TSubspace : class where TBivector : class where TSimilitude : class
    {
        var n = _states.Space.Dimensions;
        if (motion.States is not MotorStates<TSubspace, TBivector, TSimilitude> motors || motors.SpaceDimensions != n)
            throw new ArgumentException("The motion must be a versor of MotorStates for the space of the object.");

        var map = motors.Decode(motion.Mean);
        var error = motion.WithSide(ErrorSide.World).Covariance.Current;
        noise = noise?.For(_states.Dimension);
        var velocities = Enumerable.Range(0, motors.Dimension).Select(i => motors.GetVelocity(new DenseVector(motors.Dimension) { [i] = 1 })).ToArray();
        Predict(x =>
        {
            var (r, s) = (map.Rotation, map.ScalingFactor);
            var center = map.MapPoint(x.Center);
            var direction = x.Direction is null ? null : _states.Space.Subspace(r * x.Direction.BasisMatrix);
            var y = new Round(center, direction, s * x.Radius);
            var ((q, across), (q2, across2)) = (_states.GetBases(x), _states.GetBases(y));
            var parts = new List<RealMatrix> { s * r, DenseMatrix.Create(1, 1, 1) };
            if (direction is not null)
                parts.Insert(1, across2.TransposeThisAndMultiply(r * across).KroneckerProduct(q2.TransposeThisAndMultiply(r * q)));

            var k = _states.DirectionDimension;
            var g = new DenseMatrix(_states.Dimension, motors.Dimension);
            for (var p = 0; p < velocities.Length; p++)
            {
                var v = velocities[p];
                g.SetColumn(p, 0, n, v.Linear + v.Angular * center + v.Scale * center);
                g[_states.Dimension - 1, p] = v.Scale;
                if (direction is null) continue;

                var turn = across2.TransposeThisAndMultiply(v.Angular * q2);
                for (var i = 0; i < _states.DirectionSize; i++) g[n + i, p] = turn[i / k, i % k];
            }

            var total = error.Map(g);

            return new Prediction<Round>(y, BlockDiagonal(parts), noise is null ? total : total.Plus(noise));
        });
    }
}

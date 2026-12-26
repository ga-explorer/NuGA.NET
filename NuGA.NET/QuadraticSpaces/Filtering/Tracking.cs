using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Subspaces;
using static NuGA.NET.QuadraticSpaces.Filtering.FilterMatrices;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The ready measurements for a subspace, alone or with its velocity.</summary>
/// <typeparam name="TValue">The type of the state.</typeparam>
/// <typeparam name="TTangent">The type of the state with its rates.</typeparam>
/// <typeparam name="TSubspace">The type of the subspace.</typeparam>
/// <typeparam name="TBivector">The type of the bivectors.</typeparam>
/// <typeparam name="TSimilitude">The type of the versors.</typeparam>
public sealed class SubspaceMeasurements<TValue, TTangent, TSubspace, TBivector, TSimilitude>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    private readonly SubspaceStates<TSubspace, TBivector, TSimilitude> _subspaces;
    private readonly Func<TTangent, SubspaceTangent<TSubspace, TBivector, TSimilitude>> _part;

    internal SubspaceMeasurements(
        SubspaceStates<TSubspace, TBivector, TSimilitude> subspaces, Func<TTangent, SubspaceTangent<TSubspace, TBivector, TSimilitude>> part)
        => (_subspaces, _part) = (subspaces, part);

    /// <summary>A measured subspace with its uncertainty. The orientation of the blade does not count.</summary>
    public StateMeasurement<TValue, TTangent> Subspace(Gaussian<TSubspace, SubspaceTangent<TSubspace, TBivector, TSimilitude>> measured)
        => StateMeasurement.OfObject<TValue, TTangent, TSubspace, SubspaceTangent<TSubspace, TBivector, TSimilitude>>(
            x => _subspaces.Align(_part(x), measured.Mean), measured);

    /// <summary>A measured subspace with the covariance of its angles. The orientation of the blade does not count.</summary>
    public StateMeasurement<TValue, TTangent> Subspace(TSubspace measured, Covariance noise) => Subspace(new(_subspaces, measured, noise));

    /// <summary>Measured vectors that belong to the subspace.</summary>
    /// <remarks>
    /// The part of a vector along the subspace says nothing about it, so only the part across it is used. There is no unscented update.
    /// </remarks>
    /// <param name="vectors">The vectors.</param>
    /// <param name="variance">The variance of the error of a vector along every unit direction of the space.</param>
    public StateMeasurement<TValue, TTangent> Vectors(IReadOnlyList<RealVector> vectors, double variance)
        => Vectors(vectors, Covariance.FromVariance(1, variance));

    /// <param name="vectors">The vectors.</param>
    /// <param name="variance">The estimate of the variance of the error of a vector along every unit direction of the space.</param>
    /// <inheritdoc cref="Vectors(IReadOnlyList{RealVector}, double)"/>
    public StateMeasurement<TValue, TTangent> Vectors(IReadOnlyList<RealVector> vectors, NoiseEstimate variance)
        => Vectors(vectors, variance.Dimension == 1 ? variance.ToCovariance() : throw new ArgumentException("Expected one variance."));

    private NumbersMeasurement<TValue, TTangent> Vectors(IReadOnlyList<RealVector> vectors, Covariance variance)
    {
        var calculus = _subspaces.Calculus;
        var n = calculus.Space.Dimensions;
        if (vectors.Count == 0 || vectors.Any(v => v.Count != n)) throw new ArgumentException($"Expected vectors with {n} components.");

        RealMatrix columns = DenseMatrix.OfColumns(vectors);
        if (calculus.EuclideanCoordinates() is var (factor, _)) columns = factor * columns;
        var size = vectors.Count * _subspaces.Codimension;

        return new NumbersMeasurement<TValue, TTangent>(x =>
        {
            var (blade, rates) = _subspaces.ReadRates(_part(x));
            var (q, across) = _subspaces.GetBases(blade);
            var (y, inside) = (across.TransposeThisAndMultiply(columns), q.TransposeThisAndMultiply(columns));
            var h = new DenseMatrix(size, rates.ColumnCount);
            var k = q.ColumnCount;
            for (var v = 0; v < vectors.Count; v++)
                for (var j = 0; j < across.ColumnCount; j++)
                    for (var p = 0; p < rates.ColumnCount; p++)
                    {
                        // The complement turns against the subspace.
                        var sum = 0d;
                        for (var i = 0; i < k; i++) sum -= rates[j * k + i, p] * inside[i, v];
                        h[v * across.ColumnCount + j, p] = sum;
                    }

            return new NumbersWithRates(DenseVector.OfArray(y.ToColumnMajorArray()), h);
        }, null, new DenseVector(size), Covariance.Join(Enumerable.Repeat(variance, size)), null, _subspaces.Codimension) { HasUnscentedUpdate = false };
    }
}

/// <summary>Creates filters for a subspace that turns with a slowly changing velocity.</summary>
public static class SubspaceMotionFilter
{
    /// <summary>A filter with a first estimate.</summary>
    /// <param name="start">The uncertain first subspace with its velocity.</param>
    /// <param name="mode">The update mode for all measurements that do not name one.</param>
    /// <param name="gate">The probability of the outlier test, such as 0.999, or null for no test.</param>
    /// <param name="keepsHistory">False if the smoother is not needed.</param>
    /// <param name="loss">The loss that lowers the influence of wrong measurements, or null for normal errors.</param>
    public static SubspaceMotionFilter<TSubspace, TBivector, TSimilitude> Create<TSubspace, TBivector, TSimilitude>(
        Gaussian<(TSubspace Subspace, TBivector Velocity),
            (SubspaceTangent<TSubspace, TBivector, TSimilitude> Subspace, BivectorTangent<TSubspace, TBivector, TSimilitude> Velocity)> start,
        UpdateMode mode = UpdateMode.Iterated, double? gate = null, bool keepsHistory = true, RobustLoss? loss = null)
        where TSubspace : class where TBivector : class where TSimilitude : class => new(start, mode, gate, keepsHistory, loss);
}

/// <summary>The Kalman filter for a subspace that turns with a slowly changing velocity.</summary>
public sealed class SubspaceMotionFilter<TSubspace, TBivector, TSimilitude> : KalmanFilter<(TSubspace Subspace, TBivector Velocity),
    (SubspaceTangent<TSubspace, TBivector, TSimilitude> Subspace, BivectorTangent<TSubspace, TBivector, TSimilitude> Velocity)>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    private readonly SubspaceMotionStates<TSubspace, TBivector, TSimilitude> _states;

    internal SubspaceMotionFilter(
        Gaussian<(TSubspace Subspace, TBivector Velocity),
            (SubspaceTangent<TSubspace, TBivector, TSimilitude> Subspace, BivectorTangent<TSubspace, TBivector, TSimilitude> Velocity)> start,
        UpdateMode mode, double? gate, bool keepsHistory, RobustLoss? loss) : base(start, mode, gate, keepsHistory, loss)
        => _states = (SubspaceMotionStates<TSubspace, TBivector, TSimilitude>)start.States;

    /// <summary>Makes the measurements for <see cref="KalmanFilter{TValue,TTangent}.Update"/>.</summary>
    public SubspaceMeasurements<(TSubspace Subspace, TBivector Velocity),
        (SubspaceTangent<TSubspace, TBivector, TSimilitude> Subspace, BivectorTangent<TSubspace, TBivector, TSimilitude> Velocity),
        TSubspace, TBivector, TSimilitude> Measurements => _states.Measurements;

    /// <summary>The subspace turns along a geodesic, and its velocity is transported along it.</summary>
    /// <param name="time">The time.</param>
    /// <param name="acceleration">The variance that each angular velocity gets in a unit of time from random accelerations.</param>
    public void PredictMotion(double time, double acceleration = 0)
    {
        if (!(time >= 0) || !(acceleration >= 0)) throw new ArgumentException("The time and the variance must not be negative.");

        // The covariance of the integral of white noise and of its second integral.
        var (half, size) = (_states.Subspaces.Dimension, Math.Sqrt(acceleration * time));
        var root = new DenseMatrix(2 * half, 2 * half);
        for (var i = 0; i < half; i++)
            (root[i, i], root[half + i, i], root[half + i, half + i]) = (size * time / Math.Sqrt(3), size * Math.Sqrt(3) / 2, size / 2);

        var calculus = _states.Subspaces.Calculus;
        Predict(x =>
        {
            var way = x.Velocity * time;

            return (calculus.GeodesicExponential(x.Subspace, way), calculus.ParallelTransport(x.Subspace, way, x.Velocity));
        }, new Covariance(root));
    }
}

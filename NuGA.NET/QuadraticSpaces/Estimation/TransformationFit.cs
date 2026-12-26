using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.Scalars;

namespace NuGA.NET.QuadraticSpaces.Estimation;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;
using EuclideanVectorTangent = VectorTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;

/// <summary>The result of a fit. A fit that does not converge returns the best transformation that it found.</summary>
/// <param name="Transformation">The versor in the space of the fit.</param>
/// <param name="Residuals">The errors of the single coordinates, distances or directions, multiplied by the roots of the weights.</param>
/// <param name="Iterations">The number of steps from the best start.</param>
/// <param name="IsConverged">True if the fit reached a minimum.</param>
public sealed record TransformationFitResult<TSimilitude>(TSimilitude Transformation, RealVector Residuals, int Iterations, bool IsConverged)
{
    /// <summary>The root of the sum of the squared residuals.</summary>
    public double Error => Residuals.L2Norm();
}

/// <summary>Creates fits of motors, similarities and conformal maps to measured objects.</summary>
public static class TransformationFit
{
    /// <summary>A fit with motors of projective geometric algebra: translations, rotations or rigid motions.</summary>
    public static TransformationFit<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude> Create(
        PGaGeometricSpace space, TransformationGroup group = TransformationGroup.Rigid,
        LeastSquaresOptions? options = null, int startCount = 8)
    {
        if (group is TransformationGroup.Similarity or TransformationGroup.Conformal)
            throw new ArgumentException("PGA versors are Euclidean motions. Use a conformal space for this group.");

        return new(space.EuclideanSpaceBase.Dimensions, group, space.GetVersorAdapter(), options, startCount);
    }

    /// <summary>A fit with conformal versors in the canonical coordinates.</summary>
    public static TransformationFit<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude> Create(
        CanonicalCGaGeometricSpace space, TransformationGroup group = TransformationGroup.Rigid,
        LeastSquaresOptions? options = null, int startCount = 8)
        => new(space.EuclideanSpaceBase.Dimensions, group, space.GetVersorAdapter(), options, startCount);

    /// <summary>A fit with conformal versors in the Witt coordinates.</summary>
    public static TransformationFit<WittSubspace, WittBivector, WittSimilitude> Create(
        WittCGaGeometricSpace space, TransformationGroup group = TransformationGroup.Rigid,
        LeastSquaresOptions? options = null, int startCount = 8)
        => new(space.EuclideanSpaceBase.Dimensions, group, space.GetVersorAdapter(), options, startCount);
}

/// <summary>The operations of a geometric space that a fit needs.</summary>
internal sealed record VersorAdapter<TSubspace, TBivector, TSimilitude>(
    Func<EuclideanMotion, TSimilitude> OfMotion,
    Func<TSimilitude, EuclideanMotion> ToMotion,
    Func<RealMatrix, TSimilitude> OfNullMatrix,
    Func<TSimilitude, RealMatrix> ToNullMatrix,
    Func<TSimilitude, VelocityField[], SimilitudeTangent<TSubspace, TBivector, TSimilitude>> WithFields)
    where TSubspace : class where TBivector : class where TSimilitude : class;

/// <summary>
/// Least-squares fits of the transformations of a group. Each step multiplies the transformation by the exponential of a small
/// bivector, so the result is always a valid versor. The residuals are Euclidean distances and differences of unit directions.
/// </summary>
/// <remarks>
/// The target j belongs to the source j. Without a start, the fits of points, spheres, lines and planes start from a closed-form
/// estimate. The fits of points to planes and of a function choose the best <see cref="StartCount"/> rotations of a fixed set,
/// start from each of them and return the best result.
/// </remarks>
public sealed class TransformationFit<TSubspace, TBivector, TSimilitude>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    private readonly int _n;
    private readonly VersorAdapter<TSubspace, TBivector, TSimilitude> _space;
    private readonly VelocityField[] _fields;
    private readonly FitPrior<TSubspace, TBivector, TSimilitude>? _prior;

    internal TransformationFit(int dimensions, TransformationGroup group, VersorAdapter<TSubspace, TBivector, TSimilitude> space,
        LeastSquaresOptions? options, int startCount)
    {
        (_n, Group, _space, Options, StartCount) = (dimensions, group, space, options ?? new LeastSquaresOptions(), startCount);
        _fields = TransformationMap.GetGenerators(group, dimensions);
    }

    private TransformationFit(TransformationFit<TSubspace, TBivector, TSimilitude> other, FitPrior<TSubspace, TBivector, TSimilitude> prior)
        : this(other._n, other.Group, other._space, other.Options, other.StartCount) => _prior = prior;

    /// <summary>The same fit with something that is known about the transformation before.</summary>
    /// <remarks>
    /// The error of the prior estimate in standard deviations joins the residuals as the last ones, so the weights of the objects
    /// should be the inverse variances of their coordinates. The covariance can have unknown directions but no exact ones.
    /// </remarks>
    /// <param name="prior">An uncertain versor of <see cref="MotorStates"/> for the same space and group.</param>
    public TransformationFit<TSubspace, TBivector, TSimilitude> WithPrior(
        Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> prior)
    {
        if (prior.States is not MotorStates<TSubspace, TBivector, TSimilitude> states || states.Group != Group || states.SpaceDimensions != _n
            || !states.Space.Metric.Equals(_space.WithFields(prior.Mean, _fields).Space.Metric))
            throw new ArgumentException("The prior must be an uncertain versor of the space and the group of the fit.");

        return new(this, new FitPrior<TSubspace, TBivector, TSimilitude>(states, prior.Mean, prior.Covariance.GetWhitening()));
    }

    /// <summary>The transformations that the fit can use.</summary>
    public TransformationGroup Group { get; }

    /// <summary>The settings of the iteration.</summary>
    public LeastSquaresOptions Options { get; }

    /// <summary>The largest number of starts of a fit without a closed-form estimate.</summary>
    public int StartCount { get; }

    // ----------------------------------------------------------------------------------------------------- objects

    /// <summary>Moves points to points. The residuals are the coordinates of the differences.</summary>
    public TransformationFitResult<TSimilitude> FitPoints(
        IReadOnlyList<RealVector> source, IReadOnlyList<RealVector> target, IReadOnlyList<double>? weights = null, TSimilitude? start = null)
        => Fit(new PointResiduals(Points(source), Points(target), Weights(weights, source.Count, target.Count)), start);

    /// <summary>Moves points to hyperplanes. The residuals are the signed distances.</summary>
    /// <param name="points">The points.</param>
    /// <param name="planePoints">A point of each plane.</param>
    /// <param name="planeNormals">A normal of each plane, of any length.</param>
    /// <param name="weights">The weights of the squared distances, or null for 1.</param>
    /// <param name="start">A first transformation, or null for several starts.</param>
    public TransformationFitResult<TSimilitude> FitPointsToPlanes(
        IReadOnlyList<RealVector> points, IReadOnlyList<RealVector> planePoints, IReadOnlyList<RealVector> planeNormals,
        IReadOnlyList<double>? weights = null, TSimilitude? start = null)
    {
        CheckGroup();

        return Fit(new DirectedResiduals(Points(points), null, Points(planePoints), Units(planeNormals),
            Weights(weights, points.Count, planePoints.Count, planeNormals.Count), 1, false), start);
    }

    /// <summary>
    /// Moves lines to lines. The residuals are the vector from the target line to the moved source point, and the difference of
    /// the unit directions times the root of <paramref name="directionWeight"/>. The directions have an orientation.
    /// </summary>
    public TransformationFitResult<TSimilitude> FitLines(
        IReadOnlyList<RealVector> sourcePoints, IReadOnlyList<RealVector> sourceDirections,
        IReadOnlyList<RealVector> targetPoints, IReadOnlyList<RealVector> targetDirections,
        IReadOnlyList<double>? weights = null, double directionWeight = 1, TSimilitude? start = null)
        => FitDirected(sourcePoints, sourceDirections, targetPoints, targetDirections, weights, directionWeight, true, start);

    /// <summary>
    /// Moves hyperplanes to hyperplanes. The residuals are the distance from the moved source point to the target plane, and the
    /// difference of the unit normals times the root of <paramref name="normalWeight"/>. The normals have an orientation.
    /// </summary>
    public TransformationFitResult<TSimilitude> FitPlanes(
        IReadOnlyList<RealVector> sourcePoints, IReadOnlyList<RealVector> sourceNormals,
        IReadOnlyList<RealVector> targetPoints, IReadOnlyList<RealVector> targetNormals,
        IReadOnlyList<double>? weights = null, double normalWeight = 1, TSimilitude? start = null)
        => FitDirected(sourcePoints, sourceNormals, targetPoints, targetNormals, weights, normalWeight, false, start);

    /// <summary>Moves spheres to spheres. The residuals are the differences of the centres and of the radii.</summary>
    public TransformationFitResult<TSimilitude> FitSpheres(
        IReadOnlyList<RealVector> sourceCenters, IReadOnlyList<double> sourceRadii,
        IReadOnlyList<RealVector> targetCenters, IReadOnlyList<double> targetRadii,
        IReadOnlyList<double>? weights = null, TSimilitude? start = null)
    {
        if (sourceRadii.Concat(targetRadii).Any(r => !(r >= 0)))
            throw new ArgumentException("A radius must not be negative.");

        return Fit(new SphereResiduals(Points(sourceCenters), sourceRadii.ToArray(), Points(targetCenters), targetRadii.ToArray(),
            Weights(weights, sourceCenters.Count, sourceRadii.Count, targetCenters.Count, targetRadii.Count)), start);
    }

    private TransformationFitResult<TSimilitude> FitDirected(
        IReadOnlyList<RealVector> x, IReadOnlyList<RealVector> d, IReadOnlyList<RealVector> y, IReadOnlyList<RealVector> e,
        IReadOnlyList<double>? weights, double directionWeight, bool isLine, TSimilitude? start)
    {
        CheckGroup();

        return Fit(new DirectedResiduals(Points(x), Units(d), Points(y), Units(e), Weights(weights, x.Count, d.Count, y.Count, e.Count),
            directionWeight, isLine), start);
    }

    private void CheckGroup()
    {
        if (Group == TransformationGroup.Conformal)
            throw new InvalidOperationException("A conformal map does not keep lines and planes.");
    }

    private RealVector[] Points(IReadOnlyList<RealVector> x)
        => x.Count > 0 && x.All(v => v.Count == _n) ? x.ToArray() : throw new ArgumentException($"Expected vectors with {_n} components.");

    private RealVector[] Units(IReadOnlyList<RealVector> x)
        => Points(x).Select(v => v.L2Norm() > 0 ? v / v.L2Norm() : throw new ArgumentException("A direction must not be zero.")).ToArray();

    private static double[] Weights(IReadOnlyList<double>? weights, params int[] counts)
    {
        if (counts.Any(c => c != counts[0]))
            throw new ArgumentException("The source and the target need the same number of objects.");

        var w = weights?.ToArray() ?? Enumerable.Repeat(1d, counts[0]).ToArray();
        if (w.Length != counts[0] || w.Any(x => !(x >= 0)) || !w.Any(x => x > 0))
            throw new ArgumentException("Expected one weight for each pair, at least one of them positive.");

        return w;
    }

    private TransformationFitResult<TSimilitude> Fit(FitResiduals residuals, TSimilitude? start)
    {
        // Coordinates near the origin with size 1 keep the equations well conditioned.
        var zero = new DenseVector(_n);
        var (sourceOrigin, targetOrigin, unit) = ((RealVector)zero, (RealVector)zero, 1d);
        if (Group is TransformationGroup.Rigid or TransformationGroup.Similarity or TransformationGroup.Conformal)
        {
            (sourceOrigin, targetOrigin, var spread) = residuals.GetCenters();
            if (spread > 1e-8 * (1 + targetOrigin.L2Norm())) unit = spread;
        }

        var identity = DenseMatrix.CreateIdentity(_n);
        var local = TransformationMap.OfMotion(new EuclideanMotion(identity, -sourceOrigin / unit, 1 / unit));
        var back = TransformationMap.OfMotion(new EuclideanMotion(identity, targetOrigin, unit));
        residuals.Localize(sourceOrigin, targetOrigin, unit);
        var starts = start is null
            ? residuals.GetStarts(Group)
            : [TransformationMap.Adjoint(back) * ToMatrix(start) * TransformationMap.Adjoint(local)];
        var size = residuals.Size;
        RealMatrix? turn = null;
        if (_prior is not null)
        {
            if (start is null)
                starts = [.. starts, TransformationMap.Adjoint(back) * ToMatrix(_prior.Mean) * TransformationMap.Adjoint(local)];
            size = Math.Sqrt(size * size + _prior.Dimension / (unit * unit));
            // The generators of the steps in the coordinates of the world.
            turn = _prior.GetCoordinates(_fields.Select(f => f with { Linear = unit * f.Linear - f.Angular * targetOrigin - f.Scale * targetOrigin }));
        }

        (RealVector, RealMatrix?) Evaluate(RealMatrix m, bool withRates)
        {
            var result = residuals.Evaluate(m, withRates ? _fields : null);

            return _prior is null ? result : _prior.Join(result, ToVersor(back * m * local), withRates ? turn : null, 1 / unit);
        }

        var best = GetBest(Evaluate, Move, starts, size);

        return new TransformationFitResult<TSimilitude>(ToVersor(back * best.State * local), unit * best.Residuals, best.Iterations, best.IsConverged);
    }

    private TSimilitude ToVersor(RealMatrix map)
        => Group == TransformationGroup.Conformal ? _space.OfNullMatrix(map) : _space.OfMotion(TransformationMap.ToMotion(map));

    private RealMatrix ToMatrix(TSimilitude versor)
        => Group == TransformationGroup.Conformal ? _space.ToNullMatrix(versor) : TransformationMap.OfMotion(_space.ToMotion(versor));

    private RealMatrix Move(RealMatrix map, RealVector step)
    {
        var m = TransformationMap.Exp(TransformationMap.Combine(_fields, step)) * map;
        if (Group != TransformationGroup.Conformal) return m;

        // A map that moves some points nearly to infinity has large entries, and it cannot be stored accurately.
        if (!(m.FrobeniusNorm() <= 1e5))
            throw new ArgumentException("The step leaves the maps that can be stored.");

        // A Newton step to the nearest matrix that keeps the metric removes the rounding errors.
        return m + 0.5 * m * (DenseMatrix.CreateIdentity(_n + 2) - TransformationMap.Adjoint(m) * m);
    }

    private LeastSquaresResult<TState> GetBest<TState>(
        Func<TState, bool, (RealVector, RealMatrix?)> evaluate, Func<TState, RealVector, TState> move, IReadOnlyList<TState> starts, double size)
    {
        if (starts.Count > StartCount)
            starts = starts.OrderBy(x => evaluate(x, false).Item1.L2Norm()).Take(Math.Max(1, StartCount)).ToArray();

        LeastSquaresResult<TState>? best = null;
        foreach (var start in starts)
        {
            var result = LeastSquares.Minimize(evaluate, move, start, Options, size);
            if (best is null || !double.IsFinite(best.Error) || result.Error < best.Error * (1 - 1e-12)) best = result;
            if (best.IsConverged && best.Error <= 1e-13 * size) break;
        }

        return best!;
    }

    // ----------------------------------------------------------------------------------------------- own functions

    /// <summary>Minimises the sum of the squares of the components of the vectors that a function of the versor returns.</summary>
    /// <param name="residuals">
    /// The function. It gets the versor with its rates, and the methods of the geometric space accept what follows from it.
    /// </param>
    /// <param name="start">A first transformation, or null for several starts.</param>
    public TransformationFitResult<TSimilitude> FitFunction(
        Func<SimilitudeTangent<TSubspace, TBivector, TSimilitude>, IEnumerable<EuclideanVectorTangent>> residuals, TSimilitude? start = null)
        => FitFunction(versor => residuals(versor).SelectMany(v => Enumerable.Range(0, v.Dimensions).Select(i => v[i])), start);

    /// <summary>Minimises the sum of the squares of the numbers that a function of the versor returns.</summary>
    /// <param name="residuals">
    /// The function. It gets the versor with its rates, and the methods of the geometric space accept what follows from it.
    /// </param>
    /// <param name="start">A first transformation, or null for several starts.</param>
    public TransformationFitResult<TSimilitude> FitFunction(
        Func<SimilitudeTangent<TSubspace, TBivector, TSimilitude>, IEnumerable<Float64ScalarJet>> residuals, TSimilitude? start = null)
    {
        (RealVector, RealMatrix?) Evaluate(TSimilitude versor, bool withRates)
        {
            var numbers = residuals(_space.WithFields(versor, _fields)).ToArray();

            (RealVector, RealMatrix?) result = (DenseVector.Create(numbers.Length, i => numbers[i].Value),
                withRates ? DenseMatrix.Create(numbers.Length, _fields.Length, (i, j) => numbers[i].Derivative(j + 1)) : null);

            return _prior is null ? result : _prior.Join(result, versor, withRates ? DenseMatrix.CreateIdentity(_fields.Length) : null, 1);
        }

        TSimilitude Step(TSimilitude versor, RealVector step)
        {
            var tangent = _space.WithFields(versor, [TransformationMap.Combine(_fields, step)]);
            var space = tangent.Space;

            return space.Compose(space.Exp(space.Bivector(tangent.W[0])), versor);
        }

        var zero = new DenseVector(_n);
        TSimilitude[] starts = start is not null ? [start]
            : Group == TransformationGroup.Translation ? [_space.OfMotion(new EuclideanMotion(DenseMatrix.CreateIdentity(_n), zero))]
            : TransformationMap.GetRotations(_n).Select(r => _space.OfMotion(new EuclideanMotion(r, zero))).ToArray();
        if (start is null && _prior is not null) starts = [.. starts, _prior.Mean];
        var size = starts.Max(x => Evaluate(x, false).Item1.L2Norm());
        var best = GetBest(Evaluate, Step, starts, size);

        return new TransformationFitResult<TSimilitude>(best.State, best.Residuals, best.Iterations, best.IsConverged);
    }
}

/// <summary>The residuals of an uncertain estimate in a fit.</summary>
internal sealed class FitPrior<TSubspace, TBivector, TSimilitude>(
    MotorStates<TSubspace, TBivector, TSimilitude> states, TSimilitude mean, RealMatrix factor)
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    public TSimilitude Mean => mean;

    public int Dimension => factor.RowCount;

    /// <summary>The coordinates of velocity fields of the world, as columns.</summary>
    public RealMatrix GetCoordinates(IEnumerable<VelocityField> fields)
        => DenseMatrix.OfColumns(fields.Select(f => states.GetChange(new RigidVelocity(f.Linear, f.Angular, f.Scale))));

    /// <summary>Adds the error of the estimate to residuals.</summary>
    /// <param name="residuals">The residuals and their derivatives.</param>
    /// <param name="versor">The transformation.</param>
    /// <param name="steps">The velocities of the steps in the world as columns, or null if no derivative is needed.</param>
    /// <param name="scale">The factor of the residuals.</param>
    public (RealVector, RealMatrix?) Join((RealVector, RealMatrix?) residuals, TSimilitude versor, RealMatrix? steps, double scale)
    {
        if (Dimension == 0) return residuals;

        var d = states.Difference(mean, versor);
        RealVector r = DenseVector.OfEnumerable(residuals.Item1.Concat(scale * (factor * d)));
        if (steps is null) return (r, null);

        if (states.Side == ErrorSide.Body) steps = states.GetAdjoint(states.Space.Inverse(versor)) * steps;

        return (r, residuals.Item2!.Stack(scale * (factor * states.GetMoveDerivative(mean, d).Solve(steps))));
    }
}

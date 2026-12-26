using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using static NuGA.NET.QuadraticSpaces.Calculus.CalculusMatrices;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>Creates the state spaces of subspaces.</summary>
public static class SubspaceStates
{
    /// <summary>The subspaces of one dimension in a space with a positive definite metric.</summary>
    public static SubspaceStates<TSubspace, TBivector, TSimilitude> Create<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space, int subspaceDimension)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        => new(space.GetCalculus(), subspaceDimension);

    /// <summary>The subspaces of one dimension together with the velocity with which they turn.</summary>
    public static SubspaceMotionStates<TSubspace, TBivector, TSimilitude> CreateWithVelocity<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space, int subspaceDimension)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        => new(Create(space, subspaceDimension));
}

/// <summary>The subspaces of one dimension in a space with a positive definite metric.</summary>
/// <remarks>
/// A change is a tangent bivector. Its coordinates are the angles from each vector of an orthonormal basis of the subspace to each
/// vector of an orthonormal basis of the complement. The bases belong to the blade object, so two covariances can be compared
/// only for the same blade.
/// </remarks>
public sealed class SubspaceStates<TSubspace, TBivector, TSimilitude> : StateSpace<TSubspace, SubspaceTangent<TSubspace, TBivector, TSimilitude>>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    private readonly int _n, _k;

    internal SubspaceStates(QuadraticSpaceCalculus<TSubspace, TBivector, TSimilitude> calculus, int subspaceDimension)
    {
        (Calculus, _n, _k) = (calculus, calculus.Space.Dimensions, subspaceDimension);
        if (!(_k > 0 && _k < _n))
            throw new ArgumentException("The subspace must have a dimension between 0 and the dimension of the space.");

        calculus.EuclideanCoordinates();
    }

    internal QuadraticSpaceCalculus<TSubspace, TBivector, TSimilitude> Calculus { get; }

    /// <inheritdoc />
    public override int Dimension => _k * (_n - _k);

    internal int Codimension => _n - _k;

    /// <inheritdoc />
    public override TSubspace Check(TSubspace x) => Calculus.Space.Basis(x).ColumnCount == _k && Calculus.Space.Weight(x) != 0
        ? x : throw new ArgumentException($"Expected a subspace of dimension {_k}.");

    /// <summary>Orthonormal bases of a subspace and of its complement, in Euclidean coordinates.</summary>
    internal (RealMatrix Q, RealMatrix Across) GetBases(TSubspace x)
    {
        var q = Calculus.GetFrame(Calculus.Space.Basis(x), [], 1).Q;

        return (q, Complement(q));
    }

    /// <summary>The generators of the tangent bivectors with the columns of a matrix as coordinates, in Euclidean coordinates.</summary>
    internal RealMatrix[] GetGenerators(TSubspace x, RealMatrix rates)
    {
        var (q, across) = GetBases(x);

        return rates.EnumerateColumns().Select(d =>
        {
            var half = (across * DenseMatrix.Create(_n - _k, _k, (i, j) => d[i * _k + j])).TransposeAndMultiply(q);

            return half - half.Transpose();
        }).ToArray();
    }

    internal RealMatrix ReadGenerators(TSubspace x, RealMatrix[] generators)
    {
        var (q, across) = GetBases(x);

        return ReadFrame(generators.Select(w => across.TransposeThisAndMultiply(w * q)).ToArray());
    }

    private RealMatrix ReadFrame(RealMatrix[] h) => DenseMatrix.Create(Dimension, h.Length, (i, p) => h[p][i / _k, i % _k]);

    /// <summary>The tangent bivector with the given coordinates.</summary>
    public TBivector GetBivector(TSubspace x, RealVector change) => ToBivector(GetGenerators(x, change.ToColumnMatrix())[0]);

    internal TBivector ToBivector(RealMatrix generator) => Calculus.Space.Bivector(Calculus.FromEuclidean(generator));

    internal RealMatrix ToGenerator(TBivector bivector) => Calculus.ToEuclidean(Calculus.Space.Coefficients(bivector));

    /// <summary>The coordinates of the tangent part of a bivector.</summary>
    public RealVector GetCoordinates(TSubspace x, TBivector bivector) => ReadGenerators(x, [ToGenerator(bivector)]).Column(0);

    /// <inheritdoc />
    public override TSubspace Move(TSubspace x, RealVector change) => Calculus.GeodesicExponential(x, GetBivector(x, change));

    /// <inheritdoc />
    public override RealVector Difference(TSubspace x, TSubspace y) => GetCoordinates(x, Calculus.GeodesicLogarithm(x, y));

    /// <inheritdoc />
    public override SubspaceTangent<TSubspace, TBivector, TSimilitude> WithRates(TSubspace x, RealMatrix rates)
    {
        var (q, _) = GetBases(x);
        var n = GetGenerators(x, rates).Select(w => w * q);
        if (Calculus.EuclideanCoordinates() is var (factor, inverse))
        {
            // The basis is F⁻¹·q·r with the triangular matrix r of the change of basis.
            var basis = Calculus.Space.Basis(x);
            var r = q.TransposeThisAndMultiply(factor * basis);
            n = n.Select(d =>
            {
                var y = inverse * d * r;

                return y - basis * basis.TransposeThisAndMultiply(y);
            });
        }

        return new(Calculus.Space, x, new double[rates.ColumnCount], n.ToArray());
    }

    /// <inheritdoc />
    public override (TSubspace Value, RealMatrix Rates) ReadRates(SubspaceTangent<TSubspace, TBivector, TSimilitude> x)
    {
        var n = Calculus.GetFrame(Calculus.Space.Basis(x.Value), x.N, 1).N;
        var across = GetBases(x.Value).Across;

        return (x.Value, ReadFrame(n.Select(across.TransposeThisAndMultiply).ToArray()));
    }

    internal BivectorTangent<TSubspace, TBivector, TSimilitude> GetDirection(TSubspace x, RealVector change, RealMatrix rates)
        => new(Calculus.Space, GetBivector(x, change), GetGenerators(x, rates).Select(Calculus.FromEuclidean).ToArray());

    /// <summary>The rates of the coordinates of a tangent bivector at a subspace that moves. The bases turn with the subspace.</summary>
    internal RealMatrix GetCovariantRates(TSubspace x, RealMatrix[] turns, BivectorTangent<TSubspace, TBivector, TSimilitude> bivector)
    {
        var w = ToGenerator(bivector.Value);

        return ReadGenerators(x, bivector.D.Select((d, p) => Calculus.ToEuclidean(d) - (turns[p] * w - w * turns[p])).ToArray());
    }

    /// <inheritdoc />
    public override RealMatrix GetMoveDerivative(TSubspace x, RealVector change)
        => ReadRates(Calculus.GeodesicExponential(Constant(x, Dimension), GetDirection(x, change, Identity(Dimension)))).Rates;

    /// <summary>The matrix that takes the coordinates at a blade x to those at another blade y of the same subspace.</summary>
    internal RealMatrix GetFrameChange(TSubspace x, TSubspace y)
    {
        var ((q, across), (q2, across2)) = (GetBases(x), GetBases(y));

        return across2.TransposeThisAndMultiply(across).KroneckerProduct(q2.TransposeThisAndMultiply(q));
    }

    internal override RealMatrix GetMoveDerivativeAt(TSubspace x, RealVector change, TSubspace end)
        => GetFrameChange(Move(x, change), end) * GetMoveDerivative(x, change);

    /// <summary>The blade with the orientation of a reference blade.</summary>
    internal SubspaceTangent<TSubspace, TBivector, TSimilitude> Align(SubspaceTangent<TSubspace, TBivector, TSimilitude> x, TSubspace reference)
    {
        var space = Calculus.Space;
        var (q, _, sign) = Calculus.GetFrame(space.Basis(reference), [], space.Weight(reference));
        var (q2, _, sign2) = Calculus.GetFrame(space.Basis(x.Value), [], space.Weight(x.Value));

        return q.TransposeThisAndMultiply(q2).Determinant() * sign * sign2 >= 0 ? x : -x;
    }

    /// <summary>Makes the measurements of a subspace for a filter.</summary>
    public SubspaceMeasurements<TSubspace, SubspaceTangent<TSubspace, TBivector, TSimilitude>, TSubspace, TBivector, TSimilitude> Measurements
        => new(this, x => x);

    internal SubspaceTangent<TSubspace, TBivector, TSimilitude> Constant(TSubspace x, int count)
        => new(Calculus.Space, x, new double[count], Enumerable.Range(0, count).Select(_ => (RealMatrix)Zeros(_n, _k)).ToArray());

    /// <inheritdoc />
    public override RealMatrix GetStartDerivative(TSubspace x, RealVector change)
    {
        var one = Identity(Dimension);
        var log = Calculus.GeodesicLogarithm(WithRates(x, one), Constant(Move(x, change), Dimension));

        return GetCovariantRates(x, GetGenerators(x, one), log);
    }
}

/// <summary>A subspace and the velocity with which it turns, as a pair of a blade and a tangent bivector.</summary>
/// <remarks>
/// Both parts of a change have the coordinates of <see cref="SubspaceStates{TSubspace,TBivector,TSimilitude}"/>. The velocity
/// follows the subspace by parallel transport.
/// </remarks>
public sealed class SubspaceMotionStates<TSubspace, TBivector, TSimilitude>
    : StateSpace<(TSubspace Subspace, TBivector Velocity),
        (SubspaceTangent<TSubspace, TBivector, TSimilitude> Subspace, BivectorTangent<TSubspace, TBivector, TSimilitude> Velocity)>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    private readonly int _half;

    internal SubspaceMotionStates(SubspaceStates<TSubspace, TBivector, TSimilitude> subspaces) => (Subspaces, _half) = (subspaces, subspaces.Dimension);

    /// <summary>The kind of the subspace.</summary>
    public SubspaceStates<TSubspace, TBivector, TSimilitude> Subspaces { get; }

    private QuadraticSpaceCalculus<TSubspace, TBivector, TSimilitude> Calculus => Subspaces.Calculus;

    /// <inheritdoc />
    public override int Dimension => 2 * _half;

    /// <inheritdoc />
    public override (TSubspace Subspace, TBivector Velocity) Check((TSubspace Subspace, TBivector Velocity) x)
        => (Subspaces.Check(x.Subspace), Tangent(x.Subspace, x.Velocity));

    private TBivector Tangent(TSubspace x, TBivector v) => Subspaces.GetBivector(x, Subspaces.GetCoordinates(x, v));

    private (RealVector, RealVector) Split(RealVector d) => (d.SubVector(0, _half), d.SubVector(_half, _half));

    /// <inheritdoc />
    public override (TSubspace Subspace, TBivector Velocity) Move((TSubspace Subspace, TBivector Velocity) x, RealVector change)
    {
        var (d, u) = Split(change);
        var way = Subspaces.GetBivector(x.Subspace, d);
        var end = Calculus.GeodesicExponential(x.Subspace, way);
        var velocity = Subspaces.ToBivector(Subspaces.ToGenerator(x.Velocity) + Subspaces.GetGenerators(x.Subspace, u.ToColumnMatrix())[0]);

        return (end, Tangent(end, Calculus.ParallelTransport(x.Subspace, way, velocity)));
    }

    /// <inheritdoc />
    public override RealVector Difference((TSubspace Subspace, TBivector Velocity) x, (TSubspace Subspace, TBivector Velocity) y)
    {
        var back = Calculus.ParallelTransport(y.Subspace, Calculus.GeodesicLogarithm(y.Subspace, x.Subspace), y.Velocity);

        return DenseVector.OfEnumerable(Subspaces.Difference(x.Subspace, y.Subspace)
            .Concat(Subspaces.GetCoordinates(x.Subspace, back) - Subspaces.GetCoordinates(x.Subspace, x.Velocity)));
    }

    /// <inheritdoc />
    public override (SubspaceTangent<TSubspace, TBivector, TSimilitude> Subspace, BivectorTangent<TSubspace, TBivector, TSimilitude> Velocity) WithRates(
        (TSubspace Subspace, TBivector Velocity) x, RealMatrix rates)
    {
        var d = rates.SubMatrix(0, _half, 0, rates.ColumnCount);
        var w = Subspaces.ToGenerator(x.Velocity);
        var turns = Subspaces.GetGenerators(x.Subspace, d);
        var more = Subspaces.GetGenerators(x.Subspace, rates.SubMatrix(_half, _half, 0, rates.ColumnCount));

        return (Subspaces.WithRates(x.Subspace, d), new(Calculus.Space, x.Velocity,
            turns.Select((t, p) => Calculus.FromEuclidean(more[p] + t * w - w * t)).ToArray()));
    }

    /// <inheritdoc />
    public override ((TSubspace Subspace, TBivector Velocity) Value, RealMatrix Rates) ReadRates(
        (SubspaceTangent<TSubspace, TBivector, TSimilitude> Subspace, BivectorTangent<TSubspace, TBivector, TSimilitude> Velocity) x)
    {
        var (value, d) = Subspaces.ReadRates(x.Subspace);
        var u = Subspaces.GetCovariantRates(value, Subspaces.GetGenerators(value, d), x.Velocity);

        return ((value, x.Velocity.Value), d.Stack(u));
    }

    /// <inheritdoc />
    public override RealMatrix GetMoveDerivative((TSubspace Subspace, TBivector Velocity) x, RealVector change)
    {
        var ((d, u), one) = (Split(change), Identity(Dimension));
        var start = Subspaces.Constant(x.Subspace, Dimension);
        var way = Subspaces.GetDirection(x.Subspace, d, one.SubMatrix(0, _half, 0, Dimension));
        var velocity = Subspaces.GetDirection(x.Subspace, u, one.SubMatrix(_half, _half, 0, Dimension)) + x.Velocity;

        return ReadRates((Calculus.GeodesicExponential(start, way), Calculus.ParallelTransport(start, way, velocity))).Rates;
    }

    internal override RealMatrix GetMoveDerivativeAt(
        (TSubspace Subspace, TBivector Velocity) x, RealVector change, (TSubspace Subspace, TBivector Velocity) end)
    {
        var turn = Subspaces.GetFrameChange(Subspaces.Move(x.Subspace, Split(change).Item1), end.Subspace);

        return FilterMatrices.BlockDiagonal([turn, turn]) * GetMoveDerivative(x, change);
    }

    /// <summary>Makes the measurements of the subspace for a filter.</summary>
    public SubspaceMeasurements<(TSubspace Subspace, TBivector Velocity),
        (SubspaceTangent<TSubspace, TBivector, TSimilitude> Subspace, BivectorTangent<TSubspace, TBivector, TSimilitude> Velocity),
        TSubspace, TBivector, TSimilitude> Measurements => new(Subspaces, x => x.Subspace);

    /// <inheritdoc />
    public override RealMatrix GetStartDerivative((TSubspace Subspace, TBivector Velocity) x, RealVector change)
    {
        var (end, velocity) = Move(x, change);
        var one = Identity(_half);
        var fixedEnd = Subspaces.Constant(end, _half);
        var log = Calculus.GeodesicLogarithm(fixedEnd, Subspaces.WithRates(x.Subspace, one));
        var back = Calculus.ParallelTransport(fixedEnd, log, fixedEnd.Constant(velocity));
        var result = new DenseMatrix(Dimension, Dimension);
        result.SetSubMatrix(0, 0, Subspaces.GetStartDerivative(x.Subspace, Split(change).Item1));
        result.SetSubMatrix(_half, 0, Subspaces.GetCovariantRates(x.Subspace, Subspaces.GetGenerators(x.Subspace, one), back));
        result.SetSubMatrix(_half, _half, -one);

        return result;
    }
}

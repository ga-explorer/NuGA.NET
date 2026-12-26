using MathNet.Numerics.LinearAlgebra.Double;
using MathNet.Numerics.LinearAlgebra.Factorization;
using NuGA.NET.Scalars;
using static NuGA.NET.QuadraticSpaces.Calculus.CalculusMatrices;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

/// <remarks>
/// The direction of a geodesic between subspaces is a bivector W: the curve exp(tW)·A·exp(−tW) turns the blade A along the
/// shortest path. Such a bivector is tangent at A, which means that each of its planes has one vector in A and one vector
/// orthogonal to A. The geodesics need a positive definite metric, and they use the metric of the space. The methods Slerp and
/// GetKarcherMean of the library use the Euclidean metric of the coordinates, and so do their derivatives.
/// </remarks>
public sealed partial class QuadraticSpaceCalculus<TSubspace, TBivector, TSimilitude>
{
    /// <summary>F and F⁻¹ with FᵀF = M, or null for the metric 1. In the coordinates F·x the metric is Euclidean.</summary>
    private (RealMatrix Factor, RealMatrix Inverse)? _euclideanCoordinates;

    private bool _hasEuclideanCoordinates;

    internal (RealMatrix Factor, RealMatrix Inverse)? EuclideanCoordinates()
    {
        if (_hasEuclideanCoordinates) return _euclideanCoordinates;
        if (!_space.IsPositiveDefinite)
            throw new InvalidOperationException("The geodesics between subspaces need a positive definite metric.");
        if (!_space.IsEuclidean && !_space.Metric.Equals(Identity(N)))
        {
            var factor = _space.Metric.Cholesky().Factor.Transpose();
            _euclideanCoordinates = (factor, factor.Inverse());
        }

        _hasEuclideanCoordinates = true;

        return _euclideanCoordinates;
    }

    /// <summary>An orthonormal basis of a blade in Euclidean coordinates, its rates, and the sign of its orientation.</summary>
    internal (RealMatrix Q, RealMatrix[] N, double Sign) GetFrame(RealMatrix q, RealMatrix[] n, double weight)
    {
        var sign = weight < 0 ? -1d : 1d;
        if (EuclideanCoordinates() is not var (factor, _) || q.ColumnCount == 0) return (q, n, sign);

        var qr = (factor * q).QR(QRMethod.Thin);
        var (basis, inverse) = (qr.Q, qr.R.Inverse());

        return (basis, n.Select(x =>
        {
            var y = factor * x * inverse;

            return y - basis * basis.TransposeThisAndMultiply(y);
        }).ToArray(), qr.R.Determinant() < 0 ? -sign : sign);
    }

    private (RealMatrix Q, RealMatrix[] N, double Sign) GetFrame(SubspaceTangent<TSubspace, TBivector, TSimilitude> a)
        => GetFrame(_space.Basis(a.Value), a.N, _space.Weight(a.Value));

    internal RealMatrix ToEuclidean(RealMatrix w)
        => EuclideanCoordinates() is var (factor, _) ? (factor * w).TransposeAndMultiply(factor) : w;

    internal RealMatrix FromEuclidean(RealMatrix w)
        => EuclideanCoordinates() is var (_, inverse) ? (inverse * w).TransposeAndMultiply(inverse) : w;

    private BivectorTangent<TSubspace, TBivector, TSimilitude> FromEuclidean(RealMatrix w, IEnumerable<RealMatrix> rates)
        => new(_space, _space.Bivector(FromEuclidean(w)), rates.Select(FromEuclidean).ToArray());

    private SubspaceTangent<TSubspace, TBivector, TSimilitude> Lift(TSubspace a) => new(_space, a, [], []);

    private BivectorTangent<TSubspace, TBivector, TSimilitude> Lift(TBivector b) => new(_space, b, []);

    /// <summary>P·W·(1 − P) + (1 − P)·W·P for the projection P onto the span of Q, and its rates.</summary>
    private (RealMatrix W, RealMatrix[] D) TangentPart(RealMatrix q, RealMatrix[] n, BivectorTangent<TSubspace, TBivector, TSimilitude> b)
    {
        if (q.ColumnCount == 0) return (Zeros(N, N), n.Select(_ => (RealMatrix)Zeros(N, N)).ToArray());

        var w = ToEuclidean(_space.Coefficients(b.Value));
        var projection = q.TransposeAndMultiply(q);
        var half = w * projection;
        var part = half - projection * half;

        return (part - part.Transpose(), n.Select((x, p) =>
        {
            var dp = x.TransposeAndMultiply(q);
            dp += dp.Transpose();
            var rate = ToEuclidean(b.D[p]) * projection + w * dp;
            rate -= projection * rate + dp * half;

            return rate - rate.Transpose();
        }).ToArray());
    }

    /// <summary>The part of a bivector that turns a blade: a bivector that is tangent at the blade.</summary>
    /// <param name="start">The blade.</param>
    /// <param name="change">The bivector.</param>
    public BivectorTangent<TSubspace, TBivector, TSimilitude> TangentBivector(
        SubspaceTangent<TSubspace, TBivector, TSimilitude> start, BivectorTangent<TSubspace, TBivector, TSimilitude> change)
    {
        start.Check(change);
        var (q, n, _) = GetFrame(start);
        var (w, d) = TangentPart(q, n, change);

        return FromEuclidean(w, d);
    }

    /// <summary>The part of a bivector that turns a blade: a bivector that is tangent at the blade.</summary>
    public TBivector TangentBivector(TSubspace start, TBivector change) => TangentBivector(Lift(start), Lift(change)).Value;

    /// <summary>The rate of a blade as a bivector that is tangent at the blade. The rate of the weight has no influence.</summary>
    public TBivector TangentBivector(QuadraticSubspaceRate rate)
    {
        if (rate.Basis.ColumnCount == 0) return _space.Bivector(Zeros(N, N));
        var (q, n, _) = GetFrame(rate.Basis, [rate.N], rate.Weight);
        var half = n[0].TransposeAndMultiply(q);

        return _space.Bivector(FromEuclidean(half - half.Transpose()));
    }

    /// <summary>
    /// The tangent bivector W at a blade for which exp(W) turns its span to the span of another blade. The planes of W are the
    /// principal planes of the subspaces, and their angles are the principal angles.
    /// </summary>
    /// <remarks>The weights have no influence, but both blades need the same orientation.</remarks>
    /// <exception cref="ArgumentException">
    /// The dimensions or the orientations differ, or a principal angle is a right angle, where the shortest geodesic is not unique.
    /// </exception>
    public BivectorTangent<TSubspace, TBivector, TSimilitude> GeodesicLogarithm(
        SubspaceTangent<TSubspace, TBivector, TSimilitude> start, SubspaceTangent<TSubspace, TBivector, TSimilitude> target)
    {
        start.Check(target);
        if (start.Grade != target.Grade)
            throw new ArgumentException("A geodesic needs two subspaces with the same dimension.");
        var (q, n, sign) = GetFrame(start);
        var (q2, n2, sign2) = GetFrame(target);
        var isWhole = start.Grade == 0 || start.Grade == N;
        var log = isWhole ? null : new SubspaceLogarithm(q, q2);
        var isSame = log?.IsSameOrientation ?? (start.Grade == 0 || q.Determinant() * q2.Determinant() > 0);
        if (isSame != (sign == sign2))
            throw new ArgumentException("The blades have opposite orientations. Use the negative of one of them.");

        return log is null
            ? FromEuclidean(Zeros(N, N), n.Select(_ => Zeros(N, N)))
            : FromEuclidean(log.Generator, n.Select((x, p) => log.GeneratorRate(x, n2[p])));
    }

    /// <inheritdoc cref="GeodesicLogarithm(SubspaceTangent{TSubspace,TBivector,TSimilitude},SubspaceTangent{TSubspace,TBivector,TSimilitude})"/>
    public TBivector GeodesicLogarithm(TSubspace start, TSubspace target) => GeodesicLogarithm(Lift(start), Lift(target)).Value;

    /// <summary>The blade exp(W)·A·exp(−W) at the end of the geodesic from A, where W is the tangent part of the direction.</summary>
    /// <param name="start">The blade A.</param>
    /// <param name="direction">The direction.</param>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> GeodesicExponential(
        SubspaceTangent<TSubspace, TBivector, TSimilitude> start, BivectorTangent<TSubspace, TBivector, TSimilitude> direction)
        => TangentBivector(start, direction).Exp().MapSubspace(start);

    /// <summary>The blade exp(W)·A·exp(−W) at the end of the geodesic from A, where W is the tangent part of the direction.</summary>
    public TSubspace GeodesicExponential(TSubspace start, TBivector direction)
        => _space.MapSubspace(_space.Exp(TangentBivector(start, direction)), start);

    /// <summary>
    /// A tangent bivector after its parallel transport along the geodesic from a blade, which ends at
    /// <see cref="GeodesicExponential(TSubspace,TBivector)"/>.
    /// </summary>
    /// <param name="start">The blade at which the geodesic starts.</param>
    /// <param name="direction">The direction of the geodesic.</param>
    /// <param name="moved">The bivector to transport. Only its tangent part is used.</param>
    public BivectorTangent<TSubspace, TBivector, TSimilitude> ParallelTransport(
        SubspaceTangent<TSubspace, TBivector, TSimilitude> start, BivectorTangent<TSubspace, TBivector, TSimilitude> direction,
        BivectorTangent<TSubspace, TBivector, TSimilitude> moved)
        => TangentBivector(start, direction).Exp().MapBivector(TangentBivector(start, moved));

    /// <inheritdoc cref="ParallelTransport(SubspaceTangent{TSubspace,TBivector,TSimilitude},BivectorTangent{TSubspace,TBivector,TSimilitude},BivectorTangent{TSubspace,TBivector,TSimilitude})"/>
    public TBivector ParallelTransport(TSubspace start, TBivector direction, TBivector moved)
        => _space.MapBivector(_space.Exp(TangentBivector(start, direction)), TangentBivector(start, moved));

    /// <summary>The curvature of the manifold of subspaces at a blade in the plane of two tangent bivectors.</summary>
    /// <remarks>
    /// The length of a tangent bivector is the root of the sum of the squared angles, so the curvatures are from 0 to 2, and the
    /// lines have the curvature 1.
    /// </remarks>
    /// <exception cref="ArgumentException">The tangent parts of the bivectors are dependent.</exception>
    public Float64ScalarJet SectionalCurvature(
        SubspaceTangent<TSubspace, TBivector, TSimilitude> start, BivectorTangent<TSubspace, TBivector, TSimilitude> a,
        BivectorTangent<TSubspace, TBivector, TSimilitude> b)
    {
        start.Check(a);
        start.Check(b);
        var (q, n, _) = GetFrame(start);
        var ((x, dx), (y, dy)) = (TangentPart(q, n, a), TangentPart(q, n, b));
        static double Dot(RealMatrix u, RealMatrix v) => -0.5 * TraceOfProduct(u, v); // both matrices are skew-symmetric
        var (size, sizeB) = (Dot(x, x), Dot(y, y));
        // The curvature does not change if a multiple of a is added to b, so the factor counts as a constant.
        var factor = size > 0 ? Dot(x, y) / size : 0;
        y -= factor * x;
        var size2 = Dot(y, y);
        if (size == 0 || sizeB == 0 || size2 <= 1e-24 * sizeB)
            throw new ArgumentException("The curvature needs two independent tangent bivectors.");
        var bracket = x * y;
        bracket -= bracket.Transpose(); // (X·Y)ᵀ = Y·X
        var value = Dot(bracket, bracket) / (size * size2);

        return start.Number(value, p =>
        {
            var rate = dy[p] - factor * dx[p];
            var change = dx[p] * y + x * rate;
            change -= change.Transpose();

            return 2 * Dot(bracket, change) / (size * size2) - 2 * value * (Dot(x, dx[p]) / size + Dot(y, rate) / size2);
        });
    }

    /// <inheritdoc cref="SectionalCurvature(SubspaceTangent{TSubspace,TBivector,TSimilitude},BivectorTangent{TSubspace,TBivector,TSimilitude},BivectorTangent{TSubspace,TBivector,TSimilitude})"/>
    public double SectionalCurvature(TSubspace start, TBivector a, TBivector b) => SectionalCurvature(Lift(start), Lift(a), Lift(b)).Value;
}

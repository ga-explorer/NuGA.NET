using MathNet.Numerics.LinearAlgebra.Double;
using MathNet.Numerics.LinearAlgebra.Factorization;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.Scalars;
using static NuGA.NET.QuadraticSpaces.Calculus.CalculusMatrices;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>Creates the calculus of a space.</summary>
public static class QuadraticSpaceCalculus
{
    /// <summary>Derivatives of functions of the vectors, bivectors, blades and similitudes of a quadratic space.</summary>
    public static QuadraticSpaceCalculus<TSubspace, TBivector, TSimilitude> GetCalculus<TSpace, TSubspace, TBivector, TSimilitude>(
        this QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        => new(new QuadraticSpaceFamily<TSpace, TSubspace, TBivector, TSimilitude>((TSpace)space)
        {
            Metric = DenseMatrix.OfMatrix(space.GetMetricMatrix())
        });

    /// <summary>Derivatives of functions of the vectors, bivectors, blades and similitudes of a Grassmann space.</summary>
    public static QuadraticSpaceCalculus<GrassmannSubspace, GrassmannBivector, GrassmannSimilitude> GetCalculus(
        this GrassmannSpace space)
        => new(new GrassmannSpaceFamily(space) { Metric = DenseMatrix.OfMatrix(space.GetMetricMatrix()) });
}

/// <summary>
/// Derivatives of functions of the vectors, bivectors, blades and similitudes of one space. Create it with
/// <see cref="QuadraticSpaceCalculus"/>.
/// </summary>
/// <remarks>
/// The functions receive tangents, which have the methods of the library objects. The derivatives are exact up to rounding,
/// and the cost is polynomial in the dimension. A direction is a vector for vectors, a bivector for bivectors, a
/// <see cref="QuadraticSubspaceRate"/> for blades and a <see cref="QuadraticSimilitudeRate"/> for similitudes. For functions
/// of several variables see <see cref="QuadraticVariable{TValue,TRate,TTangent}.And"/>.
/// </remarks>
public sealed partial class QuadraticSpaceCalculus<TSubspace, TBivector, TSimilitude>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    private readonly SpaceFamily<TSubspace, TBivector, TSimilitude> _space;

    private readonly Lazy<RealMatrix> _inverseMetric;

    internal QuadraticSpaceCalculus(SpaceFamily<TSubspace, TBivector, TSimilitude> space)
    {
        _space = space;
        _inverseMetric = new Lazy<RealMatrix>(space.InverseMetric);
    }

    internal SpaceFamily<TSubspace, TBivector, TSimilitude> Space => _space;

    private int N => _space.Dimensions;

    private RealMatrix InverseMetric(bool isEuclidean)
    {
        if (isEuclidean) return Identity(N);
        if (_space.IsDegenerate)
            throw new InvalidOperationException(
                "A degenerate metric has no reciprocal vectors. Use Differential or Jacobian, or ask for the Euclidean pairing.");

        return _inverseMetric.Value;
    }

    // ------------------------------------------------------------------------------------------------------- rates

    /// <summary>The rate of a blade.</summary>
    /// <param name="blade">The blade.</param>
    /// <param name="relativeWeightRate">ρ = w′/w.</param>
    /// <param name="basisRate">
    /// The n×k matrix with the derivatives of the basis vectors, or null for zero. A part inside the span changes only the
    /// volume, and is added to ρ.
    /// </param>
    public QuadraticSubspaceRate Rate(TSubspace blade, double relativeWeightRate, RealMatrix? basisRate = null)
    {
        var q = _space.Basis(blade);
        var n = basisRate ?? Zeros(q.RowCount, q.ColumnCount);
        if (n.RowCount != q.RowCount || n.ColumnCount != q.ColumnCount)
            throw new ArgumentException($"Expected a basis rate of size {q.RowCount}×{q.ColumnCount}.", nameof(basisRate));
        if (q.ColumnCount == 0) return new QuadraticSubspaceRate(blade, q, _space.Weight(blade), relativeWeightRate, n);
        var inside = q.TransposeThisAndMultiply(n);

        return new QuadraticSubspaceRate(blade, q, _space.Weight(blade), relativeWeightRate + inside.Trace(), n - q * inside);
    }

    /// <summary>The rate of a similitude.</summary>
    /// <param name="similitude">The similitude.</param>
    /// <param name="relativeScaleRate">σ = s′/s.</param>
    /// <param name="bivectorRate">The bivector of the angular velocity, or null for zero.</param>
    public QuadraticSimilitudeRate Rate(TSimilitude similitude, double relativeScaleRate, TBivector? bivectorRate = null)
        => new(similitude, relativeScaleRate, bivectorRate is null ? Zeros(N, N) : _space.Coefficients(bivectorRate));

    /// <summary>The derivative of the similarity matrix s·R of a similitude.</summary>
    public RealMatrix GetSimilarityMatrixRate(QuadraticSimilitudeRate rate)
    {
        var s = (TSimilitude)rate.Point;
        var matrix = _space.Scale(s) * _space.Isometry(s);

        return rate.RelativeScaleRate * matrix + rate.W * (_space.Metric * matrix);
    }

    // --------------------------------------------------------------------------------------------------- variables

    private static TRate Same<TRate>(TRate rate, object point, object value)
        => ReferenceEquals(point, value) ? rate : throw new ArgumentException("The rate belongs to a different object.");

    private static double StepFor(double size, double speed) => speed > 0 ? 0.1 * size / speed : double.PositiveInfinity;

    /// <summary>A vector as a variable.</summary>
    public QuadraticVariable<RealVector, RealVector, VectorTangent<TSubspace, TBivector, TSimilitude>> Variable(RealVector x)
        => new()
        {
            Value = x,
            At = Variable,
            Dimensions = N,
            Tangent = r => new VectorTangent<TSubspace, TBivector, TSimilitude>(_space, x, r.ToArray()),
            FromCoordinates = c => c.Clone(),
            ToCoordinates = r => r.Clone(),
            GradientFromCoordinates = (c, e) => InverseMetric(e) * c,
            Move = (r, t) => (Variable(x + t * r), r),
            Step = r => StepFor(x.InfinityNorm() is > 0 and var size ? size : 1, r.InfinityNorm())
        };

    /// <summary>A bivector as a variable.</summary>
    public QuadraticVariable<TBivector, TBivector, BivectorTangent<TSubspace, TBivector, TSimilitude>> Variable(TBivector b)
        => new()
        {
            Value = b,
            At = Variable,
            Dimensions = N * (N - 1) / 2,
            Tangent = r => new BivectorTangent<TSubspace, TBivector, TSimilitude>(_space, b, r.Select(_space.Coefficients).ToArray()),
            FromCoordinates = c => _space.Bivector(FromUpperEntries(c.ToArray(), N)),
            ToCoordinates = r => DenseVector.OfArray(UpperEntries(_space.Coefficients(r))),
            // The reciprocal blade of e_i ∧ e_j is e^j ∧ e^i.
            GradientFromCoordinates = (c, e) => _space.Bivector(
                -(InverseMetric(e) * FromUpperEntries(c.ToArray(), N)).TransposeAndMultiply(InverseMetric(e))),
            Move = (r, t) => (Variable(_space.Bivector(_space.Coefficients(b) + t * _space.Coefficients(r))), r),
            Step = r => StepFor(Math.Max(1, MaxAbs(_space.Coefficients(b))), MaxAbs(_space.Coefficients(r)))
        };

    /// <summary>A blade as a variable.</summary>
    public QuadraticVariable<TSubspace, QuadraticSubspaceRate, SubspaceTangent<TSubspace, TBivector, TSimilitude>> Variable(TSubspace a)
    {
        var q = _space.Basis(a);
        var k = q.ColumnCount;
        var complement = new Lazy<RealMatrix>(() => CalculusMatrices.Complement(q));

        QuadraticSubspaceRate FromCoordinates(RealVector c)
            => new(a, q, _space.Weight(a), c[0], k == 0 || k == N
                ? Zeros(N, k)
                : complement.Value * DenseMatrix.OfColumnMajor(N - k, k, c.Skip(1).ToArray()));

        return new()
        {
            Value = a,
            At = Variable,
            Dimensions = k * (N - k) + 1,
            Tangent = r => new SubspaceTangent<TSubspace, TBivector, TSimilitude>(_space, a,
                r.Select(x => Same(x, x.Point, a).RelativeWeightRate).ToArray(), r.Select(x => x.N).ToArray()),
            FromCoordinates = FromCoordinates,
            ToCoordinates = r => Same(r, r.Point, a).ToCoordinates(),
            GradientFromCoordinates = (c, _) => FromCoordinates(c),
            Move = (r, t) =>
            {
                Same(r, r.Point, a);
                var weight = _space.Weight(a) * Math.Exp(r.RelativeWeightRate * t);
                if (k == 0 || k == N)
                {
                    var same = _space.WithWeight(a, weight);

                    return (Variable(same), Rate(same, r.RelativeWeightRate));
                }

                // The subspace turns uniformly in the planes of the singular vectors of N.
                var svd = r.N.SafeSvd();
                var count = svd.S.Count;
                var (u, v) = (svd.U.SubMatrix(0, N, 0, count), svd.VT.SubMatrix(0, count, 0, k));
                var turned = q.Clone();
                var speed = r.N.Clone();
                for (var i = 0; i < count; i++)
                {
                    var (row, x, y) = (v.Row(i), q * v.Row(i), u.Column(i));
                    var (sin, cos) = Math.SinCos(svd.S[i] * t);
                    turned += (x * (cos - 1) + y * sin).OuterProduct(row);
                    speed += (x * -sin + y * (cos - 1)).OuterProduct(row * svd.S[i]);
                }

                var moved = _space.Subspace(turned, weight);

                // The basis of the new blade is another orthonormal basis of the same span.
                return (Variable(moved), Rate(moved, r.RelativeWeightRate,
                    speed * turned.TransposeThisAndMultiply(_space.Basis(moved))));
            },
            Step = r => StepFor(1, r.Norm())
        };
    }

    /// <summary>A similitude as a variable.</summary>
    public QuadraticVariable<TSimilitude, QuadraticSimilitudeRate, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> Variable(TSimilitude s)
    {
        QuadraticSimilitudeRate FromCoordinates(RealVector c) => new(s, c[0], FromUpperEntries(c.ToArray().AsSpan(1), N));

        return new()
        {
            Value = s,
            At = Variable,
            Dimensions = N * (N - 1) / 2 + 1,
            Tangent = r => new SimilitudeTangent<TSubspace, TBivector, TSimilitude>(_space, s,
                r.Select(x => Same(x, x.Point, s).RelativeScaleRate).ToArray(), r.Select(x => x.W).ToArray()),
            FromCoordinates = FromCoordinates,
            ToCoordinates = r => Same(r, r.Point, s).ToCoordinates(),
            GradientFromCoordinates = (c, _) => FromCoordinates(c),
            Move = (r, t) =>
            {
                Same(r, r.Point, s);
                var turn = _space.WithScalingFactor(_space.Exp(_space.Bivector(r.W * t)), Math.Exp(r.RelativeScaleRate * t));
                var moved = _space.Compose(turn, s);

                return (Variable(moved), new QuadraticSimilitudeRate(moved, r.RelativeScaleRate, r.W));
            },
            Step = r => StepFor(1, r.Norm())
        };
    }

    // --------------------------------------------------------------------------------------------------- operators

    /// <summary>The derivative of a function of a vector along a direction.</summary>
    public TResult Differential<TResult>(
        Func<VectorTangent<TSubspace, TBivector, TSimilitude>, IQuadraticTangent<TResult>> f, RealVector x, RealVector rate)
        => Variable(x).Differential(f, rate);

    /// <summary>The derivative of a function of a bivector along a direction.</summary>
    public TResult Differential<TResult>(
        Func<BivectorTangent<TSubspace, TBivector, TSimilitude>, IQuadraticTangent<TResult>> f, TBivector b, TBivector rate)
        => Variable(b).Differential(f, rate);

    /// <summary>The derivative of a function of a blade along a rate of the blade.</summary>
    public TResult Differential<TResult>(
        Func<SubspaceTangent<TSubspace, TBivector, TSimilitude>, IQuadraticTangent<TResult>> f, TSubspace a, QuadraticSubspaceRate rate)
        => Variable(a).Differential(f, rate);

    /// <summary>The derivative of a function of a similitude along a rate of the similitude.</summary>
    public TResult Differential<TResult>(
        Func<SimilitudeTangent<TSubspace, TBivector, TSimilitude>, IQuadraticTangent<TResult>> f, TSimilitude s, QuadraticSimilitudeRate rate)
        => Variable(s).Differential(f, rate);

    /// <summary>∂·F of a vector field.</summary>
    public double Divergence(
        Func<VectorTangent<TSubspace, TBivector, TSimilitude>, VectorTangent<TSubspace, TBivector, TSimilitude>> f, RealVector x)
        => Variable(x).Jacobian(f).Trace();

    /// <summary>∂∧F of a vector field, as a bivector.</summary>
    /// <param name="f">The vector field.</param>
    /// <param name="x">The point.</param>
    /// <param name="isEuclidean">True for the reciprocal vectors of the Euclidean metric.</param>
    public TBivector Curl(
        Func<VectorTangent<TSubspace, TBivector, TSimilitude>, VectorTangent<TSubspace, TBivector, TSimilitude>> f, RealVector x,
        bool isEuclidean = false)
    {
        var a = InverseMetric(isEuclidean).TransposeAndMultiply(Variable(x).Jacobian(f));

        return _space.Bivector(a - a.Transpose());
    }

    // -------------------------------------------------------------------------------------------------- differences

    private static (RealVector Value, double Error) Difference<TValue, TRate, TTangent>(
        QuadraticVariable<TValue, TRate, TTangent> x, TRate rate, double? step, Func<TValue, RealVector> f)
    {
        var h = step ?? x.Step(rate);

        return Differences.Extrapolate(t => f(x.Move(rate, t).Point.Value), double.IsInfinity(h) ? 1 : h);
    }

    /// <summary>The derivative of an ordinary function with real values by finite differences, with an error estimate.</summary>
    /// <remarks>
    /// Use it for a function that cannot work on tangents. The function receives and returns objects of the library. The result
    /// is less accurate than the exact derivative, about 9 to 11 digits for a smooth function, and it is wrong without a warning
    /// if the function is not smooth between the points.
    /// </remarks>
    /// <param name="f">The function.</param>
    /// <param name="x">The point, from one of the methods Variable.</param>
    /// <param name="rate">The direction.</param>
    /// <param name="step">The largest distance along the curve.</param>
    public DifferenceResult<double> FiniteDifference<TValue, TRate, TTangent>(
        Func<TValue, double> f, QuadraticVariable<TValue, TRate, TTangent> x, TRate rate, double? step = null)
    {
        var (value, error) = Difference(x, rate, step, y => DenseVector.Create(1, f(y)));

        return new DifferenceResult<double>(value[0], error);
    }

    /// <summary>The derivative of an ordinary function with a vector as the result, by finite differences.</summary>
    /// <inheritdoc cref="FiniteDifference{TValue,TRate,TTangent}(Func{TValue,double},QuadraticVariable{TValue,TRate,TTangent},TRate,double?)" path="/param|/remarks"/>
    public DifferenceResult<RealVector> FiniteDifference<TValue, TRate, TTangent>(
        Func<TValue, RealVector> f, QuadraticVariable<TValue, TRate, TTangent> x, TRate rate, double? step = null)
    {
        var (value, error) = Difference(x, rate, step, f);

        return new DifferenceResult<RealVector>(value, error);
    }

    /// <summary>The derivative of an ordinary function with a bivector as the result, by finite differences.</summary>
    /// <inheritdoc cref="FiniteDifference{TValue,TRate,TTangent}(Func{TValue,double},QuadraticVariable{TValue,TRate,TTangent},TRate,double?)" path="/param|/remarks"/>
    public DifferenceResult<TBivector> FiniteDifference<TValue, TRate, TTangent>(
        Func<TValue, TBivector> f, QuadraticVariable<TValue, TRate, TTangent> x, TRate rate, double? step = null)
    {
        var (value, error) = Difference(x, rate, step, y => DenseVector.OfArray(UpperEntries(_space.Coefficients(f(y)))));

        return new DifferenceResult<TBivector>(_space.Bivector(FromUpperEntries(value.ToArray(), N)), error);
    }

    /// <summary>The derivative of an ordinary function with a blade as the result, by finite differences.</summary>
    /// <inheritdoc cref="FiniteDifference{TValue,TRate,TTangent}(Func{TValue,double},QuadraticVariable{TValue,TRate,TTangent},TRate,double?)" path="/param|/remarks"/>
    public DifferenceResult<QuadraticSubspaceRate> FiniteDifference<TValue, TRate, TTangent>(
        Func<TValue, TSubspace> f, QuadraticVariable<TValue, TRate, TTangent> x, TRate rate, double? step = null)
    {
        var start = f(x.Value);
        var (q0, w0) = (_space.Basis(start), _space.Weight(start));
        var k = q0.ColumnCount;
        var (value, error) = Difference(x, rate, step, y =>
        {
            var a = f(y);
            var (q, w) = (_space.Basis(a), _space.Weight(a));
            if (q.ColumnCount != k || w0 == 0)
                throw new ArgumentException("The grade of the result changes near the point, so it has no derivative.");
            if (k == 0) return DenseVector.Create(1, w / w0 - 1);
            var cross = q0.TransposeThisAndMultiply(q);

            // The basis of the span whose part inside the span of q0 is q0 itself.
            var graph = cross.Transpose().Solve(q.Transpose()).Transpose() - q0;

            return DenseVector.OfArray([w * cross.Determinant() / w0 - 1, .. graph.ToColumnMajorArray()]);
        });

        return new DifferenceResult<QuadraticSubspaceRate>(
            Rate(start, value[0], k == 0 ? null : DenseMatrix.OfColumnMajor(N, k, value.Skip(1).ToArray())), error);
    }

    /// <summary>The derivative of an ordinary function with a similitude as the result, by finite differences.</summary>
    /// <inheritdoc cref="FiniteDifference{TValue,TRate,TTangent}(Func{TValue,double},QuadraticVariable{TValue,TRate,TTangent},TRate,double?)" path="/param|/remarks"/>
    public DifferenceResult<QuadraticSimilitudeRate> FiniteDifference<TValue, TRate, TTangent>(
        Func<TValue, TSimilitude> f, QuadraticVariable<TValue, TRate, TTangent> x, TRate rate, double? step = null)
    {
        var start = f(x.Value);
        var (s0, r0) = (_space.Scale(start), _space.Isometry(_space.Inverse(start)));
        var (value, error) = Difference(x, rate, step, y =>
        {
            var s = f(y);

            return DenseVector.OfArray(
                [_space.Scale(s) / s0 - 1, .. (_space.Isometry(s) * r0 - Identity(N)).ToColumnMajorArray()]);
        });

        // Solve W·M = H for a skew-symmetric W. In the eigenvectors of M each entry has two equations.
        var evd = _space.Metric.Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Symmetric);
        var (lambda, v) = (evd.EigenValues.Select(z => z.Real).ToArray(), evd.EigenVectors);
        var h = v.TransposeThisAndMultiply(DenseMatrix.OfColumnMajor(N, N, value.Skip(1).ToArray())) * v;
        var w = DenseMatrix.Create(N, N, (i, j) =>
        {
            var size = lambda[i] * lambda[i] + lambda[j] * lambda[j];

            return size > 0 ? (h[i, j] * lambda[j] - h[j, i] * lambda[i]) / size : 0;
        });

        return new DifferenceResult<QuadraticSimilitudeRate>(
            new QuadraticSimilitudeRate(start, value[0], (v * w).TransposeAndMultiply(v)), error);
    }
}

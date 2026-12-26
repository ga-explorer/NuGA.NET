using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.Scalars;
using static NuGA.NET.QuadraticSpaces.Calculus.CalculusMatrices;

namespace NuGA.NET.QuadraticSpaces.Geometry.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;
using EuclideanVectorTangent = VectorTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;
using EuclideanSubspaceTangent = SubspaceTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;
using EuclideanSimilitudeTangent = SimilitudeTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;
using EuclideanSubspaceArgument = SubspaceArgument<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>;

/// <summary>The rates of the arguments of one call.</summary>
internal sealed class CallRates
{
    public CallRates(SpaceFamily<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude> euclidean, params IGeometryArgument[] arguments)
    {
        Euclidean = euclidean;
        Count = arguments.Select(a => a.Count).FirstOrDefault(c => c > 0);
        if (Count == 0)
            throw new ArgumentException("At least one argument needs rates.");
        if (arguments.Any(a => a.Count > 0 && a.Count != Count))
            throw new ArgumentException("The arguments have rates for different numbers of directions.");
    }

    public SpaceFamily<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude> Euclidean { get; }

    public int Count { get; }

    /// <summary>The dimension of the Euclidean space.</summary>
    public int N => Euclidean.Dimensions;

    public T[] Map<T>(Func<int, T> rate) => Enumerable.Range(0, Count).Select(rate).ToArray();

    public double[] Zeros => new double[Count];

    public RealVector[] ZeroVectors => Map(_ => (RealVector)new DenseVector(N));

    public RealMatrix[] ZeroMatrices(int rows, int columns) => Map(_ => (RealMatrix)new DenseMatrix(rows, columns));

    public EuclideanVectorTangent Vector(VectorArgument x) => new(Euclidean, x.Value, x.Rates ?? ZeroVectors);

    public EuclideanVectorTangent Vector(RealVector x, RealVector[] rates) => new(Euclidean, x, rates);

    public double[] Rates(ScalarArgument x) => x.Rates ?? Zeros;

    /// <summary>The rates of a number divided by its value.</summary>
    public double[] Relative(ScalarArgument x)
    {
        var d = Rates(x);
        if (x.Value == 0 && d.Any(y => y != 0))
            throw new ArgumentException("The derivative of a zero blade has no factored form.");

        return x.Value == 0 ? d : d.Select(y => y / x.Value).ToArray();
    }

    public Float64ScalarJet Number(ScalarArgument x) => Float64ScalarJet.FromRates(x.Value, Rates(x));

    public EuclideanSubspaceTangent Blade(EuclideanSubspaceArgument x)
        => x.Tangent ?? new EuclideanSubspaceTangent(Euclidean, x.Value, Zeros, ZeroMatrices(N, x.Value.SubspaceDimensions));

    /// <summary>The angular rates N·Qᵀ − Q·Nᵀ that turn the span of a blade.</summary>
    public RealMatrix[] Spin(EuclideanSubspaceTangent blade) => Map(p =>
    {
        if (blade.Grade == 0) return new DenseMatrix(N, N);

        var half = blade.N[p].TransposeAndMultiply(blade.Value.BasisMatrix);

        return half - half.Transpose();
    });
}

/// <summary>Rates of blades that a geometric space or a fit stores with its own basis.</summary>
internal static class BladeRates
{
    /// <summary>
    /// The rates of a blade that is a constant multiple of a₁ ∧ … ∧ a_k times a number with the relative rates ρ.
    /// </summary>
    public static SubspaceTangent<TSubspace, TBivector, TSimilitude> OfFrame<TSubspace, TBivector, TSimilitude>(
        SpaceFamily<TSubspace, TBivector, TSimilitude> space, TSubspace value, RealMatrix a, RealMatrix[] da, double[] rho)
        where TSubspace : class where TBivector : class where TSimilitude : class
    {
        var q = space.Basis(value);
        if (q.ColumnCount == 0) return new(space, value, rho, da.Select(_ => (RealMatrix)new DenseMatrix(space.Dimensions, 0)).ToArray());

        var determinant = q.TransposeThisAndMultiply(a).Determinant();
        if (determinant == 0) throw ZeroBlade();

        return SubspaceTangent<TSubspace, TBivector, TSimilitude>.FromFrame(space, value, space.Weight(value) / determinant, a, da, rho);
    }

    /// <summary>
    /// A basis vector and its multiples that cancel the rates ds of the offsets. The offsets of planes far from the origin are
    /// large, and so are their rates. The span of the blade contains a vector with a large offset, so a multiple of it can take
    /// their place. This changes the rates only inside the span. Without it, the projection out of the span would lose digits.
    /// </summary>
    public static (int Index, RealVector? Factors) RemoveOffsets(RealVector offsets, RealVector ds, Func<int, bool> isUsable)
    {
        var index = -1;
        for (var j = 0; j < offsets.Count; j++)
            if (isUsable(j) && (index < 0 || Math.Abs(offsets[j]) > Math.Abs(offsets[index]))) index = j;

        return index >= 0 && Math.Abs(offsets[index]) > 0.5 ? (index, ds / offsets[index]) : (index, null);
    }
}

/// <summary>The rate rules that CGA and PGA share: versors of Euclidean motions, and flats through points.</summary>
internal abstract class GeometryCalculus<TSubspace, TBivector, TSimilitude>(
    SpaceFamily<TSubspace, TBivector, TSimilitude> space, EuclideanQuadraticSpace euclideanSpace)
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    protected SpaceFamily<TSubspace, TBivector, TSimilitude> Space { get; } = space;

    protected EuclideanQuadraticSpace EuclideanSpace { get; } = euclideanSpace;

    protected SpaceFamily<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude> Euclidean { get; } =
        new QuadraticSpaceFamily<EuclideanQuadraticSpace, EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>(euclideanSpace)
        {
            Metric = DenseMatrix.OfMatrix(euclideanSpace.GetMetricMatrix())
        };

    public CallRates Call(params IGeometryArgument[] arguments) => new(Euclidean, arguments);

    /// <summary>The versor whose map moves its image points with a velocity field.</summary>
    public abstract SimilitudeTangent<TSubspace, TBivector, TSimilitude> OfField(TSimilitude value, VelocityField[] fields);

    /// <summary>The plane n·x = δ has the coordinate PlaneSign·δ.</summary>
    protected abstract double PlaneSign { get; }

    protected SubspaceTangent<TSubspace, TBivector, TSimilitude> Blade(CallRates c, SubspaceArgument<TSubspace, TBivector, TSimilitude> x)
        => x.Tangent ?? new SubspaceTangent<TSubspace, TBivector, TSimilitude>(
            Space, x.Value, c.Zeros, c.ZeroMatrices(Space.Dimensions, Space.Basis(x.Value).ColumnCount));

    // ------------------------------------------------------------------------------------------------------ motions

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Translation(TSimilitude value, VectorArgument a, double factor = 1)
    {
        var x = Call(a).Vector(a);

        return OfField(value, x.D.Select(d => VelocityField.OfLinear(factor * d)).ToArray());
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> TranslationFromPoints(TSimilitude value, VectorArgument a, VectorArgument b)
    {
        var c = Call(a, b);

        return Translation(value, c.Vector(b) - c.Vector(a));
    }

    protected (RealMatrix Matrix, RealVector Translation, VelocityField[] Fields) Plane(CallRates c, VectorArgument normal, ScalarArgument distance)
        => Motions.PlaneReflection(normal.Value, c.Vector(normal).D, PlaneSign * distance.Value, c.Rates(distance).Select(d => PlaneSign * d).ToArray());

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> HyperPlaneReflection(TSimilitude value, VectorArgument normal, ScalarArgument distance)
        => OfField(value, Plane(Call(normal, distance), normal, distance).Fields);

    /// <summary>A rotation about a point.</summary>
    protected VelocityField[] About(CallRates c, (RealMatrix R, RealMatrix[] W) rotation, VectorArgument point)
    {
        var x = c.Vector(point);

        return c.Map(p => VelocityField.AboutPoint(rotation.W[p], rotation.R, x.Value, x.D[p]));
    }

    protected static (RealMatrix R, RealMatrix[] W) Turn2D(CallRates c, ScalarArgument angle)
    {
        if (c.N != 2) throw new InvalidOperationException("This rotation is defined in two dimensions only.");

        return Motions.PlaneRotation(DenseVector.OfArray([1, 0]), c.ZeroVectors, DenseVector.OfArray([0, 1]), c.ZeroVectors, angle.Value, c.Rates(angle));
    }

    protected (RealMatrix R, RealMatrix[] W) Turn3D(CallRates c, VectorArgument axis, ScalarArgument angle)
        => Motions.AxisRotation(axis.Value, c.Vector(axis).D, angle.Value, c.Rates(angle), Space.Tolerances.Zero);

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> RotationAroundPoint2D(TSimilitude value, VectorArgument point, ScalarArgument angle)
    {
        var c = Call(point, angle);

        return OfField(value, About(c, Turn2D(c, angle), point));
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> RotationAroundAxis3D(
        TSimilitude value, VectorArgument point, VectorArgument axis, ScalarArgument angle)
    {
        var c = Call(point, axis, angle);

        return OfField(value, About(c, Turn3D(c, axis, angle), point));
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> ScrewMotion3D(
        TSimilitude value, VectorArgument point, VectorArgument axis, ScalarArgument angle, ScalarArgument distance)
    {
        var c = Call(point, axis, angle, distance);
        var fields = About(c, Turn3D(c, axis, angle), point);
        var a = c.Vector(axis);
        var t = a / a.Norm() * c.Number(distance);

        return OfField(value, c.Map(p => fields[p].AfterTranslation(t.Value, t.D[p])));
    }

    /// <summary>The rotation is a similitude of the Euclidean space with the scaling factor 1.</summary>
    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Rotation(TSimilitude value, EuclideanSimilitudeTangent rotation)
        => OfField(value, rotation.W.Select(w => VelocityField.OfAngular(w)).ToArray());

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> GlideReflection(
        TSimilitude value, VectorArgument normal, ScalarArgument distance, VectorArgument translation)
    {
        var c = Call(normal, distance, translation);
        var (n, t) = (c.Vector(normal), c.Vector(translation));
        var along = n.DotProduct(t);
        var size = c.Map(p => n.Value.L2Norm() * t.D[p].InfinityNorm() + t.Value.L2Norm() * n.D[p].InfinityNorm()).Max();
        if (along.Coefficients.Skip(1).Any(d => Math.Abs(d) > Compatibility * size))
            throw new ArgumentException("The translation must stay orthogonal to the plane normal.");

        var fields = Plane(c, normal, distance).Fields;

        return OfField(value, c.Map(p => fields[p].AfterTranslation(t.Value, t.D[p])));
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> AlignPlanes(
        TSimilitude value, VectorArgument normalA, ScalarArgument distA, VectorArgument normalB, ScalarArgument distB, bool normalize)
    {
        var c = Call(normalA, distA, normalB, distB);
        var (a, b, x, y) = (c.Vector(normalA), c.Vector(normalB), c.Number(distA), c.Number(distB));
        if (normalize) (a, x, b, y) = (a / a.Norm(), x / a.Norm(), b / b.Norm(), y / b.Norm());

        var bisector = a + b;
        if (bisector.Value.L2Norm() <= Math.Sqrt(Space.Tolerances.Geometric))
            throw new ArgumentException("The motor that aligns two opposite planes jumps, so it has no derivative.");

        var first = Plane(c, a, x).Fields;
        var (r, t, second) = Plane(c, bisector, x + y);

        return OfField(value, c.Map(p => second[p].After(r, t, first[p])));
    }

    // ------------------------------------------------------------------------------------- flats and spheres of points

    public (EuclideanSubspaceTangent Attitude, EuclideanVectorTangent Center) FlatOfPoints(CallRates c, VectorArgument[] points)
        => PointObjects.Flat(c, EuclideanSpace, points);

    public (EuclideanSubspaceTangent Attitude, EuclideanVectorTangent Center, Float64ScalarJet SquaredRadius) SphereOfPoints(
        CallRates c, VectorArgument[] points) => PointObjects.Sphere(c, EuclideanSpace, points);

    protected static IGeometryArgument[] AsArguments(VectorArgument[] points) => points.Select(p => (IGeometryArgument)p).ToArray();
}

/// <summary>The flat and the sphere through points, with their rates.</summary>
internal static class PointObjects
{
    /// <summary>The blade of the differences of points and an origin, with its rates.</summary>
    private static EuclideanSubspaceTangent Differences(
        CallRates c, EuclideanVectorTangent[] points, EuclideanSubspace attitude, EuclideanVectorTangent origin)
    {
        var q = attitude.BasisMatrix;
        var x = DenseMatrix.OfColumnVectors(points.Select(v => v.Value - origin.Value));
        var inside = q.TransposeThisAndMultiply(x);
        var (inverse, volume) = (PseudoInverse(inside), PseudoInverse(x));
        var dx = c.Map(p => (RealMatrix)DenseMatrix.OfColumnVectors(points.Select(v => v.D[p] - origin.D[p])));
        var size = dx.Max(MaxAbs);
        var n = c.Map(p =>
        {
            var across = dx[p] - q * q.TransposeThisAndMultiply(dx[p]);
            var rate = across * inverse;
            if (MaxAbs(rate * inside - across) > Compatibility * size)
                throw new ArgumentException("The points leave the common flat, whose dimension changes in this direction.");

            return rate;
        });

        // The weight is the volume of the differences, the product of their singular values.
        return new EuclideanSubspaceTangent(c.Euclidean, attitude, c.Map(p => TraceOfProduct(volume, dx[p])), n);
    }

    public static (EuclideanSubspaceTangent Attitude, EuclideanVectorTangent Center) Flat(
        CallRates c, EuclideanQuadraticSpace space, VectorArgument[] points)
    {
        var x = points.Select(c.Vector).ToArray();
        var (attitude, center) = space.GetAffineFlatAttitudeCenter(points.Select(p => p.Value).ToArray());
        var origin = c.Vector(center, c.Map(p => x.Aggregate((RealVector)new DenseVector(c.N), (s, v) => s + v.D[p]) / x.Length));

        return (attitude.SubspaceDimensions == 0 ? c.Blade(attitude) : Differences(c, x, attitude, origin), origin);
    }

    public static (EuclideanSubspaceTangent Attitude, EuclideanVectorTangent Center, Float64ScalarJet SquaredRadius) Sphere(
        CallRates c, EuclideanQuadraticSpace space, VectorArgument[] points)
    {
        var x = points.Select(c.Vector).ToArray();
        var (attitude, center, radius) = space.GetSubspaceSphere(points.Select(p => p.Value).ToArray());
        var k = attitude.SubspaceDimensions;
        if (points.Length != k + 1)
            throw new ArgumentException("The sphere through points has a derivative only for k + 1 points in general position.");
        if (k == 0)
            return (c.Blade(attitude), c.Vector(center, x[0].D), Float64ScalarJet.FromRates(0, c.Zeros));

        // The centre c = p₀ + Q·y satisfies xᵢ·(c - p₀) = ½|xᵢ|² for the differences xᵢ.
        var frame = Differences(c, x[1..], attitude, x[0]);
        var q = attitude.BasisMatrix;
        var arm = center - x[0].Value;
        var y = q.TransposeThisAndMultiply(arm);
        var rows = DenseMatrix.OfRowVectors(x[1..].Select(v => v.Value - x[0].Value));
        var lu = (rows * q).LU();
        var darm = c.Map(p =>
        {
            var turn = frame.N[p] * y;
            var right = new DenseVector(k);
            for (var i = 0; i < k; i++)
            {
                var (row, rate) = (rows.Row(i), x[i + 1].D[p] - x[0].D[p]);
                right[i] = rate.DotProduct(row) - rate.DotProduct(arm) - row.DotProduct(turn);
            }

            return turn + q * lu.Solve(right);
        });

        return (frame, c.Vector(center, c.Map(p => x[0].D[p] + darm[p])),
            Float64ScalarJet.FromRates(radius * radius, darm.Select(d => 2 * d.DotProduct(arm))));
    }

    /// <summary>The rates of the point nearest to q that satisfies Aᵀx = δ: x = q − A·z with (AᵀA)·z = Aᵀq − δ.</summary>
    public static RealVector[] Foot(CallRates c, RealMatrix a, RealMatrix[] da, RealVector delta, RealVector[] ddelta, EuclideanVectorTangent q)
    {
        if (a.ColumnCount == 0) return q.D;

        var lu = a.TransposeThisAndMultiply(a).LU();
        var z = lu.Solve(a.TransposeThisAndMultiply(q.Value) - delta);

        return c.Map(p =>
        {
            var right = da[p].TransposeThisAndMultiply(q.Value - a * z) + a.TransposeThisAndMultiply(q.D[p] - da[p] * z) - ddelta[p];

            return q.D[p] - da[p] * z - a * lu.Solve(right);
        });
    }
}

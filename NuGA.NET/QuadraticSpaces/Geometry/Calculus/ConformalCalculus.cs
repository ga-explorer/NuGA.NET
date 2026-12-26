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

/// <summary>The parts of a decoded conformal blade with their rates.</summary>
public sealed class CGaBladeComponentsTangent
{
    internal CGaBladeComponentsTangent(
        CGaBladeKind kind, EuclideanSubspaceTangent attitude, EuclideanSubspaceTangent normal, EuclideanVectorTangent center,
        Float64ScalarJet squaredRadius)
    {
        Kind = kind;
        Attitude = attitude;
        Normal = normal;
        Center = center;
        SquaredRadius = squaredRadius;
    }

    /// <summary>The kind of the blade.</summary>
    public CGaBladeKind Kind { get; }

    /// <summary>The Euclidean attitude with its weight.</summary>
    public EuclideanSubspaceTangent Attitude { get; }

    /// <summary>The dual of the attitude.</summary>
    public EuclideanSubspaceTangent Normal { get; }

    /// <summary>
    /// The centre: the point of a flat nearest to the probe point, the point of a tangent, or the centre of a round. It is zero
    /// for a direction.
    /// </summary>
    public EuclideanVectorTangent Center { get; }

    /// <summary>The squared radius of a round, negative for an imaginary round and 0 for the other kinds.</summary>
    public Float64ScalarJet SquaredRadius { get; }

    /// <summary>√|ρ²| for the squared radius ρ² of a round.</summary>
    /// <exception cref="ArgumentException">The radius is zero, where it has no derivative.</exception>
    public Float64ScalarJet RealRadius => SquaredRadius.Abs().Sqrt();

    /// <summary>The magnitude of the attitude.</summary>
    public Float64ScalarJet Weight => Float64ScalarJet.FromRates(
        Math.Abs(Attitude.Value.Weight), Attitude.Rho.Select(r => r * Math.Abs(Attitude.Value.Weight)));
}

/// <summary>The rate rules of the two conformal spaces, for the canonical (e₊, e₋) and the Witt (e_o, −e_∞) coordinates.</summary>
internal sealed class ConformalCalculus<TSubspace, TBivector, TSimilitude>(
    SpaceFamily<TSubspace, TBivector, TSimilitude> space, EuclideanQuadraticSpace euclideanSpace, bool isWitt)
    : GeometryCalculus<TSubspace, TBivector, TSimilitude>(space, euclideanSpace)
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    private int N => EuclideanSpace.Dimensions;

    private int EuclideanOffset => isWitt ? 2 : 0;

    protected override double PlaneSign => 1;

    // -------------------------------------------------------------------------------------------------- coordinates

    /// <summary>The coordinates of the vector v + w·e_o + s·e_∞.</summary>
    private RealVector FromNull(RealVector v, double w, double s)
    {
        var x = new DenseVector(N + 2);
        x.SetSubVector(EuclideanOffset, N, v);
        (x[isWitt ? 0 : N], x[isWitt ? 1 : N + 1]) = isWitt ? (w, -s) : (s - 0.5 * w, s + 0.5 * w);

        return x;
    }

    private RealMatrix FromNull(RealMatrix v, RealVector w, RealVector s)
        => DenseMatrix.OfColumnVectors(Enumerable.Range(0, v.ColumnCount).Select(j => FromNull(v.Column(j), w[j], s[j])));

    /// <summary>The Euclidean parts and the coefficients of e_o and e_∞ of the columns.</summary>
    private (RealMatrix V, RealVector W, RealVector S) ToNull(RealMatrix x)
    {
        var v = x.SubMatrix(EuclideanOffset, N, 0, x.ColumnCount);

        return isWitt
            ? (v, x.Row(0), -x.Row(1))
            : (v, x.Row(N + 1) - x.Row(N), 0.5 * (x.Row(N + 1) + x.Row(N)));
    }

    /// <summary>The matrix of a map of the null coordinates (v, w, s) in the coordinates of the space.</summary>
    public RealMatrix FromNullMatrix(RealMatrix m)
    {
        var (v, w, s) = ToNull(DenseMatrix.CreateIdentity(N + 2));
        var image = m * v.InsertRow(N, w).InsertRow(N + 1, s);

        return FromNull(image.SubMatrix(0, N, 0, N + 2), image.Row(N), image.Row(N + 1));
    }

    /// <summary>The matrix of a map of the space in the null coordinates (v, w, s).</summary>
    public RealMatrix ToNullMatrix(RealMatrix isometry)
    {
        var unit = DenseMatrix.CreateIdentity(N + 2);
        var (v, w, s) = ToNull(isometry * FromNull(unit.SubMatrix(0, N, 0, N + 2), unit.Row(N), unit.Row(N + 1)));

        return v.InsertRow(N, w).InsertRow(N + 1, s);
    }

    private RealVector Origin => FromNull(new DenseVector(N), 1, 0);

    private RealVector Infinity => FromNull(new DenseVector(N), 0, 1);

    // ----------------------------------------------------------------------------------------------------- versors

    /// <summary>The bivector of the field is Ω − a ∧ e_∞ − b ∧ e_o + λ·e_o ∧ e_∞.</summary>
    public override SimilitudeTangent<TSubspace, TBivector, TSimilitude> OfField(TSimilitude value, VelocityField[] fields)
    {
        var (eo, ei) = (Origin, Infinity);

        return new(Space, value, new double[fields.Length], fields.Select(f =>
        {
            var half = (RealMatrix)new DenseMatrix(N + 2, N + 2);
            half.SetSubMatrix(EuclideanOffset, EuclideanOffset, 0.5 * f.Angular);
            half += f.Scale * eo.OuterProduct(ei) - FromNull(f.Linear, 0, 0).OuterProduct(ei) - FromNull(f.Special, 0, 0).OuterProduct(eo);

            return half - half.Transpose();
        }).ToArray());
    }

    private VelocityField GetField(SimilitudeTangent<TSubspace, TBivector, TSimilitude> versor, int direction)
    {
        var velocity = versor.W[direction - 1] * versor.Metric;
        var (v, w, _) = ToNull(DenseMatrix.OfColumnVectors(velocity * Origin, velocity * Infinity));
        var angular = velocity.SubMatrix(EuclideanOffset, N, EuclideanOffset, N);

        return new VelocityField(v.Column(0), 0.5 * (angular - angular.Transpose()), -w[0], v.Column(1));
    }

    public EuclideanMotion DecodeMotion(TSimilitude versor)
    {
        var s = Space.Scale(versor) * Space.Isometry(versor);
        var (v, w, _) = ToNull(DenseMatrix.OfColumnVectors(s * Origin, s * Infinity));
        if (v.Column(1).L2Norm() > Space.Tolerances.Geometric * s.FrobeniusNorm())
            throw new ArgumentException("The versor does not map planes to planes, so it is not a Euclidean similarity.");

        return new EuclideanMotion(s.SubMatrix(EuclideanOffset, N, EuclideanOffset, N) * Math.Sign(w[0]), v.Column(0) / w[0], 1 / Math.Abs(w[0]));
    }

    public RigidVelocity GetVelocity(SimilitudeTangent<TSubspace, TBivector, TSimilitude> versor, int direction, bool inBody)
    {
        var f = GetField(versor, direction);
        var size = new[] { f.Linear.InfinityNorm(), MaxAbs(f.Angular), Math.Abs(f.Scale), f.Special.InfinityNorm() }.Max();
        if (f.Special.InfinityNorm() > Space.Tolerances.Geometric * size)
            throw new ArgumentException("The map does not stay a Euclidean similarity in this direction.");

        var velocity = new RigidVelocity(f.Linear, f.Angular, f.Scale);

        return inBody ? velocity.InBody(DecodeMotion(versor.Value)) : velocity;
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Transversion(TSimilitude value, VectorArgument v)
        => OfField(value, Call(v).Vector(v).D.Select(d => VelocityField.OfSpecial(2 * d)).ToArray());

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Scaling(TSimilitude value, VectorArgument center, ScalarArgument factor)
    {
        var c = Call(center, factor);
        var x = c.Vector(center);
        var rate = c.Rates(factor).Select(d => d / factor.Value).ToArray();

        return OfField(value, c.Map(p => VelocityField.OfLinear((1 - factor.Value) * x.D[p] - rate[p] * x.Value, rate[p])));
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Similitude(TSimilitude value, EuclideanSimilitudeTangent similitude)
        => OfField(value, similitude.W.Select((w, p) => VelocityField.OfAngular(w, similitude.Sigma[p])).ToArray());

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Rotation2D(TSimilitude value, ScalarArgument angle)
        => OfField(value, Turn2D(Call(angle), angle).W.Select(w => VelocityField.OfAngular(w)).ToArray());

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Rotation3D(TSimilitude value, VectorArgument axis, ScalarArgument angle)
        => OfField(value, Turn3D(Call(axis, angle), axis, angle).W.Select(w => VelocityField.OfAngular(w)).ToArray());

    private static (RealMatrix R, RealMatrix[] W) PlaneTurn(CallRates c, EuclideanSubspaceTangent plane, ScalarArgument angle)
    {
        var (q, sign) = (plane.Value.BasisMatrix, Math.Sign(plane.Value.Weight));

        return Motions.PlaneRotation(q.Column(0), c.Map(p => plane.N[p].Column(0)), q.Column(1), c.Map(p => plane.N[p].Column(1)),
            sign * angle.Value, c.Rates(angle).Select(d => sign * d).ToArray());
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> RotationFromPlane(TSimilitude value, EuclideanSubspaceArgument plane, ScalarArgument angle)
    {
        var c = Call(plane, angle);

        return OfField(value, PlaneTurn(c, c.Blade(plane), angle).W.Select(w => VelocityField.OfAngular(w)).ToArray());
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> RotationFromPlane(
        TSimilitude value, VectorArgument u, VectorArgument v, ScalarArgument angle)
    {
        var c = Call(u, v, angle);
        var (_, rates) = Motions.PlaneRotation(u.Value, c.Vector(u).D, v.Value, c.Vector(v).D, angle.Value, c.Rates(angle), Space.Tolerances.Zero);

        return OfField(value, rates.Select(w => VelocityField.OfAngular(w)).ToArray());
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> ScaledRigidBodyMotion(
        TSimilitude value, ScalarArgument factor, VectorArgument translation, EuclideanSubspaceArgument plane, ScalarArgument distance,
        ScalarArgument angle)
    {
        var c = Call(factor, translation, plane, distance, angle);
        var (b, t, dd, ds, s) = (c.Blade(plane), c.Vector(translation), c.Rates(distance), c.Rates(factor), factor.Value);
        if ((distance.Value != 0 || dd.Any(d => d != 0)) && b.N.Any(n => MaxAbs(n) != 0))
            throw new ArgumentException("The rotation centre depends on the basis of the plane blade, so a moving plane has a " +
                                        "derivative only for a rotation about the origin.");

        var (r, w) = PlaneTurn(c, b, angle);
        var u = b.Value.BasisMatrix.Column(0);

        // The field of y ↦ s·y after the rotation: the linear part scales with s.
        return OfField(value, c.Map(p =>
        {
            var field = VelocityField.AboutPoint(w[p], r, distance.Value * u, dd[p] * u);

            return (field with { Linear = s * field.Linear, Scale = ds[p] / s }).AfterTranslation(t.Value, t.D[p]);
        }));
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Loxodromic(
        TSimilitude value, VectorArgument direction, ScalarArgument distance, ScalarArgument factor)
    {
        var c = Call(direction, distance, factor);
        var a = c.Vector(direction);
        var t = a / a.Norm() * c.Number(distance);
        var scale = c.Rates(factor).Select(d => d / factor.Value).ToArray();

        return OfField(value, c.Map(p => VelocityField.OfLinear(new DenseVector(N), scale[p]).AfterTranslation(t.Value, t.D[p])));
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Loxodromic(
        TSimilitude value, VectorArgument source, VectorArgument sink, ScalarArgument factor)
    {
        var c = Call(source, sink, factor);
        var (a, b) = (SphereVector(c, c.Vector(source), 0), SphereVector(c, c.Vector(sink), 0));
        var x = (-0.5 * c.Number(factor)).Exp();

        return OfNormals(value, a * x - b * (1 / x), a - b);
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> Inversion(TSimilitude value, VectorArgument center, ScalarArgument squaredRadius)
    {
        var c = Call(center, squaredRadius);

        return OfNormals(value, SphereVector(c, c.Vector(center), squaredRadius));
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> CircleReflection(
        TSimilitude value, VectorArgument center, ScalarArgument squaredRadius, EuclideanSubspaceArgument plane, ScalarArgument distance)
    {
        var c = Call(center, squaredRadius, plane, distance);

        return OfNormals(value, SphereVector(c, c.Vector(center), squaredRadius), PlaneVector(c, UnitNormal(c, plane), distance));
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> CircularRotation(
        TSimilitude value, VectorArgument center, ScalarArgument squaredRadius, EuclideanSubspaceArgument plane, ScalarArgument distance,
        ScalarArgument angle)
    {
        var c = Call(center, squaredRadius, plane, distance, angle);

        return CircularRotation(value, SphereVector(c, c.Vector(center), squaredRadius), PlaneVector(c, UnitNormal(c, plane), distance), c.Number(angle));
    }

    public SimilitudeTangent<TSubspace, TBivector, TSimilitude> CircularRotation(
        TSimilitude value, VectorArgument center, ScalarArgument radius, VectorArgument normal, ScalarArgument angle)
    {
        var c = Call(center, radius, normal, angle);
        var (x, n, r) = (c.Vector(center), c.Vector(normal), c.Number(radius));
        n /= n.Norm();

        return CircularRotation(value, SphereVector(c, x, r * r), PlaneVector(c, n, n.DotProduct(x)), c.Number(angle));
    }

    private SimilitudeTangent<TSubspace, TBivector, TSimilitude> CircularRotation(
        TSimilitude value, VectorTangent<TSubspace, TBivector, TSimilitude> sphere, VectorTangent<TSubspace, TBivector, TSimilitude> plane,
        Float64ScalarJet angle)
    {
        sphere /= sphere.Norm();
        plane -= sphere * plane.InnerProduct(sphere);
        plane /= plane.Norm();
        var half = 0.5 * angle;

        return OfNormals(value, sphere * half.Cos() + plane * half.Sin(), sphere);
    }

    private SimilitudeTangent<TSubspace, TBivector, TSimilitude> OfNormals(
        TSimilitude value, params VectorTangent<TSubspace, TBivector, TSimilitude>[] normals)
    {
        var t = SimilitudeTangent<TSubspace, TBivector, TSimilitude>.FromNormals(normals);

        return new(Space, value, t.Sigma, t.W);
    }

    private VectorTangent<TSubspace, TBivector, TSimilitude> SphereVector(CallRates c, EuclideanVectorTangent center, ScalarArgument squaredRadius)
    {
        var (x, dr) = (center.Value, c.Rates(squaredRadius));

        return new(Space, FromNull(x, 1, 0.5 * (x.DotProduct(x) - squaredRadius.Value)),
            c.Map(p => FromNull(center.D[p], 0, center.D[p].DotProduct(x) - 0.5 * dr[p])));
    }

    private VectorTangent<TSubspace, TBivector, TSimilitude> PlaneVector(CallRates c, EuclideanVectorTangent normal, ScalarArgument distance)
    {
        var rates = c.Rates(distance);

        return new(Space, FromNull(normal.Value, 0, distance.Value), c.Map(p => FromNull(normal.D[p], 0, rates[p])));
    }

    private static EuclideanVectorTangent UnitNormal(CallRates c, EuclideanSubspaceArgument plane)
    {
        var b = c.Blade(plane);
        var v = (b.Grade == c.N - 1 ? b.GaDual() : b).ToVector();

        return v / v.Norm();
    }

    // ---------------------------------------------------------------------------------------------------- encoders

    /// <summary>The rates of a blade that turns about a point while the point moves.</summary>
    /// <param name="c">The call.</param>
    /// <param name="value">The blade.</param>
    /// <param name="center">The point.</param>
    /// <param name="attitude">The attitude or the normal, which turns the blade and gives a part of the weight.</param>
    /// <param name="weight">The weight.</param>
    /// <param name="square">The rates of ρ² for a direct round (e_o + c + ½(|c|² + ρ²)·e_∞) ∧ ….</param>
    /// <param name="containsInfinity">True for a direct flat.</param>
    private SubspaceTangent<TSubspace, TBivector, TSimilitude> Moved(
        CallRates c, TSubspace value, EuclideanVectorTangent center, EuclideanSubspaceArgument attitude, ScalarArgument weight,
        double[]? square = null, bool containsInfinity = false)
    {
        var q = Space.Basis(value);
        var blade = c.Blade(attitude);
        var spin = c.Spin(blade);
        var relative = c.Relative(weight);
        var rho = c.Map(p => blade.Rho[p] + relative[p]);
        if (q.ColumnCount == 0) return new(Space, value, rho, c.ZeroMatrices(N + 2, 0));

        var (v, w, s) = ToNull(q);
        var arm = v - center.Value.OuterProduct(w);
        var infinity = q.TransposeThisAndMultiply(Infinity);
        var zero = new DenseVector(w.Count);
        var x = c.Map(p =>
        {
            var dv = spin[p] * arm + center.D[p].OuterProduct(w);
            var ds = v.TransposeThisAndMultiply(center.D[p]) - arm.TransposeThisAndMultiply(spin[p] * center.Value);
            if (square is not null) ds += 0.5 * square[p] * w;
            if (containsInfinity)
            {
                // The offsets change only the weight.
                rho[p] += ds.DotProduct(infinity);

                return FromNull(dv, zero, zero);
            }

            var (j, factors) = BladeRates.RemoveOffsets(s, ds, i => w[i] == 0);
            if (factors is null) return FromNull(dv, zero, ds);

            rho[p] += factors[j];

            return FromNull(dv - v.Column(j).OuterProduct(factors), zero, zero);
        });

        return SubspaceTangent<TSubspace, TBivector, TSimilitude>.FromFrame(Space, value, Space.Weight(value), q, x, rho);
    }

    /// <summary>The rates of a vector v + w·e_o + s·e_∞ with a constant w, times a weight.</summary>
    private SubspaceTangent<TSubspace, TBivector, TSimilitude> NullVector(
        CallRates c, TSubspace value, ScalarArgument weight, EuclideanVectorTangent v, Func<int, double> ds)
        => BladeRates.OfFrame(Space, value, Space.ToVector(value).ToColumnMatrix() / (weight.Value == 0 ? 1 : weight.Value),
            c.Map(p => FromNull(v.D[p], 0, ds(p)).ToColumnMatrix()), c.Relative(weight));

    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Point(TSubspace value, VectorArgument point, ScalarArgument weight)
        => SphereSeed(value, point, 0, weight, 1);

    /// <summary>The vector p + e_o + ½(|p|² ± ρ²)·e_∞.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> SphereSeed(
        TSubspace value, VectorArgument point, ScalarArgument squaredRadius, ScalarArgument weight, double sign)
    {
        var c = Call(point, squaredRadius, weight);
        var (x, dr) = (c.Vector(point), c.Rates(squaredRadius));

        return NullVector(c, value, weight, x, p => x.D[p].DotProduct(x.Value) + 0.5 * sign * dr[p]);
    }

    public SubspaceTangent<TSubspace, TBivector, TSimilitude> HyperPlane(TSubspace value, VectorArgument normal, ScalarArgument distance, ScalarArgument weight)
    {
        var c = Call(normal, distance, weight);
        var rates = c.Rates(distance);

        return NullVector(c, value, weight, c.Vector(normal), p => rates[p]);
    }

    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Direction(TSubspace value, EuclideanSubspaceArgument attitude, ScalarArgument weight)
        => Moved(Call(attitude, weight), value, new EuclideanVectorTangent(Euclidean, new DenseVector(N), Call(attitude, weight).ZeroVectors), attitude, weight);

    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Flat(
        TSubspace value, VectorArgument center, EuclideanSubspaceArgument attitude, ScalarArgument weight, bool isOpns)
    {
        var c = Call(center, attitude, weight);

        return Moved(c, value, c.Vector(center), attitude, weight, containsInfinity: isOpns);
    }

    /// <summary>A round or a tangent. The sign is −1 for a dual round.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Round(
        TSubspace value, VectorArgument center, EuclideanSubspaceArgument attitude, ScalarArgument squaredRadius, ScalarArgument weight, double sign)
    {
        var c = Call(center, attitude, squaredRadius, weight);

        return Moved(c, value, c.Vector(center), attitude, weight, c.Rates(squaredRadius).Select(d => sign * d).ToArray());
    }

    public SubspaceTangent<TSubspace, TBivector, TSimilitude> FlatFromNormal(
        TSubspace value, ScalarArgument distance, EuclideanSubspaceArgument normal, ScalarArgument weight)
    {
        var c = Call(distance, normal, weight);
        var (b, dd, relative) = (c.Blade(normal), c.Rates(distance), c.Relative(weight));
        var k = b.Grade;
        if (k > 1 && (distance.Value != 0 || dd.Any(d => d != 0)) && b.N.Any(n => MaxAbs(n) != 0))
            throw new ArgumentException("The offset direction depends on the basis of the normal blade, so a moving normal has a " +
                                        "derivative only for grade 1 or for a flat through the origin.");

        var rho = c.Map(p => b.Rho[p] + relative[p]);
        if (k == 0) return new(Space, value, rho, c.ZeroMatrices(N + 2, 0));

        var (zero, first) = (new DenseVector(k), new DenseVector(k) { [0] = 1 });

        return BladeRates.OfFrame(Space, value, FromNull(b.Value.BasisMatrix, zero, distance.Value * first),
            c.Map(p => FromNull(b.N[p], zero, dd[p] * first)), rho);
    }

    // ---------------------------------------------------------------------------------------------------- decoders

    /// <summary>
    /// The columns v + w·e_o + s·e_∞ of a frame with their rates, without the columns that <see cref="SplitOrigin"/> or
    /// <see cref="SplitInfinity"/> took out, and the relative rates of the factor.
    /// </summary>
    private sealed record Columns(RealMatrix V, RealVector W, RealVector S, RealMatrix[] DV, RealVector[] DW, RealVector[] DS, double[] Rho)
    {
        /// <summary>Turns the columns so that only the first one has a coefficient of e_o, and takes it out.</summary>
        public (Columns Head, Columns Others) SplitOrigin() => Split(c => (c.W, c.DW));

        /// <summary>Turns the columns so that only the first one has a coefficient of e_∞, and takes it out.</summary>
        public (Columns Head, Columns Others) SplitInfinity() => Split(c => (c.S, c.DS));

        private (Columns, Columns) Split(Func<Columns, (RealVector, RealVector[])> coefficients)
        {
            var c = coefficients(this).Item1;
            var (k, norm) = (c.Count, c.L2Norm());
            if (k == 0 || !(norm > 64 * MathNet.Numerics.Precision.DoublePrecision))
                throw new InvalidOperationException("The blade does not have the kind that the decoder expects.");

            var h = c.Clone();
            h[0] += c[0] >= 0 ? norm : -norm;
            var turn = DenseMatrix.CreateIdentity(k) - h.OuterProduct(2 / h.DotProduct(h) * h);
            var turned = new Columns(V * turn, W * turn, S * turn, DV.Select(x => x * turn).ToArray(), DW.Select(x => x * turn).ToArray(),
                DS.Select(x => x * turn).ToArray(), Rho);
            var pivot = c[0] >= 0 ? -norm : norm;
            var rates = coefficients(turned).Item2;

            // A column with the coefficient rate r of the removed vector moves like the column minus r/pivot times the first column.
            var (first, rest) = (turned.Part(0, 1), turned.Part(1, k - 1));
            var r = rates.Select(x => (k > 1 ? x.SubVector(1, k - 1) : new DenseVector(0)) / pivot).ToArray();
            RealVector Less(RealVector rate, double value, int p) => rate - value * r[p];

            return (first, k == 1 ? rest with { Rho = Rho.Select((x, p) => x + rates[p][0] / pivot).ToArray() } : new Columns(rest.V, rest.W, rest.S,
                rest.DV.Select((x, p) => x - first.V.Column(0).OuterProduct(r[p])).ToArray(),
                rest.DW.Select((x, p) => Less(x, first.W[0], p)).ToArray(),
                rest.DS.Select((x, p) => Less(x, first.S[0], p)).ToArray(),
                Rho.Select((x, p) => x + rates[p][0] / pivot).ToArray()));
        }

        private Columns Part(int start, int count)
        {
            if (count == 0)
                return new Columns(Zeros(V.RowCount, 0), new DenseVector(0), new DenseVector(0),
                    DV.Select(_ => (RealMatrix)Zeros(V.RowCount, 0)).ToArray(), DW.Select(_ => (RealVector)new DenseVector(0)).ToArray(),
                    DS.Select(_ => (RealVector)new DenseVector(0)).ToArray(), Rho);

            return new Columns(V.SubMatrix(0, V.RowCount, start, count), W.SubVector(start, count), S.SubVector(start, count),
                DV.Select(x => x.SubMatrix(0, V.RowCount, start, count)).ToArray(), DW.Select(x => x.SubVector(start, count)).ToArray(),
                DS.Select(x => x.SubVector(start, count)).ToArray(), Rho);
        }
    }

    private Columns GetColumns(SubspaceTangent<TSubspace, TBivector, TSimilitude> blade)
    {
        var (v, w, s) = ToNull(Space.Basis(blade.Value));
        var rates = blade.N.Select(ToNull).ToArray();

        return new Columns(v, w, s, rates.Select(r => r.V).ToArray(), rates.Select(r => r.W).ToArray(), rates.Select(r => r.S).ToArray(), blade.Rho);
    }

    /// <summary>The rates of decoded components.</summary>
    /// <param name="kind">The kind of the blade.</param>
    /// <param name="isIpns">True for a dual blade, whose vectors give the normal instead of the attitude.</param>
    /// <param name="blade">The blade.</param>
    /// <param name="attitude">The decoded attitude.</param>
    /// <param name="normal">The decoded normal.</param>
    /// <param name="center">The decoded centre.</param>
    /// <param name="squaredRadius">The decoded squared radius.</param>
    /// <param name="probePoint">The probe point of a flat.</param>
    public CGaBladeComponentsTangent Decode(
        CGaBladeKind kind, bool isIpns, SubspaceArgument<TSubspace, TBivector, TSimilitude> blade, EuclideanSubspace attitude, EuclideanSubspace normal, RealVector center,
        double squaredRadius, VectorArgument? probePoint = null)
    {
        var c = probePoint is null ? Call(blade) : Call(blade, probePoint.Value);
        var columns = GetColumns(Blade(c, blade));
        Columns? head = null;
        if (kind is CGaBladeKind.Round or CGaBladeKind.Tangent || kind == CGaBladeKind.Flat && !isIpns)
            (head, columns) = columns.SplitOrigin();

        var rounds = columns;
        if (kind == CGaBladeKind.Direction || kind == CGaBladeKind.Flat && !isIpns)
            (_, columns) = columns.SplitInfinity();

        var stored = BladeRates.OfFrame(Euclidean, isIpns ? normal : attitude, columns.V, columns.DV, columns.Rho);
        var other = Dual(stored, isIpns ? attitude : normal);
        var point = c.ZeroVectors;
        var square = c.Zeros;
        if (kind == CGaBladeKind.Flat)
        {
            var q = c.Vector(probePoint ?? new DenseVector(N));
            point = isIpns ? PointObjects.Foot(c, columns.V, columns.DV, columns.S, columns.DS, q) : NearestPoint(c, HeadPoint(c, head!), stored, q);
        }
        else if (head is not null)
            (point, square) = RoundRates(c, head, rounds, center, kind == CGaBladeKind.Tangent);

        return new CGaBladeComponentsTangent(kind, isIpns ? other : stored, isIpns ? stored : other, c.Vector(center, point),
            Float64ScalarJet.FromRates(squaredRadius, kind == CGaBladeKind.Round ? square.Select(x => isIpns ? -x : x) : c.Zeros));
    }

    /// <summary>The rates of the dual, whose value has the given sign.</summary>
    private EuclideanSubspaceTangent Dual(EuclideanSubspaceTangent blade, EuclideanSubspace value)
    {
        var dual = blade.GaDual();

        return BladeRates.OfFrame(Euclidean, value, dual.Value.BasisMatrix, dual.N, dual.Rho);
    }

    private EuclideanVectorTangent HeadPoint(CallRates c, Columns head)
    {
        var w = Float64ScalarJet.FromRates(head.W[0], head.DW.Select(x => x[0]));

        return c.Vector(head.V.Column(0), head.DV.Select(x => x.Column(0)).ToArray()) / w;
    }

    /// <summary>The rates of the point of a flat p + A nearest to a point q: c = p + P_A(q − p).</summary>
    private static RealVector[] NearestPoint(CallRates c, EuclideanVectorTangent point, EuclideanSubspaceTangent attitude, EuclideanVectorTangent q)
        => (point + Project(c, attitude, q - point)).D;

    private static EuclideanVectorTangent Project(CallRates c, EuclideanSubspaceTangent attitude, EuclideanVectorTangent x)
    {
        if (attitude.Grade == 0) return x * 0;

        var a = attitude.Value.BasisMatrix;
        var y = a.TransposeThisAndMultiply(x.Value);

        return c.Vector(a * y, c.Map(p => attitude.N[p] * y + a * (attitude.N[p].TransposeThisAndMultiply(x.Value) + a.TransposeThisAndMultiply(x.D[p]))));
    }

    private (RealVector[] Center, double[] Square) RoundRates(CallRates c, Columns head, Columns rest, RealVector center, bool isTangent)
    {
        var (v, w, s) = (head.V.Column(0), head.W[0], head.S[0]);
        if (isTangent && rest.V.ColumnCount == 0 && Math.Abs(s) > Math.Abs(w)) w = v.DotProduct(v) / (2 * s);

        var (point, z) = (v / w, s / w);
        var dp = c.Map(p => (head.DV[p].Column(0) - head.DW[p][0] * point) / w);
        var dz = c.Map(p => (head.DS[p][0] - head.DW[p][0] * z) / w);
        // c = p + D·y with (DᵀD)·y = δ − Dᵀp, so c is the point nearest to p with Dᵀc = δ.
        var rates = PointObjects.Foot(c, rest.V, rest.DV, rest.S, rest.DS, c.Vector(point, dp));

        return (rates, c.Map(p => 2 * ((rates[p] - dp[p]).DotProduct(center - point) - dp[p].DotProduct(point) + dz[p])));
    }

    // --------------------------------------------------------------------------------------------------- distances

    /// <summary>The rates of the distance from a point to a flat, to a tangent or to a round.</summary>
    public Float64ScalarJet Distance(
        double value, bool isIpns, SubspaceArgument<TSubspace, TBivector, TSimilitude> blade, VectorArgument point,
        Func<SubspaceArgument<TSubspace, TBivector, TSimilitude>, VectorArgument, CGaBladeComponentsTangent> decode)
    {
        var c = Call(blade, point);
        var x = c.Vector(point);
        var parts = decode(Blade(c, blade), x);
        var arm = x - parts.Center;
        if (parts.Kind != CGaBladeKind.Round) return WithValue(value, Length(arm.DotProduct(arm), x));

        var stored = Project(c, isIpns ? parts.Normal : parts.Attitude, arm);
        var (along, across) = isIpns ? (arm - stored, stored) : (stored, arm - stored);
        var rest = Length(along.DotProduct(along), x);
        if (parts.SquaredRadius.Value > 0) rest -= parts.SquaredRadius.Sqrt();

        return WithValue(value, Length(across.DotProduct(across) + rest * rest, x));
    }

    private static Float64ScalarJet WithValue(double value, Float64ScalarJet x) => Float64ScalarJet.FromRates(value, x.Coefficients.Skip(1));

    private Float64ScalarJet Length(Float64ScalarJet squared, EuclideanVectorTangent point)
    {
        // Below this size only rounding errors decide the direction to the point.
        var limit = Space.Tolerances.Geometric * Math.Max(1, point.Value.L2Norm());
        if (squared.Value <= limit * limit)
            throw new ArgumentException("The distance has no derivative where it is zero.");

        return squared.Sqrt();
    }

    // ---------------------------------------------------------------------------------------------------- embedding

    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Embed(TSubspace value, EuclideanSubspaceTangent blade, bool setUnitWeight)
        => Embedding.Of(Space, value, blade, setUnitWeight, EuclideanOffset);
}

/// <summary>A Euclidean blade in the coordinates of a larger space.</summary>
internal static class Embedding
{
    public static SubspaceTangent<TSubspace, TBivector, TSimilitude> Of<TSubspace, TBivector, TSimilitude>(
        SpaceFamily<TSubspace, TBivector, TSimilitude> space, TSubspace value, EuclideanSubspaceTangent blade, bool setUnitWeight, int offset)
        where TSubspace : class where TBivector : class where TSimilitude : class
    {
        var (n, k) = (blade.Value.BasisMatrix.RowCount, blade.Grade);
        RealMatrix Larger(RealMatrix a)
        {
            var x = new DenseMatrix(space.Dimensions, k);
            if (k > 0) x.SetSubMatrix(offset, n, 0, k, a);

            return x;
        }

        return BladeRates.OfFrame(space, value, Larger(blade.Value.BasisMatrix), blade.N.Select(Larger).ToArray(),
            setUnitWeight ? new double[blade.Count] : blade.Rho);
    }
}

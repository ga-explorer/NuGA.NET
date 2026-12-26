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

using PGaSubspaceTangent = SubspaceTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>;
using PGaSimilitudeTangent = SimilitudeTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>;
using PGaVectorTangent = VectorTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>;

/// <summary>The rate rules of the projective space.</summary>
internal sealed class ProjectiveCalculus(
    SpaceFamily<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude> space, EuclideanQuadraticSpace euclideanSpace)
    : GeometryCalculus<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>(space, euclideanSpace)
{
    private int N => EuclideanSpace.Dimensions;

    protected override double PlaneSign => -1;

    public static EuclideanVectorTangent Cross(EuclideanVectorTangent a, EuclideanVectorTangent b) => new(a.Space,
        Motions.Cross(a.Value, b.Value), a.Map(p => Motions.Cross(a.D[p], b.Value) + Motions.Cross(a.Value, b.D[p])));

    /// <summary>The bivector of the field is Ω + a ∧ e_0.</summary>
    public override PGaSimilitudeTangent OfField(CanonicalSimilitude value, VelocityField[] fields)
        => new(Space, value, new double[fields.Length], fields.Select(f =>
        {
            var w = (RealMatrix)new DenseMatrix(N + 1, N + 1);
            w.SetSubMatrix(0, 0, f.Angular);
            for (var i = 0; i < N; i++) (w[i, N], w[N, i]) = (f.Linear[i], -f.Linear[i]);

            return w;
        }).ToArray());

    public RigidVelocity GetVelocity(PGaSimilitudeTangent motor, int direction)
    {
        var w = motor.W[direction - 1];

        return new RigidVelocity(w.Column(N, 0, N), w.SubMatrix(0, N, 0, N));
    }

    public PGaSimilitudeTangent Constant(CanonicalSimilitude motor, ScalarArgument like)
    {
        var c = Call(like);

        return new(Space, motor, c.Zeros, c.ZeroMatrices(N + 1, N + 1));
    }

    public PGaSimilitudeTangent LookAt(CanonicalSimilitude value, VectorArgument position, VectorArgument target, VectorArgument up)
    {
        var c = Call(position, target, up);
        var p = c.Vector(position);
        var f = c.Vector(target) - p;
        f /= f.Norm();
        var r = Cross(f, c.Vector(up));
        r /= r.Norm();
        var u = Cross(r, f);
        var m = DenseMatrix.OfColumnVectors(r.Value, u.Value, -f.Value);

        return OfField(value, c.Map(k =>
        {
            var w = DenseMatrix.OfColumnVectors(r.D[k], u.D[k], -f.D[k]).TransposeAndMultiply(m);

            return VelocityField.OfAngular(0.5 * (w - w.Transpose())).AfterTranslation(p.Value, p.D[k]);
        }));
    }

    public PGaSimilitudeTangent Reflection(CanonicalSimilitude value, PGaSubspaceTangent flat, EuclideanVectorTangent center)
    {
        var c = Call((SubspaceArgument<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>)flat);
        if (flat.Grade == 0) return new(Space, value, c.Zeros, c.ZeroMatrices(N + 1, N + 1));

        var normals = Normals(flat);
        var q = normals.Value.BasisMatrix;
        var r = DenseMatrix.CreateIdentity(N) - 2 * q.TransposeAndMultiply(q);
        var spin = c.Spin(normals);

        return OfField(value, c.Map(p => VelocityField.AboutPoint(2 * spin[p], r, center.Value, center.D[p])));
    }

    // ---------------------------------------------------------------------------------------------------- encoders

    /// <summary>The rates of a product of planes n + δ·e_0 that turns about a moving point.</summary>
    private PGaSubspaceTangent Moved(CallRates c, CanonicalSubspace value, EuclideanVectorTangent center, RealMatrix[] spin, double[] rho)
    {
        var q = value.BasisMatrix;
        if (q.ColumnCount == 0) return new(Space, value, rho, c.ZeroMatrices(N + 1, 0));

        var (v, offsets) = (q.SubMatrix(0, N, 0, q.ColumnCount), q.Row(N));
        var x = c.Map(p =>
        {
            var dv = spin[p] * v;
            var ds = v.TransposeThisAndMultiply(spin[p] * center.Value - center.D[p]);
            var (j, factors) = BladeRates.RemoveOffsets(offsets, ds, _ => true);
            if (factors is null) return dv.InsertRow(N, ds);

            rho[p] += factors[j];

            return (dv - v.Column(j).OuterProduct(factors)).InsertRow(N, new DenseVector(q.ColumnCount));
        });

        return PGaSubspaceTangent.FromFrame(Space, value, value.Weight, q, x, rho);
    }

    public PGaSubspaceTangent Point(CanonicalSubspace value, VectorArgument position, ScalarArgument weight)
    {
        var c = Call(position, weight);

        return Moved(c, value, c.Vector(position), c.ZeroMatrices(N, N), c.Relative(weight));
    }

    public PGaSubspaceTangent Flat(CanonicalSubspace value, VectorArgument center, EuclideanSubspaceArgument attitude, ScalarArgument weight)
    {
        var c = Call(center, attitude, weight);
        var (blade, relative) = (c.Blade(attitude), c.Relative(weight));

        return Moved(c, value, c.Vector(center), c.Spin(blade), c.Map(p => blade.Rho[p] + relative[p]));
    }

    public PGaSubspaceTangent Line(CanonicalSubspace value, VectorArgument position, VectorArgument direction, ScalarArgument weight)
    {
        var c = Call(position, direction, weight);

        return Flat(value, c.Vector(position), c.Vector(direction).ToSubspace(), c.Number(weight));
    }

    public PGaSubspaceTangent LineFromPlucker(CanonicalSubspace value, VectorArgument direction, VectorArgument moment, ScalarArgument weight)
    {
        var c = Call(direction, moment, weight);
        var d = c.Vector(direction);

        return Line(value, Cross(d, c.Vector(moment)) / d.DotProduct(d), d, c.Number(weight));
    }

    /// <summary>The blade weight·(v + δ·e_0) of grade 1.</summary>
    public PGaSubspaceTangent HyperPlane(CanonicalSubspace value, VectorArgument normal, ScalarArgument distance, ScalarArgument weight)
    {
        var c = Call(normal, distance, weight);
        var (n, dd) = (c.Vector(normal), c.Rates(distance));

        return BladeRates.OfFrame(Space, value, Extend(n.Value, distance.Value).ToColumnMatrix(),
            c.Map(p => Extend(n.D[p], dd[p]).ToColumnMatrix()), c.Relative(weight));
    }

    private static RealVector Extend(RealVector x, double last) => DenseVector.OfEnumerable(x.Append(last));

    private PGaSubspaceTangent Rebased(CanonicalSubspace value, PGaSubspaceTangent x)
        => BladeRates.OfFrame(Space, value, x.Value.BasisMatrix, x.N, x.Rho);

    public PGaSubspaceTangent Direction(CanonicalSubspace value, VectorArgument direction, ScalarArgument weight)
        => Rebased(value, HyperPlane(value.HodgeUndual(), direction, 0, weight).HodgeDual());

    public PGaSubspaceTangent IdealLine(CanonicalSubspace value, VectorArgument normal, ScalarArgument weight)
    {
        var c = Call(normal, weight);
        var n = c.Vector(normal);
        var plane = HyperPlane(Space.Subspace(Extend(n.Value, 0).ToColumnMatrix(), 1), n, 0, c.Number(weight));
        var e0 = new DenseVector(N + 1) { [N] = 1 };

        return Rebased(value, plane.GaOp(Space.Subspace(e0.ToColumnMatrix(), 1)));
    }

    public PGaSubspaceTangent Embed(CanonicalSubspace value, EuclideanSubspaceTangent blade, bool setUnitWeight)
        => Embedding.Of(Space, value, blade, setUnitWeight, 0);

    // ---------------------------------------------------------------------------------------------------- decoders

    /// <summary>The Euclidean parts of the planes of a flat as a blade.</summary>
    private EuclideanSubspaceTangent Normals(PGaSubspaceTangent flat)
    {
        var (k, value) = (flat.Grade, flat.Value);
        var a = value.BasisMatrix.SubMatrix(0, N, 0, k);

        return EuclideanSubspaceTangent.FromFrame(Euclidean, EuclideanSpace.Subspace(a, value.Weight), value.Weight, a,
            flat.N.Select(x => x.SubMatrix(0, N, 0, k)).ToArray(), flat.Rho);
    }

    public EuclideanVectorTangent DecodeCenter(RealVector value, PGaSubspaceTangent flat, VectorArgument? probePoint)
    {
        SubspaceArgument<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude> argument = flat;
        var c = probePoint is null ? Call(argument) : Call(argument, probePoint.Value);
        var q = c.Vector(probePoint ?? new DenseVector(N));
        var k = flat.Grade;
        if (k == 0) return q;

        var basis = flat.Value.BasisMatrix;

        return c.Vector(value, PointObjects.Foot(c, basis.SubMatrix(0, N, 0, k), c.Map(p => flat.N[p].SubMatrix(0, N, 0, k)),
            -basis.Row(N), c.Map(p => -flat.N[p].Row(N)), q));
    }

    public EuclideanSubspaceTangent DecodeAttitude(EuclideanSubspace value, PGaSubspaceTangent flat)
    {
        if (flat.Grade == 0) return new(Euclidean, value, flat.Rho, flat.N.Select(_ => (RealMatrix)new DenseMatrix(N, N)).ToArray());

        var x = Normals(flat).GaUndual();

        return BladeRates.OfFrame(Euclidean, value, x.Value.BasisMatrix, x.N, x.Rho);
    }

    /// <summary>The first n components of a vector.</summary>
    public EuclideanVectorTangent EuclideanPart(PGaVectorTangent x, RealVector? value = null)
        => new(Euclidean, value ?? x.Value.SubVector(0, N), x.D.Select(d => d.SubVector(0, N)).ToArray());
}

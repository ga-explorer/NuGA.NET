using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using static NuGA.NET.QuadraticSpaces.Calculus.CalculusMatrices;

namespace NuGA.NET.QuadraticSpaces.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The side on which the error of a versor acts.</summary>
public enum ErrorSide
{
    /// <summary>X = X̂·exp(δ).</summary>
    Body,

    /// <summary>X = exp(δ)·X̂.</summary>
    World
}

/// <summary>Creates the state spaces of versors.</summary>
public static class VersorStates
{
    /// <summary>The versors of a space that are products of exponentials of some bivectors.</summary>
    /// <param name="space">The space.</param>
    /// <param name="generators">The bivectors. Their commutators must be combinations of them. Null means all bivectors.</param>
    /// <param name="side">The side of the error.</param>
    public static VersorStates<TSubspace, TBivector, TSimilitude> Create<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space, IReadOnlyList<TBivector>? generators = null,
        ErrorSide side = ErrorSide.Body)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        => new(space.GetCalculus().Space, generators?.Select(g => g.CoefficientsMatrix).ToArray() ?? AllBivectors(space.Dimensions), side);

    private static RealMatrix[] AllBivectors(int n)
        => (from i in Enumerable.Range(0, n) from j in Enumerable.Range(i + 1, n - i - 1)
            select (RealMatrix)new DenseMatrix(n, n) { [i, j] = 1, [j, i] = -1 }).ToArray();
}

/// <summary>The versors that are products of exponentials of some bivectors, the generators.</summary>
public class VersorStates<TSubspace, TBivector, TSimilitude> : StateSpace<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    private readonly RealMatrix[] _generators;
    private readonly RealMatrix _maps; // the entries of G·M as columns
    private readonly RealMatrix _inverse;
    private readonly RealMatrix[] _structure; // the matrix of B ↦ [Gᵢ, B]
    private readonly RecentResults<TSimilitude, RealMatrix> _matrices;

    internal VersorStates(SpaceFamily<TSubspace, TBivector, TSimilitude> space, RealMatrix[] generators, ErrorSide side)
    {
        (Space, _generators, Side) = (space, generators, side);
        // The product of two null vectors moves no vector. It can appear in a commutator, so the maps are compared.
        _maps = DenseMatrix.OfColumns(generators.Select(g => ((RealMatrix)(g * space.Metric)).ToColumnMajorArray()));
        var svd = _maps.SafeSvd();
        if (svd.S.Count(s => s > 1e-12 * svd.S[0]) < generators.Length)
            throw new ArgumentException("The generators must be independent.");

        _inverse = svd.VT.Transpose().SubMatrix(0, generators.Length, 0, generators.Length)
            * DenseMatrix.Create(generators.Length, _maps.RowCount, (i, j) => svd.U[j, i] / svd.S[i]);
        _structure = generators.Select(a => Read(generators.Select(b =>
        {
            var product = a * space.Metric * b;

            return product - product.Transpose();
        }).ToArray())).ToArray();
        _matrices = new RecentResults<TSimilitude, RealMatrix>(space.Isometry);
    }

    /// <summary>The versors of a space whose derived class has all matrices in closed form.</summary>
    private protected VersorStates(SpaceFamily<TSubspace, TBivector, TSimilitude> space, ErrorSide side)
    {
        (Space, Side, _generators, _structure) = (space, side, [], []);
        (_maps, _inverse) = (new DenseMatrix(1), new DenseMatrix(1));
        _matrices = new RecentResults<TSimilitude, RealMatrix>(space.Isometry);
    }

    private protected VersorStates(VersorStates<TSubspace, TBivector, TSimilitude> other, ErrorSide side)
    {
        (Space, _generators, _maps, _inverse, _structure, Side) = (other.Space, other._generators, other._maps, other._inverse, other._structure, side);
        _matrices = other._matrices;
    }

    internal SpaceFamily<TSubspace, TBivector, TSimilitude> Space { get; }

    /// <summary>The side of the error.</summary>
    public ErrorSide Side { get; }

    private protected bool IsBody => Side == ErrorSide.Body;

    /// <inheritdoc />
    public override int Dimension => _generators.Length;

    /// <summary>The same versors with the error on the given side.</summary>
    public virtual VersorStates<TSubspace, TBivector, TSimilitude> WithSide(ErrorSide side) => side == Side ? this : new(this, side);

    /// <summary>The coordinates of bivectors, as columns.</summary>
    private protected virtual RealMatrix Read(RealMatrix[] bivectors, double rounding = 0)
    {
        if (bivectors.Length == 0) return new DenseMatrix(Dimension, 0);

        var flat = DenseMatrix.OfColumns(bivectors.Select(b => ((RealMatrix)(b * Space.Metric)).ToColumnMajorArray()));
        var x = _inverse * flat;
        if (MaxAbs(_maps * x - flat) > 1e-8 * MaxAbs(flat) + rounding)
            throw new InvalidOperationException("The bivector is not a combination of the generators.");

        return x;
    }

    private protected virtual RealMatrix Combine(RealVector coordinates)
    {
        var sum = new DenseMatrix(Space.Dimensions, Space.Dimensions);
        for (var k = 0; k < _generators.Length; k++)
            if (coordinates[k] != 0) _generators[k].Multiply(coordinates[k]).Add(sum, sum);

        return sum;
    }

    /// <summary>The bivector Σ δₖ·Gₖ.</summary>
    public TBivector GetBivector(RealVector coordinates) => Space.Bivector(Combine(coordinates));

    /// <summary>The numbers δ with Σ δₖ·Gₖ equal to a bivector.</summary>
    public RealVector GetCoordinates(TBivector bivector) => Read([Space.Coefficients(bivector)]).Column(0);

    /// <summary>The exponential of a change.</summary>
    public TSimilitude Exp(RealVector coordinates) => Space.Exp(GetBivector(coordinates));

    /// <summary>The coordinates of the logarithm of a versor.</summary>
    public RealVector Log(TSimilitude versor) => Log(versor, 1);

    private RealVector Log(TSimilitude versor, double size) => Read([Space.Coefficients(Space.Logarithm(versor))], 1e-12 * size).Column(0);

    private protected RealMatrix GetMatrix(TSimilitude versor) => _matrices.Get(versor);

    /// <summary>The matrix of B ↦ X·B·X⁻¹ on the coordinates.</summary>
    public virtual RealMatrix GetAdjoint(TSimilitude versor)
    {
        var r = GetMatrix(versor);

        return Read(_generators.Select(g => (r * g).TransposeAndMultiply(r)).ToArray());
    }

    /// <summary>The matrix of B ↦ [δ, B] on the coordinates.</summary>
    public virtual RealMatrix GetCommutatorMatrix(RealVector coordinates)
    {
        var sum = new DenseMatrix(Dimension, Dimension);
        for (var k = 0; k < Dimension; k++)
            if (coordinates[k] != 0) _structure[k].Multiply(coordinates[k]).Add(sum, sum);

        return sum;
    }

    /// <inheritdoc />
    /// <remarks>A product of many versors becomes a product of a few reflections again, so that a filter does not become slower
    /// with each step.</remarks>
    public override TSimilitude Check(TSimilitude x)
        => Space.ReflectionCount(x) <= 6 * Space.Dimensions ? x : Space.SimilitudeFromIsometry(_matrices.Get(x));

    /// <inheritdoc />
    public override TSimilitude Move(TSimilitude x, RealVector change)
        => IsBody ? Space.Compose(x, Exp(change)) : Space.Compose(Exp(change), x);

    /// <inheritdoc />
    public override RealVector Difference(TSimilitude x, TSimilitude y)
    {
        var back = Space.Inverse(x);
        // The rounding error of the product belongs to the size of its factors.
        var size = MaxAbs(_matrices.Get(x)) * MaxAbs(_matrices.Get(y));

        return Log(IsBody ? Space.Compose(back, y) : Space.Compose(y, back), size);
    }

    /// <inheritdoc />
    public override SimilitudeTangent<TSubspace, TBivector, TSimilitude> WithRates(TSimilitude x, RealMatrix rates)
    {
        var world = IsBody ? GetAdjoint(x) * rates : rates;

        return new(Space, x, new double[rates.ColumnCount], world.EnumerateColumns().Select(Combine).ToArray());
    }

    /// <inheritdoc />
    public override (TSimilitude Value, RealMatrix Rates) ReadRates(SimilitudeTangent<TSubspace, TBivector, TSimilitude> x)
    {
        if (x.Sigma.Any(s => s != 0)) throw new InvalidOperationException("The scaling factor of the versor changes.");

        var world = Read(x.W);

        return (x.Value, IsBody ? GetAdjoint(Space.Inverse(x.Value)) * world : world);
    }

    /// <inheritdoc />
    public override RealMatrix GetMoveDerivative(TSimilitude x, RealVector change)
    {
        var a = GetCommutatorMatrix(change);

        return FilterMatrices.Phi(IsBody ? -a : a);
    }

    /// <inheritdoc />
    public override RealMatrix GetStartDerivative(TSimilitude x, RealVector change)
    {
        var a = GetCommutatorMatrix(change);

        return -FilterMatrices.Phi(IsBody ? a : -a).Inverse();
    }

    internal Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> WithSide(
        Gaussian<TSimilitude, SimilitudeTangent<TSubspace, TBivector, TSimilitude>> x, ErrorSide side)
        => side == Side ? x : new(WithSide(side), x.Mean, x.Covariance.Map(GetAdjoint(side == ErrorSide.World ? x.Mean : Space.Inverse(x.Mean))));
}

/// <summary>A function of objects that keeps its last results. An update asks many times for the matrix of the same versor.</summary>
internal sealed class RecentResults<TKey, TResult>(Func<TKey, TResult> function) where TKey : class
{
    private volatile (TKey Key, TResult Result)[] _pairs = [];

    public TResult Get(TKey key)
    {
        var pairs = _pairs;
        foreach (var pair in pairs)
            if (ReferenceEquals(pair.Key, key)) return pair.Result;

        var result = function(key);
        _pairs = [(key, result), .. pairs.Take(5)];

        return result;
    }
}

/// <summary>Creates the state spaces of the transformations that PGA and CGA store as versors.</summary>
public static class MotorStates
{
    /// <summary>The translations, rotations or rigid motions as motors of projective geometric algebra.</summary>
    public static MotorStates<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude> Create(
        PGaGeometricSpace geometry, TransformationGroup group = TransformationGroup.Rigid, ErrorSide side = ErrorSide.Body)
        => group == TransformationGroup.Similarity
            ? throw new ArgumentException("PGA versors are Euclidean motions. Use a conformal space for this group.")
            : new(geometry.EuclideanSpaceBase.Dimensions, group, geometry.GetVersorAdapter(), geometry.Translation(new DenseVector(geometry.EuclideanSpaceBase.Dimensions)), side);

    /// <summary>The transformations as conformal versors in the canonical coordinates.</summary>
    public static MotorStates<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude> Create(
        CanonicalCGaGeometricSpace geometry, TransformationGroup group = TransformationGroup.Rigid, ErrorSide side = ErrorSide.Body)
        => new(geometry.EuclideanSpaceBase.Dimensions, group, geometry.GetVersorAdapter(), geometry.Translation(new DenseVector(geometry.EuclideanSpaceBase.Dimensions)), side);

    /// <summary>The transformations as conformal versors in the Witt coordinates.</summary>
    public static MotorStates<WittSubspace, WittBivector, WittSimilitude> Create(
        WittCGaGeometricSpace geometry, TransformationGroup group = TransformationGroup.Rigid, ErrorSide side = ErrorSide.Body)
        => new(geometry.EuclideanSpaceBase.Dimensions, group, geometry.GetVersorAdapter(), geometry.Translation(new DenseVector(geometry.EuclideanSpaceBase.Dimensions)), side);
}

/// <summary>The transformations of a group as versors of PGA or CGA.</summary>
/// <remarks>
/// The coordinates of a change are a velocity: first the vector a, then the entries (j, i) of Ω for the pairs i &lt; j in the
/// order (0,1), (0,2), …, (1,2), …, and then λ for similarities. A point y moves with a + Ω·y + λ·y.
/// </remarks>
public sealed class MotorStates<TSubspace, TBivector, TSimilitude> : VersorStates<TSubspace, TBivector, TSimilitude>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    private readonly VersorAdapter<TSubspace, TBivector, TSimilitude> _adapter;
    private readonly VelocityField[] _fields;
    private readonly RecentResults<TSimilitude, EuclideanMotion> _motions;

    internal MotorStates(int n, TransformationGroup group, VersorAdapter<TSubspace, TBivector, TSimilitude> adapter, TSimilitude one, ErrorSide side)
        : this(n, group, adapter, GetFields(group, n), adapter.WithFields(one, GetFields(group, n)), side)
    {
    }

    private MotorStates(int n, TransformationGroup group, VersorAdapter<TSubspace, TBivector, TSimilitude> adapter, VelocityField[] fields,
        SimilitudeTangent<TSubspace, TBivector, TSimilitude> generators, ErrorSide side) : base(generators.Space, generators.W, side)
    {
        (SpaceDimensions, Group, _adapter, _fields) = (n, group, adapter, fields);
        _motions = new RecentResults<TSimilitude, EuclideanMotion>(adapter.ToMotion);
    }

    private MotorStates(MotorStates<TSubspace, TBivector, TSimilitude> other, ErrorSide side) : base(other, side)
    {
        (SpaceDimensions, Group, _adapter, _fields, _motions) = (other.SpaceDimensions, other.Group, other._adapter, other._fields, other._motions);
    }

    private static VelocityField[] GetFields(TransformationGroup group, int n) => group == TransformationGroup.Conformal
        ? throw new ArgumentException("A filter needs translations, rotations, rigid motions or similarities.")
        : TransformationMap.GetGenerators(group, n);

    /// <summary>The dimension of the space in which the body moves.</summary>
    public int SpaceDimensions { get; }

    /// <summary>The transformations.</summary>
    public TransformationGroup Group { get; }

    /// <inheritdoc />
    public override VersorStates<TSubspace, TBivector, TSimilitude> WithSide(ErrorSide side)
        => side == Side ? this : new MotorStates<TSubspace, TBivector, TSimilitude>(this, side);

    /// <summary>The coordinates of a velocity, or of a displacement during a time.</summary>
    /// <exception cref="ArgumentException">The group does not have this velocity.</exception>
    public RealVector GetChange(RigidVelocity velocity, double time = 1)
    {
        var d = DenseVector.Create(Dimension, k => time * (_fields[k].Linear.DotProduct(velocity.Linear)
            + 0.5 * TraceOfProduct(_fields[k].Angular.Transpose(), velocity.Angular) + _fields[k].Scale * velocity.Scale));
        var back = GetVelocity(d);
        var size = Math.Abs(time) * (velocity.Linear.L2Norm() + velocity.Angular.FrobeniusNorm() + Math.Abs(velocity.Scale));
        if (!((back.Linear - time * velocity.Linear).L2Norm() + (back.Angular - time * velocity.Angular).FrobeniusNorm()
              + Math.Abs(back.Scale - time * velocity.Scale) <= 1e-8 * size))
            throw new ArgumentException("The group does not have this velocity.");

        return d;
    }

    /// <summary>The velocity with the given coordinates.</summary>
    public RigidVelocity GetVelocity(RealVector change)
    {
        var f = TransformationMap.Combine(_fields, change);

        return new RigidVelocity(f.Linear, f.Angular, f.Scale);
    }

    /// <summary>Independent errors with one standard deviation for each part.</summary>
    /// <param name="linear">For the vector a, a length.</param>
    /// <param name="angular">For the angles, in radians.</param>
    /// <param name="scale">For the relative lengths of a similarity.</param>
    public Covariance GetCovariance(double linear = 0, double angular = 0, double scale = 0)
        => Covariance.FromDeviations(_fields.Select(f => f.Scale != 0 ? scale : f.Linear.L2Norm() > 0 ? linear : angular));

    /// <summary>The map x ↦ s·R·x + t of a versor.</summary>
    public EuclideanMotion Decode(TSimilitude versor) => _motions.Get(versor);

    /// <summary>The versor of the map x ↦ s·R·x + t.</summary>
    public TSimilitude Encode(EuclideanMotion motion) => _adapter.OfMotion(motion);

    /// <summary>The velocity fields of the moved points, one for each direction.</summary>
    internal VelocityField[] GetFields(SimilitudeTangent<TSubspace, TBivector, TSimilitude> x)
    {
        // The coordinates on the world side belong to the fields of the generators.
        var world = ((MotorStates<TSubspace, TBivector, TSimilitude>)WithSide(ErrorSide.World)).ReadRates(x).Rates;

        return world.EnumerateColumns().Select(d => TransformationMap.Combine(_fields, d)).ToArray();
    }
}

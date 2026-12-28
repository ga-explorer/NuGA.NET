using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Spaces;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;

namespace NuGA.NET.QuadraticSpaces.Outermorphisms;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// The extension D(a ∧ b) = D(a) ∧ b + a ∧ D(b) of a linear operator x ↦ D·x.
/// <para>
/// It is the velocity of a flow: if vectors move by x′ = D·x, every blade, bivector and multivector X moves by X′ = D(X), and Exp(t) is
/// the <see cref="Outermorphism{TSpace}"/> that moves them by the time t. The static class <see cref="OuterDerivation"/> creates it.
/// </para>
/// </summary>
/// <typeparam name="TSpace">The class of the space.</typeparam>
public sealed class OuterDerivation<TSpace> where TSpace : QuadraticSpaceBase
{
    private readonly Outermorphism<TSpace> _map;

    internal OuterDerivation(TSpace space, RealMatrix matrix)
    {
        _map = new Outermorphism<TSpace>(space, matrix);
    }

    /// <summary>The space.</summary>
    public TSpace Space => _map.Space;

    internal DenseMatrix Matrix => _map.Matrix;

    /// <summary>A copy of the matrix D.</summary>
    public RealMatrix GetMatrix() => _map.GetMatrix();

    /// <summary>The outermorphism of the same operator. It has the same effect on vectors but not on other objects.</summary>
    public Outermorphism<TSpace> ToOutermorphism() => _map;

    // ------------------------------------------------------------------------------------------------- maps of objects

    /// <summary>D·x.</summary>
    public RealVector MapVector(RealVector vector) => _map.MapVector(vector);

    /// <summary>The geometric algebra of the space. <see cref="MapMultivector"/> takes and returns its multivectors.</summary>
    public XGaQuadraticSpaceAlgebra Algebra => _map.InputAlgebra;

    /// <summary>The derivation of a multivector of <see cref="Algebra"/>.</summary>
    public XGaFloat64Multivector MapMultivector(XGaFloat64Multivector multivector)
    {
        ArgumentNullException.ThrowIfNull(multivector);
        var target = Algebra.Processor;
        var vectors = DenseMatrix.CreateIdentity(Space.Dimensions).EnumerateColumns().Select(c => Algebra.FromVector(c)).ToArray();
        var rates = Matrix.EnumerateColumns().Select(c => Algebra.FromVector(c)).ToArray();
        XGaFloat64Multivector result = target.Scalar(0.0);
        foreach (var (id, scalar) in Algebra.ToCoordinates(multivector).IdScalarPairs)
        {
            var indices = id.ToArray();
            for (var j = 0; j < indices.Length; j++)
            {
                // One vector of the basis blade is replaced by its image.
                XGaFloat64KVector term = target.Scalar(scalar);
                for (var i = 0; i < indices.Length; i++) term = term.Op((i == j ? rates : vectors)[indices[i]]);
                result += term;
            }
        }

        return result;
    }

    // ----------------------------------------------------------------------------------------------------- operations

    /// <summary>The flow exp(t·D), which moves every object by the time t.</summary>
    public Outermorphism<TSpace> Exp(double time = 1.0)
        => new(Space, OutermorphismCore.Exponential(time * Matrix), OutermorphismCore.Exponential(-time * Matrix));

    /// <summary>The derivation D·E − E·D.</summary>
    public OuterDerivation<TSpace> Commutator(OuterDerivation<TSpace> other)
    {
        Check(other);

        return new OuterDerivation<TSpace>(Space, Matrix * other.Matrix - other.Matrix * Matrix);
    }

    private void Check(OuterDerivation<TSpace> other)
    {
        ArgumentNullException.ThrowIfNull(other);
        if (!OutermorphismCore.HaveSameMetric(Space, other.Space))
            throw new ArgumentException("The object must belong to the space of the derivation.", nameof(other));
    }

    /// <summary>The sum of two derivations.</summary>
    public static OuterDerivation<TSpace> operator +(OuterDerivation<TSpace> a, OuterDerivation<TSpace> b)
    {
        a.Check(b);

        return new OuterDerivation<TSpace>(a.Space, a.Matrix + b.Matrix);
    }

    /// <summary>The difference of two derivations.</summary>
    public static OuterDerivation<TSpace> operator -(OuterDerivation<TSpace> a, OuterDerivation<TSpace> b)
    {
        a.Check(b);

        return new OuterDerivation<TSpace>(a.Space, a.Matrix - b.Matrix);
    }

    /// <summary>The derivation −D.</summary>
    public static OuterDerivation<TSpace> operator -(OuterDerivation<TSpace> a) => new(a.Space, -a.Matrix);

    /// <summary>The derivation c·D.</summary>
    public static OuterDerivation<TSpace> operator *(double factor, OuterDerivation<TSpace> a) => new(a.Space, factor * a.Matrix);

    /// <summary>The derivation c·D.</summary>
    public static OuterDerivation<TSpace> operator *(OuterDerivation<TSpace> a, double factor) => factor * a;

    /// <summary>The derivation D/c.</summary>
    public static OuterDerivation<TSpace> operator /(OuterDerivation<TSpace> a, double divisor) => new(a.Space, a.Matrix / divisor);

    // ----------------------------------------------------------------------------------------------------- properties

    /// <summary>The relative rate of the volume, D(I) = tr(D)·I.</summary>
    public double Trace() => _map.Trace();

    /// <summary>
    /// The self-adjoint part, which changes lengths and angles (the rate of strain). The method SkewBivector gives the rest, which is the
    /// angular velocity.
    /// </summary>
    /// <exception cref="InvalidOperationException">The metric is degenerate.</exception>
    public OuterDerivation<TSpace> SymmetricPart() => new(Space, _map.SymmetricPart().Matrix);

    /// <summary>True if the flow keeps all inner products.</summary>
    public bool GeneratesIsometries() => _map.IsSkewAdjoint();

    /// <summary>
    /// The matrix of the derivation on k-vectors. The basis blades are in the order of ascending bit masks.
    /// </summary>
    /// <param name="grade">The grade k.</param>
    public RealMatrix CompoundMatrix(int grade)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(grade);

        return OutermorphismCore.AdditiveCompoundMatrix(Matrix, grade);
    }

    /// <inheritdoc />
    public override string ToString() => $"OuterDerivation({Space.GetType().Name}({Space.Dimensions}))";
}

/// <summary>Creates derivations, and applies them to the objects of a space.</summary>
public static class OuterDerivation
{
    /// <summary>The derivation with a given matrix D.</summary>
    public static OuterDerivation<TSpace> FromMatrix<TSpace>(TSpace space, RealMatrix matrix) where TSpace : QuadraticSpaceBase => new(space, matrix);

    /// <summary>The derivation x ↦ B·x of a bivector. Its flow is the rotation exp(t·B).</summary>
    public static OuterDerivation<TSpace> FromBivector<TSpace, TSubspace, TBivector, TSimilitude>(
        QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude> bivector)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
        => new(bivector.BaseSpace, bivector.GetIsometryGeneratorMatrix());

    /// <summary>The flow from one time to another one of a derivation that depends on the time.</summary>
    /// <remarks>
    /// The result is the map Φ with X(end) = Φ(X(start)) for X′ = D(t)(X). Each step uses the Magnus expansion of fourth order: D at two
    /// times and one commutator. The error falls with the fourth power of the number of steps. If all D(t) generate isometries, the
    /// result is an isometry for any number of steps.
    /// </remarks>
    /// <param name="derivation">The derivation D(t).</param>
    /// <param name="start">The first time.</param>
    /// <param name="end">The last time.</param>
    /// <param name="steps">The number of steps.</param>
    public static Outermorphism<TSpace> MagnusExp<TSpace>(Func<double, OuterDerivation<TSpace>> derivation, double start, double end, int steps = 1)
        where TSpace : QuadraticSpaceBase
    {
        ArgumentNullException.ThrowIfNull(derivation);
        ArgumentOutOfRangeException.ThrowIfLessThan(steps, 1);

        return Magnus(derivation, Enumerable.Range(0, steps + 1).Select(i => start + i * ((end - start) / steps)).ToArray());
    }

    /// <summary>The flow from the first to the last time of a derivation that is known at some times.</summary>
    /// <remarks>
    /// Between the samples the derivation is a cubic polynomial through the four nearest ones, so the error falls with the fourth power of
    /// their distance.
    /// </remarks>
    /// <param name="times">The times, at least two, in ascending order.</param>
    /// <param name="derivations">The derivations at these times.</param>
    public static Outermorphism<TSpace> MagnusExp<TSpace>(IReadOnlyList<double> times, IReadOnlyList<OuterDerivation<TSpace>> derivations)
        where TSpace : QuadraticSpaceBase
    {
        ArgumentNullException.ThrowIfNull(times);
        ArgumentNullException.ThrowIfNull(derivations);
        var t = times.ToArray();
        if (t.Length < 2 || t.Length != derivations.Count || Enumerable.Range(1, t.Length - 1).Any(i => !(t[i] > t[i - 1])))
            throw new ArgumentException("Expected at least two samples with ascending times.");
        var space = derivations[0].Space;
        foreach (var d in derivations) RequireMember(space, d.Space);

        return Magnus(time =>
        {
            var count = Math.Min(4, t.Length);
            var next = Array.FindIndex(t, x => x >= time);
            var first = Math.Clamp(Math.Clamp(next - 1, 0, t.Length - 2) - 1, 0, t.Length - count);
            RealMatrix sum = new DenseMatrix(space.Dimensions, space.Dimensions);
            for (var i = first; i < first + count; i++)
            {
                var factor = 1.0;
                for (var j = first; j < first + count; j++)
                    if (j != i) factor *= (time - t[j]) / (t[i] - t[j]);
                sum += factor * derivations[i].Matrix;
            }

            return new OuterDerivation<TSpace>(space, sum);
        }, t);
    }

    private static Outermorphism<TSpace> Magnus<TSpace>(Func<double, OuterDerivation<TSpace>> derivation, double[] times) where TSpace : QuadraticSpaceBase
    {
        Outermorphism<TSpace>? result = null;
        for (var i = 1; i < times.Length; i++)
        {
            var (h, middle) = (times[i] - times[i - 1], 0.5 * (times[i] + times[i - 1]));
            var (a, b) = (derivation(middle - h * Math.Sqrt(3.0) / 6.0), derivation(middle + h * Math.Sqrt(3.0) / 6.0));
            var step = (0.5 * h * (a + b) + Math.Sqrt(3.0) / 12.0 * h * h * b.Commutator(a)).Exp();
            result = result is null ? step : step * result;
        }

        return result!;
    }

    private static void RequireMember(QuadraticSpaceBase space, QuadraticSpaceBase objectSpace)
    {
        if (!OutermorphismCore.HaveSameMetric(space, objectSpace))
            throw new ArgumentException("The object must belong to the space of the derivation.");
    }

    /// <summary>The bivector with the coefficients D·C + C·Dᵀ.</summary>
    public static TBivector MapBivector<TSpace, TSubspace, TBivector, TSimilitude>(
        this OuterDerivation<TSpace> derivation, QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude> bivector)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        RequireMember(derivation.Space, bivector.BaseSpace);
        var x = derivation.Matrix * bivector.CoefficientsMatrix;

        return derivation.Space.BivectorFromCoefficientsMatrix(x - x.Transpose());
    }

    /// <summary>A blade with its rate D(B), as a tangent with one direction.</summary>
    /// <remarks>
    /// The derivation of a blade is not a blade in general, so the rate consists of the relative rate of the weight and the motion of
    /// the basis.
    /// </remarks>
    public static SubspaceTangent<TSubspace, TBivector, TSimilitude> RateOf<TSpace, TSubspace, TBivector, TSimilitude>(
        this OuterDerivation<TSpace> derivation, QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> subspace)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        RequireMember(derivation.Space, subspace.BaseSpace);
        var q = subspace.BasisMatrix;

        return SubspaceTangent<TSubspace, TBivector, TSimilitude>.FromFrame(
            derivation.Space.GetCalculus().Space, (TSubspace)subspace, subspace.Weight, q, [derivation.Matrix * q], [0.0]);
    }
}

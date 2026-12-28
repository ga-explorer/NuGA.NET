using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace NuGA.NET.QuadraticSpaces.Outermorphisms;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The outermorphism of a linear operator, which maps a quadratic space to itself.</summary>
/// <typeparam name="TSpace">The class of the space.</typeparam>
public sealed class Outermorphism<TSpace> : Outermorphism<TSpace, TSpace>
    where TSpace : QuadraticSpaceBase
{
    internal Outermorphism(TSpace space, RealMatrix matrix, RealMatrix? knownInverse = null)
        : base(space, space, matrix, knownInverse)
    {
    }

    /// <summary>The space.</summary>
    public TSpace Space => InputSpace;

    /// <summary>The map "first <paramref name="first"/>, then this one".</summary>
    public Outermorphism<TSpace> Compose(Outermorphism<TSpace> first)
    {
        ArgumentNullException.ThrowIfNull(first);
        var (matrix, inverse) = ComposeCore(first.Space, first.Matrix, first.KnownInverse);

        return new Outermorphism<TSpace>(Space, matrix, inverse);
    }

    /// <summary>The map "first <paramref name="first"/>, then <paramref name="second"/>".</summary>
    public static Outermorphism<TSpace> operator *(Outermorphism<TSpace> second, Outermorphism<TSpace> first) => second.Compose(first);

    /// <inheritdoc />
    public override Outermorphism<TSpace> Inverse() => new(Space, InverseMatrix(), Matrix);

    /// <inheritdoc />
    public override Outermorphism<TSpace> Transpose() => new(Space, Matrix.Transpose(), KnownInverse?.Transpose());

    /// <inheritdoc />
    public override Outermorphism<TSpace> Adjoint()
    {
        var (matrix, inverse) = AdjointMatrices();

        return new Outermorphism<TSpace>(Space, matrix, inverse);
    }

    /// <inheritdoc />
    public override Outermorphism<TSpace> InverseTranspose() => Inverse().Transpose();

    /// <inheritdoc />
    public override Outermorphism<TSpace> InverseAdjoint() => Inverse().Adjoint();

    /// <inheritdoc />
    public override Outermorphism<TSpace> Adjugate() => new(Space, AdjugateMatrix());

    /// <inheritdoc />
    public override Outermorphism<TSpace> LowRankApproximation(int rank) => new(Space, SingularValueDecomposition().TruncatedMatrix(rank));

    /// <inheritdoc />
    public override Outermorphism<TSpace> Pseudoinverse(int? rank = null)
        => rank is null && IsInvertible ? Inverse() : new(Space, SingularValueDecomposition().PseudoinverseMatrix(rank));

    /// <summary>The map applied <paramref name="exponent"/> times. A negative exponent needs an inverse.</summary>
    public Outermorphism<TSpace> Power(int exponent)
    {
        var factor = exponent < 0 ? Inverse() : this;
        var identity = DenseMatrix.CreateIdentity(Space.Dimensions);
        var result = new Outermorphism<TSpace>(Space, identity, identity);
        for (var k = Math.Abs((long)exponent); k > 0; k >>= 1)
        {
            if ((k & 1) == 1) result = result.Compose(factor);
            if (k > 1) factor = factor.Compose(factor);
        }

        return result;
    }

    /// <summary>True if f(f(x)) = f(x).</summary>
    public bool IsProjection()
    {
        var size = Matrix.FrobeniusNorm();

        return IsNear(Matrix * Matrix - Matrix, Math.Max(size, size * size));
    }

    /// <summary>True if f(f(x)) = x, as for every reflection.</summary>
    public bool IsInvolution()
    {
        var size = Matrix.FrobeniusNorm();

        return IsNear(Matrix * Matrix - DenseMatrix.CreateIdentity(Space.Dimensions), Math.Max(1.0, size * size));
    }

    /// <summary>True if f(x)·y = x·f(y). This also has a meaning in a degenerate metric.</summary>
    public bool IsSelfAdjoint()
    {
        var product = Space.GetMetricWeightedColumnVectors(Matrix);

        return IsNear(product - product.Transpose(), Space.MetricEntryScale * Matrix.FrobeniusNorm());
    }

    /// <summary>True for a projection along the directions that are orthogonal to its image.</summary>
    public bool IsOrthogonalProjection() => IsProjection() && IsSelfAdjoint();

    /// <summary>True if f(x)·y = −x·f(y), so that the map is x ↦ B·x for a bivector B.</summary>
    public bool IsSkewAdjoint()
    {
        var product = Space.GetMetricWeightedColumnVectors(Matrix);

        return IsNear(product + product.Transpose(), Space.MetricEntryScale * Matrix.FrobeniusNorm());
    }

    /// <summary>True if the map commutes with its adjoint. The metric must not be degenerate.</summary>
    /// <exception cref="InvalidOperationException">The metric is degenerate.</exception>
    public bool IsNormal()
    {
        var adjoint = Adjoint().Matrix;

        return IsNear(Matrix * adjoint - adjoint * Matrix, Matrix.FrobeniusNorm() * adjoint.FrobeniusNorm());
    }

    /// <inheritdoc />
    public override OutermorphismKinds Classify()
        => base.Classify()
           | If(IsProjection(), OutermorphismKinds.Projection)
           | If(IsOrthogonalProjection(), OutermorphismKinds.OrthogonalProjection)
           | If(IsInvolution(), OutermorphismKinds.Involution)
           | If(IsSelfAdjoint(), OutermorphismKinds.SelfAdjoint)
           | If(IsSkewAdjoint(), OutermorphismKinds.SkewAdjoint)
           | If(!Space.IsDegenerate && IsNormal(), OutermorphismKinds.Normal);

    /// <summary>The smallest k > 0 with fᵏ = 1, or null if there is none up to a limit.</summary>
    /// <param name="maxOrder">The limit.</param>
    public int? GetOrder(int maxOrder = 120)
    {
        // All powers of a map of finite order are bounded, so an eigenvalue with another size settles it.
        if (Matrix.Evd().EigenValues.Any(e => Math.Abs(e.Magnitude - 1.0) > 1e-3)) return null;

        var (identity, size) = (DenseMatrix.CreateIdentity(Space.Dimensions), Matrix.FrobeniusNorm());
        RealMatrix power = Matrix;
        var largest = size;
        for (var k = 1; k <= maxOrder; k++)
        {
            if (IsNear(power - identity, Math.Max(1.0, largest * size))) return k;
            power *= Matrix;
            largest = Math.Max(largest, power.FrobeniusNorm());
        }

        return null;
    }

    /// <summary>
    /// True if the map returns to the identity after at most <paramref name="maxOrder"/> steps. See <see cref="GetOrder"/>.
    /// </summary>
    public bool IsFiniteOrder(int maxOrder = 120) => GetOrder(maxOrder) is not null;

    /// <summary>The same map for another observer, g ∘ f ∘ g⁻¹ for an invertible map g from this space to the one of the observer.</summary>
    public Outermorphism<TOtherSpace> ConjugateBy<TOtherSpace>(Outermorphism<TSpace, TOtherSpace> change) where TOtherSpace : QuadraticSpaceBase
    {
        ArgumentNullException.ThrowIfNull(change);
        var result = change.Compose<TSpace>(this).Compose(change.Inverse());

        return new Outermorphism<TOtherSpace>(change.OutputSpace, result.Matrix, result.KnownInverse);
    }

    /// <summary>The map f/|det f|^(1/n), whose determinant is 1 or −1. In mechanics it is the isochoric part of a deformation.</summary>
    /// <exception cref="InvalidOperationException">The map is singular.</exception>
    public Outermorphism<TSpace> VolumePreservingPart()
    {
        var (sign, size) = SignAndLogDeterminant();
        if (sign == 0) throw new InvalidOperationException("The map is singular, so it has no volume-preserving part.");
        var factor = Math.Exp(-size / Matrix.RowCount);

        return new Outermorphism<TSpace>(Space, factor * Matrix, KnownInverse is null ? null : KnownInverse / factor);
    }

    /// <summary>The parts f = boost ∘ rotation for an observer in a Lorentzian space.</summary>
    /// <remarks>The rotation keeps the observer, and the boost turns the observer into its image.</remarks>
    /// <param name="observer">The vector of the time axis of the observer.</param>
    /// <exception cref="ArgumentException">The observer is not a timelike vector of a space with one time dimension.</exception>
    /// <exception cref="InvalidOperationException">The map is not an isometry, or it reverses the time direction.</exception>
    public BoostAndRotation<TSpace> BoostAndRotation(RealVector observer)
    {
        ArgumentNullException.ThrowIfNull(observer);
        if (observer.Count != Space.Dimensions) throw new ArgumentException("The observer must have the dimension of the space.", nameof(observer));

        var (p, q, r) = Space.Signature;
        var square = Space.InnerProduct(observer, observer);
        if (r > 0 || !((q == 1 && square < 0.0) || (p == 1 && square > 0.0)))
            throw new ArgumentException("The observer must be a timelike vector of a space with one time dimension.", nameof(observer));
        if (!IsIsometry()) throw new InvalidOperationException("The map is not an isometry.");

        double sign = Math.Sign(square);
        var u = observer / Math.Sqrt(Math.Abs(square));
        var v = MapVector(u);
        if (!(sign * Space.InnerProduct(u, v) > 0.0)) throw new InvalidOperationException("The map reverses the time direction of the observer.");

        var d = v - u;
        var rapidity = 2.0 * Math.Asinh(0.5 * Math.Sqrt(Math.Max(-sign * Space.InnerProduct(d, d), 0.0)));
        // The reflection in the hyperplane of u and then the one of u + v take u to v and keep all vectors orthogonal to both.
        var boost = Outermorphism.HyperplaneReflection(Space, u + v) * Outermorphism.HyperplaneReflection(Space, u);
        var velocity = v / Math.Cosh(rapidity) - u;
        var w = velocity * (rapidity == 0.0 ? 1.0 : rapidity / Math.Tanh(rapidity));
        var generator = sign * (w.OuterProduct(Space.GetMetricWeightedVector(u)) - u.OuterProduct(Space.GetMetricWeightedVector(w)));

        return new BoostAndRotation<TSpace>(u, boost, boost.Inverse() * this, rapidity, velocity, new OuterDerivation<TSpace>(Space, generator));
    }

    // ------------------------------------------------------------------------------------------------------- invariants

    /// <summary>The sum of the eigenvalues.</summary>
    public double Trace() => Matrix.Trace();

    /// <summary>The traces of the map on the k-vectors for k = 0 … n, which do not depend on the coordinates.</summary>
    /// <remarks>
    /// The first ones are 1 and the trace, and the last one is the determinant. They are the coefficients in det(1 + t·f) = Σ c_k·tᵏ.
    /// </remarks>
    public double[] CharacteristicCoefficients()
    {
        var n = Matrix.RowCount;
        var c = new System.Numerics.Complex[n + 1];
        c[0] = 1.0;
        // The sums stay accurate if the eigenvalues come by size, because the largest products then come last.
        var values = Matrix.Evd().EigenValues.OrderBy(x => x.Magnitude).ToArray();
        foreach (var value in values)
            for (var k = n; k > 0; k--) c[k] += value * c[k - 1];

        var result = c.Select(x => x.Real).ToArray();
        result[n] = Determinant();

        return result;
    }

    /// <summary>The self-adjoint part (f + f̄)/2. The metric must not be degenerate.</summary>
    /// <exception cref="InvalidOperationException">The metric is degenerate.</exception>
    public Outermorphism<TSpace> SymmetricPart() => new(Space, 0.5 * (Matrix + Adjoint().Matrix));

    /// <summary>The part (f − f̄)/2, which is x ↦ B·x for the bivector B of the method SkewBivector.</summary>
    /// <exception cref="InvalidOperationException">The metric is degenerate.</exception>
    public Outermorphism<TSpace> SkewPart() => new(Space, 0.5 * (Matrix - Adjoint().Matrix));

    // --------------------------------------------------------------------------------------------- logarithm and powers

    /// <summary>The principal logarithm: the derivation D with exp(D) = f.</summary>
    /// <remarks>A rotation by 180° has no principal logarithm of its matrix, but the logarithm of a similitude covers it.</remarks>
    /// <exception cref="InvalidOperationException">A real eigenvalue is negative or 0.</exception>
    public OuterDerivation<TSpace> Log() => new(Space, OutermorphismCore.PrincipalLogarithm(this));

    /// <summary>
    /// The map exp(p·log f). The square root is the one for p = ½. See <see cref="Power"/> for integers.
    /// </summary>
    /// <exception cref="InvalidOperationException">The map has no principal logarithm.</exception>
    public Outermorphism<TSpace> FractionalPower(double exponent) => Log().Exp(exponent);

    /// <summary>The same map on the multivectors of the processor of <see cref="Outermorphism{TInSpace,TOutSpace}.InputAlgebra"/>.</summary>
    public XGaFloat64LinearMapOutermorphism ToXGaOutermorphism()
        => (InputAlgebra.ToProcessorMatrix * Matrix * InputAlgebra.ToCoordinatesMatrix).ColumnsToOutermorphism(InputAlgebra.Processor);
}

/// <summary>The parts f = boost ∘ rotation of an isometry of a Lorentzian space for one observer.</summary>
/// <param name="Observer">The unit vector of the time axis of the observer.</param>
/// <param name="Boost">The boost, which acts last.</param>
/// <param name="Rotation">The rotation or rotoreflection of the space of the observer, which acts first.</param>
/// <param name="Rapidity">The angle φ of the boost. It is not negative.</param>
/// <param name="Velocity">
/// The velocity of the image of the observer in units of the speed of light. It is orthogonal to the observer and has the length tanh φ.
/// </param>
/// <param name="Generator">The derivation whose exponential is the boost. The method SkewBivector gives its bivector.</param>
public sealed record BoostAndRotation<TSpace>(
    RealVector Observer, Outermorphism<TSpace> Boost, Outermorphism<TSpace> Rotation, double Rapidity, RealVector Velocity,
    OuterDerivation<TSpace> Generator)
    where TSpace : QuadraticSpaceBase;

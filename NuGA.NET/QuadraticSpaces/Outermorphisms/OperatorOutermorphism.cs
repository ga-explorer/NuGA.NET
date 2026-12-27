using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.Matrices;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace NuGA.NET.QuadraticSpaces.Outermorphisms;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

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

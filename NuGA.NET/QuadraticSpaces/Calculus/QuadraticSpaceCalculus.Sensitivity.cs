using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.Matrices.MatrixFunctions;
using static NuGA.NET.QuadraticSpaces.Calculus.CalculusMatrices;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = Matrix<double>;

/// <remarks>
/// A condition number κ says how many digits a result can lose: a relative error e of the argument can cause a relative error
/// κ·e of the result. Errors are measured by the root of the sum of the squared matrix entries. The estimates need only a few
/// derivatives and adjoint derivatives, not the matrix of the derivative for all directions.
/// </remarks>
public sealed partial class QuadraticSpaceCalculus<TSubspace, TBivector, TSimilitude>
{
    private static RealMatrix Skew(RealMatrix a) => MatrixFunctionDerivatives.SkewPart(a);

    /// <summary>The adjoint derivative of the exponential.</summary>
    /// <remarks>
    /// For each bivector rate C′ (a skew-symmetric coefficient matrix) the sum of the products of the entries of Y and of the
    /// derivative of the matrix exp(B) along C′ equals the sum for the result and C′. If Y is the gradient of a function by the
    /// entries of exp(B), the result is its gradient by the coefficient matrix of B.
    /// </remarks>
    /// <param name="bivector">The bivector B.</param>
    /// <param name="y">The n×n matrix Y.</param>
    public RealMatrix ExponentialAdjoint(TBivector bivector, RealMatrix y)
    {
        var r = _space.Isometry(_space.Exp(bivector));

        return _space.Generator(bivector).Transpose().SkewExponentialRates([Skew(y.TransposeAndMultiply(_space.Metric * r))])[0];
    }

    /// <summary>The adjoint derivative of the logarithm.</summary>
    /// <remarks>
    /// For each angular velocity W of the similitude the sum of the products of the entries of Y and of the rate of the logarithm
    /// equals the sum for the result and W.
    /// </remarks>
    /// <param name="similitude">The similitude.</param>
    /// <param name="y">The skew-symmetric n×n matrix Y.</param>
    /// <exception cref="ArgumentException">The similitude has a half turn, where the logarithm jumps.</exception>
    public RealMatrix LogarithmAdjoint(TSimilitude similitude, RealMatrix y)
        => _space.Generator(_space.Logarithm(similitude)).Transpose().SkewLogarithmRates([Skew(y)])[0];

    /// <summary>The root of the largest eigenvalue of a symmetric operator on the skew-symmetric matrices, by power iteration.</summary>
    private double RootOfLargestEigenvalue(Func<RealMatrix, RealMatrix> apply)
    {
        // The fractions of k²φ look random, and every language gives the same numbers.
        var x = Skew(DenseMatrix.Create(N, N, (i, j) =>
        {
            double k = i * N + j + 1;

            return k * k * 0.6180339887498949 % 1 - 0.5;
        }));
        var size = 0d;
        for (var i = 0; i < 100; i++)
        {
            x = apply(x / x.FrobeniusNorm());
            var next = x.FrobeniusNorm();
            var isDone = !double.IsFinite(next) || next == 0 || Math.Abs(next - size) <= 1e-4 * next;
            size = next;
            if (isDone) break;
        }

        return Math.Sqrt(size);
    }

    /// <summary>
    /// An estimate of the relative condition number of the exponential of a bivector. It is a lower bound, in general within 1%.
    /// </summary>
    public double ExponentialCondition(TBivector bivector)
    {
        var size = _space.Coefficients(bivector).FrobeniusNorm();
        if (N < 2 || size == 0) return 0;
        var r = _space.Isometry(_space.Exp(bivector));
        var generator = _space.Generator(bivector);
        var transposed = generator.Transpose();
        var mr = _space.Metric * r;
        var square = mr.TransposeAndMultiply(mr);

        return RootOfLargestEigenvalue(c => transposed.SkewExponentialRates(
            [Skew(generator.SkewExponentialRates([c])[0] * square)])[0]) * size / r.FrobeniusNorm();
    }

    /// <summary>
    /// An estimate of the relative condition number of the logarithm of a similitude, for errors that keep it a similitude. It is
    /// a lower bound, in general within 1%.
    /// </summary>
    /// <returns>
    /// The number. It is infinite at a half turn, where the logarithm jumps, and at the identity, where the logarithm is zero.
    /// </returns>
    /// <exception cref="InvalidOperationException">The metric is degenerate.</exception>
    public double LogarithmCondition(TSimilitude similitude)
    {
        if (N < 2) return 0;
        var bivector = _space.Logarithm(similitude);
        var size = _space.Coefficients(bivector).FrobeniusNorm();
        if (size == 0) return double.PositiveInfinity;
        if (_space.IsDegenerate)
            throw new InvalidOperationException("The condition number of the logarithm needs a metric that is not degenerate.");
        var r = _space.Isometry(similitude);
        var generator = _space.Generator(bivector);
        var transposed = generator.Transpose();
        // The squared size of the change W·M·R of the matrix is a quadratic form of W with the matrix G = M·R·Rᵀ·M.
        var mr = _space.Metric * r;
        var g = mr.TransposeAndMultiply(mr);
        var evd = (0.5 * (g + g.Transpose())).Evd(Symmetricity.Symmetric);
        var (v, lambda) = (evd.EigenVectors, evd.EigenValues.Select(x => x.Real).ToArray());
        try
        {
            return RootOfLargestEigenvalue(w =>
            {
                // The rates L⁻¹(W) of the logarithm, for the operator L⁻¹·G⁻¹·L⁻ᵀ with the same largest eigenvalue.
                var x = v.TransposeThisAndMultiply(transposed.SkewLogarithmRates([w])[0]) * v;
                x.MapIndexedInplace((i, j, value) => value * 2 / (lambda[i] + lambda[j]));

                return generator.SkewLogarithmRates([Skew((v * x).TransposeAndMultiply(v))])[0];
            }) * r.FrobeniusNorm() / size;
        }
        catch (ArgumentException)
        {
            return double.PositiveInfinity;
        }
    }
}

using MathNet.Numerics.LinearAlgebra.Double;
using MathNet.Numerics.LinearAlgebra.Factorization;
using NuGA.NET.Matrices;

namespace NuGA.NET.QuadraticSpaces.Estimation;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The best state that a least-squares method found.</summary>
/// <param name="State">The state.</param>
/// <param name="Residuals">The residuals r of the state.</param>
/// <param name="Iterations">The number of steps.</param>
/// <param name="IsConverged">True if the method reached a minimum.</param>
public sealed record LeastSquaresResult<TState>(TState State, RealVector Residuals, int Iterations, bool IsConverged)
{
    /// <summary>The root of the sum of the squared residuals.</summary>
    public double Error => Residuals.L2Norm();
}

/// <summary>The settings of the Levenberg–Marquardt method.</summary>
/// <param name="MaxIterations">The largest number of steps.</param>
/// <param name="Tolerance">The method stops when the Jacobian can explain only this fraction of the residuals.</param>
public sealed record LeastSquaresOptions(int MaxIterations = 100, double Tolerance = 1e-10);

/// <summary>The Levenberg–Marquardt method for unknowns that live in a group.</summary>
public static class LeastSquares
{
    /// <summary>Minimises ½|r(x)|².</summary>
    /// <param name="evaluate">
    /// Returns the residuals r of a state and, if the flag is true, their Jacobian matrix for small steps d of
    /// <paramref name="move"/> from d = 0.
    /// </param>
    /// <param name="move">The state after a step. A step that leaves the domain can throw an exception.</param>
    /// <param name="start">The first state.</param>
    /// <param name="options">The settings.</param>
    /// <param name="size">The size of the numbers whose difference is r. Residuals of 1e-14·size count as zero.</param>
    public static LeastSquaresResult<TState> Minimize<TState>(
        Func<TState, bool, (RealVector Residuals, RealMatrix? Jacobian)> evaluate, Func<TState, RealVector, TState> move, TState start,
        LeastSquaresOptions? options = null, double size = 0)
    {
        options ??= new LeastSquaresOptions();
        var x = start;
        var (r, jacobian) = evaluate(x, true);
        var error = Norm(r);
        size = Math.Max(size, error);
        var (damping, growth) = (1e-3, 4.0);
        var p = jacobian!.ColumnCount;
        var scales = new double[p];
        for (var iteration = 0;; iteration++)
        {
            if (!double.IsFinite(error) || !jacobian!.Enumerate().All(double.IsFinite))
                return new LeastSquaresResult<TState>(x, r, iteration, false);

            for (var j = 0; j < p; j++) scales[j] = Math.Max(scales[j], jacobian.Column(j).L2Norm());
            var units = DenseVector.Create(p, j => scales[j] > 0 ? scales[j] : 1);
            var scaled = jacobian * DenseMatrix.CreateDiagonal(p, p, j => 1 / units[j]);

            // One singular value decomposition solves the equations for every damping.
            var (projected, s, v) = Decompose(scaled, -r);
            RealVector Step(double mu) => v * DenseVector.Create(s.Count, i => s[i] <= 1e-13 * s[0] && mu == 0 ? 0 : projected[i] * s[i] / (s[i] * s[i] + mu));

            // The part of the residuals that a step can remove to first order.
            var reducible = s[0] == 0 ? 0 : Math.Sqrt(Enumerable.Range(0, s.Count).Where(i => s[i] > 1e-13 * s[0]).Sum(i => projected[i] * projected[i]));
            if (reducible <= options.Tolerance * error + 1e-14 * size) return new LeastSquaresResult<TState>(x, r, iteration, true);
            if (iteration == options.MaxIterations) return new LeastSquaresResult<TState>(x, r, iteration, false);

            while (true)
            {
                var step = Step(damping);
                var (candidate, trial) = Try(evaluate, move, x, step.PointwiseDivide(units));
                if (trial < error)
                {
                    var image = (scaled * step).L2Norm();
                    var predicted = 0.5 * image * image + damping * step.DotProduct(step);
                    var gain = 0.5 * (error - trial) * (error + trial) / predicted;
                    damping = Math.Max(damping * Math.Max(0.1, 1 - Math.Pow(2 * gain - 1, 3)), 1e-15);
                    growth = 4;
                    x = candidate!;
                    break;
                }

                damping *= growth;
                growth *= 2;
                // No step reduces the error. A possible reduction below the rounding error of |r|² means success.
                if (damping > 1e15) return new LeastSquaresResult<TState>(x, r, iteration, reducible <= 1e-7 * error);
            }

            (r, jacobian) = evaluate(x, true);
            error = Norm(r);
        }
    }

    private static double Norm(RealVector r) => r.L2Norm();

    /// <summary>The state after a step and its error, which is infinite if the step leaves the domain of the functions.</summary>
    private static (TState? State, double Error) Try<TState>(
        Func<TState, bool, (RealVector Residuals, RealMatrix? Jacobian)> evaluate, Func<TState, RealVector, TState> move, TState x, RealVector step)
    {
        try
        {
            var candidate = move(x, step);

            return (candidate, Norm(evaluate(candidate, false).Residuals));
        }
        catch (Exception e) when (e is ArgumentException or InvalidOperationException or ArithmeticException or MathNet.Numerics.NonConvergenceException)
        {
            return (default, double.PositiveInfinity);
        }
    }

    /// <summary>Uᵀb, the singular values and V of a matrix A = U·S·Vᵀ.</summary>
    internal static (RealVector Projected, RealVector S, RealMatrix V) Decompose(RealMatrix a, RealVector b)
    {
        if (a.RowCount > a.ColumnCount)
        {
            var qr = a.QR(QRMethod.Thin);
            (a, b) = (qr.R, qr.Q.TransposeThisAndMultiply(b));
        }

        var svd = a.SafeSvd();
        var k = svd.S.Count;

        return (svd.U.SubMatrix(0, a.RowCount, 0, k).TransposeThisAndMultiply(b), svd.S, svd.VT.SubMatrix(0, k, 0, a.ColumnCount).Transpose());
    }

    /// <summary>The shortest solution of the least-squares problem A·x ≈ b.</summary>
    internal static RealVector Solve(RealMatrix a, RealVector b, double tolerance)
    {
        var (projected, s, v) = Decompose(a, b);

        return v * DenseVector.Create(s.Count, i => s[i] > tolerance * s[0] ? projected[i] / s[i] : 0);
    }
}

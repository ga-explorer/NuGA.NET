using System.Numerics;
using MathNet.Numerics.LinearAlgebra.Double;

namespace NuGA.NET.Matrices.MatrixFunctions;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

/// <summary>
/// Derivatives of the exponential and the logarithm of a real square matrix, without any assumption about its structure.
/// </summary>
/// <remarks>
/// The Fréchet derivative of the exponential is L(A, E) = ∫₀¹ e^((1−s)A)·E·e^(sA) ds. For A = CM with a skew-symmetric C
/// and a symmetric M, the derivative along a skew-symmetric C′ is W·M·e^A with W = ∫₀¹ e^(sA)·C′·e^(sA)ᵀ ds. This W is
/// skew-symmetric and needs no inverse of M, so it also works for a degenerate metric.
/// <para>
/// Both integrals come from a Taylor series for a short interval and the doubling rule
/// I(2h) = I(h) + e^(hA)·I(h)·e^(hA)ᵀ (or L(2h) = e^(hA)·L(h) + L(h)·e^(hA)). The logarithm runs the same rule backwards.
/// </para>
/// </remarks>
public static class MatrixFunctionDerivatives
{
    /// <summary>B_k / k! of the series x / (exp(x) − 1).</summary>
    private static readonly double[] Bernoulli =
    [
        1, -1d / 2, 1d / 12, 0, -1d / 720, 0, 1d / 30240, 0, -1d / 1209600, 0, 1d / 47900160, 0, -691d / 1307674368000,
        0, 1d / 74724249600, 0, -3617d / 10670622842880000
    ];

    private static int Halvings(RealMatrix a, double size)
    {
        var norm = a.InfinityNorm();
        if (!double.IsFinite(norm))
            throw new ArgumentException("The matrix must be finite.", nameof(a));

        return norm > size ? (int)Math.Ceiling(Math.Log2(norm / size)) : 0;
    }

    private static void Check(RealMatrix a, RealMatrix e)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(e);
        if (a.RowCount != a.ColumnCount || e.RowCount != a.RowCount || e.ColumnCount != a.RowCount)
            throw new ArgumentException("The matrix and the direction must be square and of the same size.");
    }

    /// <summary>The skew-symmetric part (A − Aᵀ)/2.</summary>
    internal static DenseMatrix SkewPart(RealMatrix a)
        => DenseMatrix.Create(a.RowCount, a.ColumnCount, (i, j) => 0.5 * (a[i, j] - a[j, i]));

    /// <summary>The Fréchet derivative of the exponential at A in the direction E.</summary>
    public static RealMatrix FrechetDerivativeOfExp(this RealMatrix a, RealMatrix e)
    {
        Check(a, e);
        var steps = Halvings(a, 0.5);
        var h = Math.ScaleB(1, -steps);
        var step = a * h;

        // Term k is the derivative of (hA)^k / k!.
        var power = DenseMatrix.CreateIdentity(a.RowCount) as RealMatrix;
        var term = e * h;
        var sum = term;
        for (var k = 2; k < 30; k++)
        {
            power = power * step / (k - 1);
            term = (term * step + power * e * h) / k;
            sum += term;
            if (term.InfinityNorm() <= 1e-18 * sum.InfinityNorm()) break;
        }

        var factor = step.ExpViaPade().Result;
        for (var i = 0; i < steps; i++)
        {
            sum = factor * sum + sum * factor;
            factor *= factor;
        }

        return sum;
    }

    /// <summary>The skew-symmetric integrals ∫₀¹ e^(sA)·C′·e^(sA)ᵀ ds for several skew-symmetric matrices C′.</summary>
    public static RealMatrix[] SkewExponentialRates(this RealMatrix a, IReadOnlyList<RealMatrix> rates)
    {
        foreach (var r in rates) Check(a, r);
        var steps = Halvings(a, 0.5);
        var h = Math.ScaleB(1, -steps);
        var step = a * h;
        var factors = new RealMatrix[steps];
        if (steps > 0) factors[0] = step.ExpViaPade().Result;
        for (var i = 1; i < steps; i++) factors[i] = factors[i - 1] * factors[i - 1];

        return rates.Select(rate =>
        {
            var term = rate * h;
            var sum = term;
            for (var k = 2; k < 30; k++)
            {
                var product = step * term; // the terms are skew-symmetric, so T·Aᵀ = −(A·T)ᵀ
                term = SkewPart(product) * (2d / k);
                sum += term;
                if (term.InfinityNorm() <= 1e-18 * sum.InfinityNorm()) break;
            }

            sum = factors.Aggregate(sum, (w, f) => w + (f * w).TransposeAndMultiply(f));

            return (RealMatrix)SkewPart(sum);
        }).ToArray();
    }

    /// <summary>
    /// The Fréchet derivative of the principal logarithm at e^A in the direction E, for a matrix A whose eigenvalues have
    /// imaginary parts between −π and π.
    /// </summary>
    /// <param name="logarithm">The logarithm A.</param>
    /// <param name="e">The direction E, a change of e^A.</param>
    public static RealMatrix FrechetDerivativeOfLog(this RealMatrix logarithm, RealMatrix e)
    {
        Check(logarithm, e);
        var steps = Halvings(logarithm, 0.25);
        var schur = new ComplexSchur(logarithm);
        var y = schur.ToSchurBasis(e, false);
        for (var i = 1; i <= steps; i++) // solve L(2h) = F·L(h) + L(h)·F for L(h)
            y = SolveSylvester(schur.Exponential(Math.ScaleB(1, -i)), y);

        var h = Math.ScaleB(1, -steps);
        var step = logarithm * h;

        // L(h)·e^(−hA) = Σ ad^k(E′)/(k + 1)!, so E′ follows from the Bernoulli series.
        var term = schur.FromSchurBasis(y, false) * (-step).ExpViaPade().Result;
        var sum = term;
        for (var k = 1; k < Bernoulli.Length; k++)
        {
            term = step * term - term * step;
            if (Bernoulli[k] != 0) sum += Bernoulli[k] * term;
        }

        return sum / h;
    }

    /// <summary>The inverse of <see cref="SkewExponentialRates"/>.</summary>
    /// <param name="logarithm">The generator A.</param>
    /// <param name="rates">The skew-symmetric matrices W.</param>
    /// <exception cref="ArgumentException">e^A has the eigenvalue −1, where the logarithm jumps.</exception>
    public static RealMatrix[] SkewLogarithmRates(this RealMatrix logarithm, IReadOnlyList<RealMatrix> rates)
    {
        foreach (var r in rates) Check(logarithm, r);
        var steps = Halvings(logarithm, 0.25);
        var schur = new ComplexSchur(logarithm);
        if (schur.Eigenvalues.Any(x => Complex.Abs(Complex.Exp(x) + 1) <= 1e-12 * logarithm.RowCount))
            throw new ArgumentException("The logarithm has no derivative at a half turn.");

        var factors = Enumerable.Range(1, steps).Select(i => schur.Exponential(Math.ScaleB(1, -i))).ToArray();
        var h = Math.ScaleB(1, -steps);
        var step = logarithm * h;

        return rates.Select(w =>
        {
            // solve W(2h) = W(h) + F·W(h)·Fᵀ for W(h)
            var y = factors.Aggregate(schur.ToSchurBasis(w, true), (z, f) => SolveStein(f, z));
            RealMatrix term = SkewPart(schur.FromSchurBasis(y, true));
            var sum = term;
            for (var k = 1; k < Bernoulli.Length; k++)
            {
                term = SkewPart(step * term) * 2d;
                if (Bernoulli[k] != 0) sum += Bernoulli[k] * term;
            }

            return (RealMatrix)SkewPart(sum / h);
        }).ToArray();
    }

    /// <summary>Solves Y + F·Y·Fᵀ = Z for an upper-triangular F.</summary>
    private static Complex[,] SolveStein(Complex[,] f, Complex[,] z)
    {
        var n = f.GetLength(0);
        var y = new Complex[n, n];
        var column = new Complex[n];
        for (var j = n - 1; j >= 0; j--)
        {
            // Σ_{l > j} Y_l F_jl, then the column system (1 + F_jj F) Y_j = Z_j − F·(that sum).
            Array.Clear(column);
            for (var l = j + 1; l < n; l++)
                if (f[j, l] != Complex.Zero)
                    for (var i = 0; i < n; i++)
                        column[i] += y[i, l] * f[j, l];

            for (var i = n - 1; i >= 0; i--)
            {
                var sum = z[i, j];
                for (var k = i; k < n; k++) sum -= f[i, k] * column[k];
                for (var k = i + 1; k < n; k++) sum -= f[j, j] * f[i, k] * y[k, j];
                y[i, j] = sum / (1 + f[j, j] * f[i, i]);
            }
        }

        return y;
    }

    /// <summary>Solves F·Y + Y·F = Z for an upper-triangular F.</summary>
    private static Complex[,] SolveSylvester(Complex[,] f, Complex[,] z)
    {
        var n = f.GetLength(0);
        var y = new Complex[n, n];
        for (var j = 0; j < n; j++)
            for (var i = n - 1; i >= 0; i--)
            {
                var sum = z[i, j];
                for (var l = 0; l < j; l++) sum -= y[i, l] * f[l, j];
                for (var k = i + 1; k < n; k++) sum -= f[i, k] * y[k, j];
                y[i, j] = sum / (f[i, i] + f[j, j]);
            }

        return y;
    }

    /// <summary>The complex Schur form A = U·T·Uᴴ of a real matrix.</summary>
    private sealed class ComplexSchur
    {
        private readonly int _n;
        private readonly RealMatrix _a;
        private readonly RealMatrix _re, _im;

        public ComplexSchur(RealMatrix a)
        {
            var n = _n = a.RowCount;
            _a = a;
            var schur = a.RealSchur(0d);
            if (!schur.Success)
                throw new InvalidOperationException("The Schur decomposition did not converge.");
            var (t, s) = (schur.QuasiTriangularMatrix, schur.SchurVectors);

            var u = new Complex[n, n];
            var c = new Complex[n, n];
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                {
                    u[i, j] = s[i, j];
                    c[i, j] = j >= i - 1 ? t[i, j] : 0;
                }

            // Rotate each 2×2 diagonal block with two complex eigenvalues to upper-triangular form.
            for (var m = n - 1; m > 0; m--)
            {
                if (c[m, m - 1] == Complex.Zero) continue;
                var (p, q, r, w) = (c[m - 1, m - 1], c[m - 1, m], c[m, m - 1], c[m, m]);
                var mean = 0.5 * (p + w);
                var root = Complex.Sqrt(0.25 * (p - w) * (p - w) + q * r);
                var x = (mean + root - w).Magnitude >= (mean - root - w).Magnitude ? mean + root - w : mean - root - w;
                var size = Math.Sqrt(x.Magnitude * x.Magnitude + r.Magnitude * r.Magnitude);
                var (g0, g1) = (x / size, r / size); // the eigenvector of the block
                for (var j = 0; j < n; j++)
                    (c[m - 1, j], c[m, j]) = (
                        Complex.Conjugate(g0) * c[m - 1, j] + Complex.Conjugate(g1) * c[m, j], g0 * c[m, j] - g1 * c[m - 1, j]);

                for (var i = 0; i < n; i++)
                {
                    (c[i, m - 1], c[i, m]) = (
                        g0 * c[i, m - 1] + g1 * c[i, m], Complex.Conjugate(g0) * c[i, m] - Complex.Conjugate(g1) * c[i, m - 1]);
                    (u[i, m - 1], u[i, m]) = (
                        g0 * u[i, m - 1] + g1 * u[i, m], Complex.Conjugate(g0) * u[i, m] - Complex.Conjugate(g1) * u[i, m - 1]);
                }

                c[m, m - 1] = 0;
            }

            Eigenvalues = Enumerable.Range(0, n).Select(i => c[i, i]).ToArray();
            _re = DenseMatrix.Create(n, n, (i, j) => u[i, j].Real);
            _im = DenseMatrix.Create(n, n, (i, j) => u[i, j].Imaginary);
        }

        public Complex[] Eigenvalues { get; }

        /// <summary>Uᴴ·X·U, or Uᴴ·X·conj(U) for a matrix that changes as X ↦ A·X·Aᵀ.</summary>
        public Complex[,] ToSchurBasis(RealMatrix x, bool isBilinear)
        {
            var (re, im) = (_re.TransposeThisAndMultiply(x), -_im.TransposeThisAndMultiply(x));
            var right = isBilinear ? -_im : _im;
            var (a, b) = (re * _re - im * right, re * right + im * _re);
            var y = new Complex[_n, _n];
            for (var i = 0; i < _n; i++)
                for (var j = 0; j < _n; j++)
                    y[i, j] = new Complex(a[i, j], b[i, j]);

            return y;
        }

        /// <summary>The real part of the inverse of <see cref="ToSchurBasis"/>.</summary>
        public RealMatrix FromSchurBasis(Complex[,] y, bool isBilinear)
        {
            var a = DenseMatrix.Create(_n, _n, (i, j) => y[i, j].Real);
            var b = DenseMatrix.Create(_n, _n, (i, j) => y[i, j].Imaginary);
            var (re, im) = (_re * a - _im * b, _re * b + _im * a);
            var right = isBilinear ? _im : -_im;

            return re.TransposeAndMultiply(_re) - im.TransposeAndMultiply(right);
        }

        /// <summary>The upper-triangular exponential exp(hT).</summary>
        public Complex[,] Exponential(double h)
        {
            var f = ToSchurBasis((_a * h).ExpViaPade().Result, false);
            for (var i = 0; i < _n; i++)
            {
                f[i, i] = Complex.Exp(h * Eigenvalues[i]);
                for (var j = 0; j < i; j++) f[i, j] = 0;
            }

            return f;
        }
    }
}

using NuGA.NET.Matrices;
using NuGA.NET.Matrices.MatrixFunctions;
using NuGA.NET.Scalars;
using static NuGA.NET.QuadraticSpaces.Calculus.CalculusMatrices;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

public sealed partial class SubspaceTangent<TSubspace, TBivector, TSimilitude>
{
    // -------------------------------------------------------------------------------------------------- geodesics

    private RealMatrix[] ZeroBasisRates => Map(_ => (RealMatrix)Zeros(Space.Dimensions, Grade));

    /// <summary>The root of the mean square of the principal angles, as the method of the library.</summary>
    /// <remarks>Equal angles and zero angles cause no problem.</remarks>
    /// <exception cref="ArgumentException">
    /// The metric is not definite, the distance is zero, or an angle is a right angle. The distance has no derivative there.
    /// </exception>
    public Float64ScalarJet GetGeodesicDistance(SubspaceTangent<TSubspace, TBivector, TSimilitude> other)
    {
        Check(other);
        var value = Space.GeodesicDistance(Value, other.Value);
        if (Grade == 0 || other.Grade == 0) return Constant(value);
        if (value == 0) throw new ArgumentException("The distance has no derivative where it is zero.");

        var (a, b) = EuclideanPair(other);
        var svd = a.Q.TransposeThisAndMultiply(b.Q).SafeSvd();
        var count = svd.S.Count;
        if (svd.S[count - 1] <= SubspaceLogarithm.RightAngle)
            throw new ArgumentException("The distance has no derivative where a principal angle is a right angle.");

        var (ga, gb) = ((RealMatrix)Zeros(a.Q.RowCount, a.Grade), (RealMatrix)Zeros(b.Q.RowCount, b.Grade));
        for (var i = 0; i < count; i++)
        {
            var (u, v) = (svd.U.Column(i), svd.VT.Row(i));
            ga += SubspaceLogarithm.Across(a.Q, b.Q, u, v, svd.S[i]).OuterProduct(u);
            gb += SubspaceLogarithm.Across(b.Q, a.Q, v, u, svd.S[i]).OuterProduct(v);
        }

        var scale = -1 / (value * Math.Max(Grade, other.Grade));

        return Number(value, p => scale * (Dot(ga, a.N[p]) + Dot(gb, b.N[p])));
    }

    private static double Dot(RealMatrix a, RealMatrix b) => TraceOfProduct(a, b.Transpose());

    /// <summary>The distance to a constant blade.</summary>
    public Float64ScalarJet GetGeodesicDistance(TSubspace other) => GetGeodesicDistance(Constant(other));

    /// <summary>The interpolation between two blades, as the method of the library.</summary>
    /// <param name="target">The blade at t = 1.</param>
    /// <param name="t">The parameter from 0 to 1, a number with rates.</param>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Slerp(SubspaceTangent<TSubspace, TBivector, TSimilitude> target, Float64ScalarJet t)
    {
        Check(target);
        var dt = Rates(t);
        var (s, value) = (t.Value, Space.Slerp(Value, target.Value, t.Value));
        // Outside of the interval the method of the library returns one of the ends.
        if (s < 0) return Rebase(value);
        if (s > 1) return target.Rebase(value);

        var zero = Space.Tolerances.Zero;
        var ratio = Math.Log(Math.Max(zero, Math.Abs(target.W)) / Math.Max(zero, Math.Abs(W)));
        double WeightRate(int p) => (1 - s) * Rho[p] + s * target.Rho[p] + dt[p] * ratio;
        if (Grade == 0 || Grade == Space.Dimensions) return new(Space, value, Map(WeightRate), ZeroBasisRates);

        var log = new SubspaceLogarithm(Q, target.Q);
        var generator = s * log.Generator;
        var rates = generator.SkewExponentialRates(Map(p => s * log.GeneratorRate(N[p], target.N[p]) + dt[p] * log.Generator));
        var turn = generator.ExpViaPade().Result;
        var moved = turn * Q;
        var q = Space.Basis(value);
        var toBasis = moved.TransposeThisAndMultiply(q);

        return new(Space, value, Map(WeightRate), Map(p =>
        {
            var n = (rates[p] * moved + turn * N[p]) * toBasis;

            return n - q * q.TransposeThisAndMultiply(n);
        }));
    }

    /// <summary>The interpolation between two blades for a constant parameter.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Slerp(SubspaceTangent<TSubspace, TBivector, TSimilitude> target, double t)
        => Slerp(target, Constant(t));

    /// <summary>The interpolation toward a constant blade.</summary>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> Slerp(TSubspace target, double t) => Slerp(Constant(target), Constant(t));

    /// <summary>The mean of several blades, as the method of the library.</summary>
    /// <param name="subspaces">The blades. Use the method Constant for the ones without rates.</param>
    /// <param name="maxIterations">The largest number of iterations for the value.</param>
    /// <exception cref="ArgumentException">The iteration did not converge, or the mean is not unique.</exception>
    public SubspaceTangent<TSubspace, TBivector, TSimilitude> GetKarcherMean(
        IReadOnlyList<SubspaceTangent<TSubspace, TBivector, TSimilitude>> subspaces, int maxIterations = 100)
    {
        foreach (var b in subspaces) Check(b);
        var value = Space.KarcherMean(subspaces.Select(b => b.Value).ToArray(), maxIterations);
        if (subspaces[0].Grade == 0) return subspaces[0]; // the library returns the first of several scalars
        var total = subspaces.Sum(b => Math.Abs(b.W));
        var rho = Map(p => subspaces.Sum(b => Math.Abs(b.W) * b.Rho[p]) / total);
        var q = Space.Basis(value);
        var (n, k) = (q.RowCount, q.ColumnCount);
        if (k == n) return new(Space, value, rho, Map(_ => (RealMatrix)Zeros(n, k)));

        // The sum of the logarithms at the mean stays zero.
        var v = CalculusMatrices.Complement(q);
        var m = (n - k) * k;
        var matrix = Zeros(m, m);
        var right = Zeros(m, Count);
        var balance = (RealMatrix)Zeros(n, k);
        void AddColumn(RealMatrix target, int column, RealMatrix x)
        {
            var c = v.TransposeThisAndMultiply(x);
            for (var i = 0; i < m; i++) target[i, column] += c[i % (n - k), i / (n - k)];
        }

        foreach (var b in subspaces)
        {
            var log = new SubspaceLogarithm(q, b.Q);
            balance += log.Matrix;
            for (var i = 0; i < m; i++)
            {
                var unit = (RealMatrix)Zeros(n, k);
                unit.SetColumn(i / (n - k), v.Column(i % (n - k)));
                AddColumn(matrix, i, log.Jacobi(unit, SubspaceLogarithm.XCotX));
            }

            for (var p = 0; p < Count; p++)
                AddColumn(right, p, log.Jacobi(log.PullBack(b.N[p]), SubspaceLogarithm.InverseSinc));
        }

        if (balance.FrobeniusNorm() > 1e-7 * subspaces.Count)
            throw new ArgumentException("The iteration for the mean did not converge, so the mean has no derivative.");
        if (!(matrix.ConditionNumber() <= 1e10))
            throw new ArgumentException("The mean is not unique, so it has no derivative.");
        if (Count == 0) return new(Space, value, rho, []);

        var solution = matrix.Solve(right);

        return new(Space, value, rho, Map(p => v * MathNet.Numerics.LinearAlgebra.Double.DenseMatrix.Create(
            n - k, k, (i, j) => solution[j * (n - k) + i, p])));
    }
}

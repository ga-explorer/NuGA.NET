using MathNet.Numerics.LinearAlgebra.Double;

namespace NuGA.NET.QuadraticSpaces.Outermorphisms;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

public partial class Outermorphism<TInSpace, TOutSpace>
{
    private (MathNet.Numerics.LinearAlgebra.Factorization.LU<double> Factors, int[] Rows, int[] Columns)? _factors;

    /// <summary>The vector x with f(x) = y, for an invertible map.</summary>
    /// <remarks>This is more accurate than <see cref="Inverse"/> and keeps its factorization for the next vector.</remarks>
    /// <exception cref="InvalidOperationException">The map is not invertible.</exception>
    public RealVector Solve(RealVector y) => SolveMany(ToColumn(y)).Column(0);

    /// <summary><see cref="Solve"/> for the columns of a matrix.</summary>
    /// <exception cref="InvalidOperationException">The map is not invertible.</exception>
    public RealMatrix SolveMany(RealMatrix y)
    {
        CheckRows(y);
        if (!IsInvertible) throw new InvalidOperationException("The map is not invertible. Use SolveLeastSquares.");
        if (KnownInverse is not null) return KnownInverse * y;

        if (_factors is null)
        {
            var (scaled, rows, columns) = OutermorphismCore.Equilibrate(Matrix);
            _factors = (scaled.LU(), rows, columns);
        }

        var (lu, r, c) = _factors.Value;
        var x = lu.Solve(DenseMatrix.Create(y.RowCount, y.ColumnCount, (i, j) => Math.ScaleB(y[i, j], -r[i])));

        return DenseMatrix.Create(x.RowCount, x.ColumnCount, (i, j) => Math.ScaleB(x[i, j], -c[i]));
    }

    /// <summary>The shortest x for which f(x) is as near as possible to y.</summary>
    /// <remarks>
    /// Lengths are those of the two metrics, as in <see cref="Pseudoinverse"/>, so the output metric can hold the weights of measurements.
    /// </remarks>
    /// <exception cref="InvalidOperationException">A metric is not positive definite, and the map is not invertible.</exception>
    public RealVector SolveLeastSquares(RealVector y) => SolveLeastSquares(ToColumn(y)).Column(0);

    /// <summary><see cref="SolveLeastSquares(RealVector)"/> for the columns of a matrix.</summary>
    /// <exception cref="InvalidOperationException">A metric is not positive definite, and the map is not invertible.</exception>
    public RealMatrix SolveLeastSquares(RealMatrix y)
    {
        CheckRows(y);

        return IsInvertible ? SolveMany(y) : SingularValueDecomposition().Solve(y);
    }

    private static RealMatrix ToColumn(RealVector y)
    {
        ArgumentNullException.ThrowIfNull(y);

        return y.ToColumnMatrix();
    }

    private void CheckRows(RealMatrix y)
    {
        ArgumentNullException.ThrowIfNull(y);
        if (y.RowCount != Matrix.RowCount) throw new ArgumentException("The vectors must have the dimension of the output space.", nameof(y));
    }
}

using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.SymmetryOperators.Signals;

namespace NuGA.NET.SymmetryOperators.Symmetry;

/// <summary>All permutations of the coordinates of ℝⁿ. Only a·1 + b·𝟏𝟏ᵀ commutes with them, for n ≥ 2.</summary>
public sealed class PermutationGroup : ISymmetryGroup
{
    /// <summary>The permutations of n coordinates.</summary>
    public PermutationGroup(int n)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(n, 2);

        (Dimension, Name) = (n, $"S{n} on ℝ^{n}");
        Generators = [PhasorVector.CyclicShift(n), Matrix<double>.Build.Dense(n, n, (i, j) => j == (i < 2 ? 1 - i : i) ? 1 : 0)];
    }

    /// <inheritdoc />
    public string Name { get; }

    /// <inheritdoc />
    public int Dimension { get; }

    /// <inheritdoc />
    public IReadOnlyList<Matrix<double>> Generators { get; }

    /// <inheritdoc />
    public Matrix<double> Average(Matrix<double> a)
    {
        var (n, trace) = (Dimension, a.Trace());
        var others = (a.RowSums().Sum() - trace) / (n * (n - 1));

        return Matrix<double>.Build.Dense(n, n, (i, j) => i == j ? trace / n : others);
    }
}

using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace NuGA.NET.QuadraticSpaces.Outermorphisms;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

/// <summary>The mean of several linear maps.</summary>
internal static class OutermorphismMean
{
    private const double Rounding = 1e-14;
    private const double Stalled = 1e-9;

    /// <summary>The matrix of the mean, and its inverse if it is known.</summary>
    public static (RealMatrix Matrix, RealMatrix? Inverse) Of<TInSpace, TOutSpace>(
        IReadOnlyList<Outermorphism<TInSpace, TOutSpace>> maps, IReadOnlyList<double>? weights, int maxIterations)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
    {
        ArgumentNullException.ThrowIfNull(maps);
        if (maps.Count == 0) throw new ArgumentException("The mean needs at least one map.", nameof(maps));
        var w = weights?.ToArray() ?? Enumerable.Repeat(1.0, maps.Count).ToArray();
        var total = w.Sum();
        if (w.Length != maps.Count || !w.All(x => x >= 0.0) || !(total > 0.0) || !double.IsFinite(total))
            throw new ArgumentException("Expected one weight for each map. The weights must not be negative.", nameof(weights));
        w = w.Select(x => x / total).ToArray();
        var (input, output) = (maps[0].InputSpace, maps[0].OutputSpace);
        if (!maps.All(f => OutermorphismCore.HaveSameMetric(f.InputSpace, input) && OutermorphismCore.HaveSameMetric(f.OutputSpace, output)))
            throw new ArgumentException("The maps must have the same input space and the same output space.", nameof(maps));
        if (!maps.All(f => f.IsInvertible)) throw new ArgumentException("All maps must be invertible.", nameof(maps));
        if (OfSimilitudes(maps, w) is { } mean) return mean;

        var (m, last) = (maps[Array.IndexOf(w, w.Max())], double.PositiveInfinity);
        for (var i = 0; i < maxIterations; i++)
        {
            var logs = maps.Select(f => OutermorphismCore.PrincipalLogarithm(new Outermorphism<TInSpace>(input, m.SolveMany(f.Matrix)))).ToArray();
            var step = logs.Select((a, k) => w[k] * a).Aggregate((a, b) => a + b);
            var (size, change) = (logs.Max(a => a.FrobeniusNorm()), step.FrobeniusNorm());
            // The logarithms have rounding errors, so the steps stop to become smaller at some point.
            if (change <= Rounding * size || (change <= Stalled * Math.Max(size, 1.0) && change >= last)) return (m.Matrix, m.KnownInverse);
            (m, last) = (new Outermorphism<TInSpace, TOutSpace>(input, output, m.Matrix * OutermorphismCore.Exponential(step)), change);
        }

        throw new InvalidOperationException("The iteration for the mean did not converge, because the maps are too far apart.");
    }

    /// <summary>The mean of the versors, with the geometric mean of the scaling factors. Null if the space or the maps do not allow it.</summary>
    private static (RealMatrix, RealMatrix?)? OfSimilitudes<TInSpace, TOutSpace>(IReadOnlyList<Outermorphism<TInSpace, TOutSpace>> maps, double[] w)
        where TInSpace : QuadraticSpaceBase where TOutSpace : QuadraticSpaceBase
    {
        if (!maps.All(f => f.IsSimilitude())) return null;
        try
        {
            RealMatrix to = null!, from = null!;
            var versors = maps.Select(f => OutermorphismCore.CanonicalSimilitudeOf(
                new Outermorphism<TInSpace>(f.InputSpace, f.Matrix, f.KnownInverse), out to, out from)).ToArray();
            if (versors.Any(v => v is null)) return null;

            var space = versors[0]!.BaseSpace;
            var units = versors.Select(v => space.SimilitudeFromIsometryMatrix(v!.GetIsometryMatrix(), 1.0)).ToArray();
            var (mean, changes) = SigmaPoints.GetMean(VersorStates.Create(space), units, w);
            // The columns are the changes to the units times the roots of their weights.
            if (!((changes * DenseVector.OfEnumerable(w.Select(Math.Sqrt))).L2Norm() <= Stalled * Math.Max(changes.FrobeniusNorm(), Rounding))) return null;

            var factor = Math.Exp(versors.Select((v, k) => w[k] * Math.Log(v!.ScalingFactor)).Sum());
            var result = space.SimilitudeFromIsometryMatrix(mean.GetIsometryMatrix(), factor);

            return (from * result.GetSimilarityMatrix() * to, from * result.GetInverse().GetSimilarityMatrix() * to);
        }
        catch (Exception e) when (e is ArgumentException or InvalidOperationException or ArithmeticException)
        {
            return null;
        }
    }
}

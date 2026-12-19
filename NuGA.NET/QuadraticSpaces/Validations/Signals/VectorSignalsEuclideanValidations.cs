using System.Text.Json;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Signals;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace NuGA.NET.QuadraticSpaces.Validations.Signals;

/// <summary>
/// Validations of <see cref="VectorSignalsEuclideanExtensions"/>. Each check compares a batched kernel with the
/// space objects: the polar similitudes are compared one at a time with <see cref="VectorSignals.ScaleRotateBatch"/>,
/// and the invariant planes are replayed from the NuGApy fixtures.
/// </summary>
public static class VectorSignalsEuclideanValidations
{
    /// <summary>Checks that the polar similitudes of random samples map vectors exactly as the batched kernel does.</summary>
    public static int ValidatePolarSimilitudes(Action<string>? log = null)
    {
        log ??= Console.WriteLine;
        var failures = 0;
        var rng = new Random(7);
        foreach (var n in new[] { 2, 3, 5 })
        {
            var space = EuclideanQuadraticSpace.Euclidean(n);
            var x = Enumerable.Range(0, 12 * n).Select(_ => 2 * rng.NextDouble() - 1).ToArray();
            var v = Enumerable.Range(0, 12 * n).Select(_ => 2 * rng.NextDouble() - 1).ToArray();
            var batch = VectorSignals.ScaleRotateBatch(VectorSignals.Decompose(x, n), v);
            var sims = space.PolarSimilitudes(x);
            var worst = 0.0;
            for (var k = 0; k < 12; k++)
            {
                var one = sims[k]!.MapVector(DenseVector.OfArray(v.Skip(k * n).Take(n).ToArray())).ToArray();
                for (var i = 0; i < n; i++) worst = Math.Max(worst, Math.Abs(one[i] - batch[k * n + i]));
            }
            var ok = worst < 1e-13;
            if (!ok) failures++;
            log($"{(ok ? "PASS" : "FAIL")}  polar similitudes vs batch, n = {n}: {worst:E2}");
        }
        return failures;
    }

    /// <summary>Fixture evaluator for "signals.invariant_planes" (rates sorted by |rate|, plane projection matrices).</summary>
    public static Dictionary<string, double[]>? EvaluateInvariantPlanes(string op, JsonElement inp, int n)
    {
        if (op != "signals.invariant_planes") return null;
        var rows = inp.GetProperty("c").EnumerateArray().Select(r => r.EnumerateArray().Select(e => e.GetDouble()).ToArray()).ToArray();
        var c = DenseMatrix.Create(n, n, (i, j) => rows[i][j]);
        var bivector = EuclideanQuadraticSpace.Euclidean(n).BivectorFromCoefficientsMatrix(c);
        var (planes, rates) = bivector.InvariantPlanes();
        var order = Enumerable.Range(0, rates.Length).OrderBy(i => Math.Abs(rates[i])).ToArray();
        var proj = new List<double>();
        foreach (var p in order)
            for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                proj.Add(planes[p * 2 * n + i] * planes[p * 2 * n + j] + planes[p * 2 * n + n + i] * planes[p * 2 * n + n + j]);
        return new() { ["rates"] = order.Select(i => Math.Abs(rates[i])).ToArray(), ["projections"] = proj.ToArray() };
    }

    /// <summary>Runs every signals validation; the fixture replay runs when <paramref name="fixturePath"/> exists.</summary>
    public static bool ValidateAll(string? fixturePath = null, Action<string>? log = null)
    {
        var failures = VectorSignalsValidations.ValidateClosedForms(log) + ValidatePolarSimilitudes(log);
        if (fixturePath is not null && File.Exists(fixturePath))
        {
            var (cases, passed, _, _) = VectorSignalsValidations.ReplayFixtures(fixturePath, log, EvaluateInvariantPlanes);
            failures += cases - passed;
        }
        return failures == 0;
    }
}

using System.Numerics;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.SymmetryOperators.Filtering;
using Xunit;
using static NuGA.NET.Tests.Filtering.FilterTesting;

namespace NuGA.NET.Tests.Filtering;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>The tracker of sequences, harmonics and frequencies.</summary>
public class PolyphaseTrackerTests
{
    private static readonly double[] Lags = [0, -2 * Math.PI / 3, 2 * Math.PI / 3];

    /// <summary>A signal that follows the model of the tracker, with the true states.</summary>
    private static (RealMatrix Samples, List<RealVector> Truth) Simulate(PolyphaseTracker t, Random random, int count, Complex[] z, double f)
    {
        var (steps, unknown) = (t.StepNoise.Deviations, t.UnknownFrequencyCount);
        var (samples, truth) = (new DenseMatrix(count, 3), new List<RealVector>());
        for (var k = 0; k < count; k++)
        {
            if (k > 0)
            {
                z = z.Select((x, i) => x * Complex.FromPolarCoordinates(1, 2 * Math.PI * t.Components[i].Harmonic * f / t.Model.SamplingRate)
                                       + new Complex(steps[unknown + 2 * i] * random.Vector(1)[0], steps[unknown + 2 * i + 1] * random.Vector(1)[0])).ToArray();
                if (unknown > 0) f += steps[0] * random.Vector(1)[0];
            }

            var state = DenseVector.OfEnumerable((unknown > 0 ? new[] { f } : []).Concat(z.SelectMany(x => new[] { x.Real, x.Imaginary })));
            truth.Add(state);
            samples.SetRow(k, t.Matrix * state + t.Model.Noise.Root * random.Vector(3));
        }

        return (samples, truth);
    }

    [Theory]
    [InlineData(true)]
    [InlineData(false)]
    public void ErrorsAgreeWithTheCovariance(bool isKnown)
    {
        var (random, squares, smooth) = (new Random(1), new List<double>(), new List<double>());
        for (var run = 0; run < 60; run++)
        {
            var t = new PolyphaseTracker(new PolyphaseModel(1000, [50], Covariance.FromVariance(3, 1e-4), 0)
            {
                Components = [new(2), new(1), new(0, 3)], ComponentNoises = [1e-2, 1e-2, 1e-3], FrequencyDeviation = isKnown ? null : 0.3, FrequencyNoise = 1e-2
            });
            var (x, truth) = Simulate(t, random, 60, [1, new Complex(0, 0.2), 0.1], isKnown ? 50 : 50 + 0.3 * random.Vector(1)[0]);
            var last = t.Track(x)[^1];
            squares.Add(last.Covariance.NormalizedSquare(last.Mean - truth[^1]));
            var middle = t.Smooth()[25];
            smooth.Add(middle.Covariance.NormalizedSquare(middle.Mean - truth[25]));
        }

        var dimension = isKnown ? 6 : 7;
        Assert.True(Consistency.Check(squares, dimension, 0.9999).IsConsistent);
        Assert.True(Consistency.Check(smooth, dimension, 0.9999).IsConsistent);
    }

    [Fact]
    public void VoltageSag()
    {
        // Example 20.1 with noise: phase a falls to 0.4 from 0.1 s to 0.2 s.
        var (random, rate) = (new Random(2), 2000d);
        bool IsSag(int k) => k is >= 200 and < 400;
        var x = DenseMatrix.Create(800, 3, (k, p) => (IsSag(k) && p == 0 ? 0.4 : 1) * Math.Cos(100 * Math.PI * k / rate + Lags[p])) + 0.05 * random.Matrix(800, 3);
        var t = new PolyphaseTracker(new PolyphaseModel(rate, [50], Covariance.FromVariance(3, 0.0025), 1));
        double GetError(IReadOnlyList<PolyphaseEstimate> path) => Math.Sqrt(Enumerable.Range(100, 600)
            .Average(k => path[k].Amplitudes.Zip(IsSag(k) ? new[] { 0.2, 0.2, 0.8 } : [0, 0, 1], (a, b) => (a - b) * (a - b)).Average()));
        var filtered = GetError(t.Track(x));
        var path = t.Smooth();
        Assert.InRange(filtered, 0, 0.03);
        Assert.InRange(GetError(path), 0, 0.8 * filtered);
        // Steady before the sag: the phasors do not turn in the synchronous frame.
        foreach (var (z, expected) in path[100].SynchronousPhasors.Zip(new[] { 0, 0, 1 })) Assert.InRange((z - expected).Magnitude, 0, 0.04);
    }

    [Fact]
    public void FrequencyOfAnUnbalancedSupply()
    {
        var (random, rate) = (new Random(3), 2000d);
        var x = DenseMatrix.Create(1000, 3, (k, p) => (p == 0 ? 0.5 : 1) * Math.Cos(101 * Math.PI * k / rate + Lags[p])) + 0.02 * random.Matrix(1000, 3);
        var t = new PolyphaseTracker(new PolyphaseModel(rate, [50], Covariance.FromVariance(3, 4e-4), 0) { FrequencyDeviation = 1 });
        var e = t.Track(x)[^1];
        Assert.InRange(e.FrequencyDeviations[0], 1e-4, 5e-3);
        Assert.InRange(Math.Abs(e.Frequencies[0] - 50.5) / e.FrequencyDeviations[0], 0, 4);
        foreach (var (a, b) in e.Amplitudes.Zip(new[] { 1 / 6d, 1 / 6d, 5 / 6d })) Assert.Equal(b, a, 0.01);
        // For a constant signal, the smoothed state at the start turned to the end is the last estimate.
        var first = t.Smooth()[0];
        Assert.Equal(e.Frequencies[0], first.Frequencies[0], 1e-4);
        foreach (var (a, b) in e.Amplitudes.Zip(first.Amplitudes)) Assert.Equal(b, a, 1e-3);
    }

    [Fact]
    public void TwoTonesThatAFourierTransformDoesNotSeparate()
    {
        // 50 Hz and 52 Hz in 0.2 s: the resolution of a transform is 5 Hz.
        var (random, rate) = (new Random(4), 5000d);
        var x = DenseMatrix.Create(1000, 3, (k, p) => Math.Cos(100 * Math.PI * k / rate + Lags[p]) + 0.3 * Math.Cos(104 * Math.PI * k / rate + Lags[p] + 1))
                + 0.02 * random.Matrix(1000, 3);
        var model = new PolyphaseModel(rate, [50, 52], Covariance.FromVariance(3, 4e-4), 0) { Components = [new(2), new(2, 1, 1)] };
        var e = new PolyphaseTracker(model).Track(x)[^1];
        var unknown = new PolyphaseTracker(model with { Frequencies = [50, 52.3], FrequencyDeviation = 0.5 });
        unknown.Track(x);
        var s = unknown.Smooth()[^1];
        for (var i = 0; i < 2; i++)
        {
            Assert.InRange(e.AmplitudeDeviations[i], 0, 0.01);
            Assert.InRange(Math.Abs(e.Amplitudes[i] - (i == 0 ? 1 : 0.3)) / e.AmplitudeDeviations[i], 0, 4);
            Assert.InRange(s.FrequencyDeviations[i], 0, 0.3);
            Assert.InRange(Math.Abs(s.Frequencies[i] - (i == 0 ? 50 : 52)) / s.FrequencyDeviations[i], 0, 4);
        }
    }

    [Fact]
    public void FiltersForModesAndMissingValues()
    {
        var x = new Random(5).Matrix(230, 3);
        x[60, 1] = double.NaN;
        var noise = 0.01 * DenseMatrix.Create(3, 3, (i, j) => i == j ? 2 : 0.5);
        var model = new PolyphaseModel(2000, [50], noise, 300)
        {
            Components = [.. from h in new[] { 1, 3, 5, 7 } from k in Enumerable.Range(0, 3) select new PolyphaseComponent(k, h)]
        };
        var (full, small) = (new PolyphaseTracker(model with { ModeDimension = int.MaxValue }), new PolyphaseTracker(model));
        Assert.True(small.UsesModes && !full.UsesModes && !new PolyphaseTracker(model with { Noise = Covariance.FromDeviations(1, 2, 1) }).UsesModes);
        var kinds = new List<bool>();
        for (var k = 0; k < x.RowCount; k++)
        {
            var z = k == 30 ? x.Row(k) + 50 : x.Row(k);
            foreach (var t in new[] { full, small }) Assert.Equal(k != 30, t.Update(z, k == 30 ? 0.999 : null).IsAccepted);
            kinds.Add(small.UsesModes);
        }

        // The full filter takes over at the missing value, until its influence is gone.
        Assert.True(kinds[59] && !kinds[60] && kinds[^1]);
        Near(full.Estimate.Mean, small.Estimate.Mean, 1e-8);
        Assert.Equal(full.LogLikelihood, small.LogLikelihood, 1e-9 * Math.Abs(full.LogLikelihood));
        foreach (var (a, b) in full.Smooth().Zip(small.Smooth())) Near(a.Mean, b.Mean, 1e-9);
    }

    [Fact]
    public void EstimatesOfThePhases()
    {
        var model = new PolyphaseModel(1000, [50], Covariance.FromVariance(3, 1e-6), 0)
        {
            Components = [new(2), new(1), new(2, 5)], StartPhasors = [1, new Complex(0, 0.5), 0.1], StartCovariance = Covariance.FromVariance(6, 1)
        };
        var e = new PolyphaseTracker(model).Estimate;
        var (z, p) = e.GetPhasePhasors();
        for (var i = 0; i < 3; i++)
        {
            var turn = Complex.FromPolarCoordinates(1, 2 * Math.PI * i / 3);
            Assert.Equal(0, (z[i] - turn * turn - new Complex(0, 0.5) * turn).Magnitude, 1e-14);
            Assert.Equal(0, (e.GetPhasePhasors(5).Phasors[i] - 0.1 * turn * turn).Magnitude, 1e-14);
            Assert.Equal((z[i] + 0.1 * turn * turn).Real, e.Signal[i], 1e-14);
            Assert.Equal(2, p.Matrix[i, i], 1e-13);
            Assert.Equal(1, e.AmplitudeDeviations[i], 1e-13);
        }

        Assert.Throws<ArgumentException>(() => new PolyphaseTracker(model with { Components = [new(1), new(4), new(0)] }));
        Assert.Throws<ArgumentException>(() => new PolyphaseTracker(model with { Components = [new(1, 1, 1), new(1), new(0)] }));
        Assert.Throws<ArgumentException>(() => new PolyphaseTracker(model).Update(V(1, 2)));
    }
}

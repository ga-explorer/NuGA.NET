using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.SymmetryOperators.Filtering;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Polarization;
using NuGA.NET.SymmetryOperators.Symmetry;
using NuGA.NET.SymmetryOperators.Transforms;
using Xunit;
using static NuGA.NET.Tests.Filtering.FilterTesting;

namespace NuGA.NET.Tests.Filtering;

using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<Complex>;
using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

/// <summary>Rotating-frame filters, filters as functions of the frequency, and uncertain ellipses.</summary>
public class FrameAndSpectrumTests
{
    private const double Angle = 2 * Math.PI / 40;

    private static RealMatrix Eye(int n) => DenseMatrix.CreateIdentity(n);

    private static RealMatrix Turn(int k) => RotatingFrameFilter.GetFrameRotation(Angle * k);

    // A salient machine: the d and q axes have different time constants and noises.
    private static readonly RealMatrix F = DenseMatrix.CreateDiagonal(2, 2, i => i == 0 ? 0.97 : 0.90);
    private static readonly RealMatrix Q = DenseMatrix.CreateDiagonal(2, 2, i => i == 0 ? 0.02 : 0.0005);

    private static RotatingFrameFilter MakeMachine(bool isSteady = false)
        => new(new FilterStep(F, Q, Eye(2), 0.05 * Eye(2)), Turn(1), Turn(1), new DenseVector(2), Covariance.FromVariance(2, 1), isSteady);

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void FilterInTheFrameAndOutside(bool hasGap)
    {
        var (random, inside, outside) = (new Random(1), MakeMachine(), new LinearKalmanFilter(new DenseVector(2), Covariance.FromVariance(2, 1)));
        for (var k = 1; k <= 150; k++)
        {
            var (now, before) = (Turn(k), Turn(k - 1));
            inside.Predict(V(0.1, 0));
            outside.Predict(now * F * before.Transpose(), now * Q * now.Transpose(), now * V(0.1, 0));
            var z = random.Vector(2);
            if (hasGap && k is 20 or 21 or 50) z[k % 2] = double.NaN;
            var expected = outside.Update(z, Eye(2), 0.05 * Eye(2)).LogLikelihood;
            Assert.Equal(expected, inside.Update(z).LogLikelihood, 1e-10 * Math.Abs(expected) + 1e-12);
        }

        Near(outside.Mean, inside.Estimate.Mean, 1e-13);
        Near(outside.Covariance.Matrix, inside.Estimate.Covariance.Matrix, 1e-14);
        Near(Turn(150), inside.Frame, 1e-13);
        foreach (var (a, b) in outside.Smooth().Zip(inside.Smooth()))
        {
            Near(a.Mean, b.Mean, 1e-12);
            Near(a.Covariance.Matrix, b.Covariance.Matrix, 1e-13);
        }
    }

    [Fact]
    public void SteadyGainAndMirrorParts()
    {
        var (random, exact, steady) = (new Random(2), MakeMachine(), MakeMachine(true));
        for (var k = 0; k < 400; k++)
        {
            var z = random.Vector(2);
            foreach (var f in new[] { exact, steady })
            {
                f.Predict();
                f.Update(z);
            }
        }

        Near(exact.Estimate.Mean, steady.Estimate.Mean, 1e-10);
        Near(exact.Estimate.Covariance.Matrix, steady.Estimate.Covariance.Matrix, 1e-12);
        // Outside, the mean over one turn is the complex-linear part.
        var p = steady.Step.GetSteadyState().Prediction;
        var (linear, mirror) = RotatingFrameFilter.GetMirrorParts(p);
        Near(linear, Enumerable.Range(0, 40).Select(k => Turn(k) * p.Matrix * Turn(k).Transpose()).Aggregate((a, b) => a + b) / 40, 1e-14);
        foreach (var k in Enumerable.Range(0, 40)) Near(Turn(2 * k) * mirror, Turn(k) * mirror * Turn(k).Transpose(), 1e-15);
        Assert.True(mirror.L2Norm() > 0.1 * p.Matrix.L2Norm());
        Assert.Throws<ArgumentException>(() => new RotatingFrameFilter(steady.Step, 2 * Eye(2), Eye(2), new DenseVector(2), Covariance.Zero(2)));
    }

    [Fact]
    public void SteadyFilterIsARotatingFrameOperator()
    {
        // On a long periodic signal, the steady filter is the operator of Theorem 5 with the multipliers of its response.
        const int period = 400;
        var (random, f) = (new Random(3), MakeMachine(true));
        var response = new SteadyResponse(f.Step);
        var t = Enumerable.Range(0, period).Select(m => response.GetFilter(2 * Math.PI * m / period)).ToArray();
        var i = Complex.ImaginaryOne;
        var expected = RotatingFrameOperator.FromMultipliers(10,
            t.Select(x => 0.5 * (x[0, 0] + x[1, 1] + i * (x[1, 0] - x[0, 1]))).ToArray(), t.Select(x => 0.5 * (x[0, 0] - x[1, 1] + i * (x[1, 0] + x[0, 1]))).ToArray());
        var z = Enumerable.Range(0, period).Select(_ => new Complex(random.Normal(), random.Normal())).ToArray();
        var y = expected.Apply(z);
        f.Update(V(z[0].Real, z[0].Imaginary));
        for (var k = 1; k < 2 * period; k++)
        {
            f.Predict();
            f.Update(V(z[k % period].Real, z[k % period].Imaginary));
            if (k >= period) Assert.Equal(0, (new Complex(f.Estimate.Mean[0], f.Estimate.Mean[1]) - y[k - period]).Magnitude, 1e-10);
        }
    }

    private static (ISymmetryGroup Group, FilterStep Step) MakeBalanced(int seed)
    {
        var (g, random) = (SymmetryGroups.CyclicChannelShift(3), new Random(seed));
        var f = g.Average(random.Matrix(3, 3));

        return (g, new FilterStep(0.8 * f / f.Evd().EigenValues.Max(x => x.Magnitude), 0.5 * Eye(3) + 0.05 * DenseMatrix.Create(3, 3, 1), Eye(3), 0.4 * Eye(3)));
    }

    private static void Close(ComplexMatrix a, ComplexMatrix b, double tolerance) => Assert.InRange((a - b).FrobeniusNorm(), 0, tolerance);

    [Fact]
    public void Wiener()
    {
        const int period = 24;
        var (_, step) = MakeBalanced(4);
        var s = WienerFilter.GetStateSpaceSpectrum(step.Matrix, step.Noise, period);
        var noise = Enumerable.Repeat((0.4 * Eye(3)).ToComplex(), period).ToArray();
        var result = WienerFilter.Create(s, noise);
        // The direct solution for the periodic signal with x(t) = F·x(t − 1) + w(t).
        var shift = DenseMatrix.Create(period, period, (i, j) => (i - j + period) % period == 1 ? 1 : 0);
        var inverse = (Eye(3 * period) - shift.KroneckerProduct(step.Matrix)).Inverse();
        var p = inverse * Eye(period).KroneckerProduct(step.Noise.Matrix) * inverse.Transpose();
        var w = p * (p + 0.4 * Eye(3 * period)).Inverse();
        Near(w, result.Operator.ToMatrix(), 1e-12);
        Near((p - w * p).SubMatrix(0, 3, 0, 3), result.ErrorCovariance, 1e-13);
        foreach (var x in result.Operator.TransferSurface())
        {
            Assert.Equal(0, x.Imaginary, 1e-13);
            Assert.InRange(x.Real, 0, 1);
        }

        Assert.Throws<ArgumentException>(() => WienerFilter.Create(s.Select(x => Complex.ImaginaryOne * x).ToArray(), noise));
        // Without noise, the filter is the projection onto the frequencies of the signal.
        var zero = ComplexMatrix.Build.Dense(3, 3);
        var h = WienerFilter.Create(s.Select((x, m) => m is >= 3 and < 22 ? zero : x).ToArray(), Enumerable.Repeat(zero, period).ToArray()).Operator.TransferMatrices();
        Close(Eye(3).ToComplex(), h[2], 1e-11);
        Close(zero, h[12], 1e-11);
    }

    [Fact]
    public void ResponsesOfSteadyFilters()
    {
        const int period = 32;
        var (group, step) = MakeBalanced(5);
        var (response, random, modes) = (new SteadyResponse(step), new Random(5), new ModeDecomposition(group));
        var s = WienerFilter.GetStateSpaceSpectrum(step.Matrix, step.Noise, period);
        var sequences = new SequenceTransform(3);
        for (var m = 0; m < period; m++)
        {
            var angle = 2 * Math.PI * m / period;
            // The smoother is the Wiener filter.
            Close(s[m] * (s[m] + (0.4 * Eye(3)).ToComplex()).Inverse(), response.GetSmoother(angle), 1e-12);
            // The blocks are the gains of the sequences.
            var t = response.GetFilter(angle);
            var blocks = response.GetModeBlocks(t, modes);
            var gains = Enumerable.Range(0, 3).Select(k => sequences.BalancedSet(k)).Select(x => x.ConjugateDotProduct(t * x)).ToArray();
            Assert.Equal(0, (blocks[0][0, 0] - gains[0]).Magnitude, 1e-13);
            Assert.Equal(0, Math.Min((blocks[1][0, 0] - gains[1]).Magnitude, (blocks[1][0, 0] - gains[2]).Magnitude), 1e-13);
        }

        // The filter after a long time: the response to an oscillation.
        var amplitude = random.Vector(3).ToComplex() + Complex.ImaginaryOne * random.Vector(3).ToComplex();
        var (filter, w) = (new LinearKalmanFilter(new DenseVector(3), Covariance.FromVariance(3, 1)), 1.1);
        var predicted = filter.Mean;
        for (var k = 0; k < 200; k++)
        {
            if (k > 0) filter.Predict(step.Matrix, step.Noise);
            predicted = filter.Mean;
            filter.Update((amplitude * Complex.FromPolarCoordinates(1, w * k)).Real(), Eye(3), step.MeasurementNoise);
        }

        var last = Complex.FromPolarCoordinates(1, w * 199);
        Near((response.GetFilter(w) * amplitude * last).Real(), filter.Mean, 1e-10);
        Near((response.GetPrediction(w) * amplitude * last).Real(), predicted, 1e-10);

        // A pole on the unit circle, where the spectrum of the signal does not exist.
        var walk = new SteadyResponse(new FilterStep(Eye(1), 0.3 * Eye(1), Eye(1), 2 * Eye(1)));
        foreach (var x in new[] { 0, 0.1, 2 })
            Assert.Equal(0, (walk.GetSmoother(x)[0, 0] - 0.3 / (0.3 + 2 * Math.Pow((1 - Complex.FromPolarCoordinates(1, -x)).Magnitude, 2))).Magnitude, 1e-13);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(5)]
    public void EllipseErrorsAgainstSamples(int n)
    {
        var random = new Random(6);
        var root = 0.01 * random.Matrix(2 * n, 2 * n);
        var z = Enumerable.Range(0, n).Select(_ => new Complex(random.Normal(), random.Normal())).ToArray();
        var e = new UncertainEllipse(z, new Covariance(root));
        for (var theta = 0d; theta < 6; theta += 0.7)
            Near(DenseVector.Create(n, i => (z[i] * Complex.FromPolarCoordinates(1, theta)).Real),
                e.SemiMajor * Math.Cos(theta + e.Phase) * e.MajorAxis + e.SemiMinor * Math.Sin(theta + e.Phase) * e.MinorAxis, 1e-13);

        var others = Enumerable.Range(0, 4000).Select(_ => root * random.Vector(2 * n))
            .Select(d => new UncertainEllipse(z.Select((x, i) => x + new Complex(d[i], d[n + i])).ToArray(), Covariance.Zero(2 * n))).ToArray();
        void Check(double expected, Func<UncertainEllipse, double> read)
        {
            var values = others.Select(read).ToArray();
            Assert.Equal(1, Math.Sqrt(values.Average(x => Math.Pow(x - values.Average(), 2))) / expected, 0.06);
        }

        Check(e.SemiMajorDeviation, o => o.SemiMajor);
        Check(e.SemiMinorDeviation, o => o.SemiMinor);
        Check(e.DirectionDeviation, o => Math.Asin(o.MajorAxis * e.MinorAxis));
        Check(e.PhaseDeviation, o => Math.IEEERemainder(o.Phase - e.Phase, Math.PI));
        if (n != 3) return;

        Check(e.TiltDeviations.Major, o => o.MajorAxis * e.Normal * Math.Sign(o.MajorAxis * e.MajorAxis));
        Check(e.TiltDeviations.Minor, o => o.MinorAxis * e.Normal * Math.Sign(o.MinorAxis * e.MinorAxis));
        foreach (var i in Enumerable.Range(0, 3)) Check(e.NormalCovariance.Deviations[i], o => o.Normal[i]);
    }

    [Fact]
    public void CirclesAndLines()
    {
        var (i, p3, p2) = (Complex.ImaginaryOne, Covariance.FromVariance(6, 1e-4), Covariance.FromVariance(4, 1e-4));
        var circle = new UncertainEllipse([1, -i, 0], p3);
        Assert.True(!circle.HasAxes && circle.HasPlane && double.IsInfinity(circle.PhaseDeviation) && double.IsInfinity(circle.DirectionDeviation));
        // Re((1, −i)·e^{iθ}) = (cos θ, sin θ) turns counterclockwise around the third axis.
        Near(V(0, 0, 1), circle.Normal, 1e-15);
        var line = new UncertainEllipse([1, 0.001 * i, 0], p3);
        Assert.True(line.HasAxes && !line.HasPlane && double.IsInfinity(line.TiltDeviations.Minor));
        Assert.Equal(0.01, line.TiltDeviations.Major, 1e-6);
        Assert.Throws<InvalidOperationException>(() => line.NormalCovariance);
        var flat = new UncertainEllipse([1, -0.02 * i], p2);
        Assert.Equal((1, -1), (flat.Sense, new UncertainEllipse([1, 0.02 * i], p2).Sense));
        Assert.Equal(0.97725, flat.SenseProbability, 1e-5);
        var exact = new UncertainEllipse([1, 0], Covariance.Zero(4));
        Assert.True(exact is { SemiMinor: 0, HasAxes: true, HasPlane: false, SenseProbability: 0.5 });
        Assert.Throws<ArgumentException>(() => new UncertainEllipse([0, 0], p2));
    }
}

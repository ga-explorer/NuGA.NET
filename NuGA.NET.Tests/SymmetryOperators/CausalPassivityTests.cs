using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.SymmetryOperators.Passivity;
using NuGA.NET.SymmetryOperators.Symmetry;
using NuGA.NET.Tests.Filtering;
using Xunit;
using static NuGA.NET.Tests.Filtering.FilterTesting;

namespace NuGA.NET.Tests.SymmetryOperators;

using RealMatrix = Matrix<double>;

/// <summary>Passivity of state-space models and stability margins.</summary>
public class CausalPassivityTests
{
    private static RealMatrix M(double[,] x) => DenseMatrix.OfArray(x);

    private static RealMatrix Eye(int n) => DenseMatrix.CreateIdentity(n);

    private static double GetLowest(StateSpaceModel model, double frequency)
    {
        var h = model.GetResponse(frequency);

        return 0.5 * (h + h.ConjugateTranspose()).Evd(Symmetricity.Hermitian).EigenValues.Min(x => x.Real);
    }

    private static RealMatrix Stabilize(RealMatrix a, double distance, bool isDiscrete)
    {
        var poles = a.Evd().EigenValues;

        return isDiscrete ? (1 - distance) * a / poles.Max(p => p.Magnitude) : a - (poles.Max(p => p.Real) + distance) * Eye(a.RowCount);
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void MarginAgainstASweep(bool isDiscrete)
    {
        var random = new Random(1);
        for (var t = 0; t < 25; t++)
        {
            var (m, n) = (random.Next(1, 3), random.Next(1, 5));
            var a = Stabilize(random.Matrix(n, n), 0.05 + 0.7 * random.NextDouble(), isDiscrete);
            var model = new StateSpaceModel(a, random.Matrix(n, m), random.Matrix(m, n), random.Matrix(m, m), isDiscrete);
            var report = model.GetPassivity();
            var sweep = Enumerable.Range(-600, 1201).Select(i => 3.14 * i / 600).Min(x => GetLowest(model, isDiscrete ? x : 2 * Math.Tan(0.5 * x)));
            var size = 1 + Math.Abs(report.Margin);
            Assert.InRange(sweep - report.Margin, -1e-12 * size, 0.02 * size);
            Assert.Equal(report.Margin, GetLowest(model, report.Worst.Frequency), 1e-10 * size);
            Assert.Equal(report.Margin >= 0, report.IsPassive);
            // The margin is the resistance that can be taken away.
            foreach (var rest in new[] { 0.001, -0.001 })
                Assert.Equal(rest > 0, new StateSpaceModel(a, model.B, model.C, model.D - (report.Margin - rest) * Eye(m), isDiscrete).GetPassivity().IsPassive);
        }
    }

    [Fact]
    public void PolesOnTheBoundary()
    {
        static bool IsPassive(double[,] a, double[,] b, double[,] c, double[,] d) => new StateSpaceModel(M(a), M(b), M(c), M(d)).GetPassivity().IsPassive;

        // A lossless tank in series with a resistor.
        var tank = new StateSpaceModel(M(new double[,] { { 0, 1 }, { -1, 0 } }), M(new double[,] { { 1 }, { 0 } }), M(new double[,] { { 1, 0 } }), M(new[,] { { 0.3 } })).GetPassivity();
        Assert.True(tank.IsPassive);
        Assert.Equal(0.3, tank.Margin, 1e-14);
        Assert.True(IsPassive(new double[,] { { 0 } }, new double[,] { { 1 } }, new double[,] { { 1 } }, new double[,] { { 0 } }));
        Assert.False(IsPassive(new double[,] { { 0 } }, new double[,] { { 1 } }, new double[,] { { -1 } }, new double[,] { { 1 } }));
        // A double integrator, an unstable pole, and an unstable state that the input does not reach.
        Assert.False(IsPassive(new double[,] { { 0, 1 }, { 0, 0 } }, new double[,] { { 0 }, { 1 } }, new double[,] { { 1, 0 } }, new double[,] { { 5 } }));
        Assert.False(IsPassive(new[,] { { 0.1 } }, new double[,] { { 1 } }, new double[,] { { 1 } }, new double[,] { { 50 } }));
        Assert.True(IsPassive(new[,] { { 0.1, 0 }, { 0, -1 } }, new double[,] { { 0 }, { 1 } }, new double[,] { { 1, 1 } }, new double[,] { { 1 } }));
        // Two inductors with a common coupling: the residue of the integrator needs a symmetric positive matrix.
        var (zero, one) = (new double[2, 2], new double[,] { { 1, 0 }, { 0, 1 } });
        Assert.True(IsPassive(zero, one, new[,] { { 1, 0.5 }, { 0.5, 1 } }, zero));
        Assert.False(IsPassive(zero, one, new[,] { { 1, 0.5 }, { 0.2, 1 } }, one));
        Assert.False(IsPassive(zero, one, new double[,] { { 1, 2 }, { 2, 1 } }, one));
        // A lossless gyrator, with a state that is not used.
        Assert.True(IsPassive(new double[,] { { -1 } }, new double[1, 2], new double[2, 1], new double[,] { { 0, 1 }, { -1, 0 } }));
    }

    [Fact]
    public void ModesOfThePorts()
    {
        var random = new Random(2);
        var shift = SymmetryGroups.CyclicChannelShift(3).Generators[0];
        var turn = shift.KroneckerProduct(Eye(2));
        var x = new FiniteMatrixGroup("both", [turn.DiagonalStack(shift)]).Average(random.Matrix(9, 9));
        var a = x.SubMatrix(0, 6, 0, 6);
        var model = new StateSpaceModel(a - 2 * a.L2Norm() * Eye(6), x.SubMatrix(0, 6, 6, 3), x.SubMatrix(6, 3, 0, 6), x.SubMatrix(6, 3, 6, 3));
        var ports = new ModeDecomposition(SymmetryGroups.CyclicChannelShift(3));
        var (whole, parts) = (model.GetPassivity(), model.GetPassivity(ports));
        Assert.Equal(2, parts.Modes.Count);
        Assert.Equal(whole.Margin, parts.Margin, 1e-13);
        // Example 22.1: the damping of a converter is negative in the positive sequence up to 23.7 Hz. The series inductor is lossless.
        var w = 2 * Math.PI * 20;
        var converter = new StateSpaceModel(M(new[,] { { -w } }), M(new[,] { { w } }), M(new[,] { { -0.12 } }), M(new[,] { { 0.05 } }));
        Assert.False(converter.GetPassivity().IsPassive);
        Assert.Equal(-0.07, converter.GetPassivity().Margin, 1e-15);
        foreach (var (f, value) in new[] { (5, -0.0629), (10, -0.046), (20, -0.010), (30, 0.0131), (50, 0.0334), (100, 0.0454), (200, 0.0488), (500, 0.0498) })
            Assert.Equal(value, GetLowest(converter, 2 * Math.PI * f), 1e-4);
        Assert.Throws<ArgumentException>(() => new StateSpaceModel(model.A, model.B, model.C, DenseMatrix.CreateDiagonal(3, 3, i => i)).GetPassivity(ports));
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void StorageFunction(bool isDiscrete)
    {
        var random = new Random(3);
        var a = Stabilize(random.Matrix(4, 4), isDiscrete ? 0.2 : 1.5, isDiscrete);
        var (b, c) = (random.Matrix(4, 2), random.Matrix(2, 4));
        var d = (0.1 - new StateSpaceModel(a, b, c, new DenseMatrix(2, 2), isDiscrete).GetPassivity().Margin) * Eye(2);
        var model = new StateSpaceModel(a, b, c, d, isDiscrete);
        var x = model.GetStorage();
        var side = c.Transpose() - (isDiscrete ? a.Transpose() * x * b : x * b);
        var loss = RealMatrix.Build.DenseOfMatrixArray(isDiscrete
            ? new[,] { { x - a.Transpose() * x * a, side }, { side.Transpose(), 2 * d - b.Transpose() * x * b } }
            : new[,] { { -a.Transpose() * x - x * a, side }, { side.Transpose(), 2 * d } });
        // The loss is never negative, and it is zero for some inputs, because X is the smallest solution.
        var values = loss.Evd(Symmetricity.Symmetric).EigenValues.Select(z => z.Real).Order().ToArray();
        Assert.True(x.Evd(Symmetricity.Symmetric).EigenValues.All(z => z.Real > 0) && values[4] > 0);
        Assert.All(values.Take(4), v => Assert.Equal(0, v, 1e-11));
        if (!isDiscrete)
        {
            Near(x, model.Discretize(3).GetStorage(), 1e-11);
            Assert.Equal(0.1, model.Discretize(3).GetPassivity().Margin, 1e-12);
        }

        Assert.Throws<InvalidOperationException>(() => new StateSpaceModel(a, b, c, d - 0.2 * Eye(2), isDiscrete).GetStorage());
    }

    [Fact]
    public void NormalLoops()
    {
        // Example 22.2 with A₀ − K₀, and Example C.14.
        var loop = BalancedStability.PaperExample();
        var modes = new ModeDecomposition(SymmetryGroups.CyclicChannelShift(3));
        var a = loop.Loop.Matrix.Real();
        var result = new StabilityMargin(a, modes);
        Assert.Equal(0.1, result.Margin, 1e-14);
        RealMatrix Unbalance(double e) => DenseMatrix.CreateDiagonal(3, 3, i => i == 0 ? e : 0);
        foreach (var (e, value) in new[] { (0.05, -0.0832), (0.09, -0.0694), (0.15, -0.0483), (0.30, 0.0069), (0.2819, 0) })
            Assert.Equal(value, (a + Unbalance(e)).Evd().EigenValues.Max(z => z.Real), 6e-5);
        Assert.True(result.Certifies(Unbalance(0.09)) && !result.Certifies(Unbalance(0.15)));
        var ring = new BalancedStability([-1, 0.35, 0, 0, 0, 0, 0, 0.25]).Loop.Matrix.Real();
        Assert.Equal(0.4, new StabilityMargin(ring, new ModeDecomposition(SymmetryGroups.CyclicChannelShift(8))).Margin, 1e-14);
        Assert.Throws<ArgumentException>(() => new StabilityMargin(a + Unbalance(1), modes));
    }

    [Theory]
    [InlineData(false)]
    [InlineData(true)]
    public void LoopsThatAreNotNormal(bool isDiscrete)
    {
        var random = new Random(4);
        var group = new FiniteMatrixGroup("D6 on two circuits", new[] { 1, -1 }.Select(s => (RealMatrix)DenseMatrix.Create(6, 6,
            (i, j) => (s == 1 ? i - j - 1 : i + j + 1) % 6 == 0 || s == 1 && i == 0 && j == 5 ? 1 : 0)).Select(g => g.KroneckerProduct(Eye(2))).ToArray());
        var (modes, largest) = (new ModeDecomposition(group), 0.0);
        for (var t = 0; t < 8; t++)
        {
            var a = Stabilize(group.Average(random.Matrix(12, 12).MapIndexed((i, j, x) => i % 2 == 0 && j % 2 == 1 ? 8 * x : x)), isDiscrete ? 0.1 : 0.5, isDiscrete);
            var (result, whole) = (new StabilityMargin(a, modes, isDiscrete), new StabilityMargin(a, null, isDiscrete));
            Assert.Equal(1, whole.Margin / result.Margin, 1e-12);
            var sweep = Enumerable.Range(-300, 601).Select(i => 3.14 * i / 300)
                .Select(x => isDiscrete ? Complex.FromPolarCoordinates(1, x) : new Complex(0, 5 * Math.Tan(0.5 * x)))
                .Min(z => (z * Eye(12).ToComplex() - a.ToComplex()).Svd(false).S[^1].Real);
            Assert.InRange(sweep - result.Margin, -1e-12, 0.05 * result.Margin);
            // A perturbation of this size just reaches instability.
            var change = result.GetSmallestPerturbation();
            Assert.Equal(result.Margin, change.L2Norm(), 1e-12);
            Assert.Equal(0, (a.ToComplex() + change).Evd().EigenValues.Min(p => Math.Abs(isDiscrete ? p.Magnitude - 1 : p.Real)), 1e-8);
            largest = Math.Max(largest, result.EigenvalueMargin / result.Margin);
        }

        Assert.True(largest > 2);
        var unstable = new StabilityMargin(DenseMatrix.CreateDiagonal(2, 2, i => i == 0 ? 0.5 : -3), null, isDiscrete);
        Assert.True(unstable is { IsStable: false, Margin: 0 });
    }
}

// ReSharper disable InconsistentNaming

using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.QuadraticSpaces.Validations;
using static NuGA.NET.GeometricAlgebra.Calculus.XGaFloat64Calculus;
using Float128 = NuGA.NET.Scalars.Float128;
using Float128Matrix = NuGA.NET.Scalars.Float128Matrix;

namespace NuGA.NET.GeometricAlgebra.Validations;

using Jets = Float128JetAlgebra;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// Measures the accuracy of the derivatives of functions of multivectors against the 128-bit <see cref="Float128JetAlgebra"/>.
/// </summary>
public sealed class MultivectorCalculusAccuracyEvaluator
    : AccuracyEvaluatorBase<MultivectorCalculusAccuracyEvaluator.Input, MultivectorCalculusAccuracyEvaluator.Problem>
{
    /// <summary>The doubles of one trial: a point, a direction, a constant, and a vector with its direction.</summary>
    public sealed record Input(RealVector X, RealVector A, RealVector B, RealVector U, RealVector V);

    /// <summary>The same data in 128-bit arithmetic.</summary>
    public sealed record Problem(Float128Matrix X, Float128Matrix A, Float128Matrix B, Float128Matrix U, Float128Matrix V);

    /// <summary>Runs all metrics of the given dimensions.</summary>
    /// <param name="dimensionsList">The dimensions, each at least 2. The reference is dense, so 5 is a practical limit.</param>
    /// <param name="trials">The number of trials for each metric.</param>
    /// <param name="seed">The seed of the random problems.</param>
    /// <param name="csvPath">A file that receives the statistics, or null.</param>
    public static void RunFullBenchmarks(int[] dimensionsList, int trials = 100, int seed = 42, string? csvPath = null)
    {
        foreach (var n in dimensionsList)
            foreach (var (q, r) in GeometricAlgebraAccuracyEvaluator.Signatures(n).Distinct())
                new MultivectorCalculusAccuracyEvaluator(n, q, r, trials, seed) { CsvPath = csvPath }.Run();
    }

    private readonly Float128Algebra _algebra;
    private readonly XGaFloat64Processor _processor;

    /// <summary>Creates the evaluator of one metric.</summary>
    /// <param name="dimensions">The number of basis vectors, n.</param>
    /// <param name="negativeCount">The number of basis vectors with square −1.</param>
    /// <param name="zeroCount">The number of null basis vectors.</param>
    /// <param name="trials">The number of trials.</param>
    /// <param name="seed">The seed of the random problems.</param>
    public MultivectorCalculusAccuracyEvaluator(int dimensions, int negativeCount, int zeroCount, int trials = 100, int seed = 42)
        : base("Multivector calculus", $"Cl({dimensions - negativeCount - zeroCount},{negativeCount},{zeroCount})", dimensions, trials, seed)
    {
        _algebra = new Float128Algebra(Enumerable
            .Range(0, dimensions)
            .Select(i => i < negativeCount ? -1d : i < negativeCount + zeroCount ? 0d : 1d)
            .ToArray());
        _processor = XGaFloat64Processor.Create(negativeCount, zeroCount);
        var frame = new OracleFrame("diagonal", _algebra.Metric, Float128Matrix.Identity(dimensions));
        HomeFrames = [frame];
        Contestants = [new Contestant("Multivector jets", "J", frame, this)];
        Catalog = BuildCatalog();
    }

    /// <inheritdoc />
    protected override IReadOnlyList<Contestant> Contestants { get; }

    /// <inheritdoc />
    protected override IReadOnlyList<OracleFrame> HomeFrames { get; }

    /// <inheritdoc />
    protected override IReadOnlyList<string> Strata { get; } = ["dense", "sparse", "scales 1e±3", "nearly equal", "small direction"];

    /// <inheritdoc />
    protected override IReadOnlyList<Operation<Input, Problem>> Catalog { get; }

    /// <inheritdoc />
    protected override IEnumerable<Type> CoveredApiTypes => [typeof(XGaFloat64Calculus)];

    /// <inheritdoc />
    protected override Input Generate(Random random, OracleFrame home, int stratum)
    {
        double Value() => 2d * random.NextDouble() - 1d;

        RealVector Multivector()
            => DenseVector.Create(_algebra.Size, _ => stratum switch
            {
                1 => random.NextDouble() < 0.4 ? Value() : 0d,
                2 => Value() * Math.Pow(10d, 6d * random.NextDouble() - 3d),
                _ => Value()
            });

        var x = Multivector();
        var a = stratum == 4 ? 1e-9 * Multivector() : Multivector();

        return new Input(x, a, stratum == 3 ? x + 1e-6 * Multivector() : Multivector(),
            DenseVector.Create(Dimensions, _ => Value()), DenseVector.Create(Dimensions, _ => Value()));
    }

    /// <inheritdoc />
    protected override Problem ToProblem(Input x, OracleFrame frame)
        => new(Float128Matrix.FromVector(x.X), Float128Matrix.FromVector(x.A), Float128Matrix.FromVector(x.B),
            Float128Matrix.FromVector(x.U), Float128Matrix.FromVector(x.V));

    /// <inheritdoc />
    protected override Problem Transport(Problem problem, OracleFrame from, OracleFrame to) => problem;

    /// <inheritdoc />
    protected override Input Round(Problem p)
        => new(p.X.ToRealVector(), p.A.ToRealVector(), p.B.ToRealVector(), p.U.ToRealVector(), p.V.ToRealVector());

    /// <inheritdoc />
    protected override Problem Perturb(Problem p, Random random, double delta)
    {
        Float128Matrix M(Float128Matrix x) => x.Map(value => value * (Float128.One + delta * (2d * random.NextDouble() - 1d)));

        return new Problem(M(p.X), M(p.A), M(p.B), M(p.U), M(p.V));
    }

    private List<Operation<Input, Problem>> BuildCatalog()
    {
        var catalog = new List<Operation<Input, Problem>>();
        var g = _algebra;
        var jets = new Jets(g);
        var n = Dimensions;

        XGaFloat64Multivector Mv(RealVector x) => g.ToMultivector(_processor, x);
        static Float128[] Arr(Float128Matrix x) => Enumerable.Range(0, x.Rows).Select(i => x[i, 0]).ToArray();
        OracleValue Value(XGaFloat64Multivector mv) => Float128Algebra.Value(g.FromMultivector(mv));

        Float128[][] Series(Float128Matrix x, Float128Matrix? a = null, int order = 1)
            => Enumerable.Range(0, order + 1).Select(k => k == 0 ? Arr(x) : k == 1 && a is not null ? Arr(a) : g.Zero()).ToArray();

        void Add(string group, string name, string[] covers, Func<Input, OracleValue> invoke, Func<Problem, OracleValue?> oracle)
            => catalog.Add(new Operation<Input, Problem> { Group = group, Name = name, Covers = covers, Invoke = (_, x) => invoke(x), Oracle = oracle });

        // The derivative of a function of x and a constant b along a.
        void First(string name, Func<XGaFloat64MultivectorJet, XGaFloat64Multivector, XGaFloat64MultivectorJet> f,
            Func<Float128[][], Float128[][], Float128[][]?> truth)
            => Add("Differential", name, ["Differential", "ValueAndDifferential"],
                x => Value(Differential(y => f(y, Mv(x.B)), Mv(x.X), Mv(x.A))),
                p => truth(Series(p.X, p.A), Series(p.B)) is { } y ? Float128Algebra.Value(y[1]) : null);

        First("Gp", (x, b) => x.Gp(b).Gp(x), (x, b) => jets.Gp(jets.Gp(x, b), x));
        First("Op", (x, b) => x.Op(b), jets.Op);
        First("Lcp", (x, b) => x.Lcp(b) + x.Lcp(x), (x, b) => Jets.Combine(1d, jets.Lcp(x, b), 1d, jets.Lcp(x, x)));
        First("Rcp", (x, b) => x.Rcp(b) - x.Rcp(x), (x, b) => Jets.Combine(1d, jets.Rcp(x, b), -1d, jets.Rcp(x, x)));
        First("Reverse", (x, b) => x.Reverse().Gp(b).Gp(x),
            (x, b) => jets.Gp(jets.Gp(Jets.Map(x, Float128Algebra.Reverse), b), x));
        First("Inverse", (x, _) => x.Inverse(), (x, _) => jets.Inverse(x));
        First("Division", (x, b) => b.Gp(x.Inverse()), (x, b) => jets.Inverse(x) is { } y ? jets.Gp(b, y) : null);
        First("Unit norm", (x, _) => x * x.Gp(x.Reverse()).Scalar().Abs().Pow(-0.5), (x, _) =>
        {
            var square = Jets.Scalar(jets.Gp(x, Jets.Map(x, Float128Algebra.Reverse)));
            if (square[0] == Float128.Zero) return null;
            if (square[0] < Float128.Zero) square = square.Select(s => -s).ToArray();

            return jets.Scale(Jets.Reciprocal(Jets.Sqrt(square)), x);
        });

        Add("Differential", "Exp", ["Differential"],
            x => Value(Differential(y => (y / Math.Max(1, x.X.L2Norm())).Exp(), Mv(x.X), Mv(x.A))),
            p =>
            {
                // The scale is a constant of the problem, so it is rounded in the same way as in the function.
                var s = Float128.One / Math.Max(1, p.X.ToRealVector().L2Norm());

                return Float128Algebra.Value(jets.Exp(Jets.Map(Series(p.X, p.A), c => Float128Algebra.Scale(s, c)))[1]);
            });

        Add("Higher derivatives", "Third derivative of a product", ["HigherDifferential"],
            x => Value(HigherDifferential(y => y.Gp(y).Gp(Mv(x.B)).Gp(y), Mv(x.X), Mv(x.A), 3)),
            p =>
            {
                var x = Series(p.X, p.A, 3);

                return Float128Algebra.Value(Float128Algebra.Scale(6d, jets.Gp(jets.Gp(jets.Gp(x, x), Series(p.B, null, 3)), x)[3]));
            });

        Add("Higher derivatives", "Second derivative of an inverse", ["HigherDifferential"],
            x => Value(HigherDifferential(y => y.Inverse(), Mv(x.X), Mv(x.A), 2)),
            p => jets.Inverse(Series(p.X, p.A, 2)) is { } y ? Float128Algebra.Value(Float128Algebra.Scale(2d, y[2])) : null);

        Add("Higher derivatives", "Mixed derivative of a product", ["MixedDifferential"],
            x => Value(MixedDifferential(y => y.Gp(Mv(x.X)).Gp(y), Mv(x.X), Mv(x.A), Mv(x.B))),
            p =>
            {
                var (x, a, b) = (Arr(p.X), Arr(p.A), Arr(p.B));

                return Float128Algebra.Value(Float128Algebra.Combine(1d, g.Gp(g.Gp(a, x), b), 1d, g.Gp(g.Gp(b, x), a)));
            });

        // The versor map v x v⁻¹ of a vector along a direction of the vector v.
        Add("Maps", "Reflection along a normal", ["VersorMap"],
            x =>
            {
                var constant = _processor.Vector(x.V.ToArray());

                return Value(Differential(y => VersorMap(y, XGaFloat64MultivectorJet.Constant(y.Truncation, constant)),
                    _processor.Vector(x.U.ToArray()), constant));
            },
            p =>
            {
                Float128[][] v = [g.Vector(p.U), g.Vector(p.V)], x = [g.Vector(p.V), g.Zero()];
                if (Math.Abs(g.Sp(v[0], v[0]).ToDouble()) < 1e-6) return null;

                return Float128Algebra.Value(Jets.Map(jets.Gp(jets.Gp(v, x), jets.VersorInverse(v)), c => Float128Algebra.Scale(-1d, c))[1]);
            });

        if (!g.IsNonDegenerate) return catalog;

        // ---- The operators of Hestenes and Hitzer. The truths are closed formulas. -------------------------------------

        Add("Operators", "Derivative of ⟨XBXA⟩", ["Derivative"],
            x => Value(Derivative(y => y.Gp(Mv(x.B)).Gp(y).Gp(Mv(x.A)).Scalar(), Mv(x.X), n)),
            p =>
            {
                var (x, a, b) = (Arr(p.X), Arr(p.A), Arr(p.B));

                return Float128Algebra.Value(Float128Algebra.Combine(1d, g.Gp(g.Gp(b, x), a), 1d, g.Gp(g.Gp(a, x), b)));
            });

        Add("Operators", "Vector derivative of x²·x", ["VectorDerivative", "Divergence"],
            x => Value(VectorDerivative(y => y.Gp(y).Gp(y), _processor.Vector(x.U.ToArray()), n)),
            p => Float128Algebra.Value(g.Scalar(g.Sp(g.Vector(p.U), g.Vector(p.U)) * (n + 2))));

        Add("Operators", "Curl of (x·x)v", ["Curl", "Gradient"],
            x => Value(Curl(y => y.Gp(y).Gp(_processor.Vector(x.V.ToArray())).GetKVectorPart(1), _processor.Vector(x.U.ToArray()), n)),
            p => Float128Algebra.Value(Float128Algebra.Scale(2d, g.Op(g.Vector(p.U), g.Vector(p.V)))));

        Add("Operators", "Adjoint of X ↦ BXA", ["Adjoint"],
            x => Value(Adjoint(y => Mv(x.B).Gp(y).Gp(Mv(x.A)), Mv(x.X), Mv(x.B), n)),
            p =>
            {
                var (a, b) = (Arr(p.A), Arr(p.B));

                return Float128Algebra.Value(g.Gp(g.Gp(a, b), b));
            });

        return catalog;
    }
}

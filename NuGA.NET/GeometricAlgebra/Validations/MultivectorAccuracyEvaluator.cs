// ReSharper disable InconsistentNaming

using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.QuadraticSpaces.Validations;
using Float128 = NuGA.NET.Scalars.Float128;
using Float128Matrix = NuGA.NET.Scalars.Float128Matrix;

namespace NuGA.NET.GeometricAlgebra.Validations;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// Measures the accuracy of the operations that only the GeometricAlgebra classes offer: products, involutions, norms,
/// inverses and exponentials of general multivectors, and scaling rotors. QuadraticSpaces has no general multivector, so
/// the two storage forms of the library, graded and uniform, are compared with each other and with the 128-bit
/// <see cref="Float128Algebra"/>.
/// </summary>
public sealed class MultivectorAccuracyEvaluator
    : AccuracyEvaluatorBase<MultivectorAccuracyEvaluator.Input, MultivectorAccuracyEvaluator.Problem>
{
    /// <summary>The doubles of one trial: two multivectors, two vectors and the factors of a blade.</summary>
    public sealed record Input(RealVector M1, RealVector M2, RealVector U, RealVector V, RealMatrix A);

    /// <summary>The same data in 128-bit arithmetic.</summary>
    public sealed record Problem(Float128Matrix M1, Float128Matrix M2, Float128Matrix U, Float128Matrix V, Float128Matrix A);

    private enum Storage { Graded, Uniform }

    /// <summary>Runs all metrics of the given dimensions.</summary>
    /// <param name="dimensionsList">The dimensions, each at least 2. The oracle is dense, so 6 is a practical limit.</param>
    /// <param name="trials">The number of trials for each metric.</param>
    /// <param name="seed">The seed of the random problems.</param>
    /// <param name="csvPath">A file that receives the statistics, or null.</param>
    public static void RunFullBenchmarks(int[] dimensionsList, int trials = 200, int seed = 42, string? csvPath = null)
    {
        foreach (var n in dimensionsList)
            foreach (var (q, r) in GeometricAlgebraAccuracyEvaluator.Signatures(n))
                new MultivectorAccuracyEvaluator(n, q, r, trials, seed) { CsvPath = csvPath }.Run();
    }

    private readonly Float128Algebra _algebra;
    private readonly XGaFloat64Processor _processor;
    private readonly bool _isEuclidean;

    /// <summary>Creates the evaluator of one metric.</summary>
    /// <param name="dimensions">The number of basis vectors, n.</param>
    /// <param name="negativeCount">The number of basis vectors with square −1.</param>
    /// <param name="zeroCount">The number of null basis vectors.</param>
    /// <param name="trials">The number of trials.</param>
    /// <param name="seed">The seed of the random problems.</param>
    public MultivectorAccuracyEvaluator(int dimensions, int negativeCount, int zeroCount, int trials = 200, int seed = 42)
        : base("GeometricAlgebra multivectors", $"Cl({dimensions - negativeCount - zeroCount},{negativeCount},{zeroCount})", dimensions, trials, seed)
    {
        _algebra = new Float128Algebra(Enumerable
            .Range(0, dimensions)
            .Select(i => i < negativeCount ? -1d : i < negativeCount + zeroCount ? 0d : 1d)
            .ToArray());
        _processor = XGaFloat64Processor.Create(negativeCount, zeroCount);
        _isEuclidean = negativeCount == 0 && zeroCount == 0;

        var frame = new OracleFrame("diagonal", _algebra.Metric, Float128Matrix.Identity(dimensions));
        HomeFrames = [frame];
        Contestants =
        [
            new Contestant("Graded multivector", "G", frame, Storage.Graded),
            new Contestant("Uniform multivector", "U", frame, Storage.Uniform)
        ];
        Catalog = BuildCatalog();
    }

    /// <inheritdoc />
    protected override IReadOnlyList<Contestant> Contestants { get; }

    /// <inheritdoc />
    protected override IReadOnlyList<OracleFrame> HomeFrames { get; }

    /// <inheritdoc />
    protected override IReadOnlyList<string> Strata { get; } = ["dense", "sparse", "scales 1e±6", "nearly cancelling", "tiny"];

    /// <inheritdoc />
    protected override IReadOnlyList<Operation<Input, Problem>> Catalog { get; }

    /// <inheritdoc />
    protected override IEnumerable<Type> CoveredApiTypes => [typeof(XGaFloat64Multivector)];

    /// <inheritdoc />
    protected override Input Generate(Random random, OracleFrame home, int stratum)
    {
        double Value() => 2d * random.NextDouble() - 1d;

        RealVector Multivector()
            => DenseVector.Create(_algebra.Size, _ => stratum switch
            {
                1 => random.NextDouble() < 0.3 ? Value() : 0d,
                2 => Value() * Math.Pow(10d, 12d * random.NextDouble() - 6d),
                4 => Value() * 1e-13,
                _ => Value()
            });

        var u = DenseVector.Create(Dimensions, _ => Value());
        var v = DenseVector.Create(Dimensions, _ => Value());
        if (stratum == 3) v = (DenseVector)(1e-6 * v - u);

        var m1 = Multivector();
        var m2 = stratum == 3 ? m1 + 1e-7 * Multivector() : Multivector();

        return new Input(m1, m2, u, v, DenseMatrix.Create(Dimensions, random.Next(1, Dimensions + 1), (_, _) => Value()));
    }

    /// <inheritdoc />
    protected override Problem ToProblem(Input x, OracleFrame frame)
        => new(Float128Matrix.FromVector(x.M1), Float128Matrix.FromVector(x.M2), Float128Matrix.FromVector(x.U),
            Float128Matrix.FromVector(x.V), Float128Matrix.FromReal(x.A));

    /// <inheritdoc />
    protected override Problem Transport(Problem problem, OracleFrame from, OracleFrame to) => problem;

    /// <inheritdoc />
    protected override Input Round(Problem p)
        => new(p.M1.ToRealVector(), p.M2.ToRealVector(), p.U.ToRealVector(), p.V.ToRealVector(), p.A.ToReal());

    /// <inheritdoc />
    protected override Problem Perturb(Problem p, Random random, double delta)
    {
        Float128Matrix M(Float128Matrix x) => x.Map(value => value * (Float128.One + delta * (2d * random.NextDouble() - 1d)));
        return new Problem(M(p.M1), M(p.M2), M(p.U), M(p.V), M(p.A));
    }

    private List<Operation<Input, Problem>> BuildCatalog()
    {
        var catalog = new List<Operation<Input, Problem>>();
        var g = _algebra;
        var n = Dimensions;

        XGaFloat64Multivector Mv(Contestant k, RealVector x)
        {
            var mv = g.ToMultivector(_processor, x);
            return (Storage)k.Space == Storage.Graded ? mv.ToGradedMultivector() : mv.ToUniformMultivector();
        }

        OracleValue Value(XGaFloat64Multivector mv) => Float128Algebra.Value(g.FromMultivector(mv));
        static Float128[] Arr(Float128Matrix x) => Enumerable.Range(0, x.Rows).Select(i => x[i, 0]).ToArray();

        void Add(string group, string name, string[] covers, Func<Contestant, Input, OracleValue> invoke, Func<Problem, OracleValue?> oracle)
            => catalog.Add(new Operation<Input, Problem> { Group = group, Name = name, Covers = covers, Invoke = invoke, Oracle = oracle });

        void Product(string name, Func<XGaFloat64Multivector, XGaFloat64Multivector, XGaFloat64Multivector> f, Func<Float128[], Float128[], Float128[]> truth)
            => Add("Products", name, [name], (k, x) => Value(f(Mv(k, x.M1), Mv(k, x.M2))), p => Float128Algebra.Value(truth(Arr(p.M1), Arr(p.M2))));

        void Unary(string name, Func<XGaFloat64Multivector, XGaFloat64Multivector> f, Func<Float128[], Float128[]> truth)
            => Add("Involutions", name, [name], (k, x) => Value(f(Mv(k, x.M1))), p => Float128Algebra.Value(truth(Arr(p.M1))));

        // ---- Products --------------------------------------------------------------------------------------------------

        Product("Gp", (a, b) => a.Gp(b), g.Gp);
        Product("Op", (a, b) => a.Op(b), g.Op);
        Product("Lcp", (a, b) => a.Lcp(b), g.Lcp);
        Product("Rcp", (a, b) => a.Rcp(b), g.Rcp);
        Product("Fdp", (a, b) => a.Fdp(b), (a, b) => g.Product(a, b, (i, j, k) => k == Math.Abs(i - j)));
        Product("Hip", (a, b) => a.Hip(b), (a, b) => g.Product(a, b, (i, j, k) => i > 0 && j > 0 && k == Math.Abs(i - j)));
        Product("Cp", (a, b) => a.Cp(b), g.Commutator);
        Product("Acp", (a, b) => a.Acp(b), (a, b) => Float128Algebra.Combine(0.5, g.Gp(a, b), 0.5, g.Gp(b, a)));
        Product("Add", (a, b) => a + b, (a, b) => Float128Algebra.Combine(1d, a, 1d, b));
        Product("Subtract", (a, b) => a - b, (a, b) => Float128Algebra.Combine(1d, a, -1d, b));

        Add("Products", "Sp", ["Sp"],
            (k, x) => new ScalarValue(Mv(k, x.M1).Sp(Mv(k, x.M2))),
            p => new ScalarValue(g.Sp(Arr(p.M1), Arr(p.M2))));

        Add("Products", "Product with a vector", ["Gp"],
            (k, x) => Value(Mv(k, x.M1).Gp(_processor.Vector(x.U.ToArray()))),
            p => Float128Algebra.Value(g.Gp(Arr(p.M1), g.Vector(p.U))));

        // ---- Involutions, norms and duals --------------------------------------------------------------------------------

        Unary("Reverse", a => a.Reverse(), Float128Algebra.Reverse);
        Unary("GradeInvolution", a => a.GradeInvolution(), Float128Algebra.GradeInvolution);
        Unary("CliffordConjugate", a => a.CliffordConjugate(), Float128Algebra.CliffordConjugate);
        if (g.IsNonDegenerate)
        {
            Unary("Dual", a => a.Dual(n), a => g.Lcp(a, g.VersorInverse(g.Pseudoscalar())));
            Unary("UnDual", a => a.UnDual(n), a => g.Lcp(a, g.Pseudoscalar()));
        }

        Add("Norms", "EMagnitude", ["EMagnitude", "EMagnitudeSquared"],
            (k, x) => new ScalarValue(Mv(k, x.M1).EMagnitude()),
            p => new ScalarValue(p.M1.FrobeniusNorm()));

        Add("Norms", "SpSquared", ["SpSquared"],
            (k, x) => new ScalarValue(Mv(k, x.M1).SpSquared()),
            p => new ScalarValue(g.Sp(Arr(p.M1), Arr(p.M1))));

        // ---- Functions -------------------------------------------------------------------------------------------------

        Add("Functions", "ExpByTaylor", ["ExpByTaylor"],
            (k, x) => Value(Mv(k, x.M1 / Math.Max(1d, x.M1.L2Norm())).ExpByTaylor(1e-17)),
            p =>
            {
                var norm = p.M1.FrobeniusNorm();
                return Float128Algebra.Value(g.Exp(Float128Algebra.Scale(norm > Float128.One ? Float128.One / norm : Float128.One, Arr(p.M1))));
            });

        // The residual m m⁻¹ − 1 is the backward error of an inverse, normalised by the condition number ‖m‖·‖m⁻¹‖.
        Add("Functions", "InverseByMatrix", ["InverseByMatrix"],
            (k, x) => Value(Mv(k, x.M1).InverseByMatrix()),
            p =>
            {
                var m = Arr(p.M1);
                var product = new Float128Matrix(g.Size, g.Size);
                for (var j = 0; j < g.Size; j++)
                {
                    var blade = g.Zero();
                    blade[j] = Float128.One;
                    var column = g.Gp(m, blade);
                    for (var i = 0; i < g.Size; i++) product[i, j] = column[i];
                }

                Float128Matrix inverse;
                try
                {
                    inverse = product.Inverse();
                }
                catch (Exception)
                {
                    return null;
                }

                return inverse.IsFinite() && inverse.Norm * product.Norm < 1e9 ? new MatrixValue(inverse.Column(0)) : null;
            });

        Add("Functions", "BladeToVectors spans the blade", ["BladeToVectors"],
            (k, x) => Value(Factors(x.A).Op(_processor)),
            p => p.A.Columns < 2 ? null : new ResidualValue(actual =>
            {
                var blade = g.Blade(p.A, Float128.One);
                var column = ((MatrixValue)actual).Matrix;
                var truth = Float128Algebra.Value(blade).Matrix;
                var scale = (column.Transpose() * truth)[0, 0] / truth.FrobeniusNormSquared();
                return new Score((column - scale * truth).Norm / column.Norm);
            }, "parallel to the blade", p.A.Norm * (p.A.Transpose() * p.A).Inverse().Norm * p.A.Norm));

        IEnumerable<XGaFloat64Vector> Factors(RealMatrix a)
            => _processor.Op(a.EnumerateColumns().Select(c => _processor.Vector(c.ToArray()))).BladeToVectors();

        if (!_isEuclidean) return catalog;

        // ---- Rotors ----------------------------------------------------------------------------------------------------

        Add("Rotors", "Scaling rotor maps the source to the target", [],
            (_, x) => Value(_processor.Vector(x.U.ToArray()).CreatePureScalingRotor(_processor.Vector(x.V.ToArray())).OmMap(_processor.Vector(x.U.ToArray()))),
            p => Float128Algebra.Value(g.Vector(p.V)));

        return catalog;
    }
}

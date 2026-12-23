// ReSharper disable InconsistentNaming

using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;
using NuGA.NET.GeometricAlgebra.LinearMaps.Versors;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Numerical;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Validations;
using Float128 = NuGA.NET.Scalars.Float128;
using Float128Matrix = NuGA.NET.Scalars.Float128Matrix;

namespace NuGA.NET.GeometricAlgebra.Validations;

using RealMatrix = Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// <para>
/// Compares the accuracy of the GeometricAlgebra classes (multivectors, subspaces, versors, rotors and outermorphisms)
/// with the QuadraticSpaces classes (subspaces, bivectors and similitudes) on the same computations.
/// </para>
/// <para>
/// Every trial draws one problem of doubles. Each operation gives both implementations exactly the same doubles, and a
/// 128-bit <see cref="Float128Algebra"/> supplies the truth. Errors are reported in units of κ·eps, where κ is the
/// condition number of the problem, so an error of order 1 is the best that any double-precision algorithm can promise.
/// The report also says which implementation is significantly more accurate on each operation.
/// </para>
/// <para>
/// The metric is diagonal with q entries −1, then r entries 0, then p entries +1, which is the basis order of
/// <see cref="XGaFloat64Processor"/>.
/// </para>
/// </summary>
public sealed class GeometricAlgebraAccuracyEvaluator
    : AccuracyEvaluatorBase<GeometricAlgebraAccuracyEvaluator.Input, GeometricAlgebraAccuracyEvaluator.Problem>
{
    /// <summary>The doubles of one trial. A, A2 and B hold the factors of blades in their columns.</summary>
    public sealed record Input(
        RealMatrix A, RealMatrix A2, RealMatrix B, double Weight,
        RealVector U, RealVector V, RealVector X,
        RealMatrix C1, RealMatrix C2, RealMatrix Normals, RealMatrix Map, RealMatrix Frame);

    /// <summary>The same data in 128-bit arithmetic.</summary>
    public sealed record Problem(
        Float128Matrix A, Float128Matrix A2, Float128Matrix B, Float128 Weight,
        Float128Matrix U, Float128Matrix V, Float128Matrix X,
        Float128Matrix C1, Float128Matrix C2, Float128Matrix Normals, Float128Matrix Map, Float128Matrix Frame);

    // -----------------------------------------------------------------------------------------------------------------
    // Entry points
    // -----------------------------------------------------------------------------------------------------------------

    /// <summary>Runs all metrics of the given dimensions.</summary>
    /// <param name="dimensionsList">The dimensions, each at least 3. The oracle is dense, so 6 is a practical limit.</param>
    /// <param name="trials">The number of trials for each metric.</param>
    /// <param name="seed">The seed of the random problems.</param>
    /// <param name="csvPath">A file that receives the statistics, or null.</param>
    public static void RunFullBenchmarks(int[] dimensionsList, int trials = 200, int seed = 42, string? csvPath = null)
    {
        foreach (var n in dimensionsList)
            foreach (var (q, r) in Signatures(n))
                new GeometricAlgebraAccuracyEvaluator(n, q, r, trials, seed) { CsvPath = csvPath }.Run();
    }

    /// <summary>The metrics tested in one dimension, as counts of basis vectors with square −1 and 0.</summary>
    public static IEnumerable<(int Negative, int Zero)> Signatures(int n)
    {
        yield return (0, 0);
        yield return (1, 0);
        yield return (n / 2, 0);
        yield return (n, 0);
        yield return (0, 1);
    }

    private readonly Float128Algebra _algebra;
    private readonly double[] _signature;
    private readonly bool _isEuclidean;

    /// <summary>Creates the evaluator of one metric.</summary>
    /// <param name="dimensions">The number of basis vectors, n.</param>
    /// <param name="negativeCount">The number of basis vectors with square −1.</param>
    /// <param name="zeroCount">The number of null basis vectors.</param>
    /// <param name="trials">The number of trials.</param>
    /// <param name="seed">The seed of the random problems.</param>
    public GeometricAlgebraAccuracyEvaluator(int dimensions, int negativeCount, int zeroCount, int trials = 200, int seed = 42)
        : base("GeometricAlgebra vs QuadraticSpaces", $"Cl({dimensions - negativeCount - zeroCount},{negativeCount},{zeroCount})", dimensions, trials, seed)
    {
        _signature = Enumerable
            .Range(0, dimensions)
            .Select(i => i < negativeCount ? -1d : i < negativeCount + zeroCount ? 0d : 1d)
            .ToArray();
        _algebra = new Float128Algebra(_signature);
        _isEuclidean = negativeCount == 0 && zeroCount == 0;

        var frame = new OracleFrame("diagonal", _algebra.Metric, Float128Matrix.Identity(dimensions));
        HomeFrames = [frame];

        var contestants = new List<Contestant>
        {
            new("GeometricAlgebra", "GA", frame, XGaFloat64Processor.Create(negativeCount, zeroCount)),
            new("QuadraticSpaces (canonical)", "QS", frame, CanonicalQuadraticSpace.Canonical(_signature))
        };
        if (_isEuclidean)
            contestants.Add(new Contestant("QuadraticSpaces (Euclidean)", "QE", frame, EuclideanQuadraticSpace.Euclidean(dimensions)));

        Contestants = contestants;
        Catalog = BuildCatalog();
    }

    /// <inheritdoc />
    protected override IReadOnlyList<Contestant> Contestants { get; }

    /// <inheritdoc />
    protected override IReadOnlyList<OracleFrame> HomeFrames { get; }

    /// <inheritdoc />
    protected override IReadOnlyList<string> Strata { get; } =
        ["generic", "nearly dependent factors", "scales 1e±4", "nearly equal vectors", "nearly opposite vectors", "nearly contained blades"];

    /// <inheritdoc />
    protected override IReadOnlyList<Operation<Input, Problem>> Catalog { get; }

    /// <inheritdoc />
    protected override IEnumerable<Type> CoveredApiTypes =>
        [typeof(XGaFloat64KVector), typeof(XGaFloat64Vector), typeof(XGaFloat64Bivector), typeof(XGaFloat64PureVersorsSequence)];

    // -----------------------------------------------------------------------------------------------------------------
    // Problems
    // -----------------------------------------------------------------------------------------------------------------

    /// <inheritdoc />
    protected override Input Generate(Random random, OracleFrame home, int stratum)
    {
        var n = Dimensions;
        double Value() => 2d * random.NextDouble() - 1d;
        RealMatrix Matrix(int columns) => DenseMatrix.Create(n, columns, (_, _) => Value());
        RealMatrix Skew(double scale)
        {
            var m = Matrix(n) * scale;
            return m - m.Transpose();
        }

        var a = random.Next(1, n);
        var b = random.Next(a, n);

        var blade = Matrix(a);
        var blade2 = Matrix(a);
        var container = Matrix(b);
        var u = Matrix(1).Column(0);
        var v = Matrix(1).Column(0);
        var small = Math.Pow(10d, -2d - 5d * random.NextDouble());

        switch (stratum)
        {
            case 1 when a > 1:
                blade.SetColumn(1, blade.Column(0) + small * blade.Column(1));
                break;
            case 2:
                for (var j = 0; j < a; j++)
                    blade.SetColumn(j, blade.Column(j) * Math.Pow(10d, 8d * random.NextDouble() - 4d));
                break;
            case 3:
                v = u + small * v;
                break;
            case 4:
                v = small * v - u;
                break;
            case 5:
                blade = container * DenseMatrix.Create(b, a, (_, _) => Value()) + small * blade;
                break;
        }

        return new Input(
            blade, blade2, container, 1d + random.NextDouble(),
            u, v, Matrix(1).Column(0),
            Skew(0.5), Skew(0.5), Matrix(random.Next(1, n + 1)), Matrix(n), Matrix(n)
        );
    }

    /// <inheritdoc />
    protected override Problem ToProblem(Input x, OracleFrame frame)
        => new(
            Float128Matrix.FromReal(x.A), Float128Matrix.FromReal(x.A2), Float128Matrix.FromReal(x.B), x.Weight,
            Float128Matrix.FromVector(x.U), Float128Matrix.FromVector(x.V), Float128Matrix.FromVector(x.X),
            Float128Matrix.FromReal(x.C1), Float128Matrix.FromReal(x.C2),
            Float128Matrix.FromReal(x.Normals), Float128Matrix.FromReal(x.Map), Float128Matrix.FromReal(x.Frame)
        );

    /// <inheritdoc />
    protected override Problem Transport(Problem problem, OracleFrame from, OracleFrame to) => problem;

    /// <inheritdoc />
    protected override Input Round(Problem p)
        => new(
            p.A.ToReal(), p.A2.ToReal(), p.B.ToReal(), p.Weight.ToDouble(),
            p.U.ToRealVector(), p.V.ToRealVector(), p.X.ToRealVector(),
            p.C1.ToReal(), p.C2.ToReal(), p.Normals.ToReal(), p.Map.ToReal(), p.Frame.ToReal()
        );

    /// <inheritdoc />
    protected override Problem Perturb(Problem p, Random random, double delta)
    {
        Float128 Factor() => Float128.One + delta * (2d * random.NextDouble() - 1d);
        Float128Matrix M(Float128Matrix x) => x.Map(value => value * Factor());

        // Skew-symmetric matrices stay skew-symmetric.
        Float128Matrix S(Float128Matrix x)
        {
            var result = x.Clone();
            for (var i = 0; i < x.Rows; i++)
                for (var j = i + 1; j < x.Columns; j++)
                {
                    result[i, j] = x[i, j] * Factor();
                    result[j, i] = -result[i, j];
                }

            return result;
        }

        return new Problem(
            M(p.A), M(p.A2), M(p.B), p.Weight * Factor(),
            M(p.U), M(p.V), M(p.X),
            S(p.C1), S(p.C2), M(p.Normals), M(p.Map), M(p.Frame)
        );
    }

    // -----------------------------------------------------------------------------------------------------------------
    // Conversion to the values of the harness
    // -----------------------------------------------------------------------------------------------------------------

    private static XGaFloat64Vector Vector(XGaFloat64Processor ga, RealVector x) => ga.Vector(x.ToArray());

    private static XGaFloat64KVector Blade(XGaFloat64Processor ga, RealMatrix columns, double weight = 1d)
        => ga.Op(columns.EnumerateColumns().Select(c => Vector(ga, c))).Times(weight);

    private static XGaFloat64Bivector Bivector(XGaFloat64Processor ga, RealMatrix c)
    {
        var composer = ga.CreateBivectorComposer();
        for (var i = 0; i < c.RowCount; i++)
            for (var j = i + 1; j < c.ColumnCount; j++)
                composer.SetBivectorTerm(i, j, c[i, j]);

        return composer.GetBivector();
    }

    private OracleValue Value(XGaFloat64Multivector mv) => Float128Algebra.Value(_algebra.FromMultivector(mv));

    private OracleValue Subspace(dynamic subspace)
        => Float128Algebra.Value(_algebra.Blade(Float128Matrix.FromReal((RealMatrix)subspace.GetBasisMatrix()), (double)subspace.Weight));

    private OracleValue SkewValue(RealMatrix c) => Float128Algebra.Value(_algebra.Bivector(Float128Matrix.FromReal(c)));

    private static OracleValue Value(RealVector x) => new MatrixValue(Float128Matrix.FromVector(x));

    private static OracleValue Value(RealMatrix x) => new MatrixValue(Float128Matrix.FromReal(x));

    private static OracleValue Value(double x) => new ScalarValue(x);

    private OracleValue VectorValue(XGaFloat64Multivector mv) => new MatrixValue(_algebra.VectorPart(_algebra.FromMultivector(mv)));

    // -----------------------------------------------------------------------------------------------------------------
    // Operations
    // -----------------------------------------------------------------------------------------------------------------

    private List<Operation<Input, Problem>> BuildCatalog()
    {
        var catalog = new List<Operation<Input, Problem>>();
        var g = _algebra;
        var n = Dimensions;

        void Add(string group, string name, string[] covers, Func<XGaFloat64Processor, Input, OracleValue> ga,
            Func<dynamic, Input, OracleValue> qs, Func<Problem, OracleValue?> oracle)
            => catalog.Add(new Operation<Input, Problem>
            {
                Group = group, Name = name, Covers = covers, Oracle = oracle,
                Invoke = (contestant, x) => contestant.Space is XGaFloat64Processor processor
                    ? ga(processor, x)
                    : qs(contestant.Space, x)
            });

        Float128[] A(Problem p) => g.Blade(p.A, p.Weight);
        Float128[] A2(Problem p) => g.Blade(p.A2, Float128.One);
        Float128[] B(Problem p) => g.Blade(p.B, Float128.One);
        Float128[] Vec(Float128Matrix x) => g.Vector(x);
        MatrixValue Truth(Float128[] x) => Float128Algebra.Value(x);
        MatrixValue VecTruth(Float128[] x) => new(g.VectorPart(x));

        // Projections and inverses need a blade that is clearly not null.
        bool IsNull(Float128[] blade)
        {
            var square = Math.Abs(g.Sp(blade, Float128Algebra.Reverse(blade)).ToDouble());
            return square <= 1e-9 * blade.Sum(x => x.ToDouble() * x.ToDouble());
        }

        // ---- Vectors ---------------------------------------------------------------------------------------------------

        Add("Vectors", "Inner product", ["Sp"],
            (s, x) => Value(Vector(s, x.U).Sp(Vector(s, x.V))),
            (s, x) => Value((double)s.InnerProduct(x.U, x.V)),
            p => new ScalarValue(g.Sp(Vec(p.U), Vec(p.V))));

        Add("Vectors", "Square of a vector", ["SpSquared"],
            (s, x) => Value(Vector(s, x.U).SpSquared()),
            (s, x) => Value((double)s.NormSquared(x.U)),
            p => new ScalarValue(g.Sp(Vec(p.U), Vec(p.U))));

        // ---- Blades ----------------------------------------------------------------------------------------------------

        Add("Blades", "Blade from its factors", ["Op"],
            (s, x) => Value(Blade(s, x.A, x.Weight)),
            (s, x) => Subspace(s.Subspace(x.A, x.Weight)),
            p => Truth(A(p)));

        Add("Blades", "Outer product", ["Op"],
            (s, x) => Value(Blade(s, x.A, x.Weight).Op(Blade(s, x.A2))),
            (s, x) => Subspace(s.Subspace(x.A, x.Weight).GaOp(s.Subspace(x.A2))),
            p => 2 * p.A.Columns > n ? null : Truth(g.Op(A(p), A2(p))));

        Add("Blades", "Scalar product", ["Sp"],
            (s, x) => Value(Blade(s, x.A, x.Weight).Sp(Blade(s, x.A2))),
            (s, x) => Value((double)s.Subspace(x.A, x.Weight).InnerProduct(s.Subspace(x.A2))),
            p => new ScalarValue(g.Sp(A(p), A2(p))));

        Add("Blades", "Squared magnitude", ["Sp", "Reverse"],
            (s, x) => Value(Blade(s, x.A, x.Weight).Sp(Blade(s, x.A, x.Weight).Reverse())),
            (s, x) => Value((double)s.Subspace(x.A, x.Weight).MagnitudeSquared()),
            p => new ScalarValue(g.Sp(A(p), Float128Algebra.Reverse(A(p)))));

        Add("Blades", "Left contraction", ["Lcp"],
            (s, x) => Value(Blade(s, x.A, x.Weight).Lcp(Blade(s, x.B))),
            (s, x) => Subspace(s.Subspace(x.A, x.Weight).GaLcp(s.Subspace(x.B))),
            p => Truth(g.Lcp(A(p), B(p))));

        Add("Blades", "Right contraction", ["Rcp"],
            (s, x) => Value(Blade(s, x.B).Rcp(Blade(s, x.A, x.Weight))),
            (s, x) => Subspace(s.Subspace(x.B).GaRcp(s.Subspace(x.A, x.Weight))),
            p => Truth(g.Rcp(B(p), A(p))));

        Add("Blades", "Inverse", ["VersorInverse"],
            (s, x) => Value(Blade(s, x.A, x.Weight).VersorInverse()),
            (s, x) => Subspace(s.Subspace(x.A, x.Weight).GaInverse()),
            p => IsNull(A(p)) ? null : Truth(g.VersorInverse(A(p))));

        if (g.IsNonDegenerate)
        {
            Add("Blades", "Dual", ["Dual"],
                (s, x) => Value(Blade(s, x.A, x.Weight).Dual(n)),
                (s, x) => Subspace(s.Subspace(x.A, x.Weight).GaDual()),
                p => Truth(g.Lcp(A(p), g.VersorInverse(g.Pseudoscalar()))));

            Add("Blades", "Undual", ["UnDual"],
                (s, x) => Value(Blade(s, x.A, x.Weight).UnDual(n)),
                (s, x) => Subspace(s.Subspace(x.A, x.Weight).GaUndual()),
                p => Truth(g.Lcp(A(p), g.Pseudoscalar())));
        }

        // ---- Projections and reflections ---------------------------------------------------------------------------------

        Float128[] Project(Float128[] x, Float128[] blade) => g.Lcp(g.Lcp(x, blade), g.VersorInverse(blade));

        Add("Projections", "Project a vector on a blade", ["ProjectOn"],
            (s, x) => VectorValue(Vector(s, x.X).ProjectOn(Blade(s, x.B), true)),
            (s, x) => Value((RealVector)s.Subspace(x.B).ProjectVector(x.X)),
            p => IsNull(B(p)) ? null : VecTruth(Project(Vec(p.X), B(p))));

        Add("Projections", "Reflect a vector in a blade", ["ReflectDirectOnDirect"],
            (s, x) => VectorValue(Vector(s, x.X).ReflectDirectOnDirect(Blade(s, x.B))),
            (s, x) => Value((RealVector)s.Subspace(x.B).ReflectVector(x.X)),
            p => IsNull(B(p)) ? null : VecTruth(Float128Algebra.Combine(2d, Project(Vec(p.X), B(p)), -1d, Vec(p.X))));

        Add("Projections", "Project a blade on a blade", ["ProjectOn"],
            (s, x) => Value(Blade(s, x.A, x.Weight).ProjectOn(Blade(s, x.B), true)),
            (s, x) => Subspace(s.Subspace(x.B).ProjectSubspace(s.Subspace(x.A, x.Weight))),
            p => IsNull(B(p)) ? null : Truth(Project(A(p), B(p))));

        Add("Projections", "Reflect a blade in a blade", ["ReflectDirectOnDirect"],
            (s, x) => Value(Blade(s, x.A, x.Weight).ReflectDirectOnDirect(Blade(s, x.B))),
            (s, x) => Subspace(s.Subspace(x.B).ReflectSubspace(s.Subspace(x.A, x.Weight))),
            p =>
            {
                if (IsNull(B(p))) return null;
                var image = new Float128Matrix(n, p.A.Columns);
                for (var j = 0; j < p.A.Columns; j++)
                {
                    var column = Float128Algebra.Combine(2d, Project(g.Vector(p.A, j), B(p)), -1d, g.Vector(p.A, j));
                    for (var i = 0; i < n; i++) image[i, j] = column[1 << i];
                }

                return Truth(g.Blade(image, p.Weight));
            });

        // ---- Versors ---------------------------------------------------------------------------------------------------

        XGaFloat64PureVersorsSequence Sequence(XGaFloat64Processor s, RealMatrix normals)
            => XGaFloat64PureVersorsSequence.Create(normals.EnumerateColumns().Reverse().Select(c => Vector(s, c)));

        // The versor h₁h₂⋯, and null if a factor is close to the null cone, where no reflection exists.
        Float128[]? Versor(Problem p)
        {
            var result = g.Scalar(Float128.One);
            for (var j = 0; j < p.Normals.Columns; j++)
            {
                var h = g.Vector(p.Normals, j);
                if (IsNull(h) || Math.Abs(g.Sp(h, h).ToDouble()) < 1e-2) return null;
                result = g.Gp(result, h);
            }

            return result;
        }

        // The product of |h|²/|h·h| over the factors h, times the norm of the mapped vector
        double SandwichScale(Problem p)
        {
            var scale = p.X.Norm;
            for (var j = 0; j < p.Normals.Columns; j++)
            {
                var h = g.Vector(p.Normals, j);
                scale *= p.Normals.Column(j).FrobeniusNormSquared().ToDouble() / Math.Abs(g.Sp(h, h).ToDouble());
            }

            return scale;
        }

        bool IsOdd(Problem p) => (p.Normals.Columns & 1) == 1;

        Add("Versors", "Map a vector by reflections", ["OmMap"],
            (s, x) => VectorValue(Sequence(s, x.Normals).OmMap(Vector(s, x.X))),
            (s, x) => Value((RealVector)s.Similitude(x.Normals).MapVector(x.X)),
            p => Versor(p) is { } versor ? VecTruth(g.Conjugate(versor, IsOdd(p), Vec(p.X))) : null);

        // The multiplied versor V = h₁h₂⋯ acts as V x V⁻¹. In an indefinite metric, its coefficients cancel in this
        // sandwich when a factor is close to the null cone, so the error scale is |x| times the product of |h|²/|h·h|.
        Add("Versors", "Map a vector by one versor", ["GetFinalVersor"],
            (s, x) => VectorValue(Sequence(s, x.Normals).GetFinalVersor().OmMap(Vector(s, x.X))),
            (s, x) => Value((RealVector)s.Similitude(x.Normals).GetIsometryMatrix().Multiply(x.X)),
            p => Versor(p) is { } versor ? new MatrixValue(g.VectorPart(g.Conjugate(versor, IsOdd(p), Vec(p.X))), SandwichScale(p)) : null);

        Add("Versors", "Map a blade by reflections", ["OmMap"],
            (s, x) => Value(Sequence(s, x.Normals).OmMap((XGaFloat64Multivector)Blade(s, x.A, x.Weight))),
            (s, x) => Subspace(s.Similitude(x.Normals).MapSubspace(s.Subspace(x.A, x.Weight))),
            p => Versor(p) is { } versor ? Truth(g.Conjugate(versor, IsOdd(p), A(p))) : null);

        Add("Versors", "Inverse versor", ["GetVersorInverse"],
            (s, x) => VectorValue(Sequence(s, x.Normals).GetVersorInverse().OmMap(Vector(s, x.X))),
            (s, x) => Value((RealVector)s.Similitude(x.Normals).GetInverse().MapVector(x.X)),
            p => Versor(p) is { } versor ? VecTruth(g.Conjugate(g.VersorInverse(versor), IsOdd(p), Vec(p.X))) : null);

        // ---- Bivectors -------------------------------------------------------------------------------------------------

        Add("Bivectors", "Commutator", ["Cp"],
            (s, x) => Value(Bivector(s, x.C1).Cp(Bivector(s, x.C2))),
            (s, x) => SkewValue((RealMatrix)s.BivectorFromCoefficientsMatrix(x.C1).Commutator(s.BivectorFromCoefficientsMatrix(x.C2)).CoefficientsMatrix),
            p => Truth(g.Commutator(g.Bivector(p.C1), g.Bivector(p.C2))));

        Add("Bivectors", "Contract with a vector", ["Rcp"],
            (s, x) => VectorValue(Bivector(s, x.C1).Rcp(Vector(s, x.X))),
            (s, x) => Value((RealVector)s.BivectorFromCoefficientsMatrix(x.C1).RightContractionWithVector(x.X, null)),
            p => VecTruth(g.Rcp(g.Bivector(p.C1), Vec(p.X))));

        Add("Bivectors", "Norm squared", ["Sp", "Reverse"],
            (s, x) => Value(Bivector(s, x.C1).Sp(Bivector(s, x.C1).Reverse())),
            (s, x) => Value((double)s.BivectorFromCoefficientsMatrix(x.C1).NormSquared()),
            p => new ScalarValue(g.Sp(g.Bivector(p.C1), Float128Algebra.Reverse(g.Bivector(p.C1)))));

        // The rotor exp(B/2) acts as exp(L), where L x = B⌊x has the matrix C·M.
        Add("Bivectors", "Rotor of a general bivector", ["ExpByTaylor"],
            (s, x) =>
            {
                var rotor = ((XGaFloat64Multivector)Bivector(s, x.C1).Times(0.5)).ExpByTaylor(1e-17);
                return VectorValue(rotor.Gp(Vector(s, x.X)).Gp(rotor.Reverse()));
            },
            (s, x) => Value((RealVector)s.SimilitudeFromBivectorCoefficientsMatrix(x.C1).MapVector(x.X)),
            p => new MatrixValue(Float128Matrix.Exp(p.C1 * g.Metric) * p.X));

        Add("Bivectors", "Rotor of a simple bivector", ["BladeExp"],
            (s, x) =>
            {
                var rotor = Vector(s, x.U).Op(Vector(s, x.V)).Times(0.5).BladeExp();
                return VectorValue(rotor.Gp(Vector(s, x.X)).Gp(rotor.Reverse()));
            },
            (s, x) => Value((RealVector)s.BivectorFromOuterProduct(x.U, x.V).Exp().MapVector(x.X)),
            p => new MatrixValue(Float128Matrix.Exp((p.U * p.V.Transpose() - p.V * p.U.Transpose()) * g.Metric) * p.X));

        // ---- Linear maps -------------------------------------------------------------------------------------------------

        Add("Linear maps", "Outermorphism of a blade", ["OmMap"],
            (s, x) => Value(x.Map.ColumnsToOutermorphism(s).OmMap((XGaFloat64Multivector)Blade(s, x.A, x.Weight))),
            (s, x) => Subspace(s.Subspace(x.A, x.Weight).MapUsing(x.Map)),
            p => Truth(g.Blade(p.Map * p.A, p.Weight)));

        Add("Linear maps", "Orthonormal basis: metric residual", ["ApplyGramSchmidt"],
            (s, x) => Value(DenseMatrix.OfColumns(x.B.EnumerateColumns().Select(c => Vector(s, c)).ApplyGramSchmidt(true).Select(v => (IEnumerable<double>)v.VectorToArray1D(n)))),
            (s, x) => Value((RealMatrix)s.Subspace(x.B).GetBasisMatrix()),
            p =>
            {
                if (!_isEuclidean) return null;
                return new ResidualValue(actual =>
                {
                    var q = ((MatrixValue)actual).Matrix;
                    var gram = q.Transpose() * q - Float128Matrix.Identity(q.Columns);
                    return new Score(Math.Max(gram.Norm, Float128Matrix.SpanDistance(q, p.B)));
                }, "orthonormality and span", p.B.Norm * Pseudoinverse(p.B).Norm);
            });

        if (!_isEuclidean) return catalog;

        // ---- Euclidean rotations ---------------------------------------------------------------------------------------

        Add("Euclidean rotations", "Rotate one vector to another", ["CreatePureRotor"],
            (s, x) => VectorValue(Unit(s, x.U).CreatePureRotor(Unit(s, x.V)).OmMap(Vector(s, x.X))),
            (s, x) =>
            {
                // Reflections in u, then in the bisector of the two directions.
                var u = x.U.Normalize(2);
                return Value((RealVector)s.Similitude((RealMatrix)DenseMatrix.OfColumnVectors(u + x.V.Normalize(2), u)).MapVector(x.X));
            },
            p =>
            {
                var u = (Float128.One / p.U.FrobeniusNorm()) * p.U;
                var v = (Float128.One / p.V.FrobeniusNorm()) * p.V;
                var rotor = Float128Algebra.Combine(1d, g.Gp(Vec(v), Vec(u)), 1d, g.Scalar(Float128.One));
                return VecTruth(g.Conjugate(rotor, false, Vec(p.X)));
            });

        Add("Euclidean rotations", "Versor of an orthogonal matrix", ["OrthogonalMatrixToVersor"],
            (s, x) => Value(Orthogonal(x.Frame).OrthogonalMatrixToVersor().VersorToMatrix(n)),
            (s, x) => Value((RealMatrix)s.SimilitudeFromIsometryMatrix(Orthogonal(x.Frame), 1d).GetIsometryMatrix()),
            p => new MatrixValue(Float128Matrix.FromReal(Orthogonal(p.Frame.ToReal()))));

        return catalog;
    }

    private static XGaFloat64Vector Unit(XGaFloat64Processor s, RealVector x) => Vector(s, x.Normalize(2));

    private static RealMatrix Orthogonal(RealMatrix x) => x.QR().Q;

    private static Float128Matrix Pseudoinverse(Float128Matrix x) => (x.Transpose() * x).Inverse() * x.Transpose();
}

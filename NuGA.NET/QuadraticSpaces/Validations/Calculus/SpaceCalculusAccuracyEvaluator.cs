// ReSharper disable InconsistentNaming

using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Validations;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Spaces;
using Float128 = NuGA.NET.Scalars.Float128;
using Float128Matrix = NuGA.NET.Scalars.Float128Matrix;
using Float64ScalarJet = NuGA.NET.Scalars.Float64ScalarJet;

namespace NuGA.NET.QuadraticSpaces.Validations.Calculus;

using Jets = Float128JetAlgebra;
using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// Measures the accuracy of the derivatives of functions of vectors, bivectors, blades and similitudes for all families of
/// spaces. Blades are compared as multivectors with the 128-bit <see cref="Float128JetAlgebra"/>, and linear maps with
/// 128-bit matrix functions.
/// </summary>
/// <remarks>
/// Each operation starts from vectors, numbers and coefficient matrices, so the measured errors include the construction of
/// the blades and similitudes and of their rates.
/// </remarks>
public sealed class SpaceCalculusAccuracyEvaluator
    : AccuracyEvaluatorBase<SpaceCalculusAccuracyEvaluator.Input, SpaceCalculusAccuracyEvaluator.Problem>
{
    /// <summary>The metrics of the validation.</summary>
    public enum MetricKind
    {
        /// <summary>The identity matrix.</summary>
        Euclidean,

        /// <summary>One negative square.</summary>
        Minkowski,

        /// <summary>One null basis vector, as in projective geometric algebra.</summary>
        Galilean,

        /// <summary>The null basis of a Witt space.</summary>
        Witt,

        /// <summary>A dense matrix with one negative eigenvalue.</summary>
        Sylvester,

        /// <summary>A dense positive definite matrix.</summary>
        Definite
    }

    /// <summary>The doubles of one trial. Each object comes with its rate, whose name starts with D.</summary>
    /// <param name="A">Two vectors as columns.</param>
    /// <param name="B">n − 1 vectors as columns.</param>
    /// <param name="U">A vector.</param>
    /// <param name="V">A vector.</param>
    /// <param name="C">The entries above the diagonal of a bivector.</param>
    /// <param name="E">The entries above the diagonal of a bivector.</param>
    public sealed record Input(
        RealMatrix A, RealMatrix DA, RealMatrix B, RealMatrix DB, RealVector U, RealVector DU, RealVector V, RealVector DV,
        RealVector C, RealVector DC, RealVector E, RealVector DE);

    /// <summary>The same data in 128-bit arithmetic.</summary>
    public sealed record Problem(
        Float128Matrix A, Float128Matrix DA, Float128Matrix B, Float128Matrix DB, Float128Matrix U, Float128Matrix DU,
        Float128Matrix V, Float128Matrix DV, Float128Matrix C, Float128Matrix DC, Float128Matrix E, Float128Matrix DE);

    /// <summary>Runs all metrics of the given dimensions.</summary>
    /// <param name="dimensionsList">The dimensions, each at least 3. The reference is dense, so 6 is a practical limit.</param>
    /// <param name="trials">The number of trials for each metric.</param>
    /// <param name="seed">The seed of the random problems.</param>
    /// <param name="csvPath">A file that receives the statistics, or null.</param>
    public static void RunFullBenchmarks(int[] dimensionsList, int trials = 100, int seed = 42, string? csvPath = null)
    {
        foreach (var n in dimensionsList)
            foreach (var kind in Enum.GetValues<MetricKind>())
                new SpaceCalculusAccuracyEvaluator(kind, n, trials, seed) { CsvPath = csvPath }.Run();
    }

    private readonly RealMatrix _m;
    private readonly Oracle _oracle;

    /// <summary>Creates the evaluator of one metric.</summary>
    /// <param name="kind">The metric.</param>
    /// <param name="dimensions">The dimension, at least 3.</param>
    /// <param name="trials">The number of trials.</param>
    /// <param name="seed">The seed of the random problems.</param>
    public SpaceCalculusAccuracyEvaluator(MetricKind kind, int dimensions, int trials = 100, int seed = 42)
        : base("Space calculus", kind.ToString(), dimensions, trials, seed)
    {
        var n = dimensions;
        (_m, var runners) = kind switch
        {
            MetricKind.Euclidean => (GrassmannSpace.Grassmann(n).GetMetricMatrix(), new (string, IRunner)[]
            {
                ("Grassmann", Create(GrassmannSpace.Grassmann(n).GetCalculus())),
                ("Euclidean", Create(EuclideanQuadraticSpace.Euclidean(n).GetCalculus())),
                ("Canonical", Create(CanonicalQuadraticSpace.Euclidean(n).GetCalculus())),
                ("Sylvester", Create(SylvesterQuadraticSpace.Euclidean(n).GetCalculus()))
            }),
            MetricKind.Minkowski => (CanonicalQuadraticSpace.Minkowski(n).GetMetricMatrix(),
            [
                ("Canonical", Create(CanonicalQuadraticSpace.Minkowski(n).GetCalculus())),
                ("Sylvester", Create(SylvesterQuadraticSpace.Sylvester(CanonicalQuadraticSpace.Minkowski(n).GetMetricMatrix()).GetCalculus()))
            ]),
            MetricKind.Galilean => (CanonicalQuadraticSpace.Galilean(n).GetMetricMatrix(),
            [
                ("Canonical", Create(CanonicalQuadraticSpace.Galilean(n).GetCalculus())),
                ("Sylvester", Create(SylvesterQuadraticSpace.Sylvester(CanonicalQuadraticSpace.Galilean(n).GetMetricMatrix()).GetCalculus()))
            ]),
            MetricKind.Witt => (WittQuadraticSpace.Witt(n - 1, 1).GetMetricMatrix(),
            [
                ("Witt", Create(WittQuadraticSpace.Witt(n - 1, 1).GetCalculus())),
                ("Sylvester", Create(SylvesterQuadraticSpace.Sylvester(WittQuadraticSpace.Witt(n - 1, 1).GetMetricMatrix()).GetCalculus()))
            ]),
            _ => Dense(n, kind == MetricKind.Sylvester)
        };
        _oracle = new Oracle(_m);
        foreach (var (_, runner) in runners) runner.Oracle = _oracle;

        var frame = new OracleFrame(kind.ToString(), Float128Matrix.FromReal(_m), Float128Matrix.Identity(n));
        HomeFrames = [frame];
        PerturbationCount = 6;
        Contestants = runners.Select(r => new Contestant(r.Item1, r.Item1[..1], frame, r.Item2)).ToArray();
        Catalog = BuildCatalog();
    }

    private static (RealMatrix, (string, IRunner)[]) Dense(int n, bool isIndefinite)
    {
        var random = new Random(5);
        var q = DenseMatrix.Create(n, n, (_, _) => random.NextDouble() - 0.5).QR().Q;
        var m = q * DenseMatrix.CreateDiagonal(n, n, i => (i == 1 && isIndefinite ? -1 : 1) * (0.6 + 1.1 * i / (n - 1))) * q.Transpose();
        m = (m + m.Transpose()) / 2;
        var space = SylvesterQuadraticSpace.Sylvester(m);

        return (space.GetMetricMatrix(), [("Sylvester", Create(space.GetCalculus()))]);
    }

    /// <inheritdoc />
    protected override IReadOnlyList<Contestant> Contestants { get; }

    /// <inheritdoc />
    protected override IReadOnlyList<OracleFrame> HomeFrames { get; }

    /// <inheritdoc />
    protected override IReadOnlyList<string> Strata { get; } =
        ["generic", "nearly dependent vectors", "nearly null vectors", "scales 1e±3", "nearly equal angles", "small bivectors"];

    /// <inheritdoc />
    protected override IReadOnlyList<Operation<Input, Problem>> Catalog { get; }

    /// <inheritdoc />
    protected override IEnumerable<Type> CoveredApiTypes => [];

    /// <inheritdoc />
    protected override Input Generate(Random random, OracleFrame home, int stratum)
    {
        var n = Dimensions;
        double Value() => 2d * random.NextDouble() - 1d;
        double Scale() => stratum == 3 ? Math.Pow(10d, 6d * random.NextDouble() - 3d) : 1d;

        RealVector Vector()
        {
            var s = Scale();

            return DenseVector.Create(n, _ => s * Value());
        }

        RealMatrix Matrix(int k) => DenseMatrix.OfColumnVectors(Enumerable.Range(0, k).Select(_ => Vector()));
        RealVector Skew(double size) => DenseVector.Create(n * (n - 1) / 2, _ => size * Value());

        var (a, b, u, v) = (Matrix(2), Matrix(n - 1), Vector(), Vector());
        if (stratum == 1)
        {
            a.SetColumn(1, a.Column(0) + 1e-4 * a.Column(1));
            b.SetColumn(1, b.Column(0) - 1e-4 * b.Column(1));
        }
        else if (stratum == 2)
        {
            // Move u close to a null vector if the metric has one that is not in the radical.
            var evd = _m.Evd();
            var (low, high) = (evd.EigenVectors.Column(0), evd.EigenVectors.Column(n - 1));
            var ratio = evd.EigenValues[0].Real / evd.EigenValues[n - 1].Real;
            if (ratio < -1e-9) u = low + high * Math.Sqrt(-ratio) * (1 + 1e-4 * Value());
        }
        else if (stratum == 4)
        {
            b.SetColumn(0, a.Column(0) + 1e-3 * Vector());
            v = u + 1e-3 * Vector();
        }

        var size = stratum switch { 5 => 1e-6, 3 => 1.5, _ => 0.4 };

        return new Input(a, Matrix(2), b, Matrix(n - 1), u, Vector(), v, Vector(), Skew(size), Skew(1), Skew(size), Skew(1));
    }

    /// <inheritdoc />
    protected override Problem ToProblem(Input x, OracleFrame frame)
    {
        static Float128Matrix M(RealMatrix a) => Float128Matrix.FromReal(a);
        static Float128Matrix V(RealVector a) => Float128Matrix.FromVector(a);

        return new Problem(M(x.A), M(x.DA), M(x.B), M(x.DB), V(x.U), V(x.DU), V(x.V), V(x.DV), V(x.C), V(x.DC), V(x.E), V(x.DE));
    }

    /// <inheritdoc />
    protected override Problem Transport(Problem problem, OracleFrame from, OracleFrame to) => problem;

    /// <inheritdoc />
    protected override Input Round(Problem p)
        => new(p.A.ToReal(), p.DA.ToReal(), p.B.ToReal(), p.DB.ToReal(), p.U.ToRealVector(), p.DU.ToRealVector(),
            p.V.ToRealVector(), p.DV.ToRealVector(), p.C.ToRealVector(), p.DC.ToRealVector(), p.E.ToRealVector(), p.DE.ToRealVector());

    /// <inheritdoc />
    protected override Problem Perturb(Problem p, Random random, double delta)
    {
        // The change is relative to the size of a column, because the operations start with an orthonormalisation.
        Float128Matrix M(Float128Matrix x)
        {
            var y = x.Clone();
            for (var j = 0; j < x.Columns; j++)
            {
                var size = delta * x.Column(j).MaxAbs();
                for (var i = 0; i < x.Rows; i++) y[i, j] += (Float128)(size * (2d * random.NextDouble() - 1d));
            }

            return y;
        }

        return new Problem(M(p.A), M(p.DA), M(p.B), M(p.DB), M(p.U), M(p.DU), M(p.V), M(p.DV), M(p.C), M(p.DC), M(p.E), M(p.DE));
    }

    // -------------------------------------------------------------------------------------------------------- oracle

    /// <summary>A matrix and its derivative in 128-bit arithmetic.</summary>
    private sealed record Dual(Float128Matrix V, Float128Matrix D)
    {
        public Dual T => new(V.Transpose(), D.Transpose());

        public static Dual Constant(Float128Matrix v) => new(v, new Float128Matrix(v.Rows, v.Columns));

        public static Dual operator +(Dual a, Dual b) => new(a.V + b.V, a.D + b.D);

        public static Dual operator -(Dual a, Dual b) => new(a.V - b.V, a.D - b.D);

        public static Dual operator *(Dual a, Dual b) => new(a.V * b.V, a.D * b.V + a.V * b.D);

        public static Dual operator *(double s, Dual a) => new((Float128)s * a.V, (Float128)s * a.D);

        public Dual Inverse()
        {
            var y = V.Inverse();

            return new Dual(y, -(y * D * y));
        }

        /// <summary>f(A) and its derivative from the matrix function of the block matrix [[A, A′], [0, A]].</summary>
        public Dual Function(Func<Float128Matrix, Float128Matrix> f)
        {
            var n = V.Rows;
            var block = new Float128Matrix(2 * n, 2 * n);
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                {
                    block[i, j] = block[i + n, j + n] = V[i, j];
                    block[i, j + n] = D[i, j];
                }

            var y = f(block);
            var (v, d) = (new Float128Matrix(n, n), new Float128Matrix(n, n));
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++) (v[i, j], d[i, j]) = (y[i, j], y[i, j + n]);

            return new Dual(v, d);
        }

        /// <summary>A′·A⁻¹.</summary>
        public Float128Matrix Velocity() => D * V.Inverse();
    }

    /// <summary>The reference for one metric.</summary>
    private sealed class Oracle
    {
        /// <summary>Finds T with M = Tᵀ·diag(±1, 0)·T by Jacobi rotations in 128-bit arithmetic.</summary>
        public Oracle(RealMatrix metric)
        {
            var n = metric.RowCount;
            M = Float128Matrix.FromReal(metric);
            var (a, q) = (M.Clone(), Float128Matrix.Identity(n));
            for (var sweep = 0; sweep < 30; sweep++)
                for (var i = 0; i < n; i++)
                    for (var j = i + 1; j < n; j++)
                    {
                        if (Math.Abs(a[i, j].ToDouble()) < 1e-34) continue;
                        var theta = (a[j, j] - a[i, i]) / (a[i, j] * 2d);
                        var t = Float128.One / (Float128.Abs(theta) + Float128.Sqrt(theta * theta + 1d));
                        if (theta < Float128.Zero) t = -t;
                        var c = Float128.One / Float128.Sqrt(t * t + 1d);
                        var r = Float128Matrix.Identity(n);
                        (r[i, i], r[j, j], r[i, j], r[j, i]) = (c, c, t * c, -(t * c));
                        a = r.Transpose() * a * r;
                        q *= r;
                    }

            T = q.Transpose();
            var signature = new double[n];
            for (var i = 0; i < n; i++)
            {
                var size = Float128.Abs(a[i, i]);
                signature[i] = size.ToDouble() < 1e-25 ? 0 : Math.Sign(a[i, i].ToDouble());
                for (var j = 0; j < n && signature[i] != 0; j++) T[i, j] *= Float128.Sqrt(size);
            }

            G = new Float128Algebra(signature);
            J = new Jets(G);
        }

        public Float128Matrix M { get; }

        /// <summary>The map to orthonormal coordinates.</summary>
        public Float128Matrix T { get; }

        public Float128Algebra G { get; }

        public Jets J { get; }

        public Float128[][] Vector(Float128Matrix x, Float128Matrix d, int column = 0)
            => [G.Vector(T * x.Column(column)), G.Vector(T * d.Column(column))];

        public Float128[][] Blade(Float128Matrix a, Float128Matrix da)
            => Enumerable.Range(0, a.Columns).Select(j => Vector(a, da, j)).Aggregate(J.Op);

        public Float128[][] Blade(Dual a) => Blade(a.V, a.D);

        public Float128Matrix Skew(Float128Matrix c)
        {
            var n = G.Dimensions;
            var w = new Float128Matrix(n, n);
            var index = 0;
            for (var i = 0; i < n; i++)
                for (var j = i + 1; j < n; j++)
                {
                    w[i, j] = c[index++, 0];
                    w[j, i] = -w[i, j];
                }

            return w;
        }

        /// <summary>The generator C·M of the entries c above the diagonal.</summary>
        public Dual Generator(Float128Matrix c, Float128Matrix d) => new(Skew(c) * M, Skew(d) * M);

        /// <summary>1 − factor·x·xᵀM/(xᵀMx).</summary>
        public Dual SubtractNormal(Dual x, double factor)
        {
            var mx = Dual.Constant(M) * x;

            return Dual.Constant(Float128Matrix.Identity(G.Dimensions)) - factor * (x * (x.T * mx).Inverse() * mx.T);
        }

        /// <summary>The metric projection onto the span of the columns.</summary>
        public Dual Projection(Dual a)
        {
            var ma = Dual.Constant(M) * a;

            return a * (a.T * ma).Inverse() * ma.T;
        }

        /// <summary>The Euclidean projection onto the span of the columns.</summary>
        public static Dual EuclideanProjection(Dual a) => a * (a.T * a).Inverse() * a.T;
    }

    // --------------------------------------------------------------------------------------------------- contestants

    /// <summary>The operations of one family of spaces, by name.</summary>
    private interface IRunner
    {
        Oracle Oracle { set; }

        OracleValue Run(string name, Input x);
    }

    private static IRunner Create<TSubspace, TBivector, TSimilitude>(QuadraticSpaceCalculus<TSubspace, TBivector, TSimilitude> calculus)
        where TSubspace : class where TBivector : class where TSimilitude : class
        => new Runner<TSubspace, TBivector, TSimilitude>(calculus);

    private sealed class Runner<TSubspace, TBivector, TSimilitude>(QuadraticSpaceCalculus<TSubspace, TBivector, TSimilitude> calculus) : IRunner
        where TSubspace : class where TBivector : class where TSimilitude : class
    {
        public Oracle Oracle { private get; set; } = null!;

        private OracleValue Value(SubspaceTangent<TSubspace, TBivector, TSimilitude> t)
        {
            var r = t.Derivative();
            Float128Matrix q = Float128Matrix.FromReal(r.Basis), n = Float128Matrix.FromReal(r.N);
            Float128[] scale = [r.Weight, (Float128)r.Weight * r.RelativeWeightRate];
            var blade = q.Columns == 0 ? Oracle.J.FromScalar([1d, 0d]) : Oracle.Blade(q, n);

            return Float128Algebra.Value(Oracle.J.Scale(scale, blade)[1]);
        }

        /// <summary>The derivative N·Qᵀ + Q·Nᵀ of the Euclidean projection onto the span.</summary>
        private static OracleValue Span(SubspaceTangent<TSubspace, TBivector, TSimilitude> t)
        {
            var r = t.Derivative();
            var half = Float128Matrix.FromReal(r.N) * Float128Matrix.FromReal(r.Basis).Transpose();

            return new MatrixValue(half + half.Transpose());
        }

        private static OracleValue Value(VectorTangent<TSubspace, TBivector, TSimilitude> t) => new MatrixValue(Float128Matrix.FromVector(t.Derivative()));

        private static OracleValue Value(Float64ScalarJet s) => new ScalarValue(s.Derivative());

        /// <summary>The matrix C′·M of a bivector.</summary>
        private OracleValue Value(BivectorTangent<TSubspace, TBivector, TSimilitude> t)
            => new MatrixValue(Oracle.Skew(Float128Matrix.FromVector(t.GetCoordinates())) * Oracle.M);

        /// <summary>σ + W·M, the velocity S′·S⁻¹.</summary>
        private OracleValue Value(SimilitudeTangent<TSubspace, TBivector, TSimilitude> t)
        {
            var r = t.Derivative();

            return new MatrixValue((Float128)r.RelativeScaleRate * Float128Matrix.Identity(Oracle.M.Rows) + Float128Matrix.FromReal(r.W) * Oracle.M);
        }

        public OracleValue Run(string name, Input x)
        {
            VectorTangent<TSubspace, TBivector, TSimilitude> Vector(RealVector v, RealVector d) => calculus.Variable(v).WithRates(d);

            SubspaceTangent<TSubspace, TBivector, TSimilitude> Blade(RealMatrix a, RealMatrix d)
                => SubspaceTangent<TSubspace, TBivector, TSimilitude>.FromVectors(
                    Enumerable.Range(0, a.ColumnCount).Select(j => Vector(a.Column(j), d.Column(j))).ToArray());

            BivectorTangent<TSubspace, TBivector, TSimilitude> Bivector(RealVector c, RealVector d)
            {
                var value = Vector(x.U, x.DU).Constant(x.U).OuterProduct(x.U); // zero, a source of FromCoordinates

                return calculus.Variable(value.FromCoordinates(c)).WithRates(value.FromCoordinates(d));
            }

            var (u, v) = (Vector(x.U, x.DU), Vector(x.V, x.DV));
            SubspaceTangent<TSubspace, TBivector, TSimilitude> A() => Blade(x.A, x.DA);
            SubspaceTangent<TSubspace, TBivector, TSimilitude> B() => Blade(x.B, x.DB);
            BivectorTangent<TSubspace, TBivector, TSimilitude> C() => Bivector(x.C, x.DC);
            BivectorTangent<TSubspace, TBivector, TSimilitude> E() => Bivector(x.E, x.DE);
            SimilitudeTangent<TSubspace, TBivector, TSimilitude> S()
                => SimilitudeTangent<TSubspace, TBivector, TSimilitude>.FromNormals([u, v], u[0] + 2 * u.DotProduct(u));

            return name switch
            {
                "Metric product of vectors" => Value(u.InnerProduct(v)),
                "Norm of a vector" => Value(u.Norm()),
                "Blade from vectors" => Value(A()),
                "Outer product" => Value(A().GaOp(u)),
                "Left contraction" => Value(A().LeftContraction(B())),
                "Right contraction" => Value(B().RightContraction(A())),
                "Contraction with a vector" => Value(B().VectorLeftContraction(u)),
                "Scalar product of blades" => Value(A().InnerProduct(u.ToSubspace().GaOp(v))),
                "Magnitude" => Value(A().Magnitude()),
                "Inverse of a blade" => Value(A().GaInverse()),
                "Dual" => Value(A().GaDual()),
                "Undual" => Value(A().GaUndual()),
                "Projection of a vector" => Value(A().ProjectVector(u)),
                "Rejection of a vector" => Value(A().RejectVector(u)),
                "Reflection of a vector" => Value(B().ReflectVector(u)),
                "Projection of a blade" => Value(B().ProjectSubspace(A())),
                "Rejection of a blade" => Value(u.ToSubspace().RejectSubspace(A())),
                "Reflection of a blade" => Value(A().ReflectSubspace(B())),
                "Reflection in a hyperplane" => Value(A().ReflectInHyperPlane(u)),
                "Projection on a hyperplane" => Value(A().ProjectOnHyperPlane(u)),
                "Sum of hyperplanes" => Value(B().AddSubspace(u.ToSubspace().GaOp(Blade(
                    x.B.SubMatrix(0, x.B.RowCount, 1, x.B.ColumnCount - 1), x.DB.SubMatrix(0, x.B.RowCount, 1, x.B.ColumnCount - 1))))),
                "Join" => Span(A().Join(u.ToSubspace())),
                "Meet" => Span(A().Meet(B())),
                "Principal angle" => Value(A().GetPrincipalAngles(u.ToSubspace())[0]),
                "Commutator" => Value(C().Commutator(E())),
                "Inner product of bivectors" => Value(C().InnerProduct(E())),
                "Bivector on a vector" => Value(C().ApplyMatrix(u)),
                "Exponential" => Value(C().Exp()),
                "Cayley transform" => Value(C().Cayley()),
                "Invariant planes" => Value(C().GetInvariantSubspaces().Select(p => p.ToBivector()).Aggregate((p, q) => p + q)),
                "Similitude from normals" => Value(S()),
                "Composition" => Value(S().Compose(C().Exp())),
                "Inverse of a similitude" => Value(S().GetInverse()),
                "Map of a similitude" => Value(C().Exp().MapSimilitude(S())),
                "Map of a vector" => Value(S().MapVector(Vector(x.A.Column(0), x.DA.Column(0)))),
                "Map of a blade" => Value(S().MapSubspace(A())),
                "Map of a bivector" => Value(S().MapBivector(C())),
                "Logarithm" => Value(SimilitudeTangent<TSubspace, TBivector, TSimilitude>.FromNormals(u, v).GetLogarithmBivector()),
                _ => throw new ArgumentException(name)
            };
        }
    }

    /// <summary>A truth whose condition number is at least the given one, which was measured for the stored operands.</summary>
    private sealed class StoredValue(OracleValue truth, double kappa) : OracleValue
    {
        private OracleValue Truth { get; } = truth;

        public override Score Compare(OracleValue actual) => Truth.Compare(actual);

        public override double Distance(OracleValue perturbedTruth)
            => Math.Max(Truth.Distance(((StoredValue)perturbedTruth).Truth), kappa * Math.ScaleB(1, -60));

        public override string Describe() => Truth.Describe();
    }

    // ------------------------------------------------------------------------------------------------------- catalog

    private List<Operation<Input, Problem>> BuildCatalog()
    {
        var catalog = new List<Operation<Input, Problem>>();
        var (o, g, j, n) = (_oracle, _oracle.G, _oracle.J, Dimensions);
        var isDefinite = Enumerable.Range(0, n).All(i => g.Metric[i, i] == Float128.One);
        var isEuclidean = (_m - DenseMatrix.CreateIdentity(n)).FrobeniusNorm() == 0;

        void Add(string group, string name, Func<Problem, OracleValue?> oracle)
            => catalog.Add(new Operation<Input, Problem>
            {
                Group = group, Name = name, Covers = [], Invoke = (k, x) => ((IRunner)k.Space).Run(name, x), Oracle = oracle
            });

        static OracleValue Mv(Float128[][] x) => Float128Algebra.Value(x[1]);
        static OracleValue Sc(Float128[] x) => new ScalarValue(x[1]);
        static OracleValue Mat(Dual x) => new MatrixValue(x.D);
        static Dual D(Float128Matrix v, Float128Matrix d) => new(v, d);
        Float128[][] A(Problem p) => o.Blade(p.A, p.DA);
        Float128[][] B(Problem p) => o.Blade(p.B, p.DB);
        Float128[][] U(Problem p) => o.Vector(p.U, p.DU);
        Float128[][] V(Problem p) => o.Vector(p.V, p.DV);
        Float128[] Abs(Float128[] s) => s[0] < Float128.Zero ? s.Select(a => -a).ToArray() : s;
        Dual One() => Dual.Constant(Float128Matrix.Identity(n));

        // An input so close to the null cone that a double cannot tell whether an operation exists.
        bool IsNull(Float128Matrix a)
            => Math.Abs((a.Transpose() * o.M * a).Determinant().ToDouble()) < 1e-9 * (a.Transpose() * a).Determinant().ToDouble();

        Dual Similitude(Problem p)
        {
            var (u, v) = (D(p.U, p.DU), D(p.V, p.DV));
            Float128 s = p.U[0, 0], d = p.DU[0, 0];
            for (var i = 0; i < n; i++)
            {
                s += 2d * p.U[i, 0] * p.U[i, 0];
                d += 4d * p.U[i, 0] * p.DU[i, 0];
            }

            var isometry = o.SubtractNormal(u, 2) * o.SubtractNormal(v, 2);

            return new Dual(s * isometry.V, d * isometry.V + s * isometry.D);
        }

        // The operations on similitudes start from the stored isometry R and velocity Ω, not from the normals. Both have their
        // own rounding errors, so the condition number is measured with independent changes of the two. For a boost with a large
        // R this matters.
        OracleValue FromStored(Problem p, Func<Problem, Dual> create, Func<Dual, OracleValue> f)
        {
            var (truth, random) = (f(create(p)), new Random(1));
            Float128Matrix Change(Float128Matrix x) => x.Map(a => a * (Float128.One + Math.ScaleB(2 * random.NextDouble() - 1, -60)));
            var kappa = 0d;
            for (var i = 0; i < 3; i++)
            {
                var v = Change(create(Perturb(p, random, Math.ScaleB(1, -60))).V);
                var omega = Change(create(Perturb(p, random, Math.ScaleB(1, -60))).Velocity());
                try
                {
                    kappa = Math.Max(kappa, truth.Distance(f(new Dual(v, omega * v))) * Math.ScaleB(1, 60));
                }
                catch (InvalidOperationException)
                {
                    // The reference logarithm does not converge for every large boost. The other samples give the condition number.
                }
            }

            if (kappa == 0) throw new InvalidOperationException("The condition number could not be measured.");

            return new StoredValue(truth, kappa);
        }

        Dual Exp(Problem p) => o.Generator(p.C, p.DC).Function(Float128Matrix.Exp);

        Add("Vectors", "Metric product of vectors", p => Sc(Jets.Scalar(j.Gp(U(p), V(p)))));
        Add("Vectors", "Norm of a vector", p => IsNull(p.U) ? null : Sc(Jets.Sqrt(Abs(Jets.Scalar(j.Gp(U(p), U(p)))))));
        Add("Vectors", "Bivector on a vector", p => Mat(o.Generator(p.C, p.DC) * D(p.U, p.DU)));

        Add("Blades", "Blade from vectors", p => Mv(A(p)));
        Add("Blades", "Outer product", p => Mv(j.Op(A(p), U(p))));
        Add("Blades", "Left contraction", p => IsNull(p.A) ? null : Mv(j.Lcp(A(p), B(p))));
        Add("Blades", "Right contraction", p => IsNull(p.A) ? null : Mv(j.Rcp(B(p), A(p))));
        Add("Blades", "Contraction with a vector", p => Mv(j.Lcp(U(p), B(p))));
        Add("Blades", "Scalar product of blades", p => Sc(Jets.Scalar(j.Gp(A(p), j.Op(U(p), V(p))))));
        Add("Blades", "Magnitude", p => IsNull(p.A) ? null : Sc(Jets.Sqrt(Abs(Jets.Scalar(j.Gp(A(p), Jets.Map(A(p), Float128Algebra.Reverse)))))));
        Add("Blades", "Inverse of a blade", p => IsNull(p.A) ? null : Mv(j.VersorInverse(A(p))));

        var pseudoscalar = Enumerable.Range(0, n).Select(i => g.Vector(o.T, i)).Aggregate(g.Op);
        
        // The library divides the dual by det M from the eigenvalues of M. Its relative error is about n·eps·cond(M).
        var condition = g.IsNonDegenerate ? _m.ConditionNumber() : double.NaN;
        if (g.IsNonDegenerate)
            Add("Blades", "Dual", p => new StoredValue(Mv(Jets.Map(A(p), x => g.Lcp(x, g.VersorInverse(pseudoscalar)))), n * condition));

        // The undual is A ⌋ I, and the image under the metric must not vanish.
        Add("Blades", "Undual", p => g.IsNonDegenerate ? Mv(Jets.Map(A(p), x => g.Lcp(x, pseudoscalar))) : null);

        Add("Projections", "Projection of a vector", p => IsNull(p.A) ? null : Mat(o.Projection(D(p.A, p.DA)) * D(p.U, p.DU)));
        Add("Projections", "Rejection of a vector", p => IsNull(p.A) ? null : Mat((One() - o.Projection(D(p.A, p.DA))) * D(p.U, p.DU)));
        Add("Projections", "Reflection of a vector", p => IsNull(p.B) ? null : Mat((2d * o.Projection(D(p.B, p.DB)) - One()) * D(p.U, p.DU)));
        Add("Projections", "Projection of a blade", p => IsNull(p.B) ? null : Mv(o.Blade(o.Projection(D(p.B, p.DB)) * D(p.A, p.DA))));
        Add("Projections", "Rejection of a blade", p => IsNull(p.U) || IsNull(p.A) ? null : Mv(o.Blade((One() - o.Projection(D(p.U, p.DU))) * D(p.A, p.DA))));
        Add("Projections", "Reflection of a blade", p => IsNull(p.A) ? null : Mv(o.Blade((2d * o.Projection(D(p.A, p.DA)) - One()) * D(p.B, p.DB))));
        Add("Projections", "Reflection in a hyperplane", p => IsNull(p.U) ? null : Mv(o.Blade(o.SubtractNormal(D(p.U, p.DU), 2) * D(p.A, p.DA))));
        Add("Projections", "Projection on a hyperplane", p => IsNull(p.U) ? null : Mv(o.Blade(o.SubtractNormal(D(p.U, p.DU), 1) * D(p.A, p.DA))));

        Add("Lattice", "Sum of hyperplanes", p =>
        {
            var rest = Enumerable.Range(1, n - 2).Select(i => o.Vector(p.B, p.DB, i)).Aggregate(j.Op);

            return Mv(Jets.Combine(1d, B(p), 1d, j.Op(U(p), rest)));
        });
        // In three dimensions the join is the whole space, and its derivative is zero.
        Add("Lattice", "Join", p => n == 3 ? null : Mat(Oracle.EuclideanProjection(D(p.A.Append(p.U), p.DA.Append(p.DU)))));
        Add("Lattice", "Meet", p =>
        {
            // The vector of the plane A in the hyperplane B: a₁·det[B, a₂] − a₂·det[B, a₁].
            Float128 Determinant(Float128Matrix b, Float128Matrix a) => b.Append(a).Determinant();

            Dual Side(int i)
            {
                var (a, d) = (p.A.Column(i), p.DA.Column(i));
                var rate = Determinant(p.B, d);
                for (var k = 0; k < n - 1; k++)
                {
                    var moved = p.B.Clone();
                    for (var r = 0; r < n; r++) moved[r, k] = p.DB[r, k];
                    rate += Determinant(moved, a);
                }

                var (v, w) = (new Float128Matrix(1, 1), new Float128Matrix(1, 1));
                (v[0, 0], w[0, 0]) = (Determinant(p.B, a), rate);

                return new Dual(v, w);
            }

            var truth = Oracle.EuclideanProjection(D(p.A.Column(0), p.DA.Column(0)) * Side(1) - D(p.A.Column(1), p.DA.Column(1)) * Side(0));

            // The library finds the common directions from the cosines of the angles, so the condition number of
            // its algorithm is the inverse square of the sine between the plane and the hyperplane.
            var basis = p.A.Orthonormalize();
            var normal = p.B.Orthonormalize();
            var sine = (basis - normal * (normal.Transpose() * basis)).Norm;

            return new StoredValue(Mat(truth), 1 / (sine * sine));
        });

        if (isDefinite)
            Add("Lattice", "Principal angle", p =>
            {
                // The angle is atan(r/q), where r and q are the lengths of the rejection and the projection of u.
                var projection = o.Projection(D(p.A, p.DA));
                Float128[] Length(Dual x)
                {
                    var s = x.T * Dual.Constant(o.M) * x;

                    return Jets.Sqrt([s.V[0, 0], s.D[0, 0]]);
                }

                var (q, r) = (Length(projection * D(p.U, p.DU)), Length((One() - projection) * D(p.U, p.DU)));

                return new ScalarValue((r[1] * q[0] - r[0] * q[1]) / (r[0] * r[0] + q[0] * q[0]));
            });

        Add("Bivectors", "Commutator", p =>
        {
            var (l, k) = (o.Generator(p.C, p.DC), o.Generator(p.E, p.DE));

            return Mat(l * k - k * l);
        });
        Add("Bivectors", "Inner product of bivectors", p =>
        {
            var product = o.Generator(p.C, p.DC) * o.Generator(p.E, p.DE);
            var trace = Float128.Zero;
            for (var i = 0; i < n; i++) trace += product.D[i, i];

            return new ScalarValue(trace * -0.5);
        });
        Add("Bivectors", "Exponential", p => new MatrixValue(Exp(p).Velocity()));
        Add("Bivectors", "Cayley transform", p =>
        {
            var l = o.Generator(p.C, p.DC);

            return new MatrixValue(((One() + l).Inverse() * (One() - l)).Velocity());
        });
        if (isEuclidean)
            Add("Bivectors", "Invariant planes", p =>
            {
                // The planes add up to the bivector. The condition number comes from the gap of the angular velocities.
                var squares = (o.Skew(p.C).Transpose() * o.Skew(p.C)).ToReal().Evd(MathNet.Numerics.LinearAlgebra.Symmetricity.Symmetric)
                    .EigenValues.Select(z => z.Real).Order().Where((_, i) => (n - i) % 2 == 1).ToArray();
                var values = (n % 2 == 1 ? squares.Skip(1) : squares).ToArray();
                var gap = values.Zip(values.Skip(1), (s, t) => t - s).Append(values[0]).Min();
                var truth = o.Skew(p.DC);

                return new ResidualValue(a => new MatrixValue(truth).Compare(a), "the sum of the planes", values[^1] / gap);
            });

        Add("Similitudes", "Similitude from normals", p => IsNull(p.U) || IsNull(p.V) ? null : new MatrixValue(Similitude(p).Velocity()));
        Add("Similitudes", "Composition", p => IsNull(p.U) || IsNull(p.V) ? null : new MatrixValue((Similitude(p) * Exp(p)).Velocity()));
        Add("Similitudes", "Inverse of a similitude", p => IsNull(p.U) || IsNull(p.V) ? null : FromStored(p, Similitude, s => new MatrixValue(s.Inverse().Velocity())));
        Add("Similitudes", "Map of a similitude", p => IsNull(p.U) || IsNull(p.V) ? null
            : FromStored(p, Similitude, s => new MatrixValue((Exp(p) * s * Exp(p).Inverse()).Velocity())));
        Add("Similitudes", "Map of a vector", p => IsNull(p.U) || IsNull(p.V) ? null : FromStored(p, Similitude, s => Mat(s * D(p.A.Column(0), p.DA.Column(0)))));
        Add("Similitudes", "Map of a blade", p => IsNull(p.U) || IsNull(p.V) ? null : FromStored(p, Similitude, s => Mv(o.Blade(s * D(p.A, p.DA)))));
        Add("Similitudes", "Map of a bivector", p =>
        {
            if (IsNull(p.U) || IsNull(p.V)) return null;

            return FromStored(p, Similitude, s => Mat(s * D(o.Skew(p.C), o.Skew(p.DC)) * s.T * Dual.Constant(o.M)));
        });
        Add("Similitudes", "Logarithm", p =>
        {
            var (su, sv) = ((p.U.Transpose() * o.M * p.U)[0, 0].ToDouble(), (p.V.Transpose() * o.M * p.V)[0, 0].ToDouble());

            // Two normals with squares of different signs are not in the image of the exponential.
            if (IsNull(p.U) || IsNull(p.V) || su * sv < 0) return null;
            try
            {
                return FromStored(p, x => o.SubtractNormal(D(x.U, x.DU), 2) * o.SubtractNormal(D(x.V, x.DV), 2), s => Mat(s.Function(Float128Matrix.PrincipalLog)));
            }
            catch (InvalidOperationException)
            {
                return null;
            }
        });

        return catalog;
    }
}

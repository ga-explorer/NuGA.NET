using System.Runtime.CompilerServices;
using System.Text.Json;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Calculus;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.GeometricAlgebra.Spaces;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.SymmetryOperators.Nonlinear;
using NuGA.NET.SymmetryOperators.Operators;
using NuGA.NET.SymmetryOperators.Polarization;
using NuGA.NET.SymmetryOperators.Signals;
using NuGA.NET.SymmetryOperators.Symmetry;
using NuGA.NET.SymmetryOperators.TimeFrequency;
using NuGA.NET.SymmetryOperators.Transforms;
using Xunit;
using Complex = System.Numerics.Complex;

namespace NuGA.NET.Tests.CrossLanguage;

/// <summary>
/// Results that the C# library and its Python port NuGApy must share. The file reference-values.json holds inputs and
/// results, and NuGApy tests its own functions against the same file (tests/cross_language). To write the file again
/// after an intended change, run this test with the environment variable NUGA_WRITE_REFERENCE set to 1, and copy the
/// file to NuGApy.
/// </summary>
public partial class ReferenceValueTests
{
    private sealed record Case(string Name, SortedDictionary<string, double[][]> Inputs, SortedDictionary<string, double[][]> Outputs);

    private readonly Random _random = new(20260101);
    private readonly List<Case> _cases = [];

    private static string FilePath([CallerFilePath] string source = "")
        => Path.Combine(Path.GetDirectoryName(source)!, "reference-values.json");

    // Inputs have few digits, so the file stays readable and the inputs are the same numbers in both languages.
    private double Draw() => Math.Round(4 * _random.NextDouble() - 2, 4);

    private Matrix<double> DrawMatrix(int rows, int columns) => DenseMatrix.Create(rows, columns, (_, _) => Draw());

    private Matrix<double> DrawSkew(int n, double scale)
    {
        var a = DrawMatrix(n, n) * scale;

        return a - a.Transpose();
    }

    private static double[][] Rows(object value) => value switch
    {
        double x => [[x]],
        double[] x => [x],
        Vector<double> x => [x.ToArray()],
        Matrix<double> x => x.ToRowArrays(),
        Vector<Complex> x => [x.Select(z => z.Real).ToArray(), x.Select(z => z.Imaginary).ToArray()],
        Matrix<Complex> x => x.Map(z => z.Real).Stack(x.Map(z => z.Imaginary)).ToRowArrays(),
        LinFloat64Quaternion q => [Components(q)],
        LinFloat64DualQuaternion q => [Components(q.RealPart), Components(q.DualPart)],
        LinFloat64Vector3D v => [[v.X, v.Y, v.Z]],
        _ => throw new NotSupportedException(value.GetType().Name)
    };

    private static double[] Components(LinFloat64Quaternion q) => [q.Scalar, q.ScalarI, q.ScalarJ, q.ScalarK];

    private void Add(string name, (string, object)[] inputs, (string, object)[] outputs)
        => _cases.Add(new Case(name, Collect(inputs), Collect(outputs)));

    private static SortedDictionary<string, double[][]> Collect((string Name, object Value)[] items)
        => new(items.ToDictionary(p => p.Name, p => Rows(p.Value)), StringComparer.Ordinal);


    // The spaces are given by the signature and, for the dense family, by the metric matrix.
    private void AddSpace<TSpace, TSubspace, TBivector, TSimilitude>(string family, QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : NuGA.NET.QuadraticSpaces.Subspaces.QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : NuGA.NET.QuadraticSpaces.Bivectors.QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : NuGA.NET.QuadraticSpaces.Similitudes.QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        var n = space.Dimensions;
        var metric = DenseMatrix.Create(n, n, space.MetricMatrixItem);
        var (p, q, r) = space.Signature;
        var a = DrawMatrix(n, 2);
        var b = DrawMatrix(n, 2);
        var x = DrawMatrix(n, 1).Column(0);
        var c = DrawSkew(n, 0.15);
        var frame = DrawMatrix(n, n - 1);

        var plane = space.Subspace(a, 1.5);
        var bivector = space.BivectorFromCoefficientsMatrix(c);
        var isometry = bivector.ExpAsMatrix();
        var similitude = space.SimilitudeFromBivector(bivector, 2);
        var outer = plane.GaOp(space.Subspace(b)).GetBasisMatrix();
        // The complement contains the radical, so its basis is compared through its Euclidean projector.
        var complement = plane.Complement().GetBasisMatrix();

        Add($"space-{family}", [("signature", new double[] { p, q, r }), ("metric", metric), ("a", a), ("b", b), ("x", x), ("c", c), ("frame", frame)],
        [
            ("projection", plane.ProjectVector(x)),
            ("plane_magnitude_squared", plane.MagnitudeSquared()),
            ("plane_matrix", plane.GetBivectorMatrix()),
            ("outer_projector", outer * outer.Transpose()),
            ("complement_projector", complement * complement.Transpose()),
            ("exp", isometry),
            ("similarity", similitude.GetSimilarityMatrix()),
            ("log", similitude.GetLogarithmBivector().CoefficientsMatrix),
            ("frame_image", space.GetOptimalFrameIsometryMatrix(frame, isometry * frame) * frame)
        ]);
    }

    private void AddQuadraticSpaces()
    {
        AddSpace("canonical", CanonicalQuadraticSpace.FromSignature(4, 1, 0));
        AddSpace("euclidean", EuclideanQuadraticSpace.Euclidean(5));
        AddSpace("witt", WittQuadraticSpace.Witt(4, 1));
        AddSpace("degenerate", CanonicalQuadraticSpace.FromSignature(3, 1, 1));

        var m = DrawMatrix(5, 5);
        AddSpace("sylvester", SylvesterQuadraticSpace.Sylvester((m + m.Transpose()) * 0.5));
    }

    private void AddConformal()
    {
        const int n = 3;
        var cga = CanonicalCGaGeometricSpace.Create(n);
        var center = DrawMatrix(n, 1).Column(0);
        var directions = DrawMatrix(n, 2);
        var attitude = EuclideanQuadraticSpace.Euclidean(n).Subspace(directions);
        var round = cga.OpnsRound(center, attitude, 1.3, 2);
        var decoded = cga.DecodeOpnsRound(round);
        var point = DrawMatrix(n, 1).Column(0);

        Add("conformal-round", [("center", center), ("directions", directions), ("point", point)],
        [
            ("center", decoded.Center),
            ("squared_radius", decoded.SquaredRadius),
            ("magnitude_squared", round.MagnitudeSquared()),
            ("attitude", cga.DecodeOpnsBladeCGaAttitude(round).GetBivectorMatrix()),
            ("point", cga.Point(point).ToVector())
        ]);
    }

    private void AddMultivectors(string name, QuadraticSpaceBase space)
    {
        var n = space.Dimensions;
        var a = DrawMatrix(1, 1 << n).Row(0);
        var b = DrawMatrix(1, 1 << n).Row(0);
        var algebra = space.CreateGeometricAlgebra();
        var (x, y) = (FromArray(algebra, a), FromArray(algebra, b));

        Add($"multivectors-{name}", [("metric", DenseMatrix.Create(n, n, space.MetricMatrixItem)), ("a", a), ("b", b)],
        [
            ("gp", Coefficients(x.Gp(y))), ("op", Coefficients(x.Op(y))), ("lcp", Coefficients(x.Lcp(y))),
            ("rcp", Coefficients(x.Rcp(y))), ("fdp", Coefficients(x.Fdp(y))), ("hip", Coefficients(x.Hip(y))),
            ("cp", Coefficients(x.Cp(y))), ("acp", Coefficients(x.Acp(y)))
        ]);

        double[] Coefficients(XGaFloat64Multivector mv) => ToArray(algebra, mv);
    }

    // Multivectors in the coordinates of a space, as arrays of 2ⁿ numbers.
    private static double[] ToArray(XGaQuadraticSpaceAlgebra algebra, XGaFloat64Multivector mv)
    {
        var coordinates = algebra.ToCoordinates(mv);

        return Enumerable.Range(0, 1 << algebra.Dimensions).Select(i => coordinates.GetBasisBladeScalar((IndexSet)i)).ToArray();
    }

    private static XGaFloat64Multivector FromArray(XGaQuadraticSpaceAlgebra algebra, Vector<double> v)
    {
        var composer = XGaFloat64Processor.Euclidean.CreateMultivectorComposer();
        for (var i = 0; i < v.Count; i++) composer.SetTerm((IndexSet)i, v[i]);

        return algebra.FromCoordinates(composer.GetMultivector());
    }

    private void AddQuaternions()
    {
        LinFloat64Vector3D DrawVector() => LinFloat64Vector3D.Create(Draw(), Draw(), Draw());

        var (axis, axis2, v, t1, t2) = (DrawVector(), DrawVector(), DrawVector(), DrawVector(), DrawVector());
        var q = LinFloat64Quaternion.CreateFromAxisAngle(axis, LinFloat64PolarAngle.FromRadians(1.1));
        var q2 = LinFloat64Quaternion.CreateFromAxisAngle(axis2, LinFloat64PolarAngle.FromRadians(2.3));

        Add("quaternions", [("axis", axis), ("axis2", axis2), ("v", v)],
        [
            ("q", q), ("product", q * q2), ("rotated", q.RotateVector(v)),
            ("first_then_second", q2.Concatenate(q).RotateVector(v)),
            ("slerp", q.Slerp(q2, 0.3)), ("yaw_pitch_roll", LinFloat64Quaternion.CreateFromYawPitchRoll(0.3, -0.5, 1.1))
        ]);

        var m = LinFloat64DualQuaternion.TranslationRotation(t1, q);
        var m2 = LinFloat64DualQuaternion.TranslationRotation(t2, q2);
        var line = LinFloat64DualQuaternion.Line(v, v.VectorCross(t1));
        var plane = LinFloat64DualQuaternion.Plane(axis, 0.7);
        var unit = axis / axis.L2Norm();

        Add("dual-quaternions", [("axis", axis), ("axis2", axis2), ("v", v), ("t1", t1), ("t2", t2)],
        [
            ("motion", m), ("product", m * m2), ("log", m.Log()), ("power", m.Pow(0.4)), ("inverse", m.Inverse()),
            ("sclerp", m.ScLerp(m2, 0.3)), ("point", m.TransformPoint(v)), ("vector", m.TransformVector(v)),
            ("line", m.TransformLine(line)), ("plane", m.TransformPlane(plane)),
            ("screw", LinFloat64DualQuaternion.ScrewMoment(unit, 1.1, 0.5, t1.VectorCross(unit)))
        ]);
    }

    private void AddSymmetryOperators()
    {
        const int n = 5;
        const int period = 12;
        Vector<Complex> DrawComplex(int length) => Vector<Complex>.Build.Dense(length, _ => new Complex(Draw(), Draw()));

        var u = DrawComplex(n);
        var samples = DrawMatrix(period, n);
        var polarization = PolarizationDecomposition.Decompose(u);
        var a = DrawMatrix(2 * n, 2 * n);
        var signal = PeriodicVectorSignal.FromSamples(samples.ToArray());
        var spectrum = JointDft.Forward(signal);
        var analytic = InstantaneousPolarization.AnalyticSignal(samples.Transpose());
        var frame = RotatingFrameOperator.FromDqGains(period, 2, 1.5, -0.5);
        var z = DrawComplex(period);
        var kernel = DrawMatrix(4, 9);
        var x = DrawMatrix(4, 9);

        Add("symmetry", [("u", u), ("samples", samples), ("a", a), ("z", z), ("kernel", kernel), ("x", x)],
        [
            ("sequences", new SequenceTransform(n).Analyze(u)),
            ("clarke", new ClarkeTransform(n).AnalyzeToVector(u)),
            ("plus", polarization.Plus.Phasor), ("minus", polarization.Minus.Phasor),
            ("cyclic", EquivariantProjection.Project(a, SymmetryGroups.CyclicPhaseShift(n))),
            ("dihedral", EquivariantProjection.Project(a, SymmetryGroups.DihedralPhaseShift(n))),
            ("dihedral_quarter_turn", EquivariantProjection.Project(a, SymmetryGroups.DihedralPhaseShiftWithQuarterTurn(n))),
            ("torus", EquivariantProjection.Project(a, SymmetryGroups.TopsTorus(n))),
            ("rotations", EquivariantProjection.Project(a, SymmetryGroups.SpecialOrthogonal(2 * n))),
            ("dimensions", new double[]
            {
                CommutantAnalysis.Dimension(SymmetryGroups.CyclicPhaseShift(n)), CommutantAnalysis.Dimension(SymmetryGroups.DihedralPhaseShift(n)),
                CommutantAnalysis.Dimension(SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(n)), CommutantAnalysis.Dimension(SymmetryGroups.QuarterTurn(n))
            }),
            ("joint_dft", Matrix<Complex>.Build.DenseOfArray(spectrum)),
            ("analytic", analytic.Transpose()),
            ("hilbert", DenseMatrix.OfRowArrays(Enumerable.Range(0, period).Select(HilbertTransform.Apply(signal).Sample))),
            ("rotating_frame", Vector<Complex>.Build.DenseOfArray(frame.Apply(z.ToArray()))),
            ("steered", SteeredConvolution.MinimalRotor(kernel).Apply(x)),
            ("steered_algebra", SteeredConvolution.Algebra(kernel).Apply(x))
        ]);
    }

    // The derivatives. Bases of blades differ between the languages, so the rate of a span is compared through its projector.
    private void AddSpaceCalculus<TSpace, TSubspace, TBivector, TSimilitude>(string family, QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude> space)
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : NuGA.NET.QuadraticSpaces.Subspaces.QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : NuGA.NET.QuadraticSpaces.Bivectors.QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : NuGA.NET.QuadraticSpaces.Similitudes.QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        var n = space.Dimensions;
        var calculus = space.GetCalculus();
        var metric = DenseMatrix.Create(n, n, space.MetricMatrixItem);
        var (p, q, r) = space.Signature;
        var (a, da, b, db) = (DrawMatrix(n, 2), DrawMatrix(n, 2), DrawMatrix(n, 3), DrawMatrix(n, 3));
        var (x, dx) = (DrawMatrix(n, 1).Column(0), DrawMatrix(n, 1).Column(0));
        var (c, dc) = (DrawSkew(n, 0.15), DrawSkew(n, 0.15));

        VectorTangent<TSubspace, TBivector, TSimilitude> Vector(Vector<double> value, Vector<double> rate) => calculus.Variable(value).WithRates(rate);
        SubspaceTangent<TSubspace, TBivector, TSimilitude> Blade(Matrix<double> value, Matrix<double> rate)
            => SubspaceTangent<TSubspace, TBivector, TSimilitude>.FromVectors(
                Enumerable.Range(0, value.ColumnCount).Select(j => Vector(value.Column(j), rate.Column(j))).ToArray());
        Matrix<double> Span(SubspaceTangent<TSubspace, TBivector, TSimilitude> t)
        {
            var half = t.Derivative().BasisRate * t.Value.GetBasisMatrix().Transpose();

            return half + half.Transpose();
        }

        var (blade, other, vector) = (Blade(a, da), Blade(b, db), Vector(x, dx));
        var bivector = calculus.Variable(space.BivectorFromCoefficientsMatrix(c)).WithRates(space.BivectorFromCoefficientsMatrix(dc));
        var turn = bivector.Exp().WithScalingFactor(vector[0] + 3);
        var outputs = new List<(string, object)>
        {
            ("blade", blade.ToBivector().Derivative().CoefficientsMatrix),
            ("outer_span", Span(blade.GaOp(vector.ToSubspace()))),
            ("contraction", blade.LeftContraction(other).ToVector().Derivative()),
            ("scalar_product", blade.InnerProduct(blade.Constant(space.Subspace(b.SubMatrix(0, n, 0, 2), 1))).Derivative()),
            ("projection", blade.ProjectVector(vector).Derivative()),
            ("reflection", other.ReflectVector(vector).Derivative()),
            ("similarity", calculus.GetSimilarityMatrixRate(turn.Derivative())),
            ("log", turn.GetLogarithmBivector().Derivative().CoefficientsMatrix),
            ("image_vector", turn.MapVector(vector).Derivative()),
            ("image_blade", turn.MapSubspace(blade).ToBivector().Derivative().CoefficientsMatrix),
            ("euclidean_gradient", calculus.Variable(x).Gradient(v => v.NormSquared() * v[0], true)),
            ("divergence", calculus.Divergence(v => v * v.NormSquared(), x))
        };
        if (r == 0) outputs.Add(("curl", calculus.Curl(v => v * v[1], x).CoefficientsMatrix));

        Add($"calculus-{family}",
            [("signature", new double[] { p, q, r }), ("metric", metric), ("a", a), ("da", da), ("b", b), ("db", db), ("x", x), ("dx", dx), ("c", c), ("dc", dc)],
            outputs.ToArray());
    }

    private void AddCalculus()
    {
        AddSpaceCalculus("canonical", CanonicalQuadraticSpace.FromSignature(4, 1, 0));
        AddSpaceCalculus("euclidean", EuclideanQuadraticSpace.Euclidean(5));
        AddSpaceCalculus("witt", WittQuadraticSpace.Witt(4, 1));
        AddSpaceCalculus("degenerate", CanonicalQuadraticSpace.FromSignature(4, 0, 1));
        var m = DrawMatrix(5, 5);
        AddSpaceCalculus("sylvester", SylvesterQuadraticSpace.Sylvester((m + m.Transpose()) * 0.5));

        m = DrawMatrix(4, 4);
        var space = SylvesterQuadraticSpace.Sylvester((m + m.Transpose()) * 0.5);
        var n = space.Dimensions;
        var algebra = space.CreateGeometricAlgebra();
        var (xs, @as, bs, vs) = (DrawMatrix(1, 1 << n).Row(0), DrawMatrix(1, 1 << n).Row(0), DrawMatrix(1, 1 << n).Row(0), DrawMatrix(n, 1).Column(0));
        xs[0] += 6;
        var (x, a, b) = (FromArray(algebra, xs), FromArray(algebra, @as), FromArray(algebra, bs));
        var v = algebra.FromVector(vs);
        double[] C(XGaFloat64Multivector mv) => ToArray(algebra, mv);

        Add("calculus-multivectors", [("metric", DenseMatrix.Create(n, n, space.MetricMatrixItem)), ("x", xs), ("a", @as), ("b", bs), ("v", vs)],
        [
            ("product", C(XGaFloat64Calculus.Differential(y => y.Gp(b).Gp(y), x, a))),
            ("inverse", C(XGaFloat64Calculus.Differential(y => y.Inverse(), x, a))),
            ("second_inverse", C(XGaFloat64Calculus.HigherDifferential(y => y.Inverse(), x, a, 2))),
            ("exp", C(XGaFloat64Calculus.Differential(y => (y * 0.25).Exp(), x, a))),
            ("derivative", C(XGaFloat64Calculus.Derivative(y => y.Gp(b).Gp(y), x, n))),
            ("adjoint", C(XGaFloat64Calculus.Adjoint(y => y.Gp(y), x, b, n))),
            ("vector_derivative", C(XGaFloat64Calculus.VectorDerivative(y => y.Gp(b).Gp(y), v, n))),
            ("laplacian", C(XGaFloat64Calculus.Laplacian(y => y.Gp(b).Gp(y), v, n)))
        ]);
    }

    [Fact]
    public void ResultsMatchTheSharedFile()
    {
        AddQuadraticSpaces();
        AddConformal();
        AddMultivectors("canonical", CanonicalQuadraticSpace.FromSignature(2, 1, 1));
        var m = DrawMatrix(4, 4);
        AddMultivectors("dense", SylvesterQuadraticSpace.Sylvester((m + m.Transpose()) * 0.5));
        AddQuaternions();
        AddSymmetryOperators();
        AddCalculus();
        AddGeometryCalculus();
        AddFiltering();
        AddSymmetricFiltering();
        AddRobustFiltering();
        AddOutermorphisms();
        AddMapOperations();
        AddForms();
        AddIntegration();

        if (Environment.GetEnvironmentVariable("NUGA_WRITE_REFERENCE") == "1")
        {
            File.WriteAllText(FilePath(), JsonSerializer.Serialize(_cases.ToDictionary(c => c.Name, c => new { c.Inputs, c.Outputs })));
            return;
        }

        using var file = JsonDocument.Parse(File.ReadAllText(FilePath()));
        foreach (var c in _cases)
        {
            var entry = file.RootElement.GetProperty(c.Name);
            Compare(c.Name, entry.GetProperty("Inputs"), c.Inputs, 0);
            Compare(c.Name, entry.GetProperty("Outputs"), c.Outputs, 1e-11);
        }

        static void Compare(string name, JsonElement expected, SortedDictionary<string, double[][]> actual, double tolerance)
        {
            foreach (var (key, rows) in actual)
            {
                var reference = expected.GetProperty(key).Deserialize<double[][]>()!;
                Assert.Equal(reference.Length, rows.Length);
                var scale = Math.Max(1, reference.SelectMany(r => r).Max(Math.Abs));
                for (var i = 0; i < rows.Length; i++)
                    for (var j = 0; j < rows[i].Length; j++)
                        Assert.True(Math.Abs(reference[i][j] - rows[i][j]) <= tolerance * scale, $"{name}/{key}[{i},{j}]: {reference[i][j]} and {rows[i][j]}");
            }
        }
    }
}

using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.QuadraticSpaces.Validations;
using Float128 = NuGA.NET.Scalars.Float128;
using Float128Matrix = NuGA.NET.Scalars.Float128Matrix;

namespace NuGA.NET.LinearAlgebra.Validations;

using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// Measures the accuracy of the 3D tools of LinearAlgebra that have no counterpart in QuadraticSpaces: angles,
/// spherical coordinates and dual quaternions (rigid motions, screws, lines and planes). They are compared with the
/// solution of the same problem in 128-bit arithmetic, computed with vectors and 4×4 matrices.
/// </summary>
public sealed class SpatialGeometryAccuracyEvaluator : VectorProblemAccuracyEvaluator
{
    /// <summary>Runs the validation.</summary>
    /// <param name="trials">The number of random problems.</param>
    /// <param name="seed">The seed of the random generator.</param>
    /// <param name="csvPath">An optional file that receives the raw results.</param>
    public static void RunFullBenchmarks(int trials = 200, int seed = 42, string? csvPath = null)
        => new SpatialGeometryAccuracyEvaluator(trials, seed) { CsvPath = csvPath }.Run();

    /// <summary>Creates the evaluator.</summary>
    /// <param name="trials">The number of random problems.</param>
    /// <param name="seed">The seed of the random generator.</param>
    public SpatialGeometryAccuracyEvaluator(int trials = 200, int seed = 42)
        : base("LinearAlgebra: angles, spherical coordinates and rigid motions", 3, trials, seed)
    {
        Contestants = [new Contestant("LinearAlgebra", "LA", CreateFrame(3), typeof(LinFloat64DualQuaternion))];
        Catalog = BuildCatalog();
    }

    /// <inheritdoc />
    protected override IReadOnlyList<Contestant> Contestants { get; }

    /// <inheritdoc />
    protected override IReadOnlyList<Operation<Input, Problem>> Catalog { get; }

    /// <inheritdoc />
    protected override IEnumerable<Type> CoveredApiTypes =>
        [typeof(LinFloat64DualQuaternion), typeof(LinFloat64DualQuaternionGeometryUtils), typeof(LinFloat64PolarAngle), typeof(LinFloat64SphericalVector3D)];

    private static LinFloat64Vector3D V(RealVector x) => LinFloat64Vector3D.Create(x[0], x[1], x[2]);

    private static OracleValue Value(LinFloat64Vector3D x) => Value(x.X, x.Y, x.Z);

    private static LinFloat64PolarAngle Angle(double x) => LinFloat64PolarAngle.FromRadians(x);

    /// <summary>The cosine and sine of an angle.</summary>
    private static OracleValue CosSin(LinFloat64PolarAngle x) => Value(x.CosValue, x.SinValue);

    private static MatrixValue CosSin(Float128 x)
    {
        var (sin, cos) = Float128.SinCos(x);
        return Column(cos, sin);
    }

    private static MatrixValue Column(params Float128[] x)
    {
        var result = new Float128Matrix(x.Length, 1);
        for (var i = 0; i < x.Length; i++) result[i, 0] = x[i];
        return new MatrixValue(result);
    }

    /// <summary>The motion that rotates around an axis through the origin, then translates.</summary>
    private static LinFloat64DualQuaternion Motion(RealVector translation, RealVector axis, double angle)
        => LinFloat64DualQuaternion.TranslationRotation(V(translation), V(axis).ToUnitLinVector3D(), Angle(angle));

    private static LinFloat64DualQuaternion Motion1(Input x) => Motion(x.V, x.U, x.Angle);

    private static LinFloat64DualQuaternion Motion2(Input x) => Motion(x.U, x.W, x.Angle2);

    private static Float128Matrix Motion(Float128Matrix translation, Float128Matrix axis, Float128 angle)
    {
        var rotation = Rotation3DAccuracyEvaluator.RotateAround(Float128Matrix.Identity(3), axis, angle);
        var result = Float128Matrix.Identity(4);
        for (var i = 0; i < 3; i++)
        {
            for (var j = 0; j < 3; j++) result[i, j] = rotation[i, j];
            result[i, 3] = translation[i, 0];
        }

        return result;
    }

    private static Float128Matrix Motion1(Problem p) => Motion(p.V, p.U, p.Angle);

    private static Float128Matrix Motion2(Problem p) => Motion(p.U, p.W, p.Angle2);

    /// <summary>
    /// The image of a point, with the error scale |x| + |translation|: this is the size of the two terms that a motion
    /// adds, which can cancel.
    /// </summary>
    private static MatrixValue Transform(Float128Matrix motion, Float128Matrix point, double scale = 0d)
    {
        var image = new Float128Matrix(3, 1);
        var translation = new Float128Matrix(3, 1);
        for (var i = 0; i < 3; i++)
        {
            translation[i, 0] = motion[i, 3];
            image[i, 0] = motion[i, 3];
            for (var j = 0; j < 3; j++) image[i, 0] += motion[i, j] * point[j, 0];
        }

        return new MatrixValue(image, Math.Max(scale, point.Norm + translation.Norm));
    }

    private static Float128Matrix Cross(Float128Matrix a, Float128Matrix b)
    {
        var result = new Float128Matrix(3, 1);
        for (var i = 0; i < 3; i++)
        {
            var (j, k) = ((i + 1) % 3, (i + 2) % 3);
            result[i, 0] = a[j, 0] * b[k, 0] - a[k, 0] * b[j, 0];
        }

        return result;
    }

    private List<Operation<Input, Problem>> BuildCatalog()
    {
        var catalog = new List<Operation<Input, Problem>>();

        void Add(string group, string name, string[] covers, Func<Input, OracleValue> linear, Func<Problem, OracleValue?> oracle)
            => catalog.Add(new Operation<Input, Problem>
            {
                Group = group, Name = name, Covers = covers, Oracle = oracle, Invoke = (_, x) => linear(x)
            });

        // ---- Angles ----------------------------------------------------------------------------------------------------

        Add("Angles", "Radians of an angle", ["FromRadians"], x => Number(Angle(x.Angle).RadiansValue), p => new ScalarValue(p.Angle));

        Add("Angles", "Sum of two angles", ["op_Addition"], x => CosSin(Angle(x.Angle) + Angle(x.Angle2)), p => CosSin(p.Angle + p.Angle2));

        Add("Angles", "Difference of two angles", ["op_Subtraction"], x => CosSin(Angle(x.Angle) - Angle(x.Angle2)), p => CosSin(p.Angle - p.Angle2));

        Add("Angles", "Half of an angle", ["HalfAngleFromCosSin"],
            x => CosSin(LinFloat64PolarAngle.HalfAngleFromCosSin(Angle(x.Angle).CosValue, Angle(x.Angle).SinValue)),
            p => CosSin((Float128)0.5d * p.Angle));

        Add("Angles", "Double of an angle", ["DoubleAngleFromCosSin"],
            x => CosSin(LinFloat64PolarAngle.DoubleAngleFromCosSin(Angle(x.Angle).CosValue, Angle(x.Angle).SinValue)),
            p => CosSin((Float128)2d * p.Angle));

        Add("Angles", "Directed angle in the plane", ["GetDirectedAngle"],
            x => CosSin(LinFloat64Vector2D.Create(x.U[0], x.U[1]).GetDirectedAngle(LinFloat64Vector2D.Create(x.V[0], x.V[1])).ToPolarAngle()),
            p => CosSin(Float128.Atan2(p.V[1, 0], p.V[0, 0]) - Float128.Atan2(p.U[1, 0], p.U[0, 0])));

        // ---- Spherical coordinates -------------------------------------------------------------------------------------

        Add("Spherical coordinates", "From Cartesian coordinates", ["ToLinSphericalVector"],
            x =>
            {
                var spherical = V(x.U).ToLinSphericalVector();
                return Value(spherical.R / x.U.L2Norm(), spherical.Theta.RadiansValue, spherical.Phi.CosValue, spherical.Phi.SinValue);
            },
            p =>
            {
                var r = Float128.Hypot(p.U[0, 0], p.U[1, 0]);
                return Column(Float128.One, Float128.Atan2(r, p.U[2, 0]), p.U[0, 0] / r, p.U[1, 0] / r);
            });

        Add("Spherical coordinates", "To Cartesian coordinates", ["ToLinVector3D"],
            x => Value(new LinFloat64SphericalVector3D(Angle(x.Angle), Angle(x.Angle2), 1d + x.T).ToLinVector3D()),
            p =>
            {
                var (sinTheta, cosTheta) = Float128.SinCos(p.Angle);
                var (sinPhi, cosPhi) = Float128.SinCos(p.Angle2);
                var r = Float128.One + p.T;
                return Column(r * sinTheta * cosPhi, r * sinTheta * sinPhi, r * cosTheta);
            });

        // ---- Rigid motions ---------------------------------------------------------------------------------------------

        Add("Rigid motions", "Move a point", ["TransformPoint"],
            x => Value(Motion1(x).TransformPoint(V(x.X))),
            p => Transform(Motion1(p), p.X));

        Add("Rigid motions", "Compose two motions", ["op_Multiply"],
            x => Value((Motion2(x) * Motion1(x)).TransformPoint(V(x.X))),
            p => Transform(Motion2(p) * Motion1(p), p.X, p.U.Norm + p.V.Norm + p.X.Norm));

        Add("Rigid motions", "Inverse motion", ["Inverse"],
            x => Value(Motion1(x).Inverse().TransformPoint(V(x.X))),
            p => Transform(Motion1(p).Inverse(), p.X));

        Add("Rigid motions", "Translation of a motion", ["GetTranslation"],
            x => Value((Motion2(x) * Motion1(x)).GetTranslation()),
            p => Transform(Motion2(p) * Motion1(p), new Float128Matrix(3, 1), p.U.Norm + p.V.Norm));

        Add("Rigid motions", "Exponential of the logarithm", ["Log", "Exp"],
            x => Value(Motion1(x).Log().Exp().TransformPoint(V(x.X))),
            p => Transform(Motion1(p), p.X));

        Add("Rigid motions", "Screw interpolation", ["ScLerp"],
            x => Value(Motion1(x).ScLerp(Motion1(x) * Motion2(x), x.T).TransformPoint(V(x.X))),
            p =>
            {
                // The interpolated relative motion is a rotation by T·angle around the same screw axis.
                var motion = Motion2(p);
                var axis = Unit(p.W);
                var along = Project(p.U, axis);
                var across = p.U - along;
                var cotangent = Float128.Cos(0.5 * p.Angle2) / Float128.Sin(0.5 * p.Angle2);
                var center = (Float128)0.5d * (across + cotangent * Cross(axis, across));
                var angle = p.T * p.Angle2;
                var translation = p.T * along + center - Rotation3DAccuracyEvaluator.RotateAround(center, axis, angle);

                return Transform(Motion1(p) * Motion(translation, axis, angle), p.X, p.U.Norm + p.V.Norm + p.X.Norm);
            });

        // ---- Lines and planes ------------------------------------------------------------------------------------------

        Add("Lines and planes", "Intersect a line with a plane", ["LineFromPoints", "PlaneFromLineAndPoint", "IntersectLinePlane"],
            x =>
            {
                // The line joins X to the origin, and the plane contains the points U, V and W.
                var line = LinFloat64DualQuaternionGeometryUtils.LineFromPoints(
                    LinFloat64DualQuaternion.Point(V(x.X)), LinFloat64DualQuaternion.Point(LinFloat64Vector3D.Zero));
                var plane = LinFloat64DualQuaternionGeometryUtils.PlaneFromLineAndPoint(
                    LinFloat64DualQuaternionGeometryUtils.LineFromPoints(LinFloat64DualQuaternion.Point(V(x.U)), LinFloat64DualQuaternion.Point(V(x.V))),
                    LinFloat64DualQuaternion.Point(V(x.W)));
                var point = LinFloat64DualQuaternionGeometryUtils.IntersectLinePlane(line, plane);
                return Value(point.DualPart.VectorPart() / point.RealPart.Scalar);
            },
            p =>
            {
                var normal = Cross(p.V - p.U, p.W - p.U);
                return new MatrixValue((Dot(normal, p.U) / Dot(normal, p.X)) * p.X);
            });

        return catalog;
    }
}

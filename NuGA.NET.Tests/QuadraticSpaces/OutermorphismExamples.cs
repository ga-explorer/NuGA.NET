using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Estimation;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Geometry.Calculus;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.SymmetryOperators.Transforms;
using Xunit;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

namespace NuGA.NET.Tests.QuadraticSpaceClasses;

/// <summary>The examples of the guides and README files about outermorphisms.</summary>
public class OutermorphismExamples
{
    [Fact]
    public void MapsBetweenSpaces()
    {
        // A map from a space with signature (3, 1) to a Euclidean space.
        var space = CanonicalQuadraticSpace.FromSignature(3, 1, 0);
        var output = EuclideanQuadraticSpace.Euclidean(3);
        var f = Outermorphism.FromMatrix(space, output, DenseMatrix.OfArray(new double[,] { { 1, 0, 0, 1 }, { 0, 2, 0, 0 }, { 0, 0, 1, 1 } }));

        var (a, b) = (space.Vector(1, 0, 0, 0), space.Vector(0, 1, 1, 0));
        var y = f.MapVector(DenseVector.OfArray([1, 2, 3, 4]));                               // (5, 4, 7)
        var isSame = f.MapSubspace(a.GaOp(b)).IsSameSubspace(f.MapSubspace(a).GaOp(f.MapSubspace(b)));  // true
        var kernel = f.Kernel();                                                              // the line of (1, 0, 1, -1)

        // The adjoint moves the map to the other side of an inner product.
        var (u, v) = (DenseVector.OfArray([1, 2, 3, 4]), DenseVector.OfArray([1, -1, 2]));
        var left = output.InnerProduct(f.MapVector(u), v);                                    // 15
        var right = space.InnerProduct(u, f.Adjoint().MapVector(v));                          // 15

        // A map of one space has a determinant and more. A mirror is its own inverse.
        var mirror = Outermorphism.HyperplaneReflection(space, DenseVector.OfArray([1, 1, 0, 0]));
        var determinant = mirror.Determinant();                                               // -1

        Assert.InRange((y - DenseVector.OfArray([5, 4, 7])).L2Norm(), 0, 1e-12);
        Assert.True(isSame);
        Assert.Equal(1, kernel.SubspaceDimensions);
        Assert.InRange(f.MapVector(DenseVector.OfArray([1, 0, 1, -1])).L2Norm(), 0, 1e-12);
        Assert.Equal(15, left, 1e-12);
        Assert.Equal(15, right, 1e-12);
        Assert.Equal(-1, determinant, 1e-12);
        Assert.True(mirror.IsInvolution() && mirror.IsIsometry());
    }

    [Fact]
    public void PartsOfADeformation()
    {
        // The deformation of a sheet, which stretches and turns it.
        var plane = EuclideanQuadraticSpace.Euclidean(2);
        var f = Outermorphism.FromMatrix(plane, DenseMatrix.OfArray(new double[,] { { 1.2, 0.5 }, { 0, 0.9 } }));

        // The stretches, and the parts "first stretch, then turn".
        var stretches = f.SingularValueDecomposition().SingularValues;       // 1.3709 and 0.7878
        var area = f.Determinant();                                          // 1.08
        var (_, isometry, stretch) = f.PolarDecomposition();                 // f = isometry ∘ stretch
        var turn = isometry.ToSimilitude();                                  // a rotation by 13.39 degrees
        var kinds = isometry.Classify();                                     // Isometry, Similitude, Rotation and others

        // The constant velocity that gives this deformation after the time 1, and the state after half of it.
        var velocity = f.Log();
        var growth = Math.Exp(velocity.Trace());                             // 1.08
        var half = velocity.Exp(0.5);                                        // half ∘ half = f

        Assert.Equal(1.3709, stretches[0], 1e-4);
        Assert.Equal(0.7878, stretches[1], 1e-4);
        Assert.Equal(1.08, area, 1e-14);
        Assert.Equal(1.08, growth, 1e-13);
        Assert.Equal(-13.3925, Math.Atan2(isometry.GetMatrix()[1, 0], isometry.GetMatrix()[0, 0]) * 180 / Math.PI, 1e-4);
        Assert.InRange((turn.GetSimilarityMatrix() * stretch.GetMatrix() - f.GetMatrix()).L2Norm(), 0, 1e-14);
        Assert.True(kinds.HasFlag(OutermorphismKinds.Isometry | OutermorphismKinds.Similitude | OutermorphismKinds.Rotation));
        Assert.InRange((half.Compose(half).GetMatrix() - f.GetMatrix()).L2Norm(), 0, 1e-13);
    }

    [Fact]
    public void WeightedMeasurements()
    {
        // Three sensors measure two numbers. The metric of the measurements holds the inverse variances.
        var state = EuclideanQuadraticSpace.Euclidean(2);
        var measured = SylvesterQuadraticSpace.Sylvester(DenseMatrix.OfDiagonalArray([1 / (0.1 * 0.1), 1 / (0.1 * 0.1), 1]));
        var f = Outermorphism.FromMatrix(state, measured, DenseMatrix.OfArray(new double[,] { { 1, 0 }, { 1, 1 }, { 0, 1 } }));
        var best = f.Pseudoinverse().MapVector(DenseVector.OfArray([1, 3, 5]));   // (0.9706, 2.0588)

        Assert.InRange((best - DenseVector.OfArray([0.970588, 2.058824])).L2Norm(), 0, 1e-5);
    }

    [Fact]
    public void CalibrationOfACamera()
    {
        var space = PGaGeometricSpace.Create(3);
        var image = PGaGeometricSpace.Create(2);
        var calibration = DenseMatrix.OfArray(new double[,] { { 800, 0, 320 }, { 0, 800, 240 }, { 0, 0, 1 } });
        var original = space.PinholeCamera(calibration, translation: DenseVector.OfArray([0.1, -0.2, 6]));

        // The corners and the face centres of a cube, seen with whole pixels. One corner has a wrong match.
        double[] signs = [-1, 1];
        var corners = from x in signs from y in signs from z in signs select DenseVector.OfArray([x, y, z]);
        var faces = from s in signs from axis in Enumerable.Range(0, 3) select DenseVector.Create(3, i => i == axis ? s : 0);
        RealVector[] points = [.. corners, .. faces];
        var seen = points.Select(p => original.MapPoint(p).PointwiseRound()).ToArray();
        seen[3] += DenseVector.OfArray([40, -25]);

        var fit = new ProjectiveMapFit(space, image, options: new MapFitOptions(Loss: new StudentTLoss())).Fit(points, seen);
        var (k, rotation, translation) = fit.Map.GetCameraParameters();      // focal lengths of 801.1 and 800.4 pixels
        var weight = fit.Weights[3];                                         // 0.00025
        var deviation = fit.StandardDeviation;                               // 0.31 pixels
        var uncertainty = fit.GetPointCovariance(new DenseVector(3));        // of the image of the origin

        Assert.Equal(801.1, k[0, 0], 0.1);
        Assert.Equal(800.4, k[1, 1], 0.1);
        Assert.Equal(0.00025, weight, 1e-5);
        Assert.Equal(0.31, deviation, 0.01);
        Assert.InRange((rotation - DenseMatrix.CreateIdentity(3)).L2Norm(), 0, 0.005);
        Assert.InRange((translation - DenseVector.OfArray([0.111, -0.19, 6.004])).L2Norm(), 0, 0.002);
        Assert.Equal(0.10, Math.Sqrt(uncertainty[0, 0]), 0.01);
    }

    [Fact]
    public void VoltageAndCurrent()
    {
        // Voltages and currents of a balanced load at one instant. The current lags by 30 degrees.
        var u = DenseVector.Create(3, k => 325 * Math.Cos(0.7 - 2 * Math.PI * k / 3));
        var i = DenseVector.Create(3, k => 10 * Math.Cos(0.7 - 2 * Math.PI * k / 3 - Math.PI / 6));

        var clarke = new ClarkeTransform(3).GetPlaneOutermorphism();         // from 3 phases to the plane (alpha, beta)
        var phases = clarke.InputSpace;
        var bivector = phases.BivectorFromOuterProduct(u, i);                // the bivector u ∧ i of the phases
        var image = clarke.MapBivector(bivector);

        // The active power and the size of the reactive power, 3/2 U I cos and 3/2 U I sin, are the same in both spaces.
        var active = clarke.MapVector(u).DotProduct(clarke.MapVector(i));    // 4221.874
        var reactive = image.Magnitude();                                    // 2437.5

        // With an offset in all three currents, the bivector of the phases changes. The one of the plane does not.
        var other = phases.BivectorFromOuterProduct(u, i + 2);
        var (inPhases, inPlane) = (other.Magnitude(), clarke.MapBivector(other).Magnitude());

        Assert.Equal(u.DotProduct(i), active, 1e-9);
        Assert.Equal(4221.874, active, 1e-3);
        Assert.Equal(2437.5, reactive, 1e-9);
        Assert.Equal(2437.5, bivector.Magnitude(), 1e-9);
        Assert.Equal(2437.5, inPlane, 1e-9);
        Assert.True(inPhases > 2700);
    }

    [Fact]
    public void PoseFromPointsAndLines()
    {
        var space = PGaGeometricSpace.Create(3);
        var poses = MotorStates.Create(space);
        var random = new Random(4);
        var camera = space.PinholeCamera(DenseMatrix.OfArray(new double[,] { { 800, 0, 320 }, { 0, 800, 240 }, { 0, 0, 1 } }));

        // Eight known points and eight known edges of a building, in front of the camera.
        RealVector Position() => DenseVector.OfArray([4 * random.NextDouble() - 2, 4 * random.NextDouble() - 2, 6 + 4 * random.NextDouble()]);
        var points = Enumerable.Range(0, 8).Select(_ => Position()).ToArray();
        var corners = Enumerable.Range(0, 8).Select(_ => Position()).ToArray();
        var edges = Enumerable.Range(0, 8).Select(_ => Position() - Position()).ToArray();

        // What the camera sees from the true pose, with errors of 0.5 pixels. One point has a wrong match.
        var (rotation, translation, _) = poses.Decode(poses.Exp(DenseVector.OfArray([0.05, -0.1, 0.08, 0.3, -0.2, 0.1])));
        RealVector See(RealVector x)
            => camera.MapPoint(rotation.TransposeThisAndMultiply(x - translation))
               + 0.5 * DenseVector.Create(2, _ => MathNet.Numerics.Distributions.Normal.Sample(random, 0, 1));
        var seen = points.Select(See).ToArray();
        var starts = corners.Select(See).ToArray();
        var ends = corners.Zip(edges, (x, d) => See(x + 0.4 * d)).ToArray();
        seen[3] += DenseVector.OfArray([60, -40]);

        var start = poses.CreateGaussian(poses.Exp(new DenseVector(6)), poses.GetCovariance(0.5, 0.2));
        var filter = MotorFilter.Create(start, loss: new StudentTLoss());
        var noise = Covariance.FromVariance(2, 0.25);
        filter.Update(filter.Measurements.CameraLines(camera, corners, edges, starts, ends, noise));
        var weights = filter.Update(filter.Measurements.CameraPoints(camera, points, seen, noise)).Weights!;
        var error = poses.Decode(filter.Mean).Translation - translation;     // about 1 cm at distances of 6 to 10 m

        Assert.InRange(weights[3], 0, 0.01);
        Assert.InRange(error.L2Norm(), 0, 0.05);
        Assert.All(filter.Covariance.Deviations, d => Assert.InRange(d, 1e-4, 0.03));
    }
}

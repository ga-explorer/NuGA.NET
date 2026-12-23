using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.GeometricAlgebra.Frames;
using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.LinearMaps.Rotors;
using NuGA.NET.GeometricAlgebra.LinearMaps.Versors;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Numerical;
using NuGA.NET.GeometricAlgebra.Numerical.Bivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Basis;
using NuGA.NET.Structures.IndexSets;
using Xunit;

namespace NuGA.NET.Tests.GeometricAlgebra;

/// <summary>Checks rotors, versors and outermorphisms, including nearly parallel and nearly opposite vectors.</summary>
public class RotorTests
{
    private const double Tolerance = 2e-14;

    private static readonly XGaFloat64EuclideanProcessor Ga = XGaFloat64Processor.Euclidean;

    private static XGaFloat64Vector RandomVector(Random rng, int n)
        => Ga.Vector(Enumerable.Range(0, n).Select(_ => 2 * rng.NextDouble() - 1).ToArray());

    private static XGaFloat64Vector[] RandomFrame(Random rng, int n, int count)
        => Enumerable.Range(0, count).Select(_ => RandomVector(rng, n)).ApplyGramSchmidt(true).ToArray();

    private static void AssertNear(XGaFloat64Multivector expected, XGaFloat64Multivector actual, double tolerance = Tolerance)
        => Assert.True(
            (expected - actual).EMagnitude() <= tolerance * Math.Max(1, expected.EMagnitude()),
            $"error {(expected - actual).EMagnitude()}\n{expected}\n{actual}"
        );

    /// <summary>Unit vector pairs with angles spread over many scales near 0 and near pi.</summary>
    public static IEnumerable<(XGaFloat64Vector U, XGaFloat64Vector V, double Angle)> VectorPairs(int n)
    {
        var rng = new Random(n);

        for (var trial = 0; trial < 20; trial++)
            foreach (var small in new[] { 0, 1e-16, 1e-12, 1e-9, 1e-8, 1e-6, 1e-3, 0.5, 1.5 })
            foreach (var opposite in new[] { false, true })
            {
                var frame = RandomFrame(rng, n, 2);
                var v = frame[0].Times(Math.Cos(small)) + frame[1].Times(Math.Sin(small));

                yield return (frame[0], opposite ? -v : v, opposite ? Math.PI - small : small);
            }
    }

    [Theory]
    [InlineData(3)]
    [InlineData(6)]
    public void VectorToVectorRotors(int n)
    {
        foreach (var (u, v, angle) in VectorPairs(n))
        {
            AssertNear(v, u.CreatePureRotor(v).OmMap(u));
            AssertNear(v, u.CreatePureScalingRotor(v).OmMap(u));
            AssertNear(3 * v, u.CreatePureScalingRotor(3 * v).OmMap(u));
            AssertNear(3 * v, (2 * u).CreateEuclideanPureScalingRotor(3 * v).OmMap(2 * u));
            AssertNear(3 * v, XGaFloat64ScalingRotor.CreateEuclideanPureScalingRotor(u, 3 * v).OmMap(u));
            AssertNear(v, XGaFloat64Rotor.CreateEuclideanPureRotor(u, v).OmMap(u));
            Assert.Equal(angle, u.GetEuclideanAngle(v).RadiansValue, 14);

            var rotor = u.CreatePureRotor(v).Multivector;
            AssertNear(Ga.ScalarOne, rotor.Gp(rotor.Reverse()));
        }
    }

    [Theory]
    [InlineData(1)]
    [InlineData(-1)]
    public void AxisRotors(int sign)
    {
        var rng = new Random(3);

        foreach (var small in new[] { 0, 1e-15, 1e-9, 1e-7, 1e-3, 1 })
        foreach (var opposite in new[] { 1, -1 })
        {
            var axis = LinBasisVector.Create(1, sign < 0);
            var a = Ga.VectorTerm(1, sign);
            var v = (opposite * a + small * RandomVector(rng, 4)).DivideByEMagnitude();

            AssertNear(a, v.CreatePureRotorToAxis(axis).OmMap(v));
            AssertNear(v, v.CreatePureRotorFromAxis(axis).OmMap(a));
            AssertNear(a, v.CreatePureRotor(axis).OmMap(v));
            AssertNear(a, (5 * v).CreatePureScalingRotorToAxis(axis).OmMap(5 * v));
            AssertNear(5 * v, (5 * v).CreatePureScalingRotorFromAxis(axis).OmMap(a));

            var e = Ga.VectorTerm(1);
            AssertNear(e, (5 * v).CreatePureScalingRotorToBasisVector(1).OmMap(5 * v));
            AssertNear(5 * e, (5 * v).CreatePureRotorToBasisVector(1).OmMap(5 * v));
            AssertNear(5 * v, (5 * v).CreatePureScalingRotorFromBasisVector(1).OmMap(e));
            AssertNear(5 * v, Ga.EuclideanPureScalingRotor(1, 5 * v).OmMap(e));
        }
    }

    [Fact]
    public void ParametricRotorsReachTheTargetForAllAngles()
    {
        foreach (var (u, v, angle) in VectorPairs(3))
        {
            if (angle > 3.1) continue;

            for (var theta = 0; theta < 360; theta += 15)
            {
                var polarAngle = ((double)theta).DegreesToPolarAngle();

                AssertNear(v, u.CreateParametricPureRotor3D(v, polarAngle).OmMap(u), 1e-13);
                AssertNear(4 * v, u.CreateScaledParametricPureRotor3D(v, polarAngle, 4).OmMap(u), 1e-13);
            }
        }
    }

    [Fact]
    public void ScalingRotors2D()
    {
        foreach (var (u, v, _) in VectorPairs(2))
        {
            AssertNear(3 * v, u.CreateEuclideanScalingRotor2D(3 * v).OmMap(u));
            AssertNear(3 * v, u.CreateEuclideanScalingRotorSquared2D(3 * v).OmMap(u));

            var r1 = u.CreateEuclideanScalingRotor2D(3 * v);
            var r2 = u.CreateEuclideanScalingRotorSquared2D(3 * v);

            AssertNear(Ga.ScalarOne, r1.GetMultivector().Gp(r1.GetMultivectorInverse()));
            AssertNear(Ga.ScalarOne, r2.GetMultivector().Gp(r2.GetMultivectorInverse()));
            AssertNear(u, r1.GetScalingRotorInverse().OmMap(3 * v));
            AssertNear(u, r2.GetScalingRotorInverse().OmMap(3 * v));
        }
    }

    [Theory]
    [InlineData(3)]
    [InlineData(5)]
    public void VectorPairRotors(int n)
    {
        var rng = new Random(n);

        foreach (var (u1, v1, _) in VectorPairs(n))
        foreach (var opposite in new[] { false, true })
        {
            // Two pairs of non-orthogonal vectors with the same angle between them
            var a = rng.NextDouble();
            var u2 = a * u1 + RandomFrame(rng, n, 1)[0];
            var w = u2 - u1 * u2.ESp(u1);
            var t = RandomVector(rng, n);
            t = (t - v1 * t.ESp(v1)).DivideByEMagnitude() * w.EMagnitude();
            var v2 = v1 * u2.ESp(u1) + (opposite ? -1 : 1) * t;

            foreach (var rotor in new XGaFloat64RotorBase[]
                     {
                         u1.CreatePureRotorSequence(u2, v1, v2),
                         XGaFloat64Rotor.CreateEuclideanPureRotor(u1, u2, v1, v2)
                     })
            {
                AssertNear(v1, rotor.OmMap(u1), 1e-13);
                AssertNear(v2, rotor.OmMap(u2), 1e-13);
            }
        }
    }

    [Theory]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void FrameRotors(int n)
    {
        var rng = new Random(n);

        for (var trial = 0; trial < 20; trial++)
        {
            var source = RandomFrame(rng, n, n);
            var target = trial % 2 == 0 ? RandomFrame(rng, n, n) : source.Select((v, i) => i < 2 ? -v : v).ToArray();

            if (source.Op(Ga).ESp(target.Op(Ga)) * source.Op(Ga).ESpSquared() < 0) target[^1] = -target[^1];

            var specs = XGaFloat64VectorFrameSpecs.CreateLinearlyIndependentSpecs();
            var sourceFrame = specs.CreateVectorFrame(source);
            var targetFrame = specs.CreateVectorFrame(target);
            Assert.True(sourceFrame.HasSameHandedness(targetFrame));

            var order = Enumerable.Range(1, n - 1).Reverse().ToArray();

            foreach (var sequence in new[]
                     {
                         XGaFloat64PureRotorSequence.CreateFromOrthonormalEuclideanFrames(sourceFrame, targetFrame),
                         XGaFloat64PureRotorSequence.CreateFromOrthonormalEuclideanFrames(sourceFrame, targetFrame, order),
                         XGaFloat64PureRotorSequence.CreateFromEuclideanFrames(n, sourceFrame, targetFrame)
                     })
            {
                Assert.True(sequence.ValidateRotation(sourceFrame, targetFrame));

                var rotor = sequence.GetMultivector();
                AssertNear(target[0], rotor.Gp(source[0]).Gp(sequence.GetMultivectorInverse()), 1e-13);
                AssertNear(Ga.ScalarOne, rotor.Gp(sequence.GetMultivectorReverse()), 1e-13);
                AssertNear(source[1], sequence.GetRotorInverse().OmMap(target[1]), 1e-13);
            }

            // A half turn has no scalar part, which is the hard case of this method
            var basisRotor =
                XGaFloat64FrameComposerUtils.CreateBasisVectorFrame(source)
                    .CreateRotorToFrame(XGaFloat64FrameComposerUtils.CreateBasisVectorFrame(target));

            for (var i = 0; i < n; i++)
                AssertNear(target[i], basisRotor.OmMap(source[i]), 1e-13);
        }
    }

    [Fact]
    public void ScalingRotorInversesAndAdjoints()
    {
        var rng = new Random(5);
        var u = RandomVector(rng, 4);
        var v = RandomVector(rng, 4);
        var x = RandomVector(rng, 4);
        var y = RandomVector(rng, 4);

        foreach (var rotor in new IXGaFloat64ScalingRotor[]
                 {
                     u.CreatePureScalingRotor(v),
                     XGaFloat64ScalingRotor.CreateEuclideanPureScalingRotor(u, v)
                 })
        {
            AssertNear(x, rotor.GetScalingRotorInverse().OmMap(rotor.OmMap(x)));
            AssertNear(Ga.ScalarOne, rotor.GetMultivector().Gp(rotor.GetMultivectorInverse()));
            Assert.Equal(rotor.OmMap(x).ESp(y), x.ESp(rotor.GetOmAdjoint().OmMap(y)), 13);
        }

        Assert.Equal(4d, Ga.IdentityScalingRotor(4d).GetScalingFactor(), 14);
    }

    [Theory]
    [InlineData(0, 2)]
    [InlineData(2, 0)]
    public void GivensRotorsFollowTheIndexOrder(int i, int j)
    {
        var angle = 0.7.RadiansToPolarAngle();
        var expected = Math.Cos(0.7) * Ga.VectorTerm(i) - Math.Sin(0.7) * Ga.VectorTerm(j);

        AssertNear(expected, Ga.GivensRotor(i, j, angle).OmMap(Ga.VectorTerm(i)));
        AssertNear(expected, XGaFloat64Rotor.CreateGivensRotor(Ga, i, j, angle).OmMap(Ga.VectorTerm(i)));
        AssertNear(expected, XGaFloat64ScalingRotor.CreateScaledGivensRotor(Ga, i, j, angle).OmMap(Ga.VectorTerm(i)));
    }

    [Fact]
    public void VersorSequencesComposeInOrder()
    {
        var rng = new Random(6);
        var sequence = XGaFloat64PureVersorsSequence.Create(RandomVector(rng, 4), RandomVector(rng, 4), RandomVector(rng, 4), RandomVector(rng, 4));
        var x = RandomVector(rng, 4);
        var t = RandomVector(rng, 4).Op(RandomVector(rng, 4)).Op(RandomVector(rng, 4)).GetHigherKVectorPart(3);

        AssertNear(sequence.OmMap(x), sequence.GetMultivector().Gp(x).Gp(sequence.GetMultivectorInverse()), 1e-13);
        AssertNear(sequence.OmMap(x), sequence.CreatePureRotorsSequence().OmMap(x), 1e-13);
        AssertNear(sequence.OmMap(t), sequence.GetFinalVersor().OmMap(t), 1e-13);
        AssertNear(sequence.OmMap(x), sequence.GetFinalVersor().OmMap(x), 1e-13);

        var odd = XGaFloat64PureVersorsSequence.Create(RandomVector(rng, 4), RandomVector(rng, 4), RandomVector(rng, 4));
        AssertNear(odd.OmMap(t), odd.GetFinalVersor().OmMap(t), 1e-13);
        AssertNear(odd.OmMap(x), odd.GetFinalVersor().OmMap(x), 1e-13);
    }

    [Fact]
    public void HouseholderDecompositionReproducesTheMap()
    {
        var rng = new Random(7);

        for (var trial = 0; trial < 20; trial++)
        {
            var matrix = Matrix<double>.Build.Dense(4, 4, (i, j) => (i == j ? 1 : 0) + (trial % 3 == 0 ? 0 : trial % 3 == 1 ? 1e-9 : 1) * (rng.NextDouble() - 0.5));
            var map = matrix.ColumnsToOutermorphism(Ga);
            var (q, r) = map.GetHouseholderQRDecomposition(4);

            for (var i = 0; i < 4; i++)
            {
                AssertNear(map.OmMapBasisVector(i), q.OmMap(r.OmMapBasisVector(i)), 1e-14);

                for (var j = i + 1; j < 4; j++)
                    Assert.Equal(0d, r.OmMapBasisVector(i)[j]);
            }
        }
    }

    [Fact]
    public void OutermorphismsPreserveOuterProducts()
    {
        var rng = new Random(8);
        var matrix = Matrix<double>.Build.Dense(5, 5, (_, _) => rng.NextDouble() - 0.5);
        var map = matrix.ColumnsToOutermorphism(Ga);
        var identity = XGaFloat64OutermorphismSequence.CreateIdentity(Ga);

        var a = RandomVector(rng, 5);
        var b = RandomVector(rng, 5);
        var c = RandomVector(rng, 5);
        var fa = map.OmMap(a);
        var fb = map.OmMap(b);
        var fc = map.OmMap(c);

        AssertNear(fa.Op(fb), map.OmMap(a.Op(b)));
        AssertNear(fa.Op(fb).Op(fc), map.OmMap(a.Op(b).Op(c)));
        AssertNear(1 + fa + fa.Op(fb).Op(fc), map.OmMap(1 + a + a.Op(b).Op(c)));
        AssertNear(-map.OmMapBasisBivector(1, 3), map.OmMapBasisBivector(3, 1));

        AssertNear(Ga.VectorTerm(2), identity.OmMapBasisVector(2));
        AssertNear(Ga.KVectorTerm((IndexSet)7), identity.OmMapBasisBlade((IndexSet)7));

        var diagonal = Ga.Vector(2, 3, 5).ToDiagonalAutomorphism();
        var blades = diagonal.GetMappedBasisBlades(3).ToDictionary(p => p.Key, p => p.Value);
        Assert.Equal(8, blades.Count);
        Assert.Equal(30d, blades[(IndexSet)7][(IndexSet)7]);
    }

    [Fact]
    public void MapMatrixColumnsAreMappedBasisBlades()
    {
        var rng = new Random(9);
        var bivector = RandomVector(rng, 4).Op(RandomVector(rng, 4)) + RandomVector(rng, 4).Op(RandomVector(rng, 4));
        var x = RandomVector(rng, 4).Op(RandomVector(rng, 4));

        var matrix = bivector.LeftECpBivectorMapMatrix(4);
        var expected = bivector.ECp(x).GetBivectorPart().BivectorToArray1D(6);
        var actual = matrix * Vector<double>.Build.DenseOfArray(x.BivectorToArray1D(6));

        Assert.Equal(0d, (actual - Vector<double>.Build.DenseOfArray(expected)).L2Norm(), 14);
    }

    [Fact]
    public void BivectorExponentials()
    {
        var rng = new Random(10);

        foreach (var scale in new[] { 0, 1e-12, 1e-7, 1e-3, 1, 20 })
        {
            var simple = scale * RandomVector(rng, 4).Op(RandomVector(rng, 4));
            var general = scale * (RandomVector(rng, 4).Op(RandomVector(rng, 4)) + RandomVector(rng, 4).Op(RandomVector(rng, 4)));

            // exp(B) = exp(B / 2^k)^(2^k), with the exponential of a tiny bivector by its series
            XGaFloat64Multivector Reference(XGaFloat64Bivector b)
            {
                XGaFloat64Multivector x = b.Times(Math.ScaleB(1, -8));
                XGaFloat64Multivector term = Ga.ScalarOne;
                var result = term;

                for (var k = 1; k < 20; k++)
                {
                    term = term.Gp(x) / k;
                    result += term;
                }

                return result.IntPower(256);
            }

            AssertNear(Reference(simple), simple.BladeExp(), 1e-11);
            AssertNear(Reference(general), general.Exp(), 1e-11);

            if (scale <= 1e-12)
                AssertNear(general, general.Exp().GetBivectorPart(), 1e-15 * scale);
        }
    }

    [Theory]
    [InlineData(4)]
    [InlineData(5)]
    public void MatrixAndVersorConversionsAreInverse(int n)
    {
        var rng = new Random(n);
        var q = Matrix<double>.Build.Dense(n, n, (_, _) => rng.NextDouble() - 0.5).QR().Q;

        Assert.True((q.OrthogonalMatrixToVersor().VersorToMatrix(n) - q).L2Norm() < 1e-13);
    }

    [Fact]
    public void BivectorAlignmentMapsTheFirstPlaneToTheSecond()
    {
        var rng = new Random(11);

        for (var trial = 0; trial < 200; trial++)
        {
            var frame = RandomFrame(rng, 4, 4);
            var b1 = frame[0].Op(frame[1]);
            var small = Math.Pow(10, -rng.Next(17));

            var b2 = (trial % 4) switch
            {
                0 => RandomFrame(rng, 4, 2).Op(Ga).GetBivectorPart(),
                1 => frame[2].Op(frame[3]),
                2 => (frame[0] + small * frame[2]).Op(frame[1] - small * frame[3]),
                _ => -(frame[0] + small * frame[2]).Op(frame[1])
            };

            b2 = b2.DivideByEMagnitude();

            var result = XGaFloat64BivectorAlignment.ComputeGeodesicRotation(b1, b2);
            var r = result.CompositeRotor;

            AssertNear(b2, r.Gp(b1).Gp(r.Reverse()), 1e-14);
            AssertNear(r, result.SimpleRotor1.Gp(result.SimpleRotor2), 1e-14);

            Vector<double> ToVector(XGaFloat64Bivector b)
                => LinFloat64BivectorAlignment.CreateBivector(b[0, 1], b[0, 2], b[0, 3], b[1, 2], b[1, 3], b[2, 3]);

            var m = LinFloat64BivectorAlignment.ComputeGeodesicRotation(ToVector(b1), ToVector(b2)).CompositeRotor;
            var m1 = LinFloat64BivectorAlignment.BivectorToMatrix(ToVector(b1));
            var m2 = LinFloat64BivectorAlignment.BivectorToMatrix(ToVector(b2));
            Assert.True((m * m1 * m.Transpose() - m2).L2Norm() < 1e-14);

            var composer = new GeodesicRotationComposer();
            var c1 = new Bivector(b1[0, 1], b1[0, 2], b1[0, 3], b1[1, 2], b1[1, 3], b1[2, 3]);
            var c2 = new Bivector(b2[0, 1], b2[0, 2], b2[0, 3], b2[1, 2], b2[1, 3], b2[2, 3]);
            Assert.True(composer.Decompose(c1, c2, out var error), error);
            Assert.True(composer.Validate(c1, c2, out var message), message);
        }
    }
}

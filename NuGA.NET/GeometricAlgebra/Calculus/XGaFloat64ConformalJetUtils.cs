using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.GeometricAlgebra.Spaces.Conformal;
using NuGA.NET.Scalars;

namespace NuGA.NET.GeometricAlgebra.Calculus;

/// <summary>
/// The conformal space for arguments that carry derivatives. The encoders take Euclidean vectors and blades and give conformal
/// blades. The decoders take vectors of the dual (IPNS) representation, of any weight, and give Euclidean vectors and numbers.
/// </summary>
public static class XGaFloat64ConformalJetUtils
{
    extension(XGaFloat64ConformalSpace space)
    {
        private int EuclideanDimensions => space.VSpaceDimensions - 2;

        /// <summary>A Euclidean blade with its basis vectors moved to the ones of the conformal space.</summary>
        private XGaFloat64MultivectorJet Encode(XGaFloat64MultivectorJet blade) => blade.MapLinear(x =>
        {
            var composer = space.Processor.CreateMultivectorComposer();
            foreach (var (id, scalar) in x.IdScalarPairs)
            {
                if (id.Count > 0 && id.LastIndex >= space.EuclideanDimensions)
                    throw new ArgumentException("The blade uses more basis vectors than the Euclidean space has.");

                composer.SetTerm(id.ShiftIndices(2), scalar);
            }

            return composer.GetMultivector();
        });

        /// <summary>v + a·e₀ + b·e₁ for a Euclidean vector v.</summary>
        private XGaFloat64MultivectorJet Vector(XGaFloat64MultivectorJet v, Float64ScalarJet a, Float64ScalarJet b)
            => space.Encode(v) + space.Processor.VectorTerm(0).Times(a) + space.Processor.VectorTerm(1).Times(b);

        /// <summary>The dual point x + ½x²·e_∞ + e_o.</summary>
        public XGaFloat64MultivectorJet CreateIpnsPoint(XGaFloat64MultivectorJet position) => space.CreateIpnsHyperSphere(position, 0);

        /// <summary>The dual hypersphere with a squared radius, which can be negative.</summary>
        public XGaFloat64MultivectorJet CreateIpnsHyperSphere(XGaFloat64MultivectorJet center, Float64ScalarJet squaredRadius)
        {
            var s = center.ESp(center) - squaredRadius;

            return space.Vector(center, 0.5 * (s + 1), 0.5 * (s - 1));
        }

        /// <summary>The dual hypersphere with a constant squared radius, which can be negative.</summary>
        public XGaFloat64MultivectorJet CreateIpnsHyperSphere(XGaFloat64MultivectorJet center, double squaredRadius)
            => space.CreateIpnsHyperSphere(center, Float64ScalarJet.Constant(center.Truncation, squaredRadius));

        /// <summary>The dual hyperplane n + δ·e_∞ of the points with n·x = δ.</summary>
        public XGaFloat64MultivectorJet CreateIpnsHyperPlane(XGaFloat64MultivectorJet normal, Float64ScalarJet delta)
            => space.Vector(normal, delta, delta);

        /// <summary>The dual hyperplane n + δ·e_∞ of the points with n·x = δ, for a constant δ.</summary>
        public XGaFloat64MultivectorJet CreateIpnsHyperPlane(XGaFloat64MultivectorJet normal, double delta)
            => space.CreateIpnsHyperPlane(normal, Float64ScalarJet.Constant(normal.Truncation, delta));

        /// <summary>The direct round P₁ ∧ … ∧ P_k through points: a point pair, a circle, a sphere, ….</summary>
        /// <remarks>
        /// The differences of the coordinates are taken before they are squared. This keeps the accuracy for points that are
        /// close to each other and far from the origin.
        /// </remarks>
        public XGaFloat64MultivectorJet CreateOpnsRound(params XGaFloat64MultivectorJet[] points)
        {
            space.CheckCount(points);

            return points.Skip(1).Aggregate(space.CreateIpnsPoint(points[0]), (result, x) =>
            {
                var d = x - points[0];
                var half = 0.5 * d.ESp(x + points[0]);

                return result.Op(space.Vector(d, half, half));
            });
        }

        /// <summary>The direct flat P₁ ∧ … ∧ P_k ∧ e_∞ through points: a line, a plane, ….</summary>
        public XGaFloat64MultivectorJet CreateOpnsFlat(params XGaFloat64MultivectorJet[] points)
        {
            space.CheckCount(points);

            return points.Skip(1)
                .Aggregate(space.Encode(points[0]) + space.OriginBasisVector, (result, x) => result.Op(space.Encode(x - points[0])))
                .Op(space.InfinityBasisVector);
        }

        private void CheckCount(XGaFloat64MultivectorJet[] points)
        {
            if (points.Length < 1 || points.Length > space.EuclideanDimensions + 1)
                throw new ArgumentException("The number of points does not fit the dimension.");
        }

        /// <summary>The direct flat P ∧ E ∧ e_∞ through a point, with the direction of a Euclidean blade.</summary>
        public XGaFloat64MultivectorJet CreateOpnsFlat(XGaFloat64MultivectorJet position, XGaFloat64KVector directionBlade)
            => space.CreateOpnsFlatWithDirection(position, XGaFloat64MultivectorJet.Constant(position.Truncation, directionBlade));

        /// <summary>
        /// The direct flat P ∧ E ∧ e_∞ through a point, with the direction of a Euclidean blade that carries derivatives.
        /// </summary>
        public XGaFloat64MultivectorJet CreateOpnsFlatWithDirection(XGaFloat64MultivectorJet position, XGaFloat64MultivectorJet directionBlade)
            => (space.Encode(position) + space.OriginBasisVector).Op(space.Encode(directionBlade)).Op(space.InfinityBasisVector);

        /// <summary>The direct direction E ∧ e_∞.</summary>
        public XGaFloat64MultivectorJet CreateOpnsDirection(XGaFloat64MultivectorJet directionBlade)
            => space.Encode(directionBlade).Op(space.InfinityBasisVector);

        /// <summary>The dual (IPNS) blade of a direct (OPNS) blade.</summary>
        public XGaFloat64MultivectorJet ToIpns(XGaFloat64MultivectorJet blade) => blade.Dual(space.VSpaceDimensions);

        /// <summary>The direct (OPNS) blade of a dual (IPNS) blade.</summary>
        public XGaFloat64MultivectorJet ToOpns(XGaFloat64MultivectorJet blade) => blade.UnDual(space.VSpaceDimensions);

        /// <summary>The weight −e_∞·X of a dual vector.</summary>
        public Float64ScalarJet GetWeight(XGaFloat64MultivectorJet vector) => vector[0] - vector[1];

        private Float64ScalarJet GetNonZeroWeight(XGaFloat64MultivectorJet vector)
        {
            var w = space.GetWeight(vector);

            return w.Value == 0
                ? throw new ArgumentException("The element has weight zero, so it has no finite position.")
                : w;
        }

        /// <summary>The normal n of a dual hyperplane n + δ·e_∞.</summary>
        public XGaFloat64MultivectorJet GetNormal(XGaFloat64MultivectorJet vector) => vector.MapLinear(x =>
        {
            var composer = XGaFloat64Processor.Euclidean.CreateMultivectorComposer();
            foreach (var (id, scalar) in x.IdScalarPairs)
                if (id.Count == 1 && id.FirstIndex >= 2) composer.SetTerm(id.ShiftIndices(-2), scalar);

            return composer.GetMultivector();
        });

        /// <summary>The position of a point or the centre of a dual hypersphere.</summary>
        public XGaFloat64MultivectorJet GetCenter(XGaFloat64MultivectorJet sphereOrPoint)
            => space.GetNormal(sphereOrPoint) / space.GetNonZeroWeight(sphereOrPoint);

        /// <summary>The squared radius of a dual hypersphere, negative for an imaginary one.</summary>
        public Float64ScalarJet GetRadiusSquared(XGaFloat64MultivectorJet sphere)
        {
            // The squares of the coordinates on basis vectors 0 and 1 nearly cancel, so their difference is factored.
            var (w, e) = (space.GetNonZeroWeight(sphere), space.GetNormal(sphere));

            return (e.ESp(e) / w - (sphere[0] + sphere[1])) / w;
        }

        /// <summary>√|ρ²| of a dual hypersphere.</summary>
        public Float64ScalarJet GetRadius(XGaFloat64MultivectorJet sphere) => space.GetRadiusSquared(sphere).Abs().Sqrt();

        /// <summary>The signed distance δ/|n| from the origin to a dual hyperplane.</summary>
        public Float64ScalarJet GetOriginDistance(XGaFloat64MultivectorJet hyperPlane)
            => 0.5 * (hyperPlane[0] + hyperPlane[1]) / space.GetNormal(hyperPlane).ENorm();

        /// <summary>The squared distance between two points of any weight.</summary>
        public Float64ScalarJet GetDistanceSquared(XGaFloat64MultivectorJet point1, XGaFloat64MultivectorJet point2)
            => -2 * point1.Sp(point2) / (space.GetNonZeroWeight(point1) * space.GetNonZeroWeight(point2));
    }
}

using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;

namespace NuGA.NET.QuadraticSpaces.Calculus;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;
using RealVector = MathNet.Numerics.LinearAlgebra.Vector<double>;

/// <summary>
/// The library operations that the derivative rules need, for one family of spaces. The Grassmann classes and the
/// classes of the quadratic spaces have no common base class, so this class gives them one interface, and every
/// derivative rule is written once. The tangents take their values from these methods.
/// </summary>
internal abstract class SpaceFamily<TSubspace, TBivector, TSimilitude>
    where TSubspace : class where TBivector : class where TSimilitude : class
{
    public abstract int Dimensions { get; }
    public abstract bool IsEuclidean { get; }
    public abstract bool IsDegenerate { get; }
    public abstract bool IsPositiveDefinite { get; }
    public abstract bool IsNegativeDefinite { get; }
    public abstract NumericalTolerances Tolerances { get; }

    /// <summary>The metric matrix M.</summary>
    public required DenseMatrix Metric { get; init; }

    /// <summary>The inverse of M. It throws for a degenerate metric.</summary>
    public abstract RealMatrix InverseMetric();

    public abstract RealMatrix Basis(TSubspace a);
    public abstract double Weight(TSubspace a);
    public abstract RealMatrix Coefficients(TBivector b);
    public abstract RealMatrix Generator(TBivector b);
    public abstract double Scale(TSimilitude s);
    public abstract int ReflectionCount(TSimilitude s);
    public abstract RealMatrix Isometry(TSimilitude s);
    public abstract TSubspace Scalar(double w);
    public abstract TSubspace ScalarZero();
    public abstract TSubspace Subspace(RealMatrix basis, double w);
    public abstract TBivector Bivector(RealMatrix c);
    public abstract TSimilitude Similitude(RealMatrix normals, double s);
    public abstract TSimilitude SimilitudeFromIsometry(RealMatrix r);
    public abstract TBivector OuterProduct(RealVector x, RealVector y);
    public abstract TBivector ToBivector(TSubspace a);
    public abstract TSubspace WithWeight(TSubspace a, double w);
    public abstract TSubspace Reverse(TSubspace a);
    public abstract TSubspace GradeInvolution(TSubspace a);
    public abstract TSubspace CliffordConjugate(TSubspace a);
    public abstract TSubspace Inverse(TSubspace a);
    public abstract double MagnitudeSquared(TSubspace a);
    public abstract double Squared(TSubspace a);
    public abstract RealVector ToVector(TSubspace a);
    public abstract TSubspace Op(TSubspace a, TSubspace b);
    public abstract double InnerProduct(TSubspace a, TSubspace b);
    public abstract TSubspace LeftContraction(TSubspace a, TSubspace b);
    public abstract TSubspace RightContraction(TSubspace a, TSubspace b);
    public abstract TSubspace VectorLeftContraction(TSubspace a, RealVector v);
    public abstract TSubspace VectorRightContraction(TSubspace a, RealVector v);
    public abstract TSubspace Undual(TSubspace a);
    public abstract TSubspace Dual(TSubspace a);
    public abstract TSubspace HodgeDual(TSubspace a);
    public abstract TSubspace HodgeUndual(TSubspace a);
    public abstract TSubspace Complement(TSubspace a);
    public abstract TSubspace Map(TSubspace a, RealMatrix m);
    public abstract RealVector ProjectVector(TSubspace a, RealVector v);
    public abstract TSubspace ProjectSubspace(TSubspace a, TSubspace b);
    public abstract TSubspace RejectSubspace(TSubspace a, TSubspace b);
    public abstract TSubspace ReflectSubspace(TSubspace a, TSubspace b);
    public abstract TSubspace ReflectInHyperPlane(TSubspace a, RealVector v);
    public abstract TSubspace ProjectOnHyperPlane(TSubspace a, RealVector v);
    public abstract TSubspace Add(TSubspace a, TSubspace b);
    public abstract TSubspace Subtract(TSubspace a, TSubspace b);
    public abstract TSubspace Join(TSubspace a, TSubspace b);
    public abstract TSubspace Meet(TSubspace a, TSubspace b);
    public abstract double[] PrincipalAngles(TSubspace a, TSubspace b);
    public abstract double GeodesicDistance(TSubspace a, TSubspace b);
    public abstract TSubspace Slerp(TSubspace a, TSubspace b, double t);
    public abstract TSubspace KarcherMean(TSubspace[] blades, int maxIterations);
    public abstract double InnerProduct(TBivector a, TBivector b);
    public abstract double NormSquared(TBivector a);
    public abstract TBivector Commutator(TBivector a, TBivector b);
    public abstract TBivector Map(TBivector a, RealMatrix m);
    public abstract RealVector ApplyMatrix(TBivector a, RealVector v);
    public abstract TSimilitude Exp(TBivector a);
    public abstract RealMatrix CayleyRotor(TBivector a);
    public abstract TSubspace[] InvariantSubspaces(TBivector a);
    public abstract TSimilitude Compose(TSimilitude a, TSimilitude b);
    public abstract TSimilitude Inverse(TSimilitude a);
    public abstract TSimilitude WithScalingFactor(TSimilitude a, double s);
    public abstract TSimilitude MapSimilitude(TSimilitude a, TSimilitude b);
    public abstract TBivector Logarithm(TSimilitude a);
    public abstract RealVector MapVector(TSimilitude a, RealVector v);
    public abstract RealMatrix MapColumns(TSimilitude a, RealMatrix m);
    public abstract TSubspace MapSubspace(TSimilitude a, TSubspace b);
    public abstract TBivector MapBivector(TSimilitude a, TBivector b);
    public abstract double InnerProduct(RealVector x, RealVector y);
    public abstract double NormSquared(RealVector x);
}

/// <summary>The classes of one of the quadratic spaces.</summary>
internal sealed class QuadraticSpaceFamily<TSpace, TSubspace, TBivector, TSimilitude>(TSpace space)
    : SpaceFamily<TSubspace, TBivector, TSimilitude>
    where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
    where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
    where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
    where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
{
    public override int Dimensions => space.Dimensions;
    public override bool IsEuclidean => space.IsEuclidean;
    public override bool IsDegenerate => space.IsDegenerate;
    public override bool IsPositiveDefinite => space.IsPositiveDefinite;
    public override bool IsNegativeDefinite => space.IsNegativeDefinite;
    public override NumericalTolerances Tolerances => space.Tolerances;

    public override RealMatrix InverseMetric() => space.GetMetricMatrixInverse();

    public override RealMatrix Basis(TSubspace a) => a.BasisMatrix;
    public override double Weight(TSubspace a) => a.Weight;
    public override RealMatrix Coefficients(TBivector b) => b.CoefficientsMatrix;
    public override RealMatrix Generator(TBivector b) => b.GetIsometryGeneratorMatrix();
    public override double Scale(TSimilitude s) => s.ScalingFactor;
    public override int ReflectionCount(TSimilitude s) => s.ReflectionVectorsMatrix.ColumnCount;
    public override RealMatrix Isometry(TSimilitude s) => s.GetIsometryMatrix();
    public override TSubspace Scalar(double w) => space.Scalar(w);
    public override TSubspace ScalarZero() => space.ScalarZero();
    public override TSubspace Subspace(RealMatrix basis, double w) => space.Subspace(basis, w);
    public override TBivector Bivector(RealMatrix c) => space.BivectorFromCoefficientsMatrix(c);
    public override TSimilitude Similitude(RealMatrix normals, double s) => space.Similitude(normals, s);
    public override TSimilitude SimilitudeFromIsometry(RealMatrix r) => space.SimilitudeFromIsometryMatrix(r, 1);
    public override TBivector OuterProduct(RealVector x, RealVector y) => space.BivectorFromOuterProduct(x, y);
    public override TBivector ToBivector(TSubspace a) => space.BivectorFromSubspace(a);
    public override TSubspace WithWeight(TSubspace a, double w) => a.WithWeight(w);
    public override TSubspace Reverse(TSubspace a) => a.GaReverse();
    public override TSubspace GradeInvolution(TSubspace a) => a.GaGradeInvolution();
    public override TSubspace CliffordConjugate(TSubspace a) => a.GaCliffordConjugate();
    public override TSubspace Inverse(TSubspace a) => a.GaInverse();
    public override double MagnitudeSquared(TSubspace a) => a.MagnitudeSquared();
    public override double Squared(TSubspace a) => a.Squared();
    public override RealVector ToVector(TSubspace a) => a.ToVector();
    public override TSubspace Op(TSubspace a, TSubspace b) => a.GaOp(b);
    public override double InnerProduct(TSubspace a, TSubspace b) => a.InnerProduct(b);
    public override TSubspace LeftContraction(TSubspace a, TSubspace b) => a.LeftContraction(b);
    public override TSubspace RightContraction(TSubspace a, TSubspace b) => a.RightContraction(b);
    public override TSubspace VectorLeftContraction(TSubspace a, RealVector v) => a.VectorLeftContraction(v);
    public override TSubspace VectorRightContraction(TSubspace a, RealVector v) => a.VectorRightContraction(v);
    public override TSubspace Undual(TSubspace a) => a.GaUndual();
    public override TSubspace Dual(TSubspace a) => a.GaDual();
    public override TSubspace HodgeDual(TSubspace a) => a.HodgeDual();
    public override TSubspace HodgeUndual(TSubspace a) => a.HodgeUndual();
    public override TSubspace Complement(TSubspace a) => a.Complement();
    public override TSubspace Map(TSubspace a, RealMatrix m) => a.MapUsing(m);
    public override RealVector ProjectVector(TSubspace a, RealVector v) => a.ProjectVector(v);
    public override TSubspace ProjectSubspace(TSubspace a, TSubspace b) => a.ProjectSubspace(b);
    public override TSubspace RejectSubspace(TSubspace a, TSubspace b) => a.RejectSubspace(b);
    public override TSubspace ReflectSubspace(TSubspace a, TSubspace b) => a.ReflectSubspace(b);
    public override TSubspace ReflectInHyperPlane(TSubspace a, RealVector v) => a.ReflectInHyperPlane(v);
    public override TSubspace ProjectOnHyperPlane(TSubspace a, RealVector v) => a.ProjectOnHyperPlane(v);
    public override TSubspace Add(TSubspace a, TSubspace b) => a.AddSubspace(b);
    public override TSubspace Subtract(TSubspace a, TSubspace b) => a.SubtractSubspace(b);
    public override TSubspace Join(TSubspace a, TSubspace b) => a.Join(b);
    public override TSubspace Meet(TSubspace a, TSubspace b) => a.Meet(b);
    public override double[] PrincipalAngles(TSubspace a, TSubspace b) => a.GetPrincipalAngles(b).ToArray();
    public override double GeodesicDistance(TSubspace a, TSubspace b) => a.GetGeodesicDistance(b);
    public override TSubspace Slerp(TSubspace a, TSubspace b, double t) => a.Slerp(b, t);
    public override TSubspace KarcherMean(TSubspace[] blades, int maxIterations) => blades[0].GetKarcherMean(blades, maxIterations);
    public override double InnerProduct(TBivector a, TBivector b) => a.InnerProduct(b);
    public override double NormSquared(TBivector a) => a.NormSquared();
    public override TBivector Commutator(TBivector a, TBivector b) => a.Commutator(b);
    public override TBivector Map(TBivector a, RealMatrix m) => a.MapUsing(m);
    public override RealVector ApplyMatrix(TBivector a, RealVector v) => a.ApplyMatrix(v);
    public override TSimilitude Exp(TBivector a) => a.Exp();
    public override RealMatrix CayleyRotor(TBivector a) => a.GetCayleyTransformRotor();
    public override TSubspace[] InvariantSubspaces(TBivector a) => a.GetInvariantSubspaces().ToArray();
    public override TSimilitude Compose(TSimilitude a, TSimilitude b) => a.Compose(b);
    public override TSimilitude Inverse(TSimilitude a) => a.GetInverse();
    public override TSimilitude WithScalingFactor(TSimilitude a, double s) => a.WithScalingFactor(s);
    public override TSimilitude MapSimilitude(TSimilitude a, TSimilitude b) => a.MapSimilitude(b);
    public override TBivector Logarithm(TSimilitude a) => a.GetLogarithmBivector();
    public override RealVector MapVector(TSimilitude a, RealVector v) => a.MapVector(v);
    public override RealMatrix MapColumns(TSimilitude a, RealMatrix m) => a.MapColumnVectors(m);
    public override TSubspace MapSubspace(TSimilitude a, TSubspace b) => a.MapSubspace(b);
    public override TBivector MapBivector(TSimilitude a, TBivector b) => a.MapBivector(b);
    public override double InnerProduct(RealVector x, RealVector y) => space.InnerProduct(x, y);
    public override double NormSquared(RealVector x) => space.NormSquared(x);
}

/// <summary>The Grassmann classes.</summary>
internal sealed class GrassmannSpaceFamily(GrassmannSpace space)
    : SpaceFamily<GrassmannSubspace, GrassmannBivector, GrassmannSimilitude>
{
    public override int Dimensions => space.Dimensions;
    public override bool IsEuclidean => true;
    public override bool IsDegenerate => false;
    public override bool IsPositiveDefinite => true;
    public override bool IsNegativeDefinite => false;
    public override NumericalTolerances Tolerances => space.Tolerances;

    public override RealMatrix InverseMetric() => space.GetMetricMatrixInverse();

    public override RealMatrix Basis(GrassmannSubspace a) => a.BasisMatrix;
    public override double Weight(GrassmannSubspace a) => a.Weight;
    public override RealMatrix Coefficients(GrassmannBivector b) => b.CoefficientsMatrix;
    public override RealMatrix Generator(GrassmannBivector b) => b.GetIsometryGeneratorMatrix();
    public override double Scale(GrassmannSimilitude s) => s.ScalingFactor;
    public override int ReflectionCount(GrassmannSimilitude s) => s.Count;
    public override RealMatrix Isometry(GrassmannSimilitude s) => s.GetIsometryMatrix();
    public override GrassmannSubspace Scalar(double w) => space.Scalar(w);
    public override GrassmannSubspace ScalarZero() => space.ScalarZero();
    public override GrassmannSubspace Subspace(RealMatrix basis, double w) => space.Subspace(basis, w);
    public override GrassmannBivector Bivector(RealMatrix c) => space.Bivector(c);
    public override GrassmannSimilitude Similitude(RealMatrix normals, double s) => space.Similitude(normals, s);
    public override GrassmannSimilitude SimilitudeFromIsometry(RealMatrix r) => space.SimilitudeFromIsometryMatrix(r, 1);
    public override GrassmannBivector OuterProduct(RealVector x, RealVector y) => space.BivectorFromOuterProduct(x, y);
    public override GrassmannBivector ToBivector(GrassmannSubspace a) => space.BivectorFromSubspace(a);
    public override GrassmannSubspace WithWeight(GrassmannSubspace a, double w) => a.WithWeight(w);
    public override GrassmannSubspace Reverse(GrassmannSubspace a) => a.GaReverse();
    public override GrassmannSubspace GradeInvolution(GrassmannSubspace a) => a.GaGradeInvolution();
    public override GrassmannSubspace CliffordConjugate(GrassmannSubspace a) => a.GaCliffordConjugate();
    public override GrassmannSubspace Inverse(GrassmannSubspace a) => a.GaInverse();
    public override double MagnitudeSquared(GrassmannSubspace a) => a.MagnitudeSquared();
    public override double Squared(GrassmannSubspace a) => a.Squared();
    public override RealVector ToVector(GrassmannSubspace a) => a.ToVector();
    public override GrassmannSubspace Op(GrassmannSubspace a, GrassmannSubspace b) => a.GaOp(b);
    public override double InnerProduct(GrassmannSubspace a, GrassmannSubspace b) => a.InnerProduct(b);
    public override GrassmannSubspace LeftContraction(GrassmannSubspace a, GrassmannSubspace b) => a.LeftContraction(b);
    public override GrassmannSubspace RightContraction(GrassmannSubspace a, GrassmannSubspace b) => a.RightContraction(b);
    public override GrassmannSubspace VectorLeftContraction(GrassmannSubspace a, RealVector v) => a.VectorLeftContraction(v);
    public override GrassmannSubspace VectorRightContraction(GrassmannSubspace a, RealVector v) => a.VectorRightContraction(v);
    public override GrassmannSubspace Undual(GrassmannSubspace a) => a.GaUndual();
    public override GrassmannSubspace Dual(GrassmannSubspace a) => a.GaDual();
    public override GrassmannSubspace HodgeDual(GrassmannSubspace a) => a.HodgeDual();
    public override GrassmannSubspace HodgeUndual(GrassmannSubspace a) => a.HodgeUndual();
    public override GrassmannSubspace Complement(GrassmannSubspace a) => a.Complement();
    public override GrassmannSubspace Map(GrassmannSubspace a, RealMatrix m) => a.MapUsing(m);
    public override RealVector ProjectVector(GrassmannSubspace a, RealVector v) => a.ProjectVector(v);
    public override GrassmannSubspace ProjectSubspace(GrassmannSubspace a, GrassmannSubspace b) => a.ProjectSubspace(b);
    public override GrassmannSubspace RejectSubspace(GrassmannSubspace a, GrassmannSubspace b) => a.RejectSubspace(b);
    public override GrassmannSubspace ReflectSubspace(GrassmannSubspace a, GrassmannSubspace b) => a.ReflectSubspace(b);
    public override GrassmannSubspace ReflectInHyperPlane(GrassmannSubspace a, RealVector v) => a.ReflectInHyperPlane(v);
    public override GrassmannSubspace ProjectOnHyperPlane(GrassmannSubspace a, RealVector v) => a.ProjectOnHyperPlane(v);
    public override GrassmannSubspace Add(GrassmannSubspace a, GrassmannSubspace b) => a.AddSubspace(b);
    public override GrassmannSubspace Subtract(GrassmannSubspace a, GrassmannSubspace b) => a.SubtractSubspace(b);
    public override GrassmannSubspace Join(GrassmannSubspace a, GrassmannSubspace b) => a.Join(b);
    public override GrassmannSubspace Meet(GrassmannSubspace a, GrassmannSubspace b) => a.Meet(b);
    public override double[] PrincipalAngles(GrassmannSubspace a, GrassmannSubspace b) => a.GetPrincipalAngles(b).ToArray();
    public override double GeodesicDistance(GrassmannSubspace a, GrassmannSubspace b) => a.GetGeodesicDistance(b);
    public override GrassmannSubspace Slerp(GrassmannSubspace a, GrassmannSubspace b, double t) => a.Slerp(b, t);
    public override GrassmannSubspace KarcherMean(GrassmannSubspace[] blades, int maxIterations) => blades[0].GetKarcherMean(blades, maxIterations);
    public override double InnerProduct(GrassmannBivector a, GrassmannBivector b) => a.InnerProduct(b);
    public override double NormSquared(GrassmannBivector a) => a.NormSquared();
    public override GrassmannBivector Commutator(GrassmannBivector a, GrassmannBivector b) => a.Commutator(b);
    public override GrassmannBivector Map(GrassmannBivector a, RealMatrix m) => a.MapUsing(m);
    public override RealVector ApplyMatrix(GrassmannBivector a, RealVector v) => a.ApplyMatrix(v);
    public override GrassmannSimilitude Exp(GrassmannBivector a) => a.Exp();
    public override RealMatrix CayleyRotor(GrassmannBivector a) => a.GetCayleyTransformRotor();
    public override GrassmannSubspace[] InvariantSubspaces(GrassmannBivector a) => a.GetInvariantSubspaces().ToArray();
    public override GrassmannSimilitude Compose(GrassmannSimilitude a, GrassmannSimilitude b) => a.Compose(b);
    public override GrassmannSimilitude Inverse(GrassmannSimilitude a) => a.GetInverse();
    public override GrassmannSimilitude WithScalingFactor(GrassmannSimilitude a, double s) => a.WithScalingFactor(s);
    public override GrassmannSimilitude MapSimilitude(GrassmannSimilitude a, GrassmannSimilitude b) => a.MapSimilitude(b);
    public override GrassmannBivector Logarithm(GrassmannSimilitude a) => a.GetLogarithmBivector();
    public override RealVector MapVector(GrassmannSimilitude a, RealVector v) => a.MapVector(v);
    public override RealMatrix MapColumns(GrassmannSimilitude a, RealMatrix m) => a.MapColumnVectors(m);
    public override GrassmannSubspace MapSubspace(GrassmannSimilitude a, GrassmannSubspace b) => a.MapSubspace(b);
    public override GrassmannBivector MapBivector(GrassmannSimilitude a, GrassmannBivector b) => a.MapBivector(b);
    public override double InnerProduct(RealVector x, RealVector y) => space.InnerProduct(x, y);
    public override double NormSquared(RealVector x) => space.NormSquared(x);
}

using System.Diagnostics;
using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.LinearAlgebra.Angles;
using NuGA.NET.LinearAlgebra.Vectors.Space2D;
using NuGA.NET.LinearAlgebra.Vectors.Space3D;
using NuGA.NET.LinearAlgebra.Vectors.Space4D;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;

namespace NuGA.NET.QuadraticSpaces.Geometry;

using RealVector = Vector<double>;
using RealMatrix = Matrix<double>;

/// <summary>
/// Encoder/decoder for Conformal Geometric Algebra (CGA) blades and versors on a Witt quadratic space
/// Witt(n + 1, 1). Maps between algebraic CGA blades (OPNS/IPNS) and their Euclidean components (kind, weight,
/// attitude, center, squared radius). It is the Witt-layout counterpart of <see cref="CanonicalCGaGeometricSpace"/>, with the
/// same public API and the same orientation conventions.
/// </summary>
/// <remarks>
/// <para>
/// <b>Coordinate layout.</b> The Witt metric has the null pair [[0, 1], [1, 0]] on indices 0, 1 and the Euclidean tail
/// on indices 2 … n+1. The null basis vectors are e₀ = e_o and e₁ = −e_∞ (e_o·e_∞ = −1), so a vector
/// v = (a, b, x) is a·e_o − b·e_∞ + x. A Euclidean point is (1, −½|x|², x), an IPNS sphere is (1, −½(|c|² − ρ²), c),
/// and an IPNS plane n·x = δ is (0, −δ, n). The e_o and e_∞ coefficients are read directly (no e₊/e₋ mixing), and
/// metric products are index swaps with no rounding.
/// </para>
/// <para>
/// <b>Orientation.</b> The Witt pseudoscalar e₀∧e₁∧e₂∧…∧e_{n+1} is exactly the canonical CGA pseudoscalar
/// e₁∧…∧e_n∧e₊∧e₋, so GaDual/GaUndual, the IPNS encoders and every decoded attitude agree with
/// <see cref="CanonicalCGaGeometricSpace"/> sign for sign.
/// </para>
/// <para>
/// All decoding follows Table 14.1 (Dorst, Fontijne, Mann — Geometric Algebra for Computer Science). Classification is
/// based on the two invariants <c>∞ ∧ X</c> and <c>∞ ⌋ X</c>. The PGA versors use planes n + δe_∞, i.e. they live in
/// the CGA_∞ copy of PGA (Hrdina, Návrat, Vašík, Dorst 2021, Prop. 3.5).
/// </para>
/// </remarks>
public partial class WittCGaGeometricSpace
{
    /// <summary>
    /// Creates a CGA space for <paramref name="euclideanDimensions"/> Euclidean dimensions on the Witt space
    /// Witt(n + 1, 1): one null pair (e₀ = e_o, e₁ = −e_∞) followed by n Euclidean coordinates.
    /// </summary>
    public static WittCGaGeometricSpace Create(int euclideanDimensions)
    {
        var minkowskiSpace = WittQuadraticSpace.Minkowski(euclideanDimensions + 2);
        var euclideanSpace = EuclideanQuadraticSpace.Euclidean(euclideanDimensions);

        return new WittCGaGeometricSpace(minkowskiSpace, euclideanSpace);
    }

    /// <summary>Creates the space from its Euclidean dimension or from existing base spaces.</summary>
    public static WittCGaGeometricSpace Create(EuclideanQuadraticSpace euclideanSpaceBase)
    {
        var minkowskiSpace = WittQuadraticSpace.Minkowski(euclideanSpaceBase.Dimensions + 2);

        return new WittCGaGeometricSpace(minkowskiSpace, euclideanSpaceBase);
    }

    /// <summary>Creates the space from its Euclidean dimension or from existing base spaces.</summary>
    public static WittCGaGeometricSpace Create(WittQuadraticSpace minkowskiSpaceBase)
    {
        var euclideanSpace = EuclideanQuadraticSpace.Euclidean(minkowskiSpaceBase.Dimensions - 2);

        return new WittCGaGeometricSpace(minkowskiSpaceBase, euclideanSpace);
    }

    /// <summary>Creates the space from its Euclidean dimension or from existing base spaces.</summary>
    public static WittCGaGeometricSpace Create(WittQuadraticSpace minkowskiSpaceBase, EuclideanQuadraticSpace euclideanSpaceBase)
    {
        return new WittCGaGeometricSpace(minkowskiSpaceBase, euclideanSpaceBase);
    }
    
    
    /// <summary>The Minkowski space with two more dimensions that holds the conformal blades.</summary>
    public WittQuadraticSpace MinkowskiSpaceBase { get; }

    /// <summary>The Euclidean space that is embedded in this space.</summary>
    public EuclideanQuadraticSpace EuclideanSpaceBase { get; }
    
    /// <summary>The numerical tolerances.</summary>
    public NumericalTolerances Tolerances 
        => MinkowskiSpaceBase.Tolerances;


    private readonly RealVector _cgaEoVector;
    private readonly RealVector _cgaEiNegVector;
    private readonly RealVector _cgaEoNegVector;
    private readonly WittSubspace _cgaEi;


    private WittCGaGeometricSpace(WittQuadraticSpace minkowskiSpaceBase, EuclideanQuadraticSpace euclideanSpaceBase)
    {
        ArgumentNullException.ThrowIfNull(minkowskiSpaceBase);
        ArgumentNullException.ThrowIfNull(euclideanSpaceBase);

        // Witt(n + 1, 1) has exactly one null pair (indices 0, 1) and an n-dimensional positive tail (indices 2 … n+1).
        if (minkowskiSpaceBase.NegativeDimensions != 1 || minkowskiSpaceBase.PositiveDimensions < 2)
            throw new InvalidOperationException("The Witt space must have signature (n + 1, 1) with n ≥ 1.");

        if (minkowskiSpaceBase.Dimensions - 2 != euclideanSpaceBase.Dimensions)
            throw new InvalidOperationException("Minkowski space dimensions must be Euclidean dimensions + 2.");

        MinkowskiSpaceBase = minkowskiSpaceBase;
        EuclideanSpaceBase = euclideanSpaceBase;

        var dim = MinkowskiSpaceBase.Dimensions;

        // e_o = e₀
        _cgaEoVector = new DenseVector(dim) { [EoIndex] = 1.0 };
        _cgaEoNegVector = new DenseVector(dim) { [EoIndex] = -1.0 };

        // −e_∞ = e₁
        _cgaEiNegVector = new DenseVector(dim) { [NegEiIndex] = 1.0 };

        _cgaEi = MinkowskiSpaceBase.Vector(new DenseVector(dim) { [NegEiIndex] = -1.0 });
    }


    /// <summary>
    /// Extracts the Euclidean part of a CGA blade (the outermorphism of the projection that drops the e₀, e₁ rows). The
    /// projected columns are re-orthonormalised in the Euclidean metric, with the volume folded into the weight.
    /// </summary>
    public EuclideanSubspace GetCGaEuclideanPart(WittSubspace cgaBlade)
    {
        if (cgaBlade.SubspaceDimensions == 0)
            return EuclideanSpaceBase.Scalar(cgaBlade.Weight);

        var n = EuclideanSpaceBase.Dimensions;
        var k = cgaBlade.SubspaceDimensions;
        var dim = cgaBlade.SpaceDimensions;

        var basis = new DenseMatrix(n, k);
        var src = cgaBlade.BasisValues;
        var dst = basis.Values;

        for (var col = 0; col < k; col++)
            Array.Copy(src, col * dim + EuclideanOffset, dst, col * n, n);

        // The projected basis is generally not orthonormal, so the constructor re-orthonormalises it.
        return EuclideanSpaceBase.Subspace(basis, cgaBlade.Weight, assumeOrthonormal: false);
    }

    /// <summary>The CGA origin vector e_o = e₀.</summary>
    public WittSubspace Eo(double weight = 1d)
    {
        var vec = new DenseVector(MinkowskiSpaceBase.Dimensions) { [EoIndex] = 1.0 };
        return MinkowskiSpaceBase.Vector(vec, weight);
    }

    /// <summary>The CGA infinity vector e_∞ = −e₁.</summary>
    public WittSubspace Ei(double weight = 1d)
    {
        var vec = new DenseVector(MinkowskiSpaceBase.Dimensions) { [NegEiIndex] = -1.0 };
        return MinkowskiSpaceBase.Vector(vec, weight);
    }
    
    /// <summary>The Euclidean pseudoscalar I_E = e₂ ∧ … ∧ e_{n+1}, embedded in the Witt space.</summary>
    public WittSubspace EuclideanPseudoscalar(double weight = 1)
    {
        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        var basis = new DenseMatrix(dim, n);
        for (var i = 0; i < n; i++)
            basis[EuclideanOffset + i, i] = 1.0;

        return MinkowskiSpaceBase.Subspace(basis, weight, assumeOrthonormal: true);
    }
    
    /// <summary>
    /// Embeds a Euclidean blade in the Witt CGA space: its basis is copied into rows 2 … n+1, and the e₀, e₁ rows stay
    /// zero. The weight is kept unless <paramref name="setUnitWeight"/> is true.
    /// </summary>
    public WittSubspace EuclideanSubspace(EuclideanSubspace euclideanDirection, bool setUnitWeight = false)
    {
        ArgumentNullException.ThrowIfNull(euclideanDirection);

        var k = euclideanDirection.SubspaceDimensions;
        var weight = setUnitWeight ? 1 : euclideanDirection.Weight;

        if (k == 0)
            return MinkowskiSpaceBase.Scalar(weight);

        var n = euclideanDirection.SpaceDimensions;
        var dim = MinkowskiSpaceBase.Dimensions;

        var basis = new DenseMatrix(dim, k);
        var src = euclideanDirection.BasisValues;
        var dst = basis.Values;

        for (var col = 0; col < k; col++)
            Array.Copy(src, col * n, dst, col * dim + EuclideanOffset, n);

        return MinkowskiSpaceBase.Subspace(basis, weight, assumeOrthonormal: true);
    }
    
    /// <summary>
    /// Embeds a Euclidean point as the conformal null vector X = e_o + x + ½|x|²·e_∞ = (1, −½|x|², x).
    /// </summary>
    public WittSubspace Point(LinFloat64Vector2D vgaPoint, double weight = 1d)
    {
        var nEuclid = MinkowskiSpaceBase.Dimensions - 2;
        if (vgaPoint.Count != nEuclid)
            throw new ArgumentException($"Point dimension must be {nEuclid} to match the Euclidean subspace of this Minkowski space.");

        ReadOnlySpan<double> x = [(double)vgaPoint.X, (double)vgaPoint.Y];
        return MinkowskiSpaceBase.Vector(ConformalVector(x, 0.0), weight);
    }

    /// <summary>
    /// Embeds a Euclidean point as the conformal null vector X = e_o + x + ½|x|²·e_∞ = (1, −½|x|², x).
    /// </summary>
    public WittSubspace Point(LinFloat64Vector3D vgaPoint, double weight = 1d)
    {
        var nEuclid = MinkowskiSpaceBase.Dimensions - 2;
        if (vgaPoint.Count != nEuclid)
            throw new ArgumentException($"Point dimension must be {nEuclid} to match the Euclidean subspace of this Minkowski space.");

        ReadOnlySpan<double> x = [(double)vgaPoint.X, (double)vgaPoint.Y, (double)vgaPoint.Z];
        return MinkowskiSpaceBase.Vector(ConformalVector(x, 0.0), weight);
    }

    /// <summary>
    /// Embeds a Euclidean point as the conformal null vector X = e_o + x + ½|x|²·e_∞ = (1, −½|x|², x).
    /// </summary>
    public WittSubspace Point(LinFloat64Vector4D vgaPoint, double weight = 1d)
    {
        var nEuclid = MinkowskiSpaceBase.Dimensions - 2;
        if (vgaPoint.Count != nEuclid)
            throw new ArgumentException($"Point dimension must be {nEuclid} to match the Euclidean subspace of this Minkowski space.");

        ReadOnlySpan<double> x = [(double)vgaPoint.X, (double)vgaPoint.Y, (double)vgaPoint.Z, (double)vgaPoint.W];
        return MinkowskiSpaceBase.Vector(ConformalVector(x, 0.0), weight);
    }

    /// <summary>
    /// Embeds a Euclidean point as the conformal null vector X = e_o + x + ½|x|²·e_∞ = (1, −½|x|², x).
    /// </summary>
    public WittSubspace Point(double[] vgaPoint, double weight = 1d)
    {
        ArgumentNullException.ThrowIfNull(vgaPoint);

        var nEuclid = MinkowskiSpaceBase.Dimensions - 2;
        if (vgaPoint.Length != nEuclid)
            throw new ArgumentException($"Point dimension must be {nEuclid} to match the Euclidean subspace of this Minkowski space.");

        return MinkowskiSpaceBase.Vector(ConformalVector(vgaPoint, 0.0), weight);
    }

    /// <summary>
    /// Embeds a Euclidean point as the conformal null vector X = e_o + x + ½|x|²·e_∞ = (1, −½|x|², x).
    /// </summary>
    public WittSubspace Point(RealVector vgaPoint, double weight = 1d)
    {
        ArgumentNullException.ThrowIfNull(vgaPoint);

        var nEuclid = MinkowskiSpaceBase.Dimensions - 2;
        if (vgaPoint.Count != nEuclid)
            throw new ArgumentException($"Point dimension must be {nEuclid} to match the Euclidean subspace of this Minkowski space.");

        return MinkowskiSpaceBase.Vector(ConformalVector(AsReadOnlySpan(vgaPoint), 0.0), weight);
    }

    /// <summary>
    /// IPNS (dual) hypersphere σ = w·(c + e_o + ½(|c|² − ρ²)·e_∞) = w·(1, −½(|c|² − ρ²), c), the set of points X with
    /// X·σ = 0. For a unit weight X·σ = −½(|x − c|² − ρ²), which is positive inside the sphere.
    /// </summary>
    /// <remarks>IpnsHyperSphere(c, ρ², w) = −IpnsRound(c, I_E, ρ², w) = −(OpnsRound(c, I_E, ρ², w))*.</remarks>
    public WittSubspace IpnsHyperSphere(RealVector p, double squaredRadius, double weight = 1d)
    {
        ArgumentNullException.ThrowIfNull(p);

        var nEuclid = MinkowskiSpaceBase.Dimensions - 2;
        if (p.Count != nEuclid)
            throw new ArgumentException($"Point dimension must be {nEuclid} to match the Euclidean subspace of this Minkowski space.", nameof(p));

        if (!double.IsFinite(squaredRadius))
            throw new ArgumentException("Squared radius must be finite.", nameof(squaredRadius));

        return MinkowskiSpaceBase.Vector(ConformalVector(AsReadOnlySpan(p), squaredRadius), weight);
    }

    /// <summary>
    /// IPNS hyperplane π = n + δ·e_∞ = (0, −δ, n), the set of points with n·x = δ.
    /// </summary>
    public WittSubspace IpnsHyperPlane(RealVector normal, double distance, double weight = 1.0)
    {
        ArgumentNullException.ThrowIfNull(normal);

        var dim = MinkowskiSpaceBase.Dimensions;
        var nEuc = dim - 2;

        if (normal.Count != nEuc)
            throw new ArgumentException($"Normal dimension must be {nEuc}.", nameof(normal));

        if (!double.IsFinite(distance))
            throw new ArgumentException("Distance must be finite.", nameof(distance));

        var piVec = new DenseVector(dim);
        WriteIpnsPlaneToSpan(piVec.Values, 0, AsReadOnlySpan(normal), distance, dim);

        return MinkowskiSpaceBase.Vector(piVec, weight);
    }

    
    /// <summary>
    /// The seed S = c + e_o + ½(|c|² + ρ²)·e_∞ = (1, −½(|c|² + ρ²), c) of OPNS rounds (Table 14.1 direct round
    /// T_c[(o + ½ρ²∞) E]).
    /// </summary>
    public WittSubspace OpnsRoundSeed(RealVector p, double squaredRadius, double weight = 1d)
    {
        ArgumentNullException.ThrowIfNull(p);

        var nEuclid = MinkowskiSpaceBase.Dimensions - 2;
        if (p.Count != nEuclid)
            throw new ArgumentException($"Point dimension must be {nEuclid} to match the Euclidean subspace of this Minkowski space.", nameof(p));

        return MinkowskiSpaceBase.Vector(ConformalVector(AsReadOnlySpan(p), -squaredRadius), weight);
    }

    /// <summary>
    /// Direct direction E ∧ e_∞ (Table 14.1: ∞∧X = 0, ∞⌋X = 0).
    /// </summary>
    /// <remarks>
    /// e_∞ = −e₁ has unit Euclidean norm in the Witt layout, so the basis [E | e₁] is already Euclidean-orthonormal and
    /// the sign of e_∞ is folded into the weight.
    /// </remarks>
    public WittSubspace OpnsDirection(EuclideanSubspace attitude, double weight = 1)
    {
        ArgumentNullException.ThrowIfNull(attitude);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;
        var k = attitude.SubspaceDimensions;

        var matrix = new DenseMatrix(dim, k + 1);
        var span = matrix.Values;
        var src = attitude.BasisValues;

        for (var col = 0; col < k; col++)
            Array.Copy(src, col * n, span, col * dim + EuclideanOffset, n);

        span[k * dim + NegEiIndex] = 1.0;

        return MinkowskiSpaceBase.Subspace(matrix, -weight * attitude.Weight, assumeOrthonormal: true);
    }

    /// <summary>
    /// Constructs a Direct Flat (OPNS) from a set of Euclidean points.
    /// <para>Formula: p_1 ∧ p_2 ∧ ... ∧ p_k ∧ e_∞</para>
    /// </summary>
    public WittSubspace OpnsFlat(EuclideanQuadraticSpace euclideanSpaceBase, params RealVector[] points)
    {
        var (attitude, center) = euclideanSpaceBase.GetAffineFlatAttitudeCenter(points);

        return OpnsFlat(center, attitude);
    }

    /// <summary>
    /// Direct flat p ∧ E ∧ e_∞ (Table 14.1: ∞∧X = 0, ∞⌋X ≠ 0).
    /// </summary>
    public WittSubspace OpnsFlat(RealVector center, EuclideanSubspace attitude, double weight = 1)
    {
        ArgumentNullException.ThrowIfNull(center);
        ArgumentNullException.ThrowIfNull(attitude);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;
        var k = attitude.SubspaceDimensions;
        var c = AsReadOnlySpan(center);

        var matrix = new DenseMatrix(dim, k + 2);
        var span = matrix.Values;

        // Col 0: the conformal point of the center.
        WriteConformalToSpan(span, 0, c, 0.0);

        // Col 1 … k: E (the translation T_c is not needed, because e_∞ is a factor of the blade).
        var src = attitude.BasisValues;
        for (var col = 0; col < k; col++)
            Array.Copy(src, col * n, span, (col + 1) * dim + EuclideanOffset, n);

        // Col k+1: e_∞ = −e₁.
        span[(k + 1) * dim + NegEiIndex] = -1.0;

        return MinkowskiSpaceBase.Subspace(matrix, attitude.Weight * weight, assumeOrthonormal: false);
    }

    /// <summary>
    /// Direct tangent p ∧ T_p[E] (Table 14.1: ∞∧X ≠ 0, ∞⌋X ≠ 0, X² = 0).
    /// </summary>
    public WittSubspace OpnsTangent(RealVector center, EuclideanSubspace attitude, double weight = 1)
        => OpnsRound(center, attitude, 0.0, weight);

    /// <summary>
    /// Constructs a Direct Real Round (OPNS) from a set of Euclidean points on its surface.
    /// <para>Internally finds the center, subspace, and radius of the subspace sphere passing through the points</para>
    /// </summary>
    public WittSubspace OpnsRealRound(EuclideanQuadraticSpace euclideanSpaceBase, params RealVector[] points)
    {
        var (attitude, center, radius) = euclideanSpaceBase.GetSubspaceSphere(points);

        return OpnsRound(center, attitude, radius * radius);
    }

    /// <summary>
    /// Constructs a Direct Imaginary Round (OPNS) from a set of Euclidean points on its surface.
    /// <para>Internally finds the center, subspace, and radius of the subspace sphere passing through the points</para>
    /// </summary>
    public WittSubspace OpnsImaginaryRound(EuclideanQuadraticSpace euclideanSpaceBase, params RealVector[] points)
    {
        var (attitude, center, radius) = euclideanSpaceBase.GetSubspaceSphere(points);

        return OpnsRound(center, attitude, -radius * radius);
    }

    /// <summary>
    /// Direct round S ∧ T_c[E], S = c + e_o + ½(|c|² + ρ²)e_∞ (Table 14.1: ∞∧X ≠ 0, ∞⌋X ≠ 0, X² ≠ 0).
    /// </summary>
    public WittSubspace OpnsRound(RealVector center, EuclideanSubspace attitude, double squaredRadius, double weight = 1)
    {
        ArgumentNullException.ThrowIfNull(center);
        ArgumentNullException.ThrowIfNull(attitude);

        var n = EuclideanSpaceBase.Dimensions;
        var (euclidean, weights, infinities, factor) =
            ConformalRoundUtils.CreateBasis(center.ToArray(), attitude, squaredRadius, 1.0, 1.0);

        var matrix = new DenseMatrix(n + 2, infinities.Length);
        for (var j = 0; j < infinities.Length; j++)
        {
            for (var i = 0; i < n; i++) matrix[EuclideanOffset + i, j] = euclidean[i, j];

            matrix[EoIndex, j] = weights[j];
            matrix[NegEiIndex, j] = -infinities[j];
        }

        return MinkowskiSpaceBase.Subspace(matrix, factor * attitude.Weight * weight, assumeOrthonormal: true);
    }
    

    /// <summary>
    /// IPNS Direction: dual of direct direction.
    /// <para>Table 14.1: dual direction.</para>
    /// </summary>
    public WittSubspace IpnsDirection(EuclideanSubspace attitude, double weight = 1.0)
    {
        var n = attitude.SpaceDimensions;
        var sign = n.IsOdd() ? -1 : 1;

        return OpnsDirection(
            attitude.GaDual(sign), 
            weight
        );
    }

    /// <summary>
    /// Constructs a Dual Flat (IPNS) from a set of Euclidean points.
    /// <para>Formula: Dual(p_1 ∧ p_2 ∧ ... ∧ p_k ∧ e_∞)</para>
    /// </summary>
    public WittSubspace IpnsFlat(EuclideanQuadraticSpace euclideanSpaceBase, params RealVector[] points)
    {
        var (attitude, center) = 
            euclideanSpaceBase.GetAffineFlatAttitudeCenter(points);

        return IpnsFlat(center, attitude);

        //var (normal, distance) = euclideanSpace.GetAffineFlatNormalDistance(points);

        //return CGaIpnsFlat(distance, normal);
    }

    /// <summary>
    /// IPNS flat (dual of p ∧ E ∧ e_∞), built as the wedge of the IPNS hyperplanes aᵢ + (c·aᵢ)e_∞ for the basis aᵢ
    /// of E*. Matches Table 14.1 dual flat E* + e_∞ ∧ (c ⌋ E*).
    /// </summary>
    public WittSubspace IpnsFlat(RealVector center, EuclideanSubspace attitude, double weight = 1)
    {
        ArgumentNullException.ThrowIfNull(center);
        ArgumentNullException.ThrowIfNull(attitude);

        // The parity shift from commuting E and o makes this exactly the dual of OpnsFlat(center, attitude).
        var k = attitude.SubspaceDimensions;
        var parity = k.IsEven() ? -1 : 1;
        var attitudeStar = attitude.GaDual(parity);
        var kStar = attitudeStar.SubspaceDimensions;

        if (kStar == 0)
            return MinkowskiSpaceBase.Scalar(weight * attitudeStar.Weight);

        var dim = MinkowskiSpaceBase.Dimensions;
        var matrix = new DenseMatrix(dim, kStar);

        WriteTranslatedBasisToSpan(matrix.Values, 0, attitudeStar, AsReadOnlySpan(center));

        return MinkowskiSpaceBase.Subspace(matrix, attitudeStar.Weight * weight, assumeOrthonormal: false);
    }

    /// <summary>
    /// IPNS flat {x : q₀·x = δ, qᵢ·x = 0 (i &gt; 0)} for the orthonormal basis qᵢ of <paramref name="normal"/>: the
    /// wedge of q₀ + δe_∞ and the planes qᵢ through the origin.
    /// </summary>
    public WittSubspace IpnsFlat(double signedDistance, EuclideanSubspace normal, double weight = 1.0)
    {
        ArgumentNullException.ThrowIfNull(normal);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;
        var k = normal.SubspaceDimensions;

        if (k == 0)
            return MinkowskiSpaceBase.Scalar(weight * normal.Weight);

        var matrix = new DenseMatrix(dim, k);
        var span = matrix.Values;
        var src = normal.BasisValues;

        for (var col = 0; col < k; col++)
            Array.Copy(src, col * n, span, col * dim + EuclideanOffset, n);

        // First column: q₀ + δ·e_∞ = (0, −δ, q₀).
        span[NegEiIndex] = -signedDistance;

        return MinkowskiSpaceBase.Subspace(matrix, normal.Weight * weight, assumeOrthonormal: false);
    }

    /// <summary>
    /// Directly constructs an IPNS Tangent blade from a Euclidean point and an attitude subspace.
    /// <para>Formula: p ∧ E*</para>
    /// </summary>
    public WittSubspace IpnsTangent(RealVector point, EuclideanSubspace attitude, double weight = 1.0)
    {
        return OpnsTangent(
            point,
            attitude.GaDual(-1),
            weight
        );
    }

    /// <summary>
    /// Constructs a Dual Real Round (IPNS) from a set of Euclidean points on its surface.
    /// <para>Internally finds the center, subspace, and radius of the subspace sphere passing through the points</para>
    /// </summary>
    public WittSubspace IpnsRealRound(EuclideanQuadraticSpace euclideanSpaceBase, params RealVector[] points)
    {
        var (attitude, center, radius) = euclideanSpaceBase.GetSubspaceSphere(points);

        return IpnsRound(center, attitude, radius * radius);
    }

    /// <summary>
    /// Constructs a Dual Imaginary Round (IPNS) from a set of Euclidean points on its surface.
    /// <para>Internally finds the center, subspace, and radius of the subspace sphere passing through the points</para>
    /// </summary>
    public WittSubspace IpnsImaginaryRound(EuclideanQuadraticSpace euclideanSpaceBase, params RealVector[] points)
    {
        var (attitude, center, radius) = euclideanSpaceBase.GetSubspaceSphere(points);

        return IpnsRound(center, attitude, -radius * radius);
    }

    /// <summary>
    /// IPNS Round: dual of direct round.
    /// <para>Table 14.1: dual round.</para>
    /// </summary>
    public WittSubspace IpnsRound(RealVector center, EuclideanSubspace attitude, double squaredRadius, double weight = 1.0)
    {
        return OpnsRound(
            center,
            attitude.GaDual(-1),
            -squaredRadius,
            weight
        );
    }
    
    
    /// <summary>
    /// The musical isomorphism e_o ↦ −e_∞, e_∞ ↦ −e_o, Euclidean vectors fixed. In the Witt layout (e₀ = e_o,
    /// e₁ = −e_∞) it is the exact swap e₀ ↔ e₁.
    /// </summary>
    public RealMatrix MusicalIsomorphismMatrix()
    {
        var dim = MinkowskiSpaceBase.Dimensions;
        var matrix = new DenseMatrix(dim, dim);

        matrix[EoIndex, NegEiIndex] = 1.0;
        matrix[NegEiIndex, EoIndex] = 1.0;

        for (var i = EuclideanOffset; i < dim; i++)
            matrix[i, i] = 1.0;

        return matrix;
    }

    /// <summary>
    /// The musical isomorphism as a single reflection in e₀ − e₁ (metric norm −2), which swaps e₀ and e₁ exactly.
    /// </summary>
    public WittSimilitude MusicalIsomorphism()
    {
        var dim = MinkowskiSpaceBase.Dimensions;

        var normals = new DenseMatrix(dim, 1);
        normals[EoIndex, 0] = 1.0;
        normals[NegEiIndex, 0] = -1.0;

        return MinkowskiSpaceBase.Similitude(normals);
    }

    /// <summary>
    /// Translation by a: reflection in the plane â·x = −|a|/2, then in â·x = 0.
    /// </summary>
    public WittSimilitude Translation(RealVector vgaTranslationVector)
    {
        ArgumentNullException.ThrowIfNull(vgaTranslationVector);

        var dim = MinkowskiSpaceBase.Dimensions;
        var aNorm = vgaTranslationVector.L2Norm();

        if (aNorm < Tolerances.Geometric)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var n = dim - 2;
        var direction = new double[n];
        for (var i = 0; i < n; i++)
            direction[i] = vgaTranslationVector[i] / aNorm;

        var normals = new DenseMatrix(dim, 2);
        WriteTranslationReflectionPair(normals.Values, 0, dim, direction, aNorm);

        return MinkowskiSpaceBase.Similitude(normals);
    }

    /// <summary>
    /// Transversion (special conformal map) x ↦ (x + v|x|²)/(1 + 2v·x + |v|²|x|²): reflection in the sphere
    /// v̂ − |v|·e_o = (−|v|, 0, v̂), then in the plane v̂ through the origin.
    /// </summary>
    public WittSimilitude Transversion(RealVector vgaTransversionVector)
    {
        ArgumentNullException.ThrowIfNull(vgaTransversionVector);

        var dim = MinkowskiSpaceBase.Dimensions;
        var vNorm = vgaTransversionVector.L2Norm();

        if (vNorm < Tolerances.Geometric)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var n = dim - 2;
        var normals = new DenseMatrix(dim, 2);
        var values = normals.Values;

        for (var k = 0; k < n; k++)
        {
            var unitVal = vgaTransversionVector[k] / vNorm;
            values[EuclideanOffset + k] = unitVal;          // plane v̂ (applied second)
            values[dim + EuclideanOffset + k] = unitVal;    // sphere v̂ − |v|e_o (applied first)
        }

        values[dim + EoIndex] = -vNorm;

        return MinkowskiSpaceBase.Similitude(normals);
    }

    /// <summary>
    /// Dilation x ↦ c + s(x − c) about <paramref name="center"/>, as reflections in two concentric
    /// spheres.
    /// </summary>
    public WittSimilitude Scaling(RealVector center, double scalingFactor)
    {
        ArgumentNullException.ThrowIfNull(center);

        if (!(scalingFactor > 0.0) || !double.IsFinite(scalingFactor))
            throw new ArgumentException("Scale must be positive and finite.", nameof(scalingFactor));

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (center.Count != n)
            throw new ArgumentException($"Center dimension must match the Euclidean base space ({n}).", nameof(center));

        if (Math.Abs(scalingFactor - 1.0) < Tolerances.Geometric)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var normals = new DenseMatrix(dim, 2);
        WriteDilationReflectionPair(normals.Values, 0, dim, AsReadOnlySpan(center), scalingFactor);

        return MinkowskiSpaceBase.Similitude(normals);
    }
    
    /// <summary>
    /// Dilation x ↦ s·x about the origin, as reflections in spheres at the origin of squared radius 1 (applied first)
    /// and s.
    /// </summary>
    public WittSimilitude Scaling(double scalingFactor)
    {
        if (!(scalingFactor > 0.0) || !double.IsFinite(scalingFactor))
            throw new ArgumentException("Scale must be positive and finite.", nameof(scalingFactor));

        var dim = MinkowskiSpaceBase.Dimensions;

        if (Math.Abs(scalingFactor - 1.0) < Tolerances.Geometric)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var normals = new DenseMatrix(dim, 2);
        WriteDilationReflectionPair(normals.Values, 0, dim, ReadOnlySpan<double>.Empty, scalingFactor);

        return MinkowskiSpaceBase.Similitude(normals);
    }
    
    /// <summary>
    /// Embeds a Euclidean similitude x ↦ s·R·x in CGA. The isometry R is embedded through its reflection normals; the
    /// scale is realised as a dilation about the origin and, for s &lt; 0, a point reflection through the origin.
    /// </summary>
    public WittSimilitude EuclideanSimilitude(EuclideanSimilitude euclideanVersor)
    {
        ArgumentNullException.ThrowIfNull(euclideanVersor);

        var dim = MinkowskiSpaceBase.Dimensions;
        var euclideanNormals = euclideanVersor.ReflectionVectorsMatrix;
        var nEuclid = euclideanNormals.RowCount;
        var k = euclideanNormals.ColumnCount;

        if (nEuclid != dim - 2)
            throw new ArgumentException($"Euclidean versor dimensions ({nEuclid}) do not match the Euclidean subspace dimensions of this CGA space ({dim - 2}).", nameof(euclideanVersor));

        var scale = euclideanVersor.ScalingFactor;
        if (scale == 0.0)
            throw new ArgumentException("A similitude with zero scale has no conformal embedding.", nameof(euclideanVersor));

        var absScale = Math.Abs(scale);
        var needsDilation = Math.Abs(absScale - 1.0) > Tolerances.Geometric;
        var needsInversion = scale < 0.0;

        var colCount = k + (needsDilation ? 2 : 0) + (needsInversion ? 2 : 0);
        if (colCount == 0)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var cgaNormals = new DenseMatrix(dim, colCount);
        var dst = cgaNormals.Values;
        var src = euclideanNormals.Values;

        // Euclidean reflections in rows 2 … n+1. Origin-centred dilation and −I commute with them.
        for (var col = 0; col < k; col++)
            Array.Copy(src, col * nEuclid, dst, col * dim + EuclideanOffset, nEuclid);

        var offset = k * dim;

        if (needsDilation)
        {
            WriteDilationReflectionPair(dst, offset, dim, ReadOnlySpan<double>.Empty, absScale);
            offset += 2 * dim;
        }

        if (needsInversion)
            WriteOriginReflectionPair(dst, offset, dim);

        return MinkowskiSpaceBase.Similitude(cgaNormals);
    }

    /// <summary>
    /// Embeds an n×n Euclidean isometry matrix (acting on rows/columns 2 … n+1; e₀ and e₁ fixed) and factors it into
    /// reflections.
    /// </summary>
    public WittSimilitude EuclideanRotation(RealMatrix euclideanRotation)
    {
        ArgumentNullException.ThrowIfNull(euclideanRotation);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (euclideanRotation.RowCount != n || euclideanRotation.ColumnCount != n)
            throw new ArgumentException("Rotation matrix must match Euclidean dimensions.", nameof(euclideanRotation));

        var matrix = new DenseMatrix(dim, dim);
        matrix[EoIndex, EoIndex] = 1.0;
        matrix[NegEiIndex, NegEiIndex] = 1.0;
        matrix.SetSubMatrix(EuclideanOffset, EuclideanOffset, euclideanRotation);

        return MinkowskiSpaceBase.SimilitudeFromIsometryMatrix(matrix, 1.0);
    }

    /// <summary>
    /// Reflection in the hyperplane through the origin with the given Euclidean normal (versor n).
    /// </summary>
    public WittSimilitude OriginHyperPlaneReflection(RealVector euclideanNormal)
    {
        ArgumentNullException.ThrowIfNull(euclideanNormal);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (euclideanNormal.Count != n)
            throw new ArgumentException($"Normal dimension must be {n}.", nameof(euclideanNormal));

        var normals = new DenseMatrix(dim, 1);
        WriteIpnsPlaneToSpan(normals.Values, 0, AsReadOnlySpan(euclideanNormal), 0.0, dim);

        return MinkowskiSpaceBase.Similitude(normals);
    }

    /// <summary>
    /// Creates an improper conformal transformation representing a reflection in a real\imaginary hypersphere (Spherical Inversion).
    /// Versor: $\sigma = c + o + \frac{1}{2}(c^2 - r^2)\infty$
    /// </summary>
    public WittSimilitude SphericalInversion(RealVector euclideanCenter, double squaredRadius)
    {
        var sphereSubspace = IpnsHyperSphere(euclideanCenter, squaredRadius);
        return new WittSimilitude(MinkowskiSpaceBase, sphereSubspace.BasisMatrix, 1.0);
    }
    
    /// <summary>
    /// Reflection through the origin, x ↦ −x: reflections in e₀ + e₁ (norm +2) and e₀ − e₁ (norm −2), whose product
    /// negates both null coordinates and fixes the Euclidean ones.
    /// </summary>
    public WittSimilitude OriginReflection()
    {
        var dim = MinkowskiSpaceBase.Dimensions;

        var normals = new DenseMatrix(dim, 2);
        WriteOriginReflectionPair(normals.Values, 0, dim);

        return MinkowskiSpaceBase.Similitude(normals);
    }

    /// <summary>
    /// Reflection (inversion) in the circle σ ∩ π, as the product of reflections in a sphere and a hyperplane.
    /// </summary>
    /// <param name="sphereEuclideanCenter">Sphere center c.</param>
    /// <param name="sphereSquaredRadius">Sphere squared radius ρ².</param>
    /// <param name="planeBivector">
    /// The hyperplane, either as an (n−1)-blade (its oriented Euclidean normal is used) or, when n ≠ 2, as a 1-blade
    /// holding the normal. Previously column 0 of an (n−1)-blade was used as the normal, which is a vector IN the plane.
    /// </param>
    /// <param name="planeOriginDistance">Signed distance δ of the plane, n̂·x = δ.</param>
    /// <remarks>The product is a true circle reflection only when the plane passes through c (σ ⟂ π).</remarks>
    public WittSimilitude CircleReflection(
        RealVector sphereEuclideanCenter,
        double sphereSquaredRadius,
        EuclideanSubspace planeBivector,
        double planeOriginDistance)
    {
        ArgumentNullException.ThrowIfNull(sphereEuclideanCenter);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (sphereEuclideanCenter.Count != n)
            throw new ArgumentException($"Center dimension must be {n}.", nameof(sphereEuclideanCenter));

        var unitNormal = GetPlaneUnitNormal(planeBivector);

        var normalsMatrix = new DenseMatrix(dim, 2);
        var span = normalsMatrix.Values;

        WriteIpnsSphereToSpan(span, 0, AsReadOnlySpan(sphereEuclideanCenter), sphereSquaredRadius, dim);
        WriteIpnsPlaneToSpan(span, dim, unitNormal, planeOriginDistance, dim);

        return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
    }

    /// <summary>
    /// Proper conformal map x ↦ s·R(x) + t: R is a rotation by <paramref name="rotationAngle"/> in the oriented plane of
    /// <paramref name="rotationPlaneBivector"/> about the (n−2)-flat through δ·u (u = first plane basis vector,
    /// δ = <paramref name="rotationPlaneOriginDistance"/>), followed by a dilation about the origin and a translation.
    /// </summary>
    public WittSimilitude ScaledRigidBodyMotion(
        double scalingFactor,
        RealVector euclideanTranslationVector,
        EuclideanSubspace rotationPlaneBivector,
        double rotationPlaneOriginDistance,
        LinFloat64PolarAngle rotationAngle)
    {
        ArgumentNullException.ThrowIfNull(euclideanTranslationVector);
        ArgumentNullException.ThrowIfNull(rotationPlaneBivector);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (!(scalingFactor > 0.0) || !double.IsFinite(scalingFactor))
            throw new ArgumentException("Scaling factor must be positive and finite.", nameof(scalingFactor));

        if (euclideanTranslationVector.Count != n)
            throw new ArgumentException($"Translation dimension must be {n}.", nameof(euclideanTranslationVector));

        if (!double.IsFinite(rotationPlaneOriginDistance))
            throw new ArgumentException("Rotation center distance must be finite.", nameof(rotationPlaneOriginDistance));

        var tNorm = euclideanTranslationVector.L2Norm();
        var needsScale = Math.Abs(scalingFactor - 1.0) > Tolerances.Geometric;
        var needsTranslation = tNorm > Tolerances.Geometric;
        var needsRotation = Math.Abs(rotationAngle.RadiansValue) > Tolerances.Geometric &&
                            rotationPlaneBivector.Weight != 0.0;

        if (needsRotation)
        {
            if (rotationPlaneBivector.SubspaceDimensions != 2)
                throw new ArgumentException("The rotation plane must be a grade-2 subspace.", nameof(rotationPlaneBivector));

            if (rotationPlaneBivector.SpaceDimensions != n)
                throw new ArgumentException($"Rotation plane ambient dimension must be {n}.", nameof(rotationPlaneBivector));
        }

        var colCount = (needsTranslation ? 2 : 0) + (needsScale ? 2 : 0) + (needsRotation ? 2 : 0);
        if (colCount == 0)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var normalsMatrix = new DenseMatrix(dim, colCount);
        var span = normalsMatrix.Values;
        var offset = 0;

        // Applied last: translation.
        if (needsTranslation)
        {
            var direction = new double[n];
            for (var i = 0; i < n; i++)
                direction[i] = euclideanTranslationVector[i] / tNorm;

            WriteTranslationReflectionPair(span, offset, dim, direction, tNorm);
            offset += 2 * dim;
        }

        // Then: dilation about the origin.
        if (needsScale)
        {
            WriteDilationReflectionPair(span, offset, dim, ReadOnlySpan<double>.Empty, scalingFactor);
            offset += 2 * dim;
        }

        // Applied first: rotation about the flat through δ·u.
        if (needsRotation)
        {
            var u = AsReadOnlySpan(rotationPlaneBivector.BasisVector(0)).ToArray();
            var v = AsReadOnlySpan(rotationPlaneBivector.BasisVector(1)).ToArray();

            var (cosHalf, sinHalf) = rotationAngle.HalfPolarAngle();
            sinHalf *= Math.Sign(rotationPlaneBivector.Weight);

            var pivot = new double[n];
            for (var i = 0; i < n; i++)
                pivot[i] = rotationPlaneOriginDistance * u[i];

            WriteRotationReflectionPair(span, offset, dim, u, v, cosHalf, sinHalf, pivot);
        }

        return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
    }

    /// <summary>
    /// Hyperbolic (dilation-type) loxodromic transformation with fixed points <paramref name="euclideanSourcePoint"/>
    /// (repelling for f &gt; 0) and <paramref name="euclideanSinkPoint"/> (attracting). It multiplies the Apollonian ratio
    /// |x − a| / |x − b| by e^f.
    /// </summary>
    /// <remarks>
    /// Reflections in two Apollonian spheres of a and b, σ_k = A − k²B (A, B the conformal points): first σ₁ = A − B (the
    /// perpendicular bisector plane), then σ_k ∝ e^(−f/2)·A − e^(f/2)·B.
    /// </remarks>
    public WittSimilitude LoxodromicTransformation(
        RealVector euclideanSourcePoint,
        RealVector euclideanSinkPoint,
        double dilationRotationFactor)
    {
        ArgumentNullException.ThrowIfNull(euclideanSourcePoint);
        ArgumentNullException.ThrowIfNull(euclideanSinkPoint);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (euclideanSourcePoint.Count != n || euclideanSinkPoint.Count != n)
            throw new ArgumentException($"Points must have dimension {n}.");

        if (!double.IsFinite(dilationRotationFactor))
            throw new ArgumentException("Factor must be finite.", nameof(dilationRotationFactor));

        var a = AsReadOnlySpan(euclideanSourcePoint);
        var b = AsReadOnlySpan(euclideanSinkPoint);

        double aSq = 0, bSq = 0, abSq = 0;
        for (var i = 0; i < n; i++)
        {
            aSq += a[i] * a[i];
            bSq += b[i] * b[i];
            var d = a[i] - b[i];
            abSq += d * d;
        }

        if (!(Math.Sqrt(abSq) > Tolerances.Geometric * Math.Max(1.0, Math.Sqrt(Math.Max(aSq, bSq)))))
            throw new ArgumentException("Source and sink points must be distinct.");

        if (Math.Abs(dilationRotationFactor) <= Tolerances.Geometric)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var alpha = Math.Exp(-0.5 * dilationRotationFactor);
        var beta = Math.Exp(0.5 * dilationRotationFactor);

        var normals = new DenseMatrix(dim, 2);
        var span = normals.Values;

        // Conformal point P = (1, −½|p|², p).  Column 0: α·A − β·B.  Column 1 (applied first): A − B.
        span[EoIndex] = alpha - beta;
        span[NegEiIndex] = -0.5 * (alpha * aSq - beta * bSq);
        span[dim + EoIndex] = 0.0;
        span[dim + NegEiIndex] = -0.5 * (aSq - bSq);

        for (var i = 0; i < n; i++)
        {
            span[EuclideanOffset + i] = alpha * a[i] - beta * b[i];
            span[dim + EuclideanOffset + i] = a[i] - b[i];
        }

        return MinkowskiSpaceBase.Similitude(normals);
    }

    /// <summary>
    /// The map x ↦ s·x + d·ŵ: dilation about the origin by <paramref name="scalingFactor"/>, then translation by
    /// <paramref name="translationDist"/> along <paramref name="translationDir"/>. (Previously x ↦ x/s² − d·ŵ.)
    /// </summary>
    public WittSimilitude LoxodromicTransformation(
        RealVector translationDir,
        double translationDist,
        double scalingFactor)
    {
        ArgumentNullException.ThrowIfNull(translationDir);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (translationDir.Count != n)
            throw new ArgumentException($"Direction dimension must be {n}.", nameof(translationDir));

        if (!(scalingFactor > 0.0) || !double.IsFinite(scalingFactor))
            throw new ArgumentException("Scaling factor must be positive and finite.", nameof(scalingFactor));

        if (!double.IsFinite(translationDist))
            throw new ArgumentException("Translation distance must be finite.", nameof(translationDist));

        var needsTranslation = Math.Abs(translationDist) > Tolerances.Geometric;
        var needsScale = Math.Abs(scalingFactor - 1.0) > Tolerances.Geometric;

        var direction = new double[n];
        if (needsTranslation)
        {
            var dirNorm = translationDir.L2Norm();
            if (!(dirNorm > Tolerances.Zero))
                throw new ArgumentException("Translation direction cannot be zero.", nameof(translationDir));

            for (var i = 0; i < n; i++)
                direction[i] = translationDir[i] / dirNorm;
        }

        var colCount = (needsTranslation ? 2 : 0) + (needsScale ? 2 : 0);
        if (colCount == 0)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var normalsMatrix = new DenseMatrix(dim, colCount);
        var span = normalsMatrix.Values;
        var offset = 0;

        if (needsTranslation)
        {
            WriteTranslationReflectionPair(span, offset, dim, direction, translationDist);
            offset += 2 * dim;
        }

        if (needsScale)
            WriteDilationReflectionPair(span, offset, dim, ReadOnlySpan<double>.Empty, scalingFactor);

        return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
    }

    /// <summary>
    /// Rotation by <paramref name="angle"/> around the circle σ ∩ π (generated by the dual circle). Points of the
    /// circle are fixed.
    /// </summary>
    /// <remarks>
    /// The second sphere of the pencil must be cos(θ/2)·σ̂ + sin(θ/2)·π̂ with σ̂, π̂ unit and metric-orthogonal. The
    /// plane π is orthogonalised against σ within the pencil, so any plane that cuts the sphere is accepted.
    /// </remarks>
    public WittSimilitude CircularRotation(
        RealVector sphereEuclideanCenter,
        double sphereSquaredRadius,
        EuclideanSubspace planeBivector,
        double planeOriginDistance,
        LinFloat64PolarAngle angle)
    {
        ArgumentNullException.ThrowIfNull(sphereEuclideanCenter);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (sphereEuclideanCenter.Count != n)
            throw new ArgumentException($"Center dimension must be {n}.", nameof(sphereEuclideanCenter));

        var sphere = new double[dim];
        WriteIpnsSphereToSpan(sphere, 0, AsReadOnlySpan(sphereEuclideanCenter), sphereSquaredRadius, dim);

        var plane = new double[dim];
        WriteIpnsPlaneToSpan(plane, 0, GetPlaneUnitNormal(planeBivector), planeOriginDistance, dim);

        return CircularRotationCore(sphere, plane, angle);
    }
    
    /// <summary>
    /// Rotation by <paramref name="rotationAngle"/> around the circle of radius <paramref name="radius"/> centred at
    /// <paramref name="centerEuclidean"/>, lying in the hyperplane through the center with normal
    /// <paramref name="rotationPlaneNormal"/> (any non-zero length). Points of the circle are fixed.
    /// </summary>
    public WittSimilitude CircularRotation(
        RealVector centerEuclidean,
        double radius,
        RealVector rotationPlaneNormal,
        LinFloat64PolarAngle rotationAngle)
    {
        ArgumentNullException.ThrowIfNull(centerEuclidean);
        ArgumentNullException.ThrowIfNull(rotationPlaneNormal);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (centerEuclidean.Count != n || rotationPlaneNormal.Count != n)
            throw new ArgumentException($"Center and normal must have dimension {n}.");

        if (!(Math.Abs(radius) > Tolerances.Zero) || !double.IsFinite(radius))
            throw new ArgumentException("Radius must be non-zero and finite.", nameof(radius));

        var center = AsReadOnlySpan(centerEuclidean);

        var normNorm = rotationPlaneNormal.L2Norm();
        if (!(normNorm > Tolerances.Zero))
            throw new ArgumentException("Plane normal cannot be zero.", nameof(rotationPlaneNormal));

        var unitNormal = new double[n];
        var distance = 0.0;
        for (var i = 0; i < n; i++)
        {
            unitNormal[i] = rotationPlaneNormal[i] / normNorm;
            distance += unitNormal[i] * center[i];
        }

        var sphere = new double[dim];
        WriteIpnsSphereToSpan(sphere, 0, center, radius * radius, dim);

        var plane = new double[dim];
        WriteIpnsPlaneToSpan(plane, 0, unitNormal, distance, dim);

        return CircularRotationCore(sphere, plane, rotationAngle);
    }

    #region General CGA Reflections

    /// <summary>
    /// Reflection in the hyperplane n·x = d (normal not necessarily unit), versor n + d·e_∞ = (0, −d, n).
    /// </summary>
    public WittSimilitude HyperPlaneReflection(RealVector euclideanNormal, double originDistance)
    {
        ArgumentNullException.ThrowIfNull(euclideanNormal);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (euclideanNormal.Count != n)
            throw new ArgumentException($"Normal dimension must be {n}.", nameof(euclideanNormal));

        var normals = new DenseMatrix(dim, 1);
        WriteIpnsPlaneToSpan(normals.Values, 0, AsReadOnlySpan(euclideanNormal), originDistance, dim);

        return MinkowskiSpaceBase.Similitude(normals);
    }

    /// <summary>
    /// Point reflection x ↦ 2p − x, as reflections in the n coordinate hyperplanes through p, eᵢ + pᵢe_∞.
    /// </summary>
    public WittSimilitude PointReflection(RealVector euclideanPoint)
    {
        ArgumentNullException.ThrowIfNull(euclideanPoint);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (euclideanPoint.Count != n)
            throw new ArgumentException($"Point dimension must be {n}.", nameof(euclideanPoint));

        var normals = new DenseMatrix(dim, n);
        var span = normals.Values;

        for (var i = 0; i < n; i++)
        {
            var offset = i * dim;
            span[offset + EuclideanOffset + i] = 1.0;
            span[offset + NegEiIndex] = -euclideanPoint[i];
        }

        return MinkowskiSpaceBase.Similitude(normals);
    }

    #endregion

    #region Dilation & Translation

    /// <summary>
    /// Dilation x ↦ c + α·(x − c) about an arbitrary center, as reflections in two concentric spheres.
    /// </summary>
    /// <remarks>
    /// The pair is written by <see cref="WriteDilationReflectionPair"/>, the same helper that the
    /// EuclideanSimilitude embedding and <see cref="ScaledRigidBodyMotion"/> use.
    /// </remarks>
    /// <param name="alpha">The uniform scale factor (positive and finite).</param>
    /// <param name="euclideanCenter">The center of dilation.</param>
    public WittSimilitude Dilation(double alpha, RealVector euclideanCenter)
    {
        ArgumentNullException.ThrowIfNull(euclideanCenter);

        if (!(alpha > 0.0) || !double.IsFinite(alpha))
            throw new ArgumentException("Scale must be positive and finite.", nameof(alpha));

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (euclideanCenter.Count != n)
            throw new ArgumentException($"Center dimension must be {n}.", nameof(euclideanCenter));

        if (Math.Abs(alpha - 1.0) < Tolerances.Geometric)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var normalsMatrix = new DenseMatrix(dim, 2);
        WriteDilationReflectionPair(normalsMatrix.Values, 0, dim, AsReadOnlySpan(euclideanCenter), alpha);

        return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
    }

    /// <summary>
    /// Creates a CGA Translation versor map that translates <paramref name="fromPoint"/> to <paramref name="toPoint"/>.
    /// </summary>
    public WittSimilitude TranslationFromPoints(RealVector fromPoint, RealVector toPoint)
    {
        var n = MinkowskiSpaceBase.Dimensions - 2;
        if (fromPoint.Count != n || toPoint.Count != n)
            throw new ArgumentException($"Points must have dimension {n}.");

        return Translation(toPoint - fromPoint);
    }

    #endregion

    #region General nD Rotations
    
    /// <summary>
    /// Rotation in the plane spanned by the oriented 2-blade <paramref name="planeBivector"/> (u → v for a positive
    /// angle when the weight is positive). Works in any dimension n ≥ 2.
    /// </summary>
    public WittSimilitude EuclideanRotationFromPlaneAngle(EuclideanSubspace planeBivector, LinFloat64PolarAngle angle)
    {
        ArgumentNullException.ThrowIfNull(planeBivector);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (planeBivector.SubspaceDimensions != 2)
            throw new ArgumentException("The subspace must be a 2D plane (grade 2).", nameof(planeBivector));

        if (planeBivector.SpaceDimensions != n)
            throw new ArgumentException($"Plane ambient dimension must be {n}.", nameof(planeBivector));

        var orientationSign = Math.Sign(planeBivector.Weight);
        if (orientationSign == 0 || Math.Abs(angle.RadiansValue) < Tolerances.Geometric)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var u = AsReadOnlySpan(planeBivector.BasisVector(0));
        var v = AsReadOnlySpan(planeBivector.BasisVector(1));

        var (cosHalf, sinHalf) = angle.HalfPolarAngle();
        sinHalf *= orientationSign;

        var normalsMatrix = new DenseMatrix(dim, 2);
        WriteRotationReflectionPair(normalsMatrix.Values, 0, dim, u, v, cosHalf, sinHalf, ReadOnlySpan<double>.Empty);

        return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
    }

    /// <summary>
    /// Rotation by <paramref name="angle"/> in the plane of <paramref name="u"/> and <paramref name="v"/>, taking u
    /// towards v. The pair is always Gram–Schmidt orthonormalised.
    /// </summary>
    public WittSimilitude EuclideanRotationFromPlaneAngle(RealVector u, RealVector v, LinFloat64PolarAngle angle)
    {
        ArgumentNullException.ThrowIfNull(u);
        ArgumentNullException.ThrowIfNull(v);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (u.Count != n || v.Count != n)
            throw new ArgumentException($"Vectors must have dimension {n}.");

        if (Math.Abs(angle.RadiansValue) < Tolerances.Geometric)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var uNorm = u.L2Norm();
        if (!(uNorm > Tolerances.Zero))
            throw new ArgumentException("Vectors must span a 2D plane.", nameof(u));

        var uh = new double[n];
        var vh = new double[n];
        var dot = 0.0;
        for (var i = 0; i < n; i++)
        {
            uh[i] = u[i] / uNorm;
            dot += uh[i] * v[i];
        }

        var vNormSq = 0.0;
        for (var i = 0; i < n; i++)
        {
            vh[i] = v[i] - dot * uh[i];
            vNormSq += vh[i] * vh[i];
        }

        var vNorm = Math.Sqrt(vNormSq);
        if (!(vNorm > Tolerances.Geometric * Math.Max(1.0, v.L2Norm())))
            throw new ArgumentException("Vectors must span a 2D plane.", nameof(v));

        for (var i = 0; i < n; i++)
            vh[i] /= vNorm;

        var (cosHalf, sinHalf) = angle.HalfPolarAngle();

        var normalsMatrix = new DenseMatrix(dim, 2);
        WriteRotationReflectionPair(normalsMatrix.Values, 0, dim, uh, vh, cosHalf, sinHalf, ReadOnlySpan<double>.Empty);

        return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
    }

    #endregion

    #region 2D/3D Specializations

    /// <summary>
    /// Counter-clockwise rotation about the origin in 2D.
    /// </summary>
    public WittSimilitude EuclideanRotation2D(LinFloat64PolarAngle angle)
    {
        var dim = MinkowskiSpaceBase.Dimensions;

        if (dim - 2 != 2)
            throw new InvalidOperationException("This method is only valid for 2D Euclidean spaces.");

        if (Math.Abs(angle.RadiansValue) < Tolerances.Geometric)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var (cosHalf, sinHalf) = angle.HalfPolarAngle();

        var normalsMatrix = new DenseMatrix(dim, 2);
        WriteRotationReflectionPair(normalsMatrix.Values, 0, dim, [1.0, 0.0], [0.0, 1.0], cosHalf, sinHalf, ReadOnlySpan<double>.Empty);

        return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
    }

    /// <summary>
    /// Counter-clockwise rotation about an arbitrary point in 2D.
    /// </summary>
    public WittSimilitude EuclideanRotationAroundPoint2D(ILinFloat64Vector2D euclideanPoint, LinFloat64PolarAngle angle)
    {
        var dim = MinkowskiSpaceBase.Dimensions;

        if (dim - 2 != 2)
            throw new InvalidOperationException("This method is only valid for 2D Euclidean spaces.");

        if (Math.Abs(angle.RadiansValue) < Tolerances.Geometric)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var (cosHalf, sinHalf) = angle.HalfPolarAngle();
        double pX = euclideanPoint.X;
        double pY = euclideanPoint.Y;

        var normalsMatrix = new DenseMatrix(dim, 2);
        WriteRotationReflectionPair(normalsMatrix.Values, 0, dim, [1.0, 0.0], [0.0, 1.0], cosHalf, sinHalf, [pX, pY]);

        return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
    }

    /// <summary>
    /// Right-handed rotation about an axis through the origin in 3D.
    /// </summary>
    public WittSimilitude EuclideanRotation3D(ILinFloat64Vector3D axisDirection, LinFloat64PolarAngle angle)
    {
        var dim = MinkowskiSpaceBase.Dimensions;

        if (dim - 2 != 3)
            throw new InvalidOperationException("This method is only valid for 3D Euclidean spaces.");

        if (Math.Abs(angle.RadiansValue) < Tolerances.Geometric)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var (_, u, v) = GetAxisFrame3D(axisDirection);
        var (cosHalf, sinHalf) = angle.HalfPolarAngle();

        var normalsMatrix = new DenseMatrix(dim, 2);
        WriteRotationReflectionPair3D(normalsMatrix.Values, 0, dim, u, v, cosHalf, sinHalf, 0.0, 0.0);

        return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
    }

    /// <summary>
    /// Right-handed rotation about an arbitrary axis in 3D.
    /// </summary>
    public WittSimilitude EuclideanRotationAroundAxis3D(ILinFloat64Vector3D euclideanPoint, ILinFloat64Vector3D axisDirection, LinFloat64PolarAngle angle)
    {
        var dim = MinkowskiSpaceBase.Dimensions;

        if (dim - 2 != 3)
            throw new InvalidOperationException("This method is only valid for 3D Euclidean spaces.");

        if (Math.Abs(angle.RadiansValue) < Tolerances.Geometric)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var (_, u, v) = GetAxisFrame3D(axisDirection);
        var (cosHalf, sinHalf) = angle.HalfPolarAngle();

        double uDotP = euclideanPoint.VectorDot(u);
        double vDotP = euclideanPoint.VectorDot(v);

        var normalsMatrix = new DenseMatrix(dim, 2);
        WriteRotationReflectionPair3D(normalsMatrix.Values, 0, dim, u, v, cosHalf, sinHalf, uDotP, vDotP);

        return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
    }

    /// <summary>
    /// Right-handed rotation about an axis through the origin in 3D (same map as <see cref="EuclideanRotation3D"/>).
    /// </summary>
    public WittSimilitude EuclideanRotationFromAxisAngle3D(ILinFloat64Vector3D axis, LinFloat64PolarAngle angle)
        => EuclideanRotation3D(axis, angle);

    /// <summary>
    /// Screw motion in 3D: right-handed rotation about the axis plus translation by
    /// <paramref name="translationDistance"/> along the axis direction.
    /// </summary>
    public WittSimilitude ScrewMotion3D(ILinFloat64Vector3D euclideanAxisPoint, ILinFloat64Vector3D axisDirection, LinFloat64PolarAngle rotationAngle, double translationDistance)
    {
        var dim = MinkowskiSpaceBase.Dimensions;

        if (dim - 2 != 3)
            throw new InvalidOperationException("Screw motion is only valid for 3D Euclidean spaces.");

        var needsRotation = Math.Abs(rotationAngle.RadiansValue) > Tolerances.Geometric;
        var needsTranslation = Math.Abs(translationDistance) > Tolerances.Geometric;

        if (!needsRotation && !needsTranslation)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var (d, u, v) = GetAxisFrame3D(axisDirection);

        var colCount = (needsRotation ? 2 : 0) + (needsTranslation ? 2 : 0);
        var normalsMatrix = new DenseMatrix(dim, colCount);
        var span = normalsMatrix.Values;
        var offset = 0;

        // Rotation about the axis and translation along it commute, so the order of the two pairs is immaterial.
        if (needsRotation)
        {
            var (cosHalf, sinHalf) = rotationAngle.HalfPolarAngle();
            double uDotP = euclideanAxisPoint.VectorDot(u);
            double vDotP = euclideanAxisPoint.VectorDot(v);

            WriteRotationReflectionPair3D(span, offset, dim, u, v, cosHalf, sinHalf, uDotP, vDotP);
            offset += 2 * dim;
        }

        if (needsTranslation)
            WriteTranslationReflectionPair(span, offset, dim, [d[0], d[1], d[2]], translationDistance);

        return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
    }
    
    /// <summary>
    /// Right-handed rotation about an axis through the origin in 3D, from a quaternion q = (cos θ/2, −sin θ/2·â).
    /// Non-unit quaternions are accepted; q and −q give the same rotation.
    /// </summary>
    /// <remarks>
    /// This is the convention of <see cref="LinFloat64Quaternion"/>, x ↦ q̃·x·q, so the result is the same map as
    /// <see cref="LinFloat64Quaternion.RotateVector(ILinFloat64Vector3D)"/>.
    /// The angle and axis are θ = 2·atan2(|v|, w) and â = −v/|v|, where v is the vector
    /// part of q, and the versor is the minimal pair of reflections from <see cref="EuclideanRotation3D"/>.
    /// </remarks>
    public WittSimilitude EuclideanRotationFromQuaternion3D(LinFloat64Quaternion quaternion)
    {
        if (MinkowskiSpaceBase.Dimensions - 2 != 3)
            throw new InvalidOperationException("This method is only valid for 3D Euclidean spaces.");

        double w = quaternion.Scalar;
        double x = quaternion.ScalarI;
        double y = quaternion.ScalarJ;
        double z = quaternion.ScalarK;

        if (!double.IsFinite(w) || !double.IsFinite(x) || !double.IsFinite(y) || !double.IsFinite(z))
            throw new ArgumentException("Quaternion components must be finite.", nameof(quaternion));

        var vNorm = Math.Sqrt(x * x + y * y + z * z);
        var qNorm = Math.Sqrt(w * w + vNorm * vNorm);

        if (!(qNorm > Tolerances.Zero))
            throw new ArgumentException("Quaternion cannot be zero.", nameof(quaternion));

        // A pure scalar quaternion is the identity rotation.
        if (vNorm == 0.0)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(MinkowskiSpaceBase.Dimensions, 0));

        // atan2 keeps small angles accurate (no acos of a value near 1).
        var radians = 2.0 * Math.Atan2(vNorm, w);
        var axis = LinFloat64Vector3D.Create(-x / vNorm, -y / vNorm, -z / vNorm);

        return EuclideanRotation3D(axis, LinFloat64PolarAngle.FromRadians(radians));
    }

    /// <summary>
    /// Creates a CGA Motor (rigid body transformation) from a 3D dual quaternion.
    /// The real part encodes rotation; the dual part encodes translation.
    /// </summary>
    /// <remarks>
    /// For a dual quaternion q = r + ε·d representing a rigid motion,
    /// the translation vector is t = 2·d·r̃ where r̃ is the quaternion conjugate of r.
    /// </remarks>
    public WittSimilitude MotorFromDualQuaternion3D(in LinFloat64DualQuaternion dualQuaternion)
    {
        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (n != 3)
            throw new InvalidOperationException("This method is only valid for 3D Euclidean spaces.");

        // The real part acts by r·v·r̃. GetRotation() returns its conjugate, which is the same rotation in the convention
        // q̃·v·q of LinFloat64Quaternion.
        var r = dualQuaternion.GetRotation();

        // GetTranslation() natively extracts t = 2 * d * conjugate(r)
        var t = dualQuaternion.GetTranslation();

        var translation = 
            RealVector.Build.DenseOfArray([t.X, t.Y, t.Z]);

        // Map the components from LinFloat64Quaternion (Scalar = w, ScalarI = x, ScalarJ = y, ScalarK = z)
        var rotation = 
            EuclideanRotationFromQuaternion3D(r);

        // Motor = Translation ∘ Rotation  (rotation applied first, then translation)
        return Translation(translation).Compose(rotation);
    }

    #endregion

    #region PGA (CGA_∞ copy of PGA) Versors

    /// <summary>The translation by a Euclidean vector.</summary>
    public WittSimilitude PGaTranslation(RealVector pgaTranslationVector)
        => Translation(pgaTranslationVector);

    /// <summary>The reflection in the hyperplane n·x = d.</summary>
    public WittSimilitude PGaHyperPlaneReflection(RealVector euclideanNormal, double originDistance)
        => HyperPlaneReflection(euclideanNormal, originDistance);

    /// <summary>The rotation of the plane around a point.</summary>
    public WittSimilitude PGaEuclideanRotationAroundPoint2D(ILinFloat64Vector2D euclideanPoint, LinFloat64PolarAngle angle)
        => EuclideanRotationAroundPoint2D(euclideanPoint, angle);

    /// <summary>The right-handed rotation around an axis in 3D.</summary>
    public WittSimilitude PGaEuclideanRotationAroundAxis3D(ILinFloat64Vector3D euclideanPoint, ILinFloat64Vector3D axisDirection, LinFloat64PolarAngle angle)
        => EuclideanRotationAroundAxis3D(euclideanPoint, axisDirection, angle);

    /// <summary>The right-handed rotation around an axis in 3D, followed by a translation along the axis.</summary>
    public WittSimilitude PGaScrewMotion3D(ILinFloat64Vector3D euclideanAxisPoint, ILinFloat64Vector3D axisDirection, LinFloat64PolarAngle rotationAngle, double translationDistance)
        => ScrewMotion3D(euclideanAxisPoint, axisDirection, rotationAngle, translationDistance);

    /// <summary>
    /// Embeds a Euclidean rotation matrix as a PGA (CGA_∞) rotation versor about the origin; e₀ and e₁ are fixed.
    /// </summary>
    public WittSimilitude PGaEuclideanRotation(RealMatrix euclideanRotation)
        => EuclideanRotation(euclideanRotation);

    /// <summary>
    /// Pure Euclidean rotations about the origin are the same versor in CGA and in its PGA subalgebra
    /// (Hrdina et al. 2021, Prop. 3.5), so this delegates to <see cref="EuclideanRotationFromQuaternion3D"/>.
    /// </summary>
    public WittSimilitude PGaEuclideanRotationFromQuaternion3D(LinFloat64Quaternion quaternion)
        => EuclideanRotationFromQuaternion3D(quaternion);

    /// <summary>
    /// Creates a PGA Motor (rigid body transformation) from a 3D dual quaternion.
    /// </summary>
    public WittSimilitude PGaMotorFromDualQuaternion3D(in LinFloat64DualQuaternion dualQuaternion)
    {
        var r = dualQuaternion.GetRotation();
        var t = dualQuaternion.GetTranslation();
        
        var translation = t.ToMathNetVector();
        var rotation = PGaEuclideanRotationFromQuaternion3D(r);
        
        // Note: Translation Compose Rotation applies rotation first, then translation.
        return PGaTranslation(translation).Compose(rotation);
    }

    /// <summary>The reflection in a point, x ↦ 2p − x.</summary>
    public WittSimilitude PGaPointReflection(RealVector euclideanPoint)
        => PointReflection(euclideanPoint);

    /// <summary>
    /// Half-turn about a line in 3D: reflections in two orthogonal planes that contain the line.
    /// </summary>
    public WittSimilitude PGaLineReflection3D(ILinFloat64Vector3D pointOnLine, ILinFloat64Vector3D lineDirection)
    {
        var dim = MinkowskiSpaceBase.Dimensions;

        if (dim - 2 != 3)
            throw new InvalidOperationException("Line reflection is only valid for 3D Euclidean spaces.");

        var (_, u, v) = GetAxisFrame3D(lineDirection);
        double uDotP = pointOnLine.VectorDot(u);
        double vDotP = pointOnLine.VectorDot(v);

        // A rotation by π: cos(π/2) = 0, sin(π/2) = 1, written exactly.
        var normalsMatrix = new DenseMatrix(dim, 2);
        WriteRotationReflectionPair3D(normalsMatrix.Values, 0, dim, u, v, 0.0, 1.0, uDotP, vDotP);

        return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
    }

    /// <summary>
    /// Glide reflection: reflection in the plane n·x = δ combined with a translation parallel to it.
    /// </summary>
    public WittSimilitude PGaGlideReflection(RealVector euclideanNormal, double originDistance, RealVector translationVector)
    {
        ArgumentNullException.ThrowIfNull(euclideanNormal);
        ArgumentNullException.ThrowIfNull(translationVector);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (euclideanNormal.Count != n || translationVector.Count != n)
            throw new ArgumentException($"Vectors must have dimension {n}.");

        var nNorm = euclideanNormal.L2Norm();
        if (!(nNorm > Tolerances.Zero))
            throw new ArgumentException("Plane normal cannot be zero.", nameof(euclideanNormal));

        var tNorm = translationVector.L2Norm();
        if (tNorm <= Tolerances.Geometric)
            return HyperPlaneReflection(euclideanNormal, originDistance);

        if (Math.Abs(euclideanNormal.DotProduct(translationVector)) > Tolerances.Geometric * nNorm * tNorm)
            throw new ArgumentException("Translation vector must be orthogonal to the plane normal for a glide reflection.", nameof(translationVector));

        var normals = new DenseMatrix(dim, 3);
        var span = normals.Values;

        // Plane n + δ·e_∞; it commutes with the parallel translation.
        WriteIpnsPlaneToSpan(span, 0, AsReadOnlySpan(euclideanNormal), originDistance, dim);

        var direction = new double[n];
        for (var i = 0; i < n; i++)
            direction[i] = translationVector[i] / tNorm;

        WriteTranslationReflectionPair(span, dim, dim, direction, tNorm);

        return MinkowskiSpaceBase.Similitude(normals);
    }

    /// <summary>
    /// Motor that maps the oriented plane A (n_A·x = d_A) onto the oriented plane B (n_B·x = d_B). Normals need not be
    /// unit. Generic case: reflect in A, then in the bisector of A and B. Antiparallel case: half-turn about a line in
    /// the mid-plane.
    /// </summary>
    public WittSimilitude PGaMotorToAlignPlanes(RealVector normalA, double distA, RealVector normalB, double distB)
    {
        ArgumentNullException.ThrowIfNull(normalA);
        ArgumentNullException.ThrowIfNull(normalB);

        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;

        if (normalA.Count != n || normalB.Count != n)
            throw new ArgumentException($"Normals must have dimension {n}.");

        var normA = normalA.L2Norm();
        var normB = normalB.L2Norm();
        if (!(normA > Tolerances.Zero) || !(normB > Tolerances.Zero))
            throw new ArgumentException("Plane normals cannot be zero.");

        var nA = new double[n];
        var nB = new double[n];
        var bis = new double[n];
        var bisNormSq = 0.0;
        for (var i = 0; i < n; i++)
        {
            nA[i] = normalA[i] / normA;
            nB[i] = normalB[i] / normB;
            bis[i] = nA[i] + nB[i];
            bisNormSq += bis[i] * bis[i];
        }

        var deltaA = distA / normA;
        var deltaB = distB / normB;
        var bisNorm = Math.Sqrt(bisNormSq);

        var normalsMatrix = new DenseMatrix(dim, 2);
        var span = normalsMatrix.Values;

        if (bisNorm > Tolerances.Geometric)
        {
            // Column 1 (applied first): plane A.  Column 0: bisector (n̂_A + n̂_B)·x = δ_A + δ_B, normalised.
            for (var i = 0; i < n; i++)
                bis[i] /= bisNorm;

            WriteIpnsPlaneToSpan(span, 0, bis, (deltaA + deltaB) / bisNorm, dim);
            WriteIpnsPlaneToSpan(span, dim, nA, deltaA, dim);

            return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
        }

        // Antiparallel: B is n̂_A·x = −δ_B. The mid-plane is n̂_A·x = (δ_A − δ_B)/2.
        var midDistance = 0.5 * (deltaA - deltaB);

        if (n == 1)
        {
            // No room for a half-turn: translate A onto B (as sets).
            WriteIpnsPlaneToSpan(span, 0, nA, midDistance, dim);
            WriteIpnsPlaneToSpan(span, dim, nA, deltaA, dim);

            return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
        }

        // Plane through the origin orthogonal to n̂_A; with the mid-plane it gives a half-turn that maps n̂_A to −n̂_A.
        var tangent = new double[n];
        var maxIndex = 0;
        for (var i = 1; i < n; i++)
            if (Math.Abs(nA[i]) > Math.Abs(nA[maxIndex]))
                maxIndex = i;

        tangent[(maxIndex + 1) % n] = 1.0;
        var proj = nA[(maxIndex + 1) % n];
        var tNormSq = 0.0;
        for (var i = 0; i < n; i++)
        {
            tangent[i] -= proj * nA[i];
            tNormSq += tangent[i] * tangent[i];
        }

        var tNorm = Math.Sqrt(tNormSq);
        for (var i = 0; i < n; i++)
            tangent[i] /= tNorm;

        WriteIpnsPlaneToSpan(span, 0, nA, midDistance, dim);
        WriteIpnsPlaneToSpan(span, dim, tangent, 0.0, dim);

        return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
    }

    /// <summary>
    /// Creates a PGA Rotation versor map from a 3D axis-angle specification.
    /// The rotation axis passes through the origin.
    /// </summary>
    public WittSimilitude PGaEuclideanRotationFromAxisAngle3D(ILinFloat64Vector3D axis, LinFloat64PolarAngle angle)
    {
        // Rotation around the origin is identical in PGA and CGA.
        return EuclideanRotationFromAxisAngle3D(axis, angle);
    }

    /// <summary>A rotation followed by a translation. It is the scaled rigid motion with scale 1.</summary>
    public WittSimilitude PGaRigidBodyMotion(
        RealVector euclideanTranslationVector,
        EuclideanSubspace rotationPlaneBivector,
        double rotationPlaneOriginDistance,
        LinFloat64PolarAngle rotationAngle)
        => ScaledRigidBodyMotion(1.0, euclideanTranslationVector, rotationPlaneBivector, rotationPlaneOriginDistance, rotationAngle);

    /// <summary>
    /// Creates a PGA Translation versor map that translates <paramref name="fromPoint"/> to <paramref name="toPoint"/>.
    /// </summary>
    public WittSimilitude PGaTranslationFromPoints(RealVector fromPoint, RealVector toPoint)
    {
        var n = MinkowskiSpaceBase.Dimensions - 2;
        if (fromPoint.Count != n || toPoint.Count != n)
            throw new ArgumentException($"Points must have dimension {n}.");

        return PGaTranslation(toPoint - fromPoint);
    }

    /// <summary>
    /// Creates a PGA Rotation versor map for a rotation in the specified 2D Euclidean plane by the given angle.
    /// </summary>
    public WittSimilitude PGaEuclideanRotationFromPlaneAngle(EuclideanSubspace planeBivector, LinFloat64PolarAngle angle)
    {
        return EuclideanRotationFromPlaneAngle(planeBivector, angle);
    }

    /// <summary>
    /// Creates a PGA Rotation versor map for a rotation in the plane spanned by two orthonormal
    /// Euclidean vectors <paramref name="u"/> and <paramref name="v"/> by the specified angle.
    /// </summary>
    public WittSimilitude PGaEuclideanRotationFromPlaneAngle(RealVector u, RealVector v, LinFloat64PolarAngle angle)
    {
        return EuclideanRotationFromPlaneAngle(u, v, angle);
    }

    /// <summary>
    /// Creates a PGA Rotation versor map for a rotation around the origin in 2D.
    /// </summary>
    public WittSimilitude PGaEuclideanRotation2D(LinFloat64PolarAngle angle)
    {
        return EuclideanRotation2D(angle);
    }

    /// <summary>
    /// Creates a PGA Rotation versor map for a rotation around an arbitrary axis through the origin in 3D.
    /// </summary>
    public WittSimilitude PGaEuclideanRotation3D(ILinFloat64Vector3D axisDirection, LinFloat64PolarAngle angle)
    {
        return EuclideanRotation3D(axisDirection, angle);
    }

    /// <summary>
    /// Creates an improper PGA transformation representing a reflection in a hyperplane passing through the origin.
    /// </summary>
    public WittSimilitude PGaOriginHyperPlaneReflection(RealVector euclideanNormal)
    {
        return OriginHyperPlaneReflection(euclideanNormal);
    }
    #endregion    
    
    
    /// <summary>
    /// Writes the IPNS sphere c + e_o + ½(|c|² − ρ²)e_∞ = (1, −½(|c|² − ρ²), c) at a column offset.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static void WriteIpnsSphereToSpan(double[] span, int offset, RealVector center, double radiusSquared, int dim)
        => WriteConformalToSpan(span, offset, AsReadOnlySpan(center), radiusSquared);

    /// <summary>
    /// Writes the IPNS sphere c + e_o + ½(|c|² − ρ²)e_∞ = (1, −½(|c|² − ρ²), c) at a column offset. An empty center
    /// is the origin.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static void WriteIpnsSphereToSpan(double[] span, int offset, ReadOnlySpan<double> center, double radiusSquared, int dim)
        => WriteConformalToSpan(span, offset, center, radiusSquared);

    /// <summary>
    /// Writes the IPNS plane n + δ·e_∞ = (0, −δ, n) at a column offset.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static void WriteIpnsPlaneToSpan(double[] span, int offset, ReadOnlySpan<double> normal, double distance, int dim)
    {
        span[offset + EoIndex] = 0.0;
        span[offset + NegEiIndex] = -distance;

        for (var i = 0; i < normal.Length; i++)
            span[offset + EuclideanOffset + i] = normal[i];
    }

    /// <summary>
    /// Writes two reflections whose product rotates by θ (from u towards v) about the (n−2)-flat through
    /// <paramref name="pivot"/> (empty = origin). Column <paramref name="offset"/> holds m = cos(θ/2)u + sin(θ/2)v and
    /// column offset + dim holds u, so u is applied first.
    /// </summary>
    private static void WriteRotationReflectionPair(
        double[] span, int offset, int dim,
        ReadOnlySpan<double> u, ReadOnlySpan<double> v,
        double cosHalf, double sinHalf,
        ReadOnlySpan<double> pivot)
    {
        var n = u.Length;
        var hasPivot = !pivot.IsEmpty;
        var mDot = 0.0;
        var uDot = 0.0;

        for (var i = 0; i < n; i++)
        {
            var ui = u[i];
            var mi = cosHalf * ui + sinHalf * v[i];

            span[offset + EuclideanOffset + i] = mi;
            span[offset + dim + EuclideanOffset + i] = ui;

            if (hasPivot)
            {
                mDot += mi * pivot[i];
                uDot += ui * pivot[i];
            }
        }

        // Planes through the pivot: n + (n·p)·e_∞ = (0, −n·p, n).
        span[offset + EoIndex] = 0.0;
        span[offset + NegEiIndex] = -mDot;
        span[offset + dim + EoIndex] = 0.0;
        span[offset + dim + NegEiIndex] = -uDot;
    }

    /// <summary>
    /// 3D variant of <see cref="WriteRotationReflectionPair"/> with precomputed u·p and v·p.
    /// </summary>
    private static void WriteRotationReflectionPair3D(
        double[] span, int offset, int dim,
        LinFloat64Vector3D u, LinFloat64Vector3D v,
        double cosHalf, double sinHalf,
        double uDotPivot, double vDotPivot)
    {
        for (var i = 0; i < 3; i++)
        {
            double ui = u[i];
            double vi = v[i];

            span[offset + EuclideanOffset + i] = cosHalf * ui + sinHalf * vi;
            span[offset + dim + EuclideanOffset + i] = ui;
        }

        var mDot = cosHalf * uDotPivot + sinHalf * vDotPivot;

        span[offset + EoIndex] = 0.0;
        span[offset + NegEiIndex] = -mDot;
        span[offset + dim + EoIndex] = 0.0;
        span[offset + dim + NegEiIndex] = -uDotPivot;
    }

    /// <summary>
    /// Writes two parallel plane reflections whose product translates by distance·d̂ (d̂ unit). The column at offset is
    /// d̂·x = 0; the column at offset + dim is d̂·x = −distance/2, i.e. (0, distance/2, d̂), and is applied first.
    /// </summary>
    private static void WriteTranslationReflectionPair(double[] span, int offset, int dim, ReadOnlySpan<double> unitDirection, double distance)
    {
        WriteIpnsPlaneToSpan(span, offset, unitDirection, 0.0, dim);
        WriteIpnsPlaneToSpan(span, offset + dim, unitDirection, -0.5 * distance, dim);
    }

    /// <summary>
    /// Writes two concentric sphere reflections whose product dilates by <paramref name="scale"/> about
    /// <paramref name="center"/> (empty = origin): radius² = scale·ρ² at offset, radius² = ρ² at offset + dim (applied first),
    /// with ρ² = 1 + |center|².
    /// </summary>
    /// <remarks>
    /// Every ρ gives the same versor. A small sphere far from the origin is nearly a null vector and loses digits, and this ρ
    /// keeps the Euclidean size of the normals close to their metric size.
    /// </remarks>
    private static void WriteDilationReflectionPair(double[] span, int offset, int dim, ReadOnlySpan<double> center, double scale)
    {
        var squaredRadius = 1.0;
        foreach (var x in center)
            squaredRadius += x * x;

        WriteIpnsSphereToSpan(span, offset, center, scale * squaredRadius, dim);
        WriteIpnsSphereToSpan(span, offset + dim, center, squaredRadius, dim);
    }

    /// <summary>
    /// Shared core of both CircularRotation overloads. σ is scaled to σ̂² = 1, π is orthogonalised against σ̂
    /// inside the pencil and normalised, and the second reflection is cos(θ/2)σ̂ + sin(θ/2)π̂.
    /// </summary>
    private WittSimilitude CircularRotationCore(double[] sphere, double[] plane, LinFloat64PolarAngle angle)
    {
        var dim = MinkowskiSpaceBase.Dimensions;

        var sphereSq = MinkowskiInner(sphere, sphere, dim);
        if (!(sphereSq > Tolerances.Zero))
            throw new ArgumentException("Circular rotation requires a real sphere (positive squared radius).");

        var invSphere = 1.0 / Math.Sqrt(sphereSq);
        for (var i = 0; i < dim; i++)
            sphere[i] *= invSphere;

        var overlap = MinkowskiInner(plane, sphere, dim);
        for (var i = 0; i < dim; i++)
            plane[i] -= overlap * sphere[i];

        // With a unit plane normal, π'² = 1 − ((n̂·c − δ)/ρ)²; it is positive exactly when the plane cuts the sphere.
        var planeSq = MinkowskiInner(plane, plane, dim);
        if (!(planeSq > Tolerances.Geometric))
            throw new ArgumentException("The plane does not intersect the sphere in a real circle.");

        var invPlane = 1.0 / Math.Sqrt(planeSq);
        for (var i = 0; i < dim; i++)
            plane[i] *= invPlane;

        if (Math.Abs(angle.RadiansValue) < Tolerances.Geometric)
            return MinkowskiSpaceBase.Similitude(new DenseMatrix(dim, 0));

        var (cosHalf, sinHalf) = angle.HalfPolarAngle();

        var normalsMatrix = new DenseMatrix(dim, 2);
        var span = normalsMatrix.Values;
        for (var i = 0; i < dim; i++)
        {
            span[i] = cosHalf * sphere[i] + sinHalf * plane[i];
            span[dim + i] = sphere[i];
        }

        return new WittSimilitude(MinkowskiSpaceBase, normalsMatrix, 1.0);
    }

    /// <summary>⟨x, y⟩ in the Witt CGA metric: x₀y₁ + x₁y₀ + Σᵢ≥₂ xᵢyᵢ.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static double MinkowskiInner(double[] x, double[] y, int dim)
    {
        var sum = x[EoIndex] * y[NegEiIndex] + x[NegEiIndex] * y[EoIndex];
        for (var i = EuclideanOffset; i < dim; i++)
            sum += x[i] * y[i];

        return sum;
    }

    /// <summary>
    /// Unit normal of a hyperplane given as an (n−1)-blade, or (when n ≠ 2) as a 1-blade holding the normal.
    /// </summary>
    /// <remarks>
    /// The normal of an (n−1)-blade H is H.GaDual(), the inverse of GaUndual and the same convention as
    /// <see cref="WittCGaBladeComponents.GetVGaNormal"/>.
    /// </remarks>
    private double[] GetPlaneUnitNormal(EuclideanSubspace plane)
    {
        ArgumentNullException.ThrowIfNull(plane);

        var n = EuclideanSpaceBase.Dimensions;
        if (plane.SpaceDimensions != n)
            throw new ArgumentException($"Plane ambient dimension must be {n}.", nameof(plane));

        if (plane.Weight == 0.0)
            throw new ArgumentException("Plane blade has zero weight.", nameof(plane));

        RealVector normal;
        if (plane.SubspaceDimensions == n - 1)
            normal = plane.GaDual().ToVector();
        else if (plane.SubspaceDimensions == 1)
            normal = plane.ToVector();
        else
            throw new ArgumentException("Expected a hyperplane (grade n−1) or its normal (grade 1).", nameof(plane));

        var norm = normal.L2Norm();
        if (!(norm > Tolerances.Zero))
            throw new ArgumentException("Plane normal is degenerate.", nameof(plane));

        var result = new double[n];
        for (var i = 0; i < n; i++)
            result[i] = normal[i] / norm;

        return result;
    }

    /// <summary>
    /// Robust orthonormal frame (d, u, v = d × u) for a 3D axis; d is the unit axis direction.
    /// </summary>
    private (LinFloat64Vector3D D, LinFloat64Vector3D U, LinFloat64Vector3D V) GetAxisFrame3D(ILinFloat64Vector3D axisDirection)
    {
        double axisNorm = axisDirection.L2Norm();
        if (!(axisNorm > Tolerances.Zero))
            throw new ArgumentException("Axis direction cannot be zero.", nameof(axisDirection));

        var d = axisDirection.VectorDivide(axisNorm);

        // u ⟂ d, built by zeroing the smallest component of d.
        LinFloat64Vector3D u;
        if (Math.Abs(d[0]) < Math.Abs(d[1]))
        {
            u = Math.Abs(d[0]) < Math.Abs(d[2])
                ? LinFloat64Vector3D.Create(0.0, -d[2], d[1])
                : LinFloat64Vector3D.Create(-d[1], d[0], 0.0);
        }
        else
        {
            u = Math.Abs(d[1]) < Math.Abs(d[2])
                ? LinFloat64Vector3D.Create(d[2], 0.0, -d[0])
                : LinFloat64Vector3D.Create(-d[1], d[0], 0.0);
        }
        u /= u.L2Norm();

        var v = LinFloat64Vector3D.Create(
            d[1] * u[2] - d[2] * u[1],
            d[2] * u[0] - d[0] * u[2],
            d[0] * u[1] - d[1] * u[0]
        );

        return (d, u, v);
    }

    /// <summary>Read-only view of a vector's values (no copy for dense vectors).</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static ReadOnlySpan<double> AsReadOnlySpan(RealVector vector)
        => vector is DenseVector dense ? dense.Values.AsSpan(0, dense.Count) : vector.ToArray();

    
    // =====================================================================
    // CGA BLADE CLASSIFICATION
    // =====================================================================

    /// <summary>
    /// X² = 0 test that separates tangents from rounds. It is true if |ρ²| is zero within rounding for the size
    /// N = 1 + |c|² of the blade: |ρ²| ≤ min(Zero·N², Geometric·N). The rank of the metric Gram matrix of X is not enough,
    /// because its smallest eigenvalue is about ρ²/N², which is below the rank tolerance for a round far from the origin.
    /// Call it only for a blade X with ∞⌋X ≠ 0, which has a centre.
    /// </summary>
    private bool IsNullBlade(WittSubspace cgaBlade)
    {
        var (center, squaredRadius) = DecodeRound(cgaBlade);
        var size = 1.0 + center.DotProduct(center);
        return !(Math.Abs(squaredRadius) > size * Math.Min(Tolerances.Zero * size, Tolerances.Geometric));
    }

    /// <summary>True for a direction.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsDirection(WittSubspace cgaBlade)
    {
        return IsEiWedgeZero(cgaBlade) && 
               IsEiContractionZero(cgaBlade);
    }

    /// <summary>
    /// True for an IPNS hyperplane (grade 1, ∞⌋X = 0, ∞∧X ≠ 0) or an OPNS hyperplane (grade N−1, ∞∧X = 0, ∞⌋X ≠ 0).
    /// </summary>
    /// <remarks>Directions such as e_∞ satisfy only one of the two ∞-conditions, so both are checked.</remarks>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsHyperPlane(WittSubspace cgaBlade)
    {
        var k = cgaBlade.SubspaceDimensions;

        if (k == 1)
            return IsEiContractionZero(cgaBlade) && !IsEiWedgeZero(cgaBlade);

        if (k == MinkowskiSpaceBase.Dimensions - 1)
            return IsEiWedgeZero(cgaBlade) && !IsEiContractionZero(cgaBlade);

        return false;
    }

    /// <summary>True for a flat.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsFlat(WittSubspace cgaBlade)
    {
        return IsEiWedgeZero(cgaBlade) ^ 
               IsEiContractionZero(cgaBlade);
    }

    /// <summary>True for a tangent.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsTangent(WittSubspace cgaBlade)
    {
        return !IsEiWedgeZero(cgaBlade) &&
               !IsEiContractionZero(cgaBlade) &&
               IsNullBlade(cgaBlade);
    }

    /// <summary>True for a point or hypersphere.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsPointOrHyperSphere(WittSubspace cgaBlade)
    {
        var k = cgaBlade.SubspaceDimensions;

        return (k == 1 && !IsEiContractionZero(cgaBlade)) || 
               (k == MinkowskiSpaceBase.Dimensions - 1 && !IsEiWedgeZero(cgaBlade));
    }

    /// <summary>True for a round.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsRound(WittSubspace cgaBlade)
    {
        return !IsEiWedgeZero(cgaBlade) &&
               !IsEiContractionZero(cgaBlade) &&
               !IsNullBlade(cgaBlade);
    }

    /// <summary>True for a round or tangent.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsRoundOrTangent(WittSubspace cgaBlade)
    {
        return !IsEiWedgeZero(cgaBlade) &&
               !IsEiContractionZero(cgaBlade);
    }


    /// <summary>True for an OPNS direction.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsOpnsDirection(WittSubspace cgaBlade)
    {
        return IsEiWedgeZero(cgaBlade) && 
               IsEiContractionZero(cgaBlade);
    }
    
    /// <summary>True for an OPNS hyperplane.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsOpnsHyperPlane(WittSubspace cgaBlade)
    {
        return cgaBlade.SubspaceDimensions == MinkowskiSpaceBase.Dimensions - 1 && 
               IsEiWedgeZero(cgaBlade) && 
               !IsEiContractionZero(cgaBlade);
    }

    /// <summary>True for an OPNS flat.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsOpnsFlat(WittSubspace cgaBlade)
    {
        return IsEiWedgeZero(cgaBlade) && 
               !IsEiContractionZero(cgaBlade);
    }

    /// <summary>True for an OPNS tangent.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsOpnsTangent(WittSubspace cgaBlade)
        => IsTangent(cgaBlade);

    /// <summary>True for an OPNS hypersphere.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsOpnsHyperSphere(WittSubspace cgaBlade)
    {
        return cgaBlade.SubspaceDimensions == MinkowskiSpaceBase.Dimensions - 1 &&
               IsRound(cgaBlade);
    }

    /// <summary>True for an OPNS point or hypersphere.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsOpnsPointOrHyperSphere(WittSubspace cgaBlade)
    {
        return cgaBlade.SubspaceDimensions == MinkowskiSpaceBase.Dimensions - 1 && 
               !IsEiWedgeZero(cgaBlade) && 
               !IsEiContractionZero(cgaBlade);
    }

    /// <summary>True for an OPNS round.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsOpnsRound(WittSubspace cgaBlade)
        => IsRound(cgaBlade);

    /// <summary>True for an OPNS round or tangent.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsOpnsRoundOrTangent(WittSubspace cgaBlade)
    {
        return !IsEiWedgeZero(cgaBlade) &&
               !IsEiContractionZero(cgaBlade);
    }


    /// <summary>True for an IPNS direction.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsIpnsDirection(WittSubspace cgaBlade)
    {
        return IsEiWedgeZero(cgaBlade) && 
               IsEiContractionZero(cgaBlade);
    }
    
    /// <summary>True for an IPNS hyperplane.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsIpnsHyperPlane(WittSubspace cgaBlade)
    {
        return cgaBlade.SubspaceDimensions == 1 && 
               IsEiContractionZero(cgaBlade) && 
               !IsEiWedgeZero(cgaBlade);
    }

    /// <summary>True for an IPNS flat.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsIpnsFlat(WittSubspace cgaBlade)
    {
        return IsEiContractionZero(cgaBlade) && 
               !IsEiWedgeZero(cgaBlade);
    }

    /// <summary>True for an IPNS tangent.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsIpnsTangent(WittSubspace cgaBlade)
        => IsTangent(cgaBlade);

    /// <summary>True for an IPNS hypersphere.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsIpnsHyperSphere(WittSubspace cgaBlade)
    {
        return cgaBlade.SubspaceDimensions == 1 &&
               IsRound(cgaBlade);
    }

    /// <summary>True for an IPNS point or hypersphere.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsIpnsPointOrHyperSphere(WittSubspace cgaBlade)
    {
        return cgaBlade.SubspaceDimensions == 1 &&
               !IsEiWedgeZero(cgaBlade) &&
               !IsEiContractionZero(cgaBlade);
    }

    /// <summary>True for an IPNS round.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsIpnsRound(WittSubspace cgaBlade)
        => IsRound(cgaBlade);

    /// <summary>True for an IPNS round or tangent.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool IsIpnsRoundOrTangent(WittSubspace cgaBlade)
    {
        return !IsEiWedgeZero(cgaBlade) &&
               !IsEiContractionZero(cgaBlade);
    }

    
    /// <summary>The kind of an OPNS blade.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public CGaBladeKind GetOpnsBladeKind(WittSubspace cgaBlade)
    {
        var infinityWedgeZero = IsEiWedgeZero(cgaBlade);
        var infinityContrZero = IsEiContractionZero(cgaBlade);

        if (infinityWedgeZero && infinityContrZero)
            return CGaBladeKind.Direction;

        if (infinityWedgeZero)
            return CGaBladeKind.Flat;

        if (infinityContrZero)
            throw new InvalidOperationException("Unknown OPNS blade kind: ∞⌋X = 0 but ∞∧X ≠ 0 (this is an IPNS flat).");

        return IsNullBlade(cgaBlade)
            ? CGaBladeKind.Tangent
            : CGaBladeKind.Round;
    }

    /// <summary>The kind of an IPNS blade.</summary>
    public CGaBladeKind GetIpnsBladeKind(WittSubspace cgaBlade)
    {
        var infinityWedgeZero = IsEiWedgeZero(cgaBlade);
        var infinityContrZero = IsEiContractionZero(cgaBlade);

        if (infinityWedgeZero && infinityContrZero)
            return CGaBladeKind.Direction;

        if (infinityContrZero)
            return CGaBladeKind.Flat;

        if (infinityWedgeZero)
            throw new InvalidOperationException("Unknown IPNS blade kind: ∞∧X = 0 but ∞⌋X ≠ 0 (this is an OPNS flat).");

        return IsNullBlade(cgaBlade)
            ? CGaBladeKind.Tangent
            : CGaBladeKind.Round;
    }

    /// <summary>The kind of a blade. The same test is valid for the OPNS and the IPNS form.</summary>
    public CGaBladeKind GetBladeKind(WittSubspace cgaBlade)
    {
        var infinityWedgeZero = IsEiWedgeZero(cgaBlade);
        var infinityContrZero = IsEiContractionZero(cgaBlade);

        if (infinityWedgeZero && infinityContrZero)
            return CGaBladeKind.Direction;

        if (infinityWedgeZero ^ infinityContrZero)
            return CGaBladeKind.Flat;

        return IsNullBlade(cgaBlade)
            ? CGaBladeKind.Tangent
            : CGaBladeKind.Round;
    }

    // =====================================================================
    // Is Same Blade
    // =====================================================================

    /// <summary>True when two OPNS directions have the same components up to the tolerance.</summary>
    public bool IsSameOpnsDirection(WittSubspace cgaBlade1, WittSubspace cgaBlade2, bool normalizeAttitudes = false, double tolerance = Float64Utils.DefaultTolerance)
    {
        var components1 = DecodeOpnsDirection(cgaBlade1);
        var components2 = DecodeOpnsDirection(cgaBlade2);

        return components1.IsSameAs(components2, normalizeAttitudes, tolerance);
    }

    /// <summary>True when two OPNS flats have the same components up to the tolerance.</summary>
    public bool IsSameOpnsFlat(WittSubspace cgaBlade1, WittSubspace cgaBlade2, bool normalizeAttitudes = false, double tolerance = Float64Utils.DefaultTolerance)
    {
        var components1 = DecodeOpnsFlat(cgaBlade1);
        var components2 = DecodeOpnsFlat(cgaBlade2);

        return components1.IsSameAs(components2, normalizeAttitudes, tolerance);
    }

    /// <summary>True when two OPNS tangents have the same components up to the tolerance.</summary>
    public bool IsSameOpnsTangent(WittSubspace cgaBlade1, WittSubspace cgaBlade2, bool normalizeAttitudes = false, double tolerance = Float64Utils.DefaultTolerance)
    {
        var components1 = DecodeOpnsTangent(cgaBlade1);
        var components2 = DecodeOpnsTangent(cgaBlade2);

        return components1.IsSameAs(components2, normalizeAttitudes, tolerance);
    }

    /// <summary>True when two OPNS rounds have the same components up to the tolerance.</summary>
    public bool IsSameOpnsRound(WittSubspace cgaBlade1, WittSubspace cgaBlade2, bool normalizeAttitudes = false, double tolerance = Float64Utils.DefaultTolerance)
    {
        var components1 = DecodeOpnsRound(cgaBlade1);
        var components2 = DecodeOpnsRound(cgaBlade2);

        return components1.IsSameAs(components2, normalizeAttitudes, tolerance);
    }

    /// <summary>True when two OPNS blades have the same components up to the tolerance.</summary>
    public bool IsSameOpnsBlade(WittSubspace cgaBlade1, WittSubspace cgaBlade2, bool normalizeAttitudes = false, double tolerance = Float64Utils.DefaultTolerance)
    {
        var components1 = DecodeOpnsBlade(cgaBlade1);
        var components2 = DecodeOpnsBlade(cgaBlade2);

        return components1.IsSameAs(components2, normalizeAttitudes, tolerance);
    }


    /// <summary>True when two IPNS directions have the same components up to the tolerance.</summary>
    public bool IsSameIpnsDirection(WittSubspace cgaBlade1, WittSubspace cgaBlade2, bool normalizeAttitudes = false, double tolerance = Float64Utils.DefaultTolerance)
    {
        var components1 = DecodeIpnsDirection(cgaBlade1);
        var components2 = DecodeIpnsDirection(cgaBlade2);

        return components1.IsSameAs(components2, normalizeAttitudes, tolerance);
    }

    /// <summary>True when two IPNS flats have the same components up to the tolerance.</summary>
    public bool IsSameIpnsFlat(WittSubspace cgaBlade1, WittSubspace cgaBlade2, bool normalizeAttitudes = false, double tolerance = Float64Utils.DefaultTolerance)
    {
        var components1 = DecodeIpnsFlat(cgaBlade1);
        var components2 = DecodeIpnsFlat(cgaBlade2);

        return components1.IsSameAs(components2, normalizeAttitudes, tolerance);
    }

    /// <summary>True when two IPNS tangents have the same components up to the tolerance.</summary>
    public bool IsSameIpnsTangent(WittSubspace cgaBlade1, WittSubspace cgaBlade2, bool normalizeAttitudes = false, double tolerance = Float64Utils.DefaultTolerance)
    {
        var components1 = DecodeIpnsTangent(cgaBlade1);
        var components2 = DecodeIpnsTangent(cgaBlade2);

        return components1.IsSameAs(components2, normalizeAttitudes, tolerance);
    }

    /// <summary>True when two IPNS rounds have the same components up to the tolerance.</summary>
    public bool IsSameIpnsRound(WittSubspace cgaBlade1, WittSubspace cgaBlade2, bool normalizeAttitudes = false, double tolerance = Float64Utils.DefaultTolerance)
    {
        var components1 = DecodeIpnsRound(cgaBlade1);
        var components2 = DecodeIpnsRound(cgaBlade2);

        return components1.IsSameAs(components2, normalizeAttitudes, tolerance);
    }

    /// <summary>True when two IPNS blades have the same components up to the tolerance.</summary>
    public bool IsSameIpnsBlade(WittSubspace cgaBlade1, WittSubspace cgaBlade2, bool normalizeAttitudes = false, double tolerance = Float64Utils.DefaultTolerance)
    {
        var components1 = DecodeIpnsBlade(cgaBlade1);
        var components2 = DecodeIpnsBlade(cgaBlade2);

        return components1.IsSameAs(components2, normalizeAttitudes, tolerance);
    }

    // =====================================================================
    // BLADES (OPNS/IPNS)
    // =====================================================================

    /// <summary>Decodes an OPNS direction into its components.</summary>
    public WittCGaBladeComponents DecodeOpnsDirection(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsDirection(cgaBlade));
        
        var cgaAttitude = cgaBlade.VectorLeftContraction(_cgaEoNegVector);
        var vgaAttitude = GetCGaEuclideanPart(cgaAttitude);

        var k = vgaAttitude.SubspaceDimensions;
        if (k.IsOdd()) vgaAttitude.NegateWeightInPlace();

        return WittCGaBladeComponents.DirectionFromAttitude(
            this, vgaAttitude
        );
    }

    /// <summary>Decodes a blade of the Euclidean algebra as a direction.</summary>
    public WittCGaBladeComponents DecodeVGaDirection(WittSubspace cgaBlade)
    {
        var vgaAttitude = GetCGaEuclideanPart(cgaBlade);
        
        return WittCGaBladeComponents.DirectionFromAttitude(
            this, vgaAttitude
        );
    }

    /// <summary>
    /// Decodes an OPNS hyperplane into its components. With a <paramref name="probePoint"/>, the centre is the point
    /// of the flat closest to it, otherwise the one closest to the origin.
    /// </summary>
    public WittCGaBladeComponents DecodeOpnsHyperPlane(WittSubspace cgaBlade, RealVector? probePoint = null)
    {
        Debug.Assert(IsOpnsHyperPlane(cgaBlade));

        return DecodeIpnsHyperPlane(cgaBlade.GaDual(), probePoint);
    }

    /// <summary>
    /// Decodes an OPNS flat into its components. With a <paramref name="probePoint"/>, the centre is the point of the
    /// flat closest to it, otherwise the one closest to the origin.
    /// </summary>
    public WittCGaBladeComponents DecodeOpnsFlat(WittSubspace cgaBlade, RealVector? probePoint = null)
    {
        Debug.Assert(IsOpnsFlat(cgaBlade));

        var cgaAttitude = cgaBlade.VectorLeftContraction(_cgaEiNegVector).VectorLeftContraction(_cgaEoNegVector); // Extracts E
        var vgaAttitude = GetCGaEuclideanPart(cgaAttitude);

        var k = cgaAttitude.Grade;
        if (k.IsOdd()) vgaAttitude.NegateWeightInPlace();

        // (q ⌋ X)/X is the metric projection of q.
        var qVector = probePoint == null ? _cgaEoVector : PointVector(probePoint);
        var v = cgaBlade.ProjectVector(qVector);

        var w = v[EoIndex];
        var center = ExtractEuclideanPoint(v, w);

        return WittCGaBladeComponents.FlatFromAttitude(
            this, vgaAttitude, center
        );
    }

    /// <summary>Decodes an OPNS tangent into its components.</summary>
    public WittCGaBladeComponents DecodeOpnsTangent(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsTangent(cgaBlade));

        var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);
        var vgaAttitude = GetCGaEuclideanPart(b);

        var center = DecodeRound(cgaBlade, isTangent: true).Center;

        return WittCGaBladeComponents.TangentFromAttitude(
            this, vgaAttitude, center
        );
    }

    /// <summary>Decodes an OPNS hypersphere into its components.</summary>
    public WittCGaBladeComponents DecodeOpnsHyperSphere(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsPointOrHyperSphere(cgaBlade));

        return DecodeIpnsHyperSphere(cgaBlade.GaDual());
    }

    /// <summary>Decodes an OPNS round into its components.</summary>
    public WittCGaBladeComponents DecodeOpnsRound(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);

        var (center, squaredRadius) = DecodeRound(cgaBlade, isIpns: false);

        return WittCGaBladeComponents.RoundFromAttitude(
            this,
            GetCGaEuclideanPart(b),
            center,
            squaredRadius
        );
    }

    /// <summary>
    /// Decodes an OPNS blade into its components. With a <paramref name="probePoint"/>, the centre is the point of
    /// the flat closest to it, otherwise the one closest to the origin.
    /// </summary>
    public WittCGaBladeComponents DecodeOpnsBlade(WittSubspace cgaBlade, RealVector? probePoint = null)
    {
        return GetOpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeOpnsRound(cgaBlade),
            CGaBladeKind.Tangent => DecodeOpnsTangent(cgaBlade),
            CGaBladeKind.Flat => DecodeOpnsFlat(cgaBlade, probePoint),
            CGaBladeKind.Direction => DecodeOpnsDirection(cgaBlade),
            _ => throw new ArgumentException("Invalid OPNS subspace kind.", nameof(cgaBlade))
        };
    }


    /// <summary>Decodes an IPNS direction into its components.</summary>
    public WittCGaBladeComponents DecodeIpnsDirection(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsDirection(cgaBlade));

        // Bypasses GaUndual() completely
        var cgaNormal = cgaBlade.VectorLeftContraction(_cgaEoNegVector);
        var vgaNormal = GetCGaEuclideanPart(cgaNormal);

        var n = EuclideanSpaceBase.Dimensions;
        var k = n - vgaNormal.SubspaceDimensions;
        if (k.IsOdd()) vgaNormal.NegateWeightInPlace();

        return WittCGaBladeComponents.DirectionFromNormal(
            this, vgaNormal
        );
    }

    /// <summary>
    /// Decodes an IPNS hyperplane into its components. With a <paramref name="probePoint"/>, the centre is the point
    /// of the flat closest to it, otherwise the one closest to the origin.
    /// </summary>
    public WittCGaBladeComponents DecodeIpnsHyperPlane(WittSubspace cgaBlade, RealVector? probePoint = null)
    {
        Debug.Assert(IsIpnsHyperPlane(cgaBlade));

        var sVector = cgaBlade.ToVector();

        return WittCGaBladeComponents.FlatFromNormal(
            this,
            IpnsHyperPlaneVGaNormalCore(sVector),
            IpnsHyperPlaneCenterCore(sVector, probePoint)
        );
    }

    /// <summary>
    /// Decodes an IPNS flat into its components. With a <paramref name="probePoint"/>, the centre is the point of the
    /// flat closest to it, otherwise the one closest to the origin.
    /// </summary>
    public WittCGaBladeComponents DecodeIpnsFlat(WittSubspace cgaBlade, RealVector? probePoint = null)
    {
        if (cgaBlade.SubspaceDimensions == 1)
            return DecodeIpnsHyperPlane(cgaBlade, probePoint);

        Debug.Assert(IsIpnsFlat(cgaBlade));

        // Bypasses GaUndual() completely, extracting E* via structural Euclidean projection
        var vgaNormal = GetCGaEuclideanPart(cgaBlade);

        var n = EuclideanSpaceBase.Dimensions;
        var k = n - vgaNormal.SubspaceDimensions;
        if (k.IsEven()) vgaNormal.NegateWeightInPlace();

        var center = DecodeIpnsFlatCenter(cgaBlade, probePoint);

        return WittCGaBladeComponents.FlatFromNormal(
            this, vgaNormal, center
        );
    }

    /// <summary>Decodes an IPNS tangent into its components.</summary>
    public WittCGaBladeComponents DecodeIpnsTangent(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsTangent(cgaBlade));

        var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);
        var inversePseudoscalarWeight = MinkowskiSpaceBase.InversePseudoscalarWeight();

        var n = EuclideanSpaceBase.Dimensions;
        var sign = ((n & 2) == 0) ? -1 : 1;
        var vgaNormal = GetCGaEuclideanPart(
            b.Times(sign * inversePseudoscalarWeight)
        );

        var center = DecodeRound(cgaBlade, isTangent: true).Center;

        return WittCGaBladeComponents.TangentFromNormal(
            this, vgaNormal, center
        );
    }

    /// <summary>Decodes an IPNS hypersphere into its components.</summary>
    public WittCGaBladeComponents DecodeIpnsHyperSphere(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsPointOrHyperSphere(cgaBlade));

        if (!TryDecodeIpnsHyperSphereCore(cgaBlade.ToVector(), out var w, out var center, out var squaredRadius))
            throw new InvalidOperationException("Degenerate hypersphere: its e_o coefficient is zero.");

        // Same weighted attitude as DecodeIpnsHyperSphereVGaAttitude and DecodeIpnsRound (−w·I_E).
        var vgaAttitude = EuclideanSpaceBase.Pseudoscalar(-w);

        // A zero-radius sphere is a point, which GetIpnsBladeKind classifies as a Tangent.
        return squaredRadius == 0.0
            ? WittCGaBladeComponents.TangentFromAttitude(this, vgaAttitude, center)
            : WittCGaBladeComponents.RoundFromAttitude(this, vgaAttitude, center, squaredRadius);
    }

    /// <summary>Decodes an IPNS round into its components.</summary>
    public WittCGaBladeComponents DecodeIpnsRound(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);
        var inversePseudoscalarWeight = MinkowskiSpaceBase.InversePseudoscalarWeight();

        var n = EuclideanSpaceBase.Dimensions;
        var sign = (n & 2) - 1;
        var vgaNormal = GetCGaEuclideanPart(
            b.Times(sign * inversePseudoscalarWeight)
        );

        var (center, squaredRadius) = DecodeRound(cgaBlade, isIpns: true);

        return WittCGaBladeComponents.RoundFromNormal(
            this,
            vgaNormal,
            center,
            squaredRadius
        );
    }

    /// <summary>
    /// Decodes an IPNS blade into its components. With a <paramref name="probePoint"/>, the centre is the point of
    /// the flat closest to it, otherwise the one closest to the origin.
    /// </summary>
    public WittCGaBladeComponents DecodeIpnsBlade(WittSubspace cgaBlade, RealVector? probePoint = null)
    {
        return GetIpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeIpnsRound(cgaBlade),
            CGaBladeKind.Tangent => DecodeIpnsTangent(cgaBlade),
            CGaBladeKind.Flat => DecodeIpnsFlat(cgaBlade, probePoint),
            CGaBladeKind.Direction => DecodeIpnsDirection(cgaBlade),
            _ => throw new ArgumentException("Invalid IPNS subspace kind.", nameof(cgaBlade))
        };
    }

    // =====================================================================
    // Blade CGA Embedded Attitudes
    // =====================================================================

    /// <summary>The attitude, as a conformal blade, of an OPNS direction.</summary>
    public WittSubspace DecodeOpnsDirectionCGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsDirection(cgaBlade));

        var cgaAttitude = cgaBlade.VectorLeftContraction(_cgaEoNegVector);
        
        var k = cgaAttitude.SubspaceDimensions;
        if (k.IsOdd()) cgaAttitude.NegateWeightInPlace();

        return cgaAttitude;
    }

    /// <summary>The attitude, as a conformal blade, of an OPNS hyperplane.</summary>
    public WittSubspace DecodeOpnsHyperPlaneCGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsHyperPlane(cgaBlade));

        return DecodeIpnsHyperPlaneCGaAttitude(cgaBlade.GaDual());
    }

    /// <summary>The attitude, as a conformal blade, of an OPNS flat.</summary>
    public WittSubspace DecodeOpnsFlatCGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsFlat(cgaBlade));

        var cgaAttitude = cgaBlade
            .VectorLeftContraction(_cgaEiNegVector)
            .VectorLeftContraction(_cgaEoNegVector); // Extracts E
        
        var k = cgaAttitude.Grade;
        if (k.IsOdd()) cgaAttitude.NegateWeightInPlace();

        return cgaAttitude;
    }

    /// <summary>The attitude, as a conformal blade, of an OPNS tangent.</summary>
    public WittSubspace DecodeOpnsTangentCGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsTangent(cgaBlade));

        return EuclideanSubspace(DecodeOpnsTangentVGaAttitude(cgaBlade));
    }

    /// <summary>The attitude, as a conformal blade, of an OPNS hypersphere.</summary>
    public WittSubspace DecodeOpnsHyperSphereCGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsPointOrHyperSphere(cgaBlade));

        return EuclideanSubspace(DecodeOpnsHyperSphereVGaAttitude(cgaBlade));
    }

    /// <summary>The attitude, as a conformal blade, of an OPNS round.</summary>
    public WittSubspace DecodeOpnsRoundCGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return EuclideanSubspace(DecodeOpnsRoundVGaAttitude(cgaBlade));
    }

    /// <summary>The attitude, as a conformal blade, of an OPNS blade.</summary>
    public WittSubspace DecodeOpnsBladeCGaAttitude(WittSubspace cgaBlade)
    {
        return GetOpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeOpnsRoundCGaAttitude(cgaBlade),
            CGaBladeKind.Tangent => DecodeOpnsTangentCGaAttitude(cgaBlade),
            CGaBladeKind.Flat => DecodeOpnsFlatCGaAttitude(cgaBlade),
            CGaBladeKind.Direction => DecodeOpnsDirectionCGaAttitude(cgaBlade),
            _ => throw new ArgumentException("Invalid or undefined OPNS subspace kind.", nameof(cgaBlade))
        };
    }


    /// <summary>The attitude, as a conformal blade, of an IPNS direction.</summary>
    public WittSubspace DecodeIpnsDirectionCGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsDirection(cgaBlade));

        return EuclideanSubspace(DecodeIpnsDirectionVGaAttitude(cgaBlade));
    }

    /// <summary>The attitude, as a conformal blade, of an IPNS hyperplane.</summary>
    public WittSubspace DecodeIpnsHyperPlaneCGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsHyperPlane(cgaBlade));

        var vgaAttitude = DecodeIpnsHyperPlaneVGaAttitude(cgaBlade);
        return EuclideanSubspace(vgaAttitude);
    }

    /// <summary>The attitude, as a conformal blade, of an IPNS flat.</summary>
    public WittSubspace DecodeIpnsFlatCGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsFlat(cgaBlade));

        return EuclideanSubspace(DecodeIpnsFlatVGaAttitude(cgaBlade));
    }

    /// <summary>The attitude, as a conformal blade, of an IPNS tangent.</summary>
    public WittSubspace DecodeIpnsTangentCGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsTangent(cgaBlade));

        // Fast bypass for Grade-1 Point Tangents
        if (cgaBlade.SubspaceDimensions == 1)
        {
            var sVector = cgaBlade.ToVector();
            var w = sVector[EoIndex];

            return EuclideanPseudoscalar(-w);
        }
        else
        {
            // Extract normal attitude directly via contraction and inverse pseudoscalar mapping
            var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);
            var inversePseudoscalarWeight = MinkowskiSpaceBase.InversePseudoscalarWeight();
            var vgaNormal = GetCGaEuclideanPart(
                b.Times(inversePseudoscalarWeight)
            );

            // Normalize and apply orientation parity
            var n = EuclideanSpaceBase.Dimensions;
            if ((n & 2) == 0) vgaNormal.NegateWeightInPlace();

            return EuclideanSubspace(vgaNormal.GaUndual());
        }
    }

    /// <summary>The attitude, as a conformal blade, of an IPNS hypersphere.</summary>
    public WittSubspace DecodeIpnsHyperSphereCGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsPointOrHyperSphere(cgaBlade));

        var w = MinkowskiSpaceBase.InnerProduct(_cgaEiNegVector, cgaBlade.ToVector());
        return EuclideanPseudoscalar(-w);
    }

    /// <summary>The attitude, as a conformal blade, of an IPNS round.</summary>
    public WittSubspace DecodeIpnsRoundCGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return EuclideanSubspace(DecodeIpnsRoundVGaAttitude(cgaBlade));
    }

    /// <summary>The attitude, as a conformal blade, of an IPNS blade.</summary>
    public WittSubspace DecodeIpnsBladeCGaAttitude(WittSubspace cgaBlade)
    {
        return GetIpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeIpnsRoundCGaAttitude(cgaBlade),
            CGaBladeKind.Tangent => DecodeIpnsTangentCGaAttitude(cgaBlade),
            CGaBladeKind.Flat => DecodeIpnsFlatCGaAttitude(cgaBlade),
            CGaBladeKind.Direction => DecodeIpnsDirectionCGaAttitude(cgaBlade),
            _ => throw new ArgumentException("Invalid or undefined IPNS subspace kind.", nameof(cgaBlade))
        };
    }

    // =====================================================================
    // Blade VGA Embedded Attitudes
    // =====================================================================

    /// <summary>The attitude, as a Euclidean blade, of an OPNS direction.</summary>
    public EuclideanSubspace DecodeOpnsDirectionVGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsDirection(cgaBlade));

        var cgaAttitude = cgaBlade.VectorLeftContraction(_cgaEoNegVector);
        var vgaAttitude = GetCGaEuclideanPart(cgaAttitude);

        var k = vgaAttitude.SubspaceDimensions;
        if (k.IsOdd()) vgaAttitude.NegateWeightInPlace();

        return vgaAttitude;
    }

    /// <summary>The attitude, as a Euclidean blade, of an OPNS hyperplane.</summary>
    public EuclideanSubspace DecodeOpnsHyperPlaneVGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsHyperPlane(cgaBlade));

        return DecodeIpnsHyperPlaneVGaAttitude(cgaBlade.GaDual());
    }

    /// <summary>The attitude, as a Euclidean blade, of an OPNS flat.</summary>
    public EuclideanSubspace DecodeOpnsFlatVGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsFlat(cgaBlade));

        var cgaAttitude = cgaBlade.VectorLeftContraction(_cgaEiNegVector).VectorLeftContraction(_cgaEoNegVector); // Extracts E
        var vgaAttitude = GetCGaEuclideanPart(cgaAttitude);

        var k = cgaAttitude.Grade;
        if (k.IsOdd()) vgaAttitude.NegateWeightInPlace();

        return vgaAttitude;
    }

    /// <summary>The attitude, as a Euclidean blade, of an OPNS tangent.</summary>
    public EuclideanSubspace DecodeOpnsTangentVGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsTangent(cgaBlade));

        // Redirect n-1 dimensions to IPNS handling
        if (cgaBlade.SubspaceDimensions == MinkowskiSpaceBase.Dimensions - 1)
        {
            // Use the metric-aware GaUndual() instead of the Euclidean Hodge Dual.
            // GetHodgeDualData() ignores the metric of the null pair (e₀, e₁),
            // corrupting the conformal representation of the point.
            var sVector = cgaBlade.GaUndual().ToVector();
            var w = sVector[EoIndex];

            var n = EuclideanSpaceBase.Dimensions;
            var sign = (n & 2) - 1;

            return EuclideanSpaceBase.Pseudoscalar(sign * w);
        }
        else
        {
            // Extract direction/attitude directly via contraction with negative infinity
            var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);
            return GetCGaEuclideanPart(b);
        }
    }

    /// <summary>The attitude, as a Euclidean blade, of an OPNS hypersphere.</summary>
    public EuclideanSubspace DecodeOpnsHyperSphereVGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsPointOrHyperSphere(cgaBlade));

        return GetCGaEuclideanPart(
            cgaBlade.VectorLeftContraction(_cgaEiNegVector)
        );
    }

    /// <summary>The attitude, as a Euclidean blade, of an OPNS round.</summary>
    public EuclideanSubspace DecodeOpnsRoundVGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return GetCGaEuclideanPart(
            cgaBlade.VectorLeftContraction(_cgaEiNegVector)
        );
    }

    /// <summary>The attitude, as a Euclidean blade, of an OPNS blade.</summary>
    public EuclideanSubspace DecodeOpnsBladeVGaAttitude(WittSubspace cgaBlade)
    {
        return GetOpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeOpnsRoundVGaAttitude(cgaBlade),
            CGaBladeKind.Tangent => DecodeOpnsTangentVGaAttitude(cgaBlade),
            CGaBladeKind.Flat => DecodeOpnsFlatVGaAttitude(cgaBlade),
            CGaBladeKind.Direction => DecodeOpnsDirectionVGaAttitude(cgaBlade),
            _ => throw new ArgumentException("Invalid or undefined OPNS subspace kind.", nameof(cgaBlade))
        };
    }


    /// <summary>The attitude, as a Euclidean blade, of an IPNS direction.</summary>
    public EuclideanSubspace DecodeIpnsDirectionVGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsDirection(cgaBlade));

        return DecodeIpnsDirectionVGaNormal(cgaBlade).GaUndual();
    }

    /// <summary>
    /// The attitude (direction space) of an IPNS hyperplane: the (n−1)-blade dual to its normal. Previously this
    /// returned the unit normal vector.
    /// </summary>
    public EuclideanSubspace DecodeIpnsHyperPlaneVGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsHyperPlane(cgaBlade));

        return IpnsHyperPlaneVGaNormalCore(cgaBlade.ToVector()).GaUndual();
    }

    /// <summary>The attitude, as a Euclidean blade, of an IPNS flat.</summary>
    public EuclideanSubspace DecodeIpnsFlatVGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsFlat(cgaBlade));

        return DecodeIpnsFlatVGaNormal(cgaBlade).GaUndual();
    }

    /// <summary>The attitude, as a Euclidean blade, of an IPNS tangent.</summary>
    public EuclideanSubspace DecodeIpnsTangentVGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsTangent(cgaBlade));

        // Fast bypass for Grade-1 Point Tangents
        if (cgaBlade.SubspaceDimensions == 1)
        {
            var sVector = cgaBlade.ToVector();
            var w = sVector[EoIndex];
            
            return EuclideanSpaceBase.Pseudoscalar(-w);
        }
        else
        {
            // Extract normal attitude directly via contraction and inverse pseudoscalar mapping
            var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);
            var inversePseudoscalarWeight = MinkowskiSpaceBase.InversePseudoscalarWeight();
            var vgaNormal = GetCGaEuclideanPart(
                b.Times(inversePseudoscalarWeight)
            );

            // Normalize and apply orientation parity
            var n = EuclideanSpaceBase.Dimensions;
            if ((n & 2) == 0) vgaNormal.NegateWeightInPlace();

            return vgaNormal.GaUndual();
        }
    }

    /// <summary>The attitude, as a Euclidean blade, of an IPNS hypersphere.</summary>
    public EuclideanSubspace DecodeIpnsHyperSphereVGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsPointOrHyperSphere(cgaBlade));

        var w = MinkowskiSpaceBase.InnerProduct(_cgaEiNegVector, cgaBlade.ToVector());
        return EuclideanSpaceBase.Pseudoscalar(-w);
    }

    /// <summary>The attitude, as a Euclidean blade, of an IPNS round.</summary>
    public EuclideanSubspace DecodeIpnsRoundVGaAttitude(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return DecodeIpnsRoundVGaNormal(cgaBlade).GaUndual();
    }

    /// <summary>The attitude, as a Euclidean blade, of an IPNS blade.</summary>
    public EuclideanSubspace DecodeIpnsBladeVGaAttitude(WittSubspace cgaBlade)
    {
        return GetIpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeIpnsRoundVGaAttitude(cgaBlade),
            CGaBladeKind.Tangent => DecodeIpnsTangentVGaAttitude(cgaBlade),
            CGaBladeKind.Flat => DecodeIpnsFlatVGaAttitude(cgaBlade),
            CGaBladeKind.Direction => DecodeIpnsDirectionVGaAttitude(cgaBlade),
            _ => throw new ArgumentException("Invalid or undefined IPNS subspace kind.", nameof(cgaBlade))
        };
    }

    // =====================================================================
    // Blade CGA Embedded Attitude Normals
    // =====================================================================

    /// <summary>The normal, as a conformal blade, of an OPNS direction.</summary>
    public WittSubspace DecodeOpnsDirectionCGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsDirection(cgaBlade));

        return EuclideanSubspace(DecodeOpnsDirectionVGaNormal(cgaBlade));
    }

    /// <summary>The normal, as a conformal blade, of an OPNS hyperplane.</summary>
    public WittSubspace DecodeOpnsHyperPlaneCGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsHyperPlane(cgaBlade));

        return EuclideanSubspace(DecodeOpnsHyperPlaneVGaNormal(cgaBlade));
    }

    /// <summary>The normal, as a conformal blade, of an OPNS flat.</summary>
    public WittSubspace DecodeOpnsFlatCGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsFlat(cgaBlade));

        return EuclideanSubspace(DecodeOpnsFlatVGaNormal(cgaBlade));
    }

    /// <summary>The normal, as a conformal blade, of an OPNS tangent.</summary>
    public WittSubspace DecodeOpnsTangentCGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsTangent(cgaBlade));

        // Redirect n-1 dimensions to IPNS handling
        if (cgaBlade.SubspaceDimensions == MinkowskiSpaceBase.Dimensions - 1)
        {
            // Use the metric-aware GaUndual() instead of the Euclidean Hodge Dual.
            // GetHodgeDualData() ignores the metric of the null pair (e₀, e₁),
            // corrupting the conformal representation of the point.
            var sVector = cgaBlade.GaUndual().ToVector();
            var w = sVector[EoIndex];

            var n = EuclideanSpaceBase.Dimensions;
            var sign = (n & 2) - 1;

            return MinkowskiSpaceBase.Scalar(sign * w);
        }
        else
        {
            // Extract direction/attitude directly via contraction with negative infinity
            return EuclideanSubspace(
                GetCGaEuclideanPart(
                    cgaBlade.VectorLeftContraction(_cgaEiNegVector)
                ).GaDual()
            );
        }
    }

    /// <summary>The normal, as a conformal blade, of an OPNS hypersphere.</summary>
    public WittSubspace DecodeOpnsHyperSphereCGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsPointOrHyperSphere(cgaBlade));

        return EuclideanSubspace(DecodeOpnsHyperSphereVGaNormal(cgaBlade));
    }

    /// <summary>The normal, as a conformal blade, of an OPNS round.</summary>
    public WittSubspace DecodeOpnsRoundCGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return EuclideanSubspace(DecodeOpnsRoundVGaNormal(cgaBlade));
    }

    /// <summary>The normal, as a conformal blade, of an OPNS blade.</summary>
    public WittSubspace DecodeOpnsBladeCGaNormal(WittSubspace cgaBlade)
    {
        return GetOpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeOpnsRoundCGaNormal(cgaBlade),
            CGaBladeKind.Tangent => DecodeOpnsTangentCGaNormal(cgaBlade),
            CGaBladeKind.Flat => DecodeOpnsFlatCGaNormal(cgaBlade),
            CGaBladeKind.Direction => DecodeOpnsDirectionCGaNormal(cgaBlade),
            _ => throw new ArgumentException("Invalid or undefined OPNS subspace kind.", nameof(cgaBlade))
        };
    }


    /// <summary>The normal, as a conformal blade, of an IPNS direction.</summary>
    public WittSubspace DecodeIpnsDirectionCGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsDirection(cgaBlade));

        var cgaNormal = cgaBlade.VectorLeftContraction(_cgaEoNegVector);
        
        var n = EuclideanSpaceBase.Dimensions;
        var k = n - cgaNormal.SubspaceDimensions;
        if (k.IsOdd()) cgaNormal.NegateWeightInPlace();

        return cgaNormal;
    }

    /// <summary>The normal, as a conformal blade, of an IPNS hyperplane.</summary>
    public WittSubspace DecodeIpnsHyperPlaneCGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsHyperPlane(cgaBlade));

        return EuclideanSubspace(DecodeIpnsHyperPlaneVGaNormal(cgaBlade));
    }

    /// <summary>The normal, as a conformal blade, of an IPNS flat.</summary>
    public WittSubspace DecodeIpnsFlatCGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsFlat(cgaBlade));

        return EuclideanSubspace(DecodeIpnsFlatVGaNormal(cgaBlade));
    }

    /// <summary>The normal, as a conformal blade, of an IPNS tangent.</summary>
    public WittSubspace DecodeIpnsTangentCGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsTangent(cgaBlade));

        // Fast bypass for Grade-1 Point Tangents
        if (cgaBlade.SubspaceDimensions == 1)
        {
            var sVector = cgaBlade.ToVector();
            var w = sVector[EoIndex];

            return MinkowskiSpaceBase.Scalar(-w);
        }
        else
        {
            // Extract normal attitude directly via contraction and inverse pseudoscalar mapping
            var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);
            var inversePseudoscalarWeight = MinkowskiSpaceBase.InversePseudoscalarWeight();
            var vgaNormal = GetCGaEuclideanPart(
                b.Times(inversePseudoscalarWeight)
            );

            // Normalize and apply orientation parity
            var n = EuclideanSpaceBase.Dimensions;
            if ((n & 2) == 0) vgaNormal.NegateWeightInPlace();

            return EuclideanSubspace(vgaNormal);
        }
    }

    /// <summary>The normal, as a conformal blade, of an IPNS hypersphere.</summary>
    public WittSubspace DecodeIpnsHyperSphereCGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsPointOrHyperSphere(cgaBlade));

        var w = MinkowskiSpaceBase.InnerProduct(_cgaEiNegVector, cgaBlade.ToVector());
        return MinkowskiSpaceBase.Scalar(-w);
    }

    /// <summary>The normal, as a conformal blade, of an IPNS round.</summary>
    public WittSubspace DecodeIpnsRoundCGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return EuclideanSubspace(DecodeIpnsRoundVGaNormal(cgaBlade));
    }

    /// <summary>The normal, as a conformal blade, of an IPNS blade.</summary>
    public WittSubspace DecodeIpnsBladeCGaNormal(WittSubspace cgaBlade)
    {
        return GetIpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeIpnsRoundCGaNormal(cgaBlade),
            CGaBladeKind.Tangent => DecodeIpnsTangentCGaNormal(cgaBlade),
            CGaBladeKind.Flat => DecodeIpnsFlatCGaNormal(cgaBlade),
            CGaBladeKind.Direction => DecodeIpnsDirectionCGaNormal(cgaBlade),
            _ => throw new ArgumentException("Invalid or undefined IPNS subspace kind.", nameof(cgaBlade))
        };
    }

    // =====================================================================
    // Blade VGA Embedded Attitude Normals
    // =====================================================================

    /// <summary>The normal, as a Euclidean blade, of an OPNS direction.</summary>
    public EuclideanSubspace DecodeOpnsDirectionVGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsDirection(cgaBlade));

        return DecodeOpnsDirectionVGaAttitude(cgaBlade).GaDual();
    }

    /// <summary>The normal, as a Euclidean blade, of an OPNS hyperplane.</summary>
    public EuclideanSubspace DecodeOpnsHyperPlaneVGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsHyperPlane(cgaBlade));

        return DecodeIpnsHyperPlaneVGaNormal(cgaBlade.GaDual());
    }

    /// <summary>The normal, as a Euclidean blade, of an OPNS flat.</summary>
    public EuclideanSubspace DecodeOpnsFlatVGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsFlat(cgaBlade));

        return DecodeOpnsFlatVGaAttitude(cgaBlade).GaDual();
    }

    /// <summary>The normal, as a Euclidean blade, of an OPNS tangent.</summary>
    public EuclideanSubspace DecodeOpnsTangentVGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsTangent(cgaBlade));

        // Redirect n-1 dimensions to IPNS handling
        if (cgaBlade.SubspaceDimensions == MinkowskiSpaceBase.Dimensions - 1)
        {
            // Use the metric-aware GaUndual() instead of the Euclidean Hodge Dual.
            // GetHodgeDualData() ignores the metric of the null pair (e₀, e₁),
            // corrupting the conformal representation of the point.
            var sVector = cgaBlade.GaUndual().ToVector();
            var w = sVector[EoIndex];

            var n = EuclideanSpaceBase.Dimensions;
            var sign = (n & 2) - 1;

            return EuclideanSpaceBase.Scalar(sign * w);
        }
        else
        {
            // Extract direction/attitude directly via contraction with negative infinity
            var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);
            return GetCGaEuclideanPart(b).GaDual();
        }
    }

    /// <summary>The normal, as a Euclidean blade, of an OPNS hypersphere.</summary>
    public EuclideanSubspace DecodeOpnsHyperSphereVGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsPointOrHyperSphere(cgaBlade));

        return DecodeIpnsHyperSphereVGaNormal(cgaBlade.GaDual());
    }

    /// <summary>The normal, as a Euclidean blade, of an OPNS round.</summary>
    public EuclideanSubspace DecodeOpnsRoundVGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return DecodeOpnsRoundVGaAttitude(cgaBlade).GaDual();
    }

    /// <summary>The normal, as a Euclidean blade, of an OPNS blade.</summary>
    public EuclideanSubspace DecodeOpnsBladeVGaNormal(WittSubspace cgaBlade)
    {
        return GetOpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeOpnsRoundVGaNormal(cgaBlade),
            CGaBladeKind.Tangent => DecodeOpnsTangentVGaNormal(cgaBlade),
            CGaBladeKind.Flat => DecodeOpnsFlatVGaNormal(cgaBlade),
            CGaBladeKind.Direction => DecodeOpnsDirectionVGaNormal(cgaBlade),
            _ => throw new ArgumentException("Invalid or undefined OPNS subspace kind.", nameof(cgaBlade))
        };
    }


    /// <summary>The normal, as a Euclidean blade, of an IPNS direction.</summary>
    public EuclideanSubspace DecodeIpnsDirectionVGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsDirection(cgaBlade));

        var cgaNormal = cgaBlade.VectorLeftContraction(_cgaEoNegVector);
        var vgaNormal = GetCGaEuclideanPart(cgaNormal);

        var n = EuclideanSpaceBase.Dimensions;
        var k = n - vgaNormal.SubspaceDimensions;
        if (k.IsOdd()) vgaNormal.NegateWeightInPlace();

        return vgaNormal;
    }

    /// <summary>
    /// The normal of an IPNS hyperplane as a weighted Euclidean 1-blade, with the same orientation convention as
    /// <see cref="DecodeIpnsFlatVGaNormal"/>. Previously this returned the (n−1)-dimensional complement with weight ±1.
    /// </summary>
    public EuclideanSubspace DecodeIpnsHyperPlaneVGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsHyperPlane(cgaBlade));

        return IpnsHyperPlaneVGaNormalCore(cgaBlade.ToVector());
    }

    /// <summary>The normal, as a Euclidean blade, of an IPNS flat.</summary>
    public EuclideanSubspace DecodeIpnsFlatVGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsFlat(cgaBlade));

        // IPNS Flat E* extraction natively drops e_infinity components 
        // bypassing GaUndual() completely.
        var vgaNormal = GetCGaEuclideanPart(cgaBlade);

        var n = EuclideanSpaceBase.Dimensions;
        var k = n - vgaNormal.SubspaceDimensions;
        if (k.IsEven()) vgaNormal.NegateWeightInPlace();

        return vgaNormal;
    }

    /// <summary>The normal, as a Euclidean blade, of an IPNS tangent.</summary>
    public EuclideanSubspace DecodeIpnsTangentVGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsTangent(cgaBlade));

        // Fast bypass for Grade-1 Point Tangents
        if (cgaBlade.SubspaceDimensions == 1)
        {
            var sVector = cgaBlade.ToVector();
            var w = sVector[EoIndex];

            return EuclideanSpaceBase.Scalar(-w);
        }
        else
        {
            // Extract normal attitude directly via contraction and inverse pseudoscalar mapping
            var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);
            var inversePseudoscalarWeight = MinkowskiSpaceBase.InversePseudoscalarWeight();
            var vgaNormal = GetCGaEuclideanPart(
                b.Times(inversePseudoscalarWeight)
            );

            // Normalize and apply orientation parity
            var n = EuclideanSpaceBase.Dimensions;
            if ((n & 2) == 0) vgaNormal.NegateWeightInPlace();

            return vgaNormal;
        }
    }

    /// <summary>The normal, as a Euclidean blade, of an IPNS hypersphere.</summary>
    public EuclideanSubspace DecodeIpnsHyperSphereVGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsPointOrHyperSphere(cgaBlade));

        var w = MinkowskiSpaceBase.InnerProduct(_cgaEiNegVector, cgaBlade.ToVector());
        return EuclideanSpaceBase.Scalar(-w);
    }

    /// <summary>The normal, as a Euclidean blade, of an IPNS round.</summary>
    public EuclideanSubspace DecodeIpnsRoundVGaNormal(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);
        var inversePseudoscalarWeight = MinkowskiSpaceBase.InversePseudoscalarWeight();

        var n = EuclideanSpaceBase.Dimensions;
        var sign = (n & 2) - 1;
        return GetCGaEuclideanPart(
            b.Times(sign * inversePseudoscalarWeight)
        );
    }

    /// <summary>The normal, as a Euclidean blade, of an IPNS blade.</summary>
    public EuclideanSubspace DecodeIpnsBladeVGaNormal(WittSubspace cgaBlade)
    {
        return GetIpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeIpnsRoundVGaNormal(cgaBlade),
            CGaBladeKind.Tangent => DecodeIpnsTangentVGaNormal(cgaBlade),
            CGaBladeKind.Flat => DecodeIpnsFlatVGaNormal(cgaBlade),
            CGaBladeKind.Direction => DecodeIpnsDirectionVGaNormal(cgaBlade),
            _ => throw new ArgumentException("Invalid or undefined IPNS subspace kind.", nameof(cgaBlade))
        };
    }

    // =====================================================================
    // Blade Weights
    // =====================================================================

    /// <summary>The weight of an OPNS direction.</summary>
    public double DecodeOpnsDirectionWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsDirection(cgaBlade));

        return cgaBlade.VectorLeftContraction(_cgaEoNegVector).Magnitude();
    }

    /// <summary>The weight of an OPNS hyperplane.</summary>
    public double DecodeOpnsHyperPlaneWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsHyperPlane(cgaBlade));

        return DecodeIpnsHyperPlaneWeight(cgaBlade.GaDual());
    }

    /// <summary>The weight of an OPNS flat.</summary>
    public double DecodeOpnsFlatWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsFlat(cgaBlade));

        return cgaBlade
            .VectorLeftContraction(_cgaEiNegVector)
            .VectorLeftContraction(_cgaEoNegVector)
            .Magnitude();
    }

    /// <summary>The weight of an OPNS tangent.</summary>
    public double DecodeOpnsTangentWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsTangent(cgaBlade));

        return cgaBlade.VectorLeftContraction(_cgaEiNegVector).Magnitude();
    }

    /// <summary>The weight of an OPNS hypersphere.</summary>
    public double DecodeOpnsHyperSphereWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsPointOrHyperSphere(cgaBlade));

        return cgaBlade.VectorLeftContraction(_cgaEiNegVector).Magnitude();
    }

    /// <summary>The weight of an OPNS round.</summary>
    public double DecodeOpnsRoundWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return cgaBlade.VectorLeftContraction(_cgaEiNegVector).Magnitude();
    }

    /// <summary>The weight of an OPNS blade.</summary>
    public double DecodeOpnsBladeWeight(WittSubspace cgaBlade)
    {
        return GetOpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => cgaBlade.VectorLeftContraction(_cgaEiNegVector).Magnitude(),
            CGaBladeKind.Tangent => cgaBlade.VectorLeftContraction(_cgaEiNegVector).Magnitude(),
            CGaBladeKind.Flat => cgaBlade.VectorLeftContraction(_cgaEiNegVector).VectorLeftContraction(_cgaEoNegVector).Magnitude(),
            CGaBladeKind.Direction => cgaBlade.VectorLeftContraction(_cgaEoNegVector).Magnitude(),
            _ => throw new ArgumentException()
        };
    }


    /// <summary>The weight of an IPNS direction.</summary>
    public double DecodeIpnsDirectionWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsDirection(cgaBlade));

        return cgaBlade.VectorLeftContraction(_cgaEoNegVector).Magnitude();
    }

    /// <summary>The weight of an IPNS hyperplane.</summary>
    public double DecodeIpnsHyperPlaneWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsHyperPlane(cgaBlade));

        // For an IPNS hyperplane π = n + δe_∞ = (0, −δ, n), the weight is |n|.
        return EuclideanNorm(cgaBlade.ToVector());
    }

    /// <summary>The weight of an IPNS flat.</summary>
    public double DecodeIpnsFlatWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsFlat(cgaBlade));

        if (cgaBlade.SubspaceDimensions == 1)
            return EuclideanNorm(cgaBlade.ToVector());

        // Bypasses GaUndual() → (−e_∞) → (−e_o) entirely.
        return GetCGaEuclideanPart(cgaBlade).Magnitude();
    }

    /// <summary>The weight of an IPNS tangent.</summary>
    public double DecodeIpnsTangentWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsTangent(cgaBlade));

        return cgaBlade.VectorLeftContraction(_cgaEiNegVector).Magnitude();
    }

    /// <summary>The weight of an IPNS hypersphere.</summary>
    public double DecodeIpnsHyperSphereWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsPointOrHyperSphere(cgaBlade));

        // Weight = |e_o coefficient| = |σ[0]|.
        return Math.Abs(cgaBlade.ToVector()[EoIndex]);
    }

    /// <summary>The weight of an IPNS round.</summary>
    public double DecodeIpnsRoundWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return cgaBlade.VectorLeftContraction(_cgaEiNegVector).Magnitude();
    }

    /// <summary>The weight of an IPNS blade.</summary>
    public double DecodeIpnsBladeWeight(WittSubspace cgaBlade)
    {
        return GetIpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeIpnsRoundWeight(cgaBlade),
            CGaBladeKind.Tangent => DecodeIpnsTangentWeight(cgaBlade),
            CGaBladeKind.Flat => DecodeIpnsFlatWeight(cgaBlade),
            CGaBladeKind.Direction => DecodeIpnsDirectionWeight(cgaBlade),
            _ => throw new ArgumentException("Invalid or undefined IPNS subspace kind.", nameof(cgaBlade))
        };
    }

    
    /// <summary>The weight of a direction.</summary>
    public double DecodeDirectionWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(IsDirection(cgaBlade));

        return cgaBlade.VectorLeftContraction(_cgaEoNegVector).Magnitude();
    }

    /// <summary>The weight of a flat.</summary>
    public double DecodeFlatWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(IsFlat(cgaBlade));

        var eiWedgeZero = IsEiWedgeZero(cgaBlade);
        var eiContractionZero = IsEiContractionZero(cgaBlade);
        
        if (eiWedgeZero && !eiContractionZero) 
            return DecodeOpnsFlatWeight(cgaBlade);
        
        if (!eiWedgeZero && eiContractionZero) 
            return DecodeIpnsFlatWeight(cgaBlade);

        throw new InvalidOperationException("The CGA blade is not a flat!");
    }

    /// <summary>The weight of a tangent.</summary>
    public double DecodeTangentWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(IsTangent(cgaBlade));

        return cgaBlade.VectorLeftContraction(_cgaEiNegVector).Magnitude();
    }

    /// <summary>The weight of a round.</summary>
    public double DecodeRoundWeight(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return cgaBlade.VectorLeftContraction(_cgaEiNegVector).Magnitude();
    }

    /// <summary>The weight of a blade.</summary>
    public double DecodeBladeWeight(WittSubspace cgaBlade)
    {
        var eiWedgeZero = IsEiWedgeZero(cgaBlade);
        var eiContrZero = IsEiContractionZero(cgaBlade);

        // It's a direction
        if (eiWedgeZero && eiContrZero)
            return cgaBlade.VectorLeftContraction(_cgaEoNegVector).Magnitude();
        
        // It's an OPNS flat
        if (eiWedgeZero && !eiContrZero) 
            return cgaBlade
                .VectorLeftContraction(_cgaEiNegVector)
                .VectorLeftContraction(_cgaEoNegVector)
                .Magnitude();
        
        // It's an IPNS flat
        if (!eiWedgeZero && eiContrZero) 
            return GetCGaEuclideanPart(cgaBlade).Magnitude();

        // It's a round or tangent
        return cgaBlade.VectorLeftContraction(_cgaEiNegVector).Magnitude();
    }

    // =====================================================================
    // Blade Centers
    // =====================================================================

    /// <summary>
    /// The Euclidean centre of an OPNS hyperplane. With a <paramref name="probePoint"/>, the centre is the point of
    /// the flat closest to it, otherwise the one closest to the origin.
    /// </summary>
    public RealVector DecodeOpnsHyperPlaneCenter(WittSubspace cgaBlade, RealVector? probePoint = null)
    {
        Debug.Assert(IsOpnsHyperPlane(cgaBlade));

        return DecodeIpnsHyperPlaneCenter(cgaBlade.GaDual(), probePoint);
    }

    /// <summary>
    /// The Euclidean centre of an OPNS flat. With a <paramref name="probePoint"/>, the centre is the point of the
    /// flat closest to it, otherwise the one closest to the origin.
    /// </summary>
    public RealVector DecodeOpnsFlatCenter(WittSubspace cgaBlade, RealVector? probePoint = null)
    {
        Debug.Assert(IsOpnsFlat(cgaBlade));

        // (q ⌋ X)/X is the metric projection of q. 
        // Bypasses GaOp, FactorOut, and ToVector completely. O(N K^2).
        var qVector = probePoint == null ? _cgaEoVector : PointVector(probePoint);
        var v = cgaBlade.ProjectVector(qVector);
        var w = v[EoIndex];
        return ExtractEuclideanPoint(v, w);
    }

    /// <summary>The Euclidean centre of an OPNS tangent.</summary>
    public RealVector DecodeOpnsTangentCenter(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsTangent(cgaBlade));

        return DecodeRound(cgaBlade, isTangent: true).Center;
    }

    /// <summary>The Euclidean centre of an OPNS hypersphere.</summary>
    public RealVector DecodeOpnsHyperSphereCenter(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsPointOrHyperSphere(cgaBlade));

        return DecodeIpnsHyperSphereCenter(cgaBlade.GaDual());
    }

    /// <summary>The Euclidean centre of an OPNS round.</summary>
    public RealVector DecodeOpnsRoundCenter(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return DecodeRound(cgaBlade).Center;
    }

    /// <summary>
    /// The Euclidean centre of an OPNS blade. With a <paramref name="probePoint"/>, the centre is the point of the
    /// flat closest to it, otherwise the one closest to the origin.
    /// </summary>
    public RealVector DecodeOpnsBladeCenter(WittSubspace cgaBlade, RealVector? probePoint = null)
    {
        return GetOpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeOpnsRoundCenter(cgaBlade),
            CGaBladeKind.Tangent => DecodeOpnsTangentCenter(cgaBlade),
            CGaBladeKind.Flat => DecodeOpnsFlatCenter(cgaBlade, probePoint),
            CGaBladeKind.Direction => RealVector.Build.Sparse(EuclideanSpaceBase.Dimensions),
            _ => throw new ArgumentException("Invalid or undefined OPNS subspace kind.", nameof(cgaBlade))
        };
    }


    /// <summary>
    /// The Euclidean centre of an IPNS hyperplane. With a <paramref name="probePoint"/>, the centre is the point of
    /// the flat closest to it, otherwise the one closest to the origin.
    /// </summary>
    public RealVector DecodeIpnsHyperPlaneCenter(WittSubspace cgaBlade, RealVector? probePoint = null)
    {
        Debug.Assert(IsIpnsHyperPlane(cgaBlade));

        return IpnsHyperPlaneCenterCore(cgaBlade.ToVector(), probePoint);
    }

    /// <summary>
    /// The Euclidean centre of an IPNS flat. With a <paramref name="probePoint"/>, the centre is the point of the
    /// flat closest to it, otherwise the one closest to the origin.
    /// </summary>
    public RealVector DecodeIpnsFlatCenter(WittSubspace cgaBlade, RealVector? probePoint = null)
    {
        Debug.Assert(IsIpnsFlat(cgaBlade));

        // O(N) path for hyperplanes.
        if (cgaBlade.SubspaceDimensions == 1)
            return IpnsHyperPlaneCenterCore(cgaBlade.ToVector(), probePoint);

        // The rejection of q from the IPNS flat is its projection onto the OPNS flat: the foot point of q.
        var qVec = probePoint is null ? _cgaEoVector : PointVector(probePoint);
        var v = cgaBlade.RejectVector(qVec);
        var w = v[EoIndex];
        return ExtractEuclideanPoint(v, w);
    }

    /// <summary>The Euclidean centre of an IPNS tangent.</summary>
    public RealVector DecodeIpnsTangentCenter(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsTangent(cgaBlade));

        return DecodeRound(cgaBlade, isTangent: true).Center;
    }

    /// <summary>The Euclidean centre of an IPNS hypersphere.</summary>
    public RealVector DecodeIpnsHyperSphereCenter(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsPointOrHyperSphere(cgaBlade));

        if (!TryDecodeIpnsHyperSphereCore(cgaBlade.ToVector(), out _, out var center, out _))
            throw new InvalidOperationException("Degenerate hypersphere: cannot extract center from zero weight.");

        return center;
    }

    /// <summary>The Euclidean centre of an IPNS round.</summary>
    public RealVector DecodeIpnsRoundCenter(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return DecodeRound(cgaBlade).Center;
    }

    /// <summary>
    /// The Euclidean centre of an IPNS blade. With a <paramref name="probePoint"/>, the centre is the point of the
    /// flat closest to it, otherwise the one closest to the origin.
    /// </summary>
    public RealVector DecodeIpnsBladeCenter(WittSubspace cgaBlade, RealVector? probePoint = null)
    {
        return GetIpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeIpnsRoundCenter(cgaBlade),
            CGaBladeKind.Tangent => DecodeIpnsTangentCenter(cgaBlade),
            CGaBladeKind.Flat => DecodeIpnsFlatCenter(cgaBlade, probePoint),
            CGaBladeKind.Direction => RealVector.Build.Sparse(EuclideanSpaceBase.Dimensions),
            _ => throw new ArgumentException("Invalid or undefined IPNS subspace kind.", nameof(cgaBlade))
        };
    }


    /// <summary>The weight and the Euclidean centre of an OPNS hypersphere.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public (double Weight, RealVector Center) DecodeOpnsHyperSphereWeightAndCenter(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsPointOrHyperSphere(cgaBlade));

        return DecodeIpnsHyperSphereWeightAndCenter(cgaBlade.GaDual());
    }

    /// <summary>
    /// The Euclidean centre and the squared radius of an OPNS hypersphere. An imaginary sphere has a negative squared
    /// radius.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public (RealVector Center, double SquaredRadius) DecodeOpnsHyperSphereCenterAndSquaredRadius(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsPointOrHyperSphere(cgaBlade));

        return DecodeIpnsHyperSphereCenterAndSquaredRadius(cgaBlade.GaDual());
    }

    /// <summary>
    /// The Euclidean centre and the squared radius of an OPNS round. An imaginary sphere has a negative squared
    /// radius.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public (RealVector Center, double SquaredRadius) DecodeOpnsRoundCenterAndSquaredRadius(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return DecodeRound(cgaBlade, isIpns: false);
    }

    
    /// <summary>The weight and the Euclidean centre of an IPNS hypersphere.</summary>
    public (double Weight, RealVector Center) DecodeIpnsHyperSphereWeightAndCenter(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsPointOrHyperSphere(cgaBlade));

        if (!TryDecodeIpnsHyperSphereCore(cgaBlade.ToVector(), out var w, out var center, out _))
            throw new InvalidOperationException("Degenerate hypersphere: weight is zero.");

        return (Math.Abs(w), center);
    }

    /// <summary>
    /// The Euclidean centre and the squared radius of an IPNS hypersphere. An imaginary sphere has a negative squared
    /// radius.
    /// </summary>
    public (RealVector Center, double SquaredRadius) DecodeIpnsHyperSphereCenterAndSquaredRadius(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsPointOrHyperSphere(cgaBlade));

        if (!TryDecodeIpnsHyperSphereCore(cgaBlade.ToVector(), out _, out var center, out var squaredRadius))
            throw new InvalidOperationException("Degenerate hypersphere: weight is zero.");

        return (center, squaredRadius);
    }

    /// <summary>
    /// The Euclidean centre and the squared radius of an IPNS round. An imaginary sphere has a negative squared
    /// radius.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public (RealVector Center, double SquaredRadius) DecodeIpnsRoundCenterAndSquaredRadius(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return DecodeRound(cgaBlade, isIpns: true);
    }

    // =====================================================================
    // Round Radius
    // =====================================================================

    /// <summary>The squared radius of an OPNS hypersphere. An imaginary sphere has a negative squared radius.</summary>
    public double DecodeOpnsHyperSphereSquaredRadius(WittSubspace cgaBlade)
    {
        Debug.Assert(IsOpnsPointOrHyperSphere(cgaBlade));

        return DecodeIpnsHyperSphereSquaredRadius(cgaBlade.GaDual());
    }

    /// <summary>The squared radius of an OPNS round. An imaginary sphere has a negative squared radius.</summary>
    public double DecodeOpnsRoundSquaredRadius(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return DecodeRound(cgaBlade, isIpns: false).SquaredRadius;
    }

    /// <summary>The squared radius of an OPNS blade.</summary>
    public double DecodeOpnsBladeSquaredRadius(WittSubspace cgaBlade)
    {
        return GetOpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeOpnsRoundSquaredRadius(cgaBlade),
            CGaBladeKind.Tangent => 0d,
            CGaBladeKind.Flat => 0d,
            CGaBladeKind.Direction => 0d,
            _ => throw new ArgumentException("Invalid or undefined OPNS subspace kind.", nameof(cgaBlade))
        };
    }


    /// <summary>The squared radius of an IPNS hypersphere. An imaginary sphere has a negative squared radius.</summary>
    public double DecodeIpnsHyperSphereSquaredRadius(WittSubspace cgaBlade)
    {
        Debug.Assert(IsIpnsPointOrHyperSphere(cgaBlade));

        // A blade with no e_o component is a hyperplane; its radius is reported as 0, as before.
        return TryDecodeIpnsHyperSphereCore(cgaBlade.ToVector(), out _, out _, out var squaredRadius)
            ? squaredRadius
            : 0.0;
    }

    /// <summary>The squared radius of an IPNS round. An imaginary sphere has a negative squared radius.</summary>
    public double DecodeIpnsRoundSquaredRadius(WittSubspace cgaBlade)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return DecodeRound(cgaBlade, isIpns: true).SquaredRadius;
    }

    /// <summary>The squared radius of an IPNS blade.</summary>
    public double DecodeIpnsBladeSquaredRadius(WittSubspace cgaBlade)
    {
        return GetIpnsBladeKind(cgaBlade) switch
        {
            CGaBladeKind.Round => DecodeIpnsRoundSquaredRadius(cgaBlade),
            CGaBladeKind.Tangent => 0d,
            CGaBladeKind.Flat => 0d,
            CGaBladeKind.Direction => 0d,
            _ => throw new ArgumentException("Invalid or undefined IPNS subspace kind.", nameof(cgaBlade))
        };
    }

    // =====================================================================
    // Distance Computations
    // =====================================================================

    /// <summary>True when a Euclidean point lies on an OPNS flat, up to the tolerance.</summary>
    public bool OpnsFlatContainsPoint(WittSubspace cgaBlade, RealVector point)
    {
        Debug.Assert(IsOpnsFlat(cgaBlade));

        // Uses O(N) pure Euclidean projection, bypassing SVD entirely.
        return OpnsFlatDistanceToPoint(cgaBlade, point).IsNearZero(Tolerances.Geometric);
    }
    
    /// <summary>True when a Euclidean point lies on an OPNS round, up to the tolerance.</summary>
    public bool OpnsRoundContainsPoint(WittSubspace cgaBlade, RealVector point)
    {
        // Scale tolerance by the round's real radius to account for floating-point 
        // expansion on massive spheres.
        var radius = DecodeOpnsRoundSquaredRadius(cgaBlade).SqrtOfAbs();

        // Uses O(N) pure Euclidean projection, bypassing SVD entirely.
        return OpnsRoundDistanceToPoint(cgaBlade, point).IsNearZero(Tolerances.Geometric * Math.Max(1.0, radius));
    }


    /// <summary>True when a Euclidean point lies on an IPNS flat, up to the tolerance.</summary>
    public bool IpnsFlatContainsPoint(WittSubspace cgaBlade, RealVector point)
    {
        Debug.Assert(IsIpnsFlat(cgaBlade));

        return IsPointMetricOrthogonalTo(cgaBlade, point);
    }

    /// <summary>True when a Euclidean point lies on an IPNS round, up to the tolerance.</summary>
    public bool IpnsRoundContainsPoint(WittSubspace cgaBlade, RealVector point)
    {
        Debug.Assert(HasRoundCenter(cgaBlade));

        return IsPointMetricOrthogonalTo(cgaBlade, point);
    }


    /// <summary>The Euclidean distance between a point and an OPNS flat.</summary>
    public double OpnsFlatDistanceToPoint(WittSubspace cgaBlade, RealVector point)
    {
        // DecodeOpnsFlatCenter with a probe point inherently computes the orthogonal projection
        var projectedPoint = DecodeOpnsFlatCenter(cgaBlade, point);

        return point.EuclideanDistance(projectedPoint);
    }

    /// <summary>The Euclidean distance between a point and an OPNS tangent.</summary>
    public double OpnsTangentDistanceToPoint(WittSubspace cgaBlade, RealVector point)
    {
        var center = DecodeOpnsTangentCenter(cgaBlade);

        return point.EuclideanDistance(center);
    }

    /// <summary>
    /// The Euclidean distance between a point and an OPNS round. For an imaginary round, it is the distance to the
    /// centre.
    /// </summary>
    public double OpnsRoundDistanceToPoint(WittSubspace cgaBlade, RealVector point)
    {
        var (center, squaredRadius) = DecodeOpnsRoundCenterAndSquaredRadius(cgaBlade);

        // Clamp negative (imaginary) radii to 0 to safely degrade to center-point distance
        var radius = squaredRadius > 0d ? Math.Sqrt(squaredRadius) : 0d;

        var vgaAttitude = DecodeOpnsRoundVGaAttitude(cgaBlade);
        var v = point - center;

        // Project onto the round's carrier subspace
        var vParallel = vgaAttitude.ProjectVector(v);
        var vPerpSq = 0.0;

        // O(N) allocation-free extraction of perpendicular squared length
        if (v is DenseVector dv && vParallel is DenseVector dp)
        {
            var vVals = dv.Values;
            var pVals = dp.Values;
            for (var i = 0; i < vVals.Length; i++)
            {
                var diff = vVals[i] - pVals[i];
                vPerpSq += diff * diff;
            }
        }
        else
        {
            for (var i = 0; i < v.Count; i++)
            {
                var diff = v[i] - vParallel[i];
                vPerpSq += diff * diff;
            }
        }

        var dParallel = vParallel.L2Norm();
        var distToBoundary = dParallel - radius;

        return Math.Sqrt(vPerpSq + distToBoundary * distToBoundary);
    }


    /// <summary>The Euclidean distance between a point and an IPNS flat.</summary>
    public double IpnsFlatDistanceToPoint(WittSubspace cgaBlade, RealVector point)
    {
        // DecodeIpnsFlatCenter with a probe point inherently computes the orthogonal projection
        var projectedPoint = DecodeIpnsFlatCenter(cgaBlade, point);

        return point.EuclideanDistance(projectedPoint);
    }

    /// <summary>The Euclidean distance between a point and an IPNS tangent.</summary>
    public double IpnsTangentDistanceToPoint(WittSubspace cgaBlade, RealVector point)
    {
        var center = DecodeIpnsTangentCenter(cgaBlade);

        return point.EuclideanDistance(center);
    }

    /// <summary>
    /// The Euclidean distance between a point and an IPNS round. For an imaginary round, it is the distance to the
    /// centre.
    /// </summary>
    public double IpnsRoundDistanceToPoint(WittSubspace cgaBlade, RealVector point)
    {
        var (center, squaredRadius) = DecodeIpnsRoundCenterAndSquaredRadius(cgaBlade);

        // Clamp negative (imaginary) radii to 0 to safely degrade to center-point distance
        var radius = squaredRadius > 0d ? Math.Sqrt(squaredRadius) : 0d;

        // For IPNS, extracting the Normal avoids calculating an O(N^2) Hodge Dual
        var vgaNormal = DecodeIpnsRoundVGaNormal(cgaBlade);
        var v = point - center;

        // Projecting onto the normal isolates the perpendicular component natively
        var vPerp = vgaNormal.ProjectVector(v);
        var vParallelSq = 0.0;

        // O(N) allocation-free extraction of parallel squared length
        if (v is DenseVector dv && vPerp is DenseVector dp)
        {
            var vVals = dv.Values;
            var pVals = dp.Values;
            for (var i = 0; i < vVals.Length; i++)
            {
                var diff = vVals[i] - pVals[i];
                vParallelSq += diff * diff;
            }
        }
        else
        {
            for (var i = 0; i < v.Count; i++)
            {
                var diff = v[i] - vPerp[i];
                vParallelSq += diff * diff;
            }
        }

        var dParallel = Math.Sqrt(vParallelSq);
        var dPerpSq = vPerp.DotProduct(vPerp);

        var distToBoundary = dParallel - radius;

        return Math.Sqrt(dPerpSq + distToBoundary * distToBoundary);
    }

    // =====================================================================
    // Supporting Simplex
    // =====================================================================

    /// <summary>Points on an OPNS flat that are the vertices of a regular simplex.</summary>
    public RealVector[] DecodeOpnsFlatSimplexPoints(WittSubspace cgaBlade)
    {
        return DecodeOpnsFlat(cgaBlade).GetSupportingSimplexPoints();
    }

    /// <summary>Points on an OPNS round that are the vertices of a regular simplex.</summary>
    public RealVector[] DecodeOpnsRoundSimplexPoints(WittSubspace cgaBlade)
    {
        return DecodeOpnsRound(cgaBlade).GetSupportingSimplexPoints();
    }
    
    
    /// <summary>Points on an IPNS flat that are the vertices of a regular simplex.</summary>
    public RealVector[] DecodeIpnsFlatSimplexPoints(WittSubspace cgaBlade)
    {
        return DecodeIpnsFlat(cgaBlade).GetSupportingSimplexPoints();
    }

    /// <summary>Points on an IPNS round that are the vertices of a regular simplex.</summary>
    public RealVector[] DecodeIpnsRoundSimplexPoints(WittSubspace cgaBlade)
    {
        return DecodeIpnsRound(cgaBlade).GetSupportingSimplexPoints();
    }

    // =====================================================================
    // Blade Conversion
    // =====================================================================

    /// <summary>The OPNS flat with the attitude of an OPNS direction and the given centre.</summary>
    public WittSubspace OpnsDirectionToFlat(WittSubspace cgaBlade, RealVector center)
    {
        var components = DecodeOpnsDirection(cgaBlade);

        return OpnsFlat(center, components.GetVGaAttitude());
    }
    
    /// <summary>The OPNS tangent with the attitude of an OPNS direction and the given centre.</summary>
    public WittSubspace OpnsDirectionToTangent(WittSubspace cgaBlade, RealVector center)
    {
        var components = DecodeOpnsDirection(cgaBlade);

        return OpnsTangent(center, components.GetVGaAttitude());
    }

    /// <summary>The OPNS round with the attitude of an OPNS direction and the given centre and squared radius.</summary>
    public WittSubspace OpnsDirectionToRound(WittSubspace cgaBlade, RealVector center, double squaredRadius)
    {
        var components = DecodeOpnsDirection(cgaBlade);

        return OpnsRound(center, components.GetVGaAttitude(), squaredRadius);
    }

    
    /// <summary>The OPNS direction with the attitude of an OPNS flat.</summary>
    public WittSubspace OpnsFlatToDirection(WittSubspace cgaBlade)
    {
        var attitude = DecodeOpnsFlatVGaAttitude(cgaBlade);
        
        return OpnsDirection(attitude);
    }

    /// <summary>The OPNS tangent with the attitude of an OPNS flat and its centre.</summary>
    public WittSubspace OpnsFlatToTangent(WittSubspace cgaBlade, RealVector? probePoint = null)
    {
        var components = DecodeOpnsFlat(cgaBlade, probePoint);
        
        return components.GetOpnsTangentBlade();
    }

    /// <summary>The OPNS round with the attitude of an OPNS flat and its centre, and the given squared radius.</summary>
    public WittSubspace OpnsFlatToRound(WittSubspace cgaBlade, double squaredRadius, RealVector? probePoint = null)
    {
        var components = DecodeOpnsFlat(cgaBlade, probePoint);
        
        return OpnsRound(components.Center, components.GetVGaAttitude(), squaredRadius);
    }

    
    /// <summary>The OPNS direction with the attitude of an OPNS tangent.</summary>
    public WittSubspace OpnsTangentToDirection(WittSubspace cgaBlade)
    {
        var attitude = DecodeOpnsTangentVGaAttitude(cgaBlade);
        
        return OpnsDirection(attitude);
    }

    /// <summary>The OPNS flat with the attitude of an OPNS tangent and its centre.</summary>
    public WittSubspace OpnsTangentToFlat(WittSubspace cgaBlade)
    {
        var components = DecodeOpnsTangent(cgaBlade);
        
        return components.GetOpnsFlatBlade();
    }

    /// <summary>
    /// The OPNS round with the attitude of an OPNS tangent and its centre, and the given squared radius.
    /// </summary>
    public WittSubspace OpnsTangentToRound(WittSubspace cgaBlade, double squaredRadius)
    {
        var components = DecodeOpnsTangent(cgaBlade);
        
        return OpnsRound(components.Center, components.GetVGaAttitude(), squaredRadius);
    }

    
    /// <summary>The OPNS direction with the attitude of an OPNS round.</summary>
    public WittSubspace OpnsRoundToDirection(WittSubspace cgaBlade)
    {
        var attitude = DecodeOpnsRoundVGaAttitude(cgaBlade);
        
        return OpnsDirection(attitude);
    }

    /// <summary>The OPNS flat with the attitude of an OPNS round and its centre.</summary>
    public WittSubspace OpnsRoundToFlat(WittSubspace cgaBlade)
    {
        var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);

        return OpnsFlat(DecodeRound(cgaBlade).Center, GetCGaEuclideanPart(b));
    }

    /// <summary>The OPNS tangent with the attitude of an OPNS round and its centre.</summary>
    public WittSubspace OpnsRoundToTangent(WittSubspace cgaBlade)
    {
        var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);

        return OpnsTangent(DecodeRound(cgaBlade).Center, GetCGaEuclideanPart(b));
    }

    
    /// <summary>The IPNS flat with the attitude of an IPNS direction and the given centre.</summary>
    public WittSubspace IpnsDirectionToFlat(WittSubspace cgaBlade, RealVector center)
    {
        var components = DecodeIpnsDirection(cgaBlade);

        return IpnsFlat(center, components.GetVGaAttitude());
    }
    
    /// <summary>The IPNS tangent with the attitude of an IPNS direction and the given centre.</summary>
    public WittSubspace IpnsDirectionToTangent(WittSubspace cgaBlade, RealVector center)
    {
        var components = DecodeIpnsDirection(cgaBlade);

        return IpnsTangent(center, components.GetVGaAttitude());
    }

    /// <summary>The IPNS round with the attitude of an IPNS direction and the given centre and squared radius.</summary>
    public WittSubspace IpnsDirectionToRound(WittSubspace cgaBlade, RealVector center, double squaredRadius)
    {
        var components = DecodeIpnsDirection(cgaBlade);

        return IpnsRound(center, components.GetVGaAttitude(), squaredRadius);
    }

    
    /// <summary>The IPNS direction with the attitude of an IPNS flat.</summary>
    public WittSubspace IpnsFlatToDirection(WittSubspace cgaBlade)
    {
        var attitude = DecodeIpnsFlatVGaAttitude(cgaBlade);
        
        return IpnsDirection(attitude);
    }

    /// <summary>The IPNS tangent with the attitude of an IPNS flat and its centre.</summary>
    public WittSubspace IpnsFlatToTangent(WittSubspace cgaBlade, RealVector? probePoint = null)
    {
        var components = DecodeIpnsFlat(cgaBlade, probePoint);
        
        return components.GetIpnsTangentBlade();
    }

    /// <summary>The IPNS round with the attitude of an IPNS flat and its centre, and the given squared radius.</summary>
    public WittSubspace IpnsFlatToRound(WittSubspace cgaBlade, double squaredRadius, RealVector? probePoint = null)
    {
        var components = DecodeIpnsFlat(cgaBlade, probePoint);
        
        return IpnsRound(components.Center, components.GetVGaAttitude(), squaredRadius);
    }

    
    /// <summary>The IPNS direction with the attitude of an IPNS tangent.</summary>
    public WittSubspace IpnsTangentToDirection(WittSubspace cgaBlade)
    {
        var attitude = DecodeIpnsTangentVGaAttitude(cgaBlade);
        
        return IpnsDirection(attitude);
    }

    /// <summary>The IPNS flat with the attitude of an IPNS tangent and its centre.</summary>
    public WittSubspace IpnsTangentToFlat(WittSubspace cgaBlade)
    {
        var components = DecodeIpnsTangent(cgaBlade);
        
        return components.GetIpnsFlatBlade();
    }

    /// <summary>
    /// The IPNS round with the attitude of an IPNS tangent and its centre, and the given squared radius.
    /// </summary>
    public WittSubspace IpnsTangentToRound(WittSubspace cgaBlade, double squaredRadius)
    {
        var components = DecodeIpnsTangent(cgaBlade);
        
        return IpnsRound(components.Center, components.GetVGaAttitude(), squaredRadius);
    }

    
    /// <summary>The IPNS direction with the attitude of an IPNS round.</summary>
    public WittSubspace IpnsRoundToDirection(WittSubspace cgaBlade)
    {
        var attitude = DecodeIpnsRoundVGaAttitude(cgaBlade);
        
        return IpnsDirection(attitude);
    }

    /// <summary>The IPNS flat with the attitude of an IPNS round and its centre.</summary>
    public WittSubspace IpnsRoundToFlat(WittSubspace cgaBlade)
    {
        var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);

        return IpnsFlat(DecodeRound(cgaBlade).Center, IpnsRoundAttitudeFromContraction(b));
    }

    /// <summary>The IPNS tangent with the attitude of an IPNS round and its centre.</summary>
    public WittSubspace IpnsRoundToTangent(WittSubspace cgaBlade)
    {
        var b = cgaBlade.VectorLeftContraction(_cgaEiNegVector);

        return IpnsTangent(DecodeRound(cgaBlade).Center, IpnsRoundAttitudeFromContraction(b));
    }

    // =====================================================================
    // Normalize
    // =====================================================================

    /// <summary>Divides an OPNS direction by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeOpnsDirection(WittSubspace cgaBlade)
    {
        var weight = DecodeOpnsDirectionWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }
    
    /// <summary>Divides an OPNS flat by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeOpnsFlat(WittSubspace cgaBlade)
    {
        var weight = DecodeOpnsFlatWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }

    /// <summary>Divides an OPNS tangent by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeOpnsTangent(WittSubspace cgaBlade)
    {
        var weight = DecodeOpnsTangentWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }

    /// <summary>Divides an OPNS round by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeOpnsRound(WittSubspace cgaBlade)
    {
        var weight = DecodeOpnsRoundWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }

    /// <summary>Divides an OPNS blade by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeOpnsBlade(WittSubspace cgaBlade)
    {
        var weight = DecodeOpnsBladeWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }
    
    
    /// <summary>Divides an IPNS direction by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeIpnsDirection(WittSubspace cgaBlade)
    {
        var weight = DecodeIpnsDirectionWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }
    
    /// <summary>Divides an IPNS flat by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeIpnsFlat(WittSubspace cgaBlade)
    {
        var weight = DecodeIpnsFlatWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }

    /// <summary>Divides an IPNS tangent by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeIpnsTangent(WittSubspace cgaBlade)
    {
        var weight = DecodeIpnsTangentWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }

    /// <summary>Divides an IPNS round by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeIpnsRound(WittSubspace cgaBlade)
    {
        var weight = DecodeIpnsRoundWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }

    /// <summary>Divides an IPNS blade by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeIpnsBlade(WittSubspace cgaBlade)
    {
        var weight = DecodeIpnsBladeWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }

    
    /// <summary>Divides a direction by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeDirection(WittSubspace cgaBlade)
    {
        var weight = DecodeDirectionWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }
    
    /// <summary>Divides a flat by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeFlat(WittSubspace cgaBlade)
    {
        var weight = DecodeFlatWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }

    /// <summary>Divides a tangent by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeTangent(WittSubspace cgaBlade)
    {
        var weight = DecodeTangentWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }

    /// <summary>Divides a round by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeRound(WittSubspace cgaBlade)
    {
        var weight = DecodeRoundWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }

    /// <summary>Divides a blade by its weight. A blade with zero weight is returned unchanged.</summary>
    public WittSubspace NormalizeBlade(WittSubspace cgaBlade)
    {
        var weight = DecodeBladeWeight(cgaBlade);
        return weight.IsNearZero(Tolerances.Zero) 
            ? cgaBlade 
            : cgaBlade.Divide(weight);
    }

    // =====================================================================
    // INTERNAL HELPERS
    // =====================================================================

    /// <summary>
    /// ∞ ∧ X = 0  ⇔  e_∞ lies in span(X). e_∞ = −e₁ is a Euclidean unit vector here, so with the Euclidean-orthonormal
    /// basis Q the test is the residual ‖e₁ − Q(Qᵀe₁)‖ ≤ Geometric, independent of the blade weight. A zero blade
    /// satisfies both ∞-tests.
    /// </summary>
    private bool IsEiWedgeZero(WittSubspace cgaBlade)
    {
        var dim = MinkowskiSpaceBase.Dimensions;
        var k = cgaBlade.SubspaceDimensions;

        if (k >= dim || cgaBlade.Weight == 0.0) return true;
        if (k == 0) return false;

        var q = cgaBlade.BasisValues;

        // Residual r = e₁ − Q(Qᵀe₁), where (Qᵀe₁)ⱼ = qⱼ[1].
        Span<double> r = dim <= 256 ? stackalloc double[dim] : new double[dim];
        r.Clear();
        r[NegEiIndex] = 1.0;

        for (var j = 0; j < k; j++)
        {
            var offset = j * dim;
            var c = q[offset + NegEiIndex];
            if (c == 0.0) continue;

            for (var i = 0; i < dim; i++)
                r[i] -= c * q[offset + i];
        }

        var residualSq = 0.0;
        for (var i = 0; i < dim; i++)
            residualSq += r[i] * r[i];

        return Math.Sqrt(residualSq) <= Tolerances.Geometric;
    }

    /// <summary>
    /// ∞ ⌋ X = 0  ⇔  e_∞ is metric-orthogonal to span(X)  ⇔  QᵀMe_∞ = 0. Here ⟨qⱼ, e_∞⟩ = −qⱼ[0] and ‖Me_∞‖ = 1, so
    /// the weight-free measure is ‖(qⱼ[0])ⱼ‖.
    /// </summary>
    private bool IsEiContractionZero(WittSubspace cgaBlade) => IsEiContractionZero(cgaBlade, Tolerances.Geometric);

    /// <summary>
    /// True if a round decoder can find a centre, which only needs ∞⌋X ≠ 0. This is weaker than the test for the kind of
    /// the blade: at a distance d from the origin, ‖∞⌋X‖ of a round is as small as 1/d², so that a small round far away
    /// looks like a flat at the geometric tolerance, although its centre and radius are accurate.
    /// </summary>
    private bool HasRoundCenter(WittSubspace cgaBlade) => !IsEiContractionZero(cgaBlade, 1e-15);

    /// <summary>The test ∞ ⌋ X = 0 with the given limit for the weight-free measure of the contraction.</summary>
    private bool IsEiContractionZero(WittSubspace cgaBlade, double tolerance)
    {
        var dim = MinkowskiSpaceBase.Dimensions;
        var k = cgaBlade.SubspaceDimensions;

        if (k == 0 || cgaBlade.Weight == 0.0) return true;

        var q = cgaBlade.BasisValues;

        var sumSq = 0.0;
        for (var j = 0; j < k; j++)
        {
            var c = q[j * dim + EoIndex];
            sumSq += c * c;
        }

        return Math.Sqrt(sumSq) <= tolerance;
    }

    /// <summary>
    /// Normal 1-blade of an IPNS hyperplane vector s = n + δe_∞ (weighted), oriented like DecodeIpnsFlatVGaNormal.
    /// </summary>
    private EuclideanSubspace IpnsHyperPlaneVGaNormalCore(RealVector sVector)
    {
        var n = EuclideanSpaceBase.Dimensions;
        var dir = new DenseVector(n);
        var dirVals = dir.Values;

        for (var i = 0; i < n; i++)
            dirVals[i] = sVector[EuclideanOffset + i];

        var sign = (n - 1).IsEven() ? -1d : 1d;
        var normal = EuclideanSpaceBase.Vector(dir, sign);

        if (normal.SubspaceDimensions != 1)
            throw new InvalidOperationException("Degenerate hyperplane: zero Euclidean normal component.");

        return normal;
    }

    /// <summary>
    /// Foot point of an IPNS hyperplane s = n + δe_∞ = (0, −δ, n) (plane n·x = δ): the point closest to the origin, or
    /// to <paramref name="probePoint"/> when given, computed as q − ((n·q − δ)/|n|²)·n.
    /// </summary>
    private DenseVector IpnsHyperPlaneCenterCore(RealVector sVector, RealVector? probePoint)
    {
        var n = EuclideanSpaceBase.Dimensions;
        var sv = sVector is DenseVector dense ? dense.Values : sVector.ToArray();

        var nNormSq = 0.0;
        for (var i = 0; i < n; i++)
        {
            var ni = sv[EuclideanOffset + i];
            nNormSq += ni * ni;
        }

        var delta = -sv[NegEiIndex];

        if (!(Math.Sqrt(nNormSq) > Tolerances.Zero * Math.Max(1.0, Math.Abs(delta))))
            throw new InvalidOperationException("Degenerate hyperplane: zero Euclidean normal component.");

        var center = new DenseVector(n);
        var c = center.Values;

        if (probePoint is null)
        {
            var f = delta / nNormSq;
            for (var i = 0; i < n; i++)
                c[i] = f * sv[EuclideanOffset + i];

            return center;
        }

        if (probePoint.Count != n)
            throw new ArgumentException($"Probe point dimension must be {n}.", nameof(probePoint));

        var nDotQ = 0.0;
        for (var i = 0; i < n; i++)
            nDotQ += sv[EuclideanOffset + i] * probePoint[i];

        var g = (nDotQ - delta) / nNormSq;
        for (var i = 0; i < n; i++)
            c[i] = probePoint[i] - g * sv[EuclideanOffset + i];

        return center;
    }

    /// <summary>
    /// The centre and the squared radius of a round or tangent blade, both independent of the weight of the blade.
    /// See <see cref="ConformalRoundUtils"/> for the method and its accuracy.
    /// </summary>
    /// <param name="cgaBlade">The blade. It must have a finite centre, so it cannot be a flat or a direction.</param>
    /// <param name="isIpns">True if the blade is a dual (IPNS) round. This changes only the sign of the squared radius.</param>
    /// <param name="isTangent">True if the blade is known to be a tangent, whose squared radius is zero.</param>
    private (RealVector Center, double SquaredRadius) DecodeRound(WittSubspace cgaBlade, bool isIpns = false, bool isTangent = false)
    {
        var n = EuclideanSpaceBase.Dimensions;
        var k = cgaBlade.SubspaceDimensions;
        var basis = cgaBlade.BasisMatrix;
        var euclidean = new DenseMatrix(n, k);
        var weights = new double[k];
        var infinities = new double[k];

        for (var j = 0; j < k; j++)
        {
            for (var i = 0; i < n; i++) euclidean[i, j] = basis[EuclideanOffset + i, j];

            weights[j] = basis[EoIndex, j];
            infinities[j] = -basis[NegEiIndex, j];
        }

        var (center, squaredRadius) = ConformalRoundUtils.Decode(euclidean, weights, infinities, isTangent);
        return (center, isIpns ? -squaredRadius : squaredRadius);
    }

    /// <summary>
    /// Attitude of an IPNS round from b = −∞⌋X (same convention as DecodeIpnsRound / DecodeIpnsRoundVGaNormal).
    /// </summary>
    private EuclideanSubspace IpnsRoundAttitudeFromContraction(WittSubspace b)
    {
        var inversePseudoscalarWeight = MinkowskiSpaceBase.InversePseudoscalarWeight();
        var sign = (EuclideanSpaceBase.Dimensions & 2) - 1;

        return GetCGaEuclideanPart(b.Times(sign * inversePseudoscalarWeight)).GaUndual();
    }

    /// <summary>
    /// ‖QᵀM·P(x)‖ ≤ tol·‖P(x)‖ for the unit-weight conformal point P(x); independent of the blade weight.
    /// </summary>
    private bool IsPointMetricOrthogonalTo(WittSubspace cgaBlade, RealVector point)
    {
        ArgumentNullException.ThrowIfNull(point);
    
        if (cgaBlade.SubspaceDimensions == 0)
            return true;
    
        var p = Point(point).ToVector();
        var cross = cgaBlade.GetMetricCrossVector(p);
    
        return cross.L2Norm() <= Tolerances.Geometric * p.L2Norm();
    }

    /// <summary>
    /// Euclidean point x = v_E / w of a homogeneous conformal vector v = (w, ·, v_E). The zero test is relative to ‖v‖∞.
    /// </summary>
    private RealVector ExtractEuclideanPoint(RealVector v, double w)
    {
        if (!IsOriginWeightSignificant(w, v))
            throw new InvalidOperationException("CGA element is a pure direction with no center.");

        var n = EuclideanSpaceBase.Dimensions;
        var center = new DenseVector(n);
        var cValues = center.Values;
        var scale = 1.0 / w;

        if (v is DenseVector dv)
        {
            var vValues = dv.Values;
            for (var i = 0; i < n; i++)
                cValues[i] = vValues[EuclideanOffset + i] * scale;
        }
        else
        {
            for (var i = 0; i < n; i++)
                cValues[i] = v[EuclideanOffset + i] * scale;
        }

        return center;
    }

    /// <summary>
    /// Relative threshold for treating the e_o coefficient w of a homogeneous conformal vector v as zero:
    /// |w| ≤ 64·ε·‖v‖∞. It does not depend on the weight of v. An absolute test would reject valid blades with small
    /// weights and accept badly conditioned ones with large weights.
    /// </summary>
    private const double OriginWeightRelativeTolerance = 64.0 * 2.220446049250313e-16;

    /// <summary>True when the e_o coefficient <paramref name="w"/> of <paramref name="v"/> is significant relative to
    /// v.</summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static bool IsOriginWeightSignificant(double w, RealVector v)
        => double.IsFinite(w) && Math.Abs(w) > OriginWeightRelativeTolerance * v.InfinityNorm();

    /// <summary>
    /// Decodes σ = w·(c + e_o + β·e_∞) = (w, −wβ, wc): w = σ[0], c = σ_E / w, and ρ² = |c|² − 2β = |c|² + 2σ[1]/w.
    /// Returns false when w is not significant relative to σ (σ is a hyperplane or a direction).
    /// </summary>
    /// <remarks>
    /// The Witt layout stores the e_o and e_∞ coefficients directly, so ρ² needs no difference of squares (the canonical
    /// layout's v₊² − v₋²), and the only cancellation left is the inherent one in |c|² − 2β.
    /// </remarks>
    private bool TryDecodeIpnsHyperSphereCore(RealVector sVector, out double w, out DenseVector center, out double squaredRadius)
    {
        var n = EuclideanSpaceBase.Dimensions;
        var s = sVector is DenseVector dense ? dense.Values : sVector.ToArray();

        w = s[EoIndex];

        center = new DenseVector(n);
        squaredRadius = 0.0;

        if (!IsOriginWeightSignificant(w, sVector))
            return false;

        var scale = 1.0 / w;
        var c = center.Values;
        var cSq = 0.0;

        for (var i = 0; i < n; i++)
        {
            var ci = s[EuclideanOffset + i] * scale;
            c[i] = ci;
            cSq += ci * ci;
        }

        var rSq = cSq + 2.0 * s[NegEiIndex] * scale;

        // Clamp only rounding noise, relative to the magnitude that cancelled; true negatives (imaginary spheres) remain.
        squaredRadius = Math.Abs(rSq) <= Tolerances.Zero * Math.Max(1.0, cSq) ? 0.0 : rSq;
        return true;
    }

    // =================================================================================================================
    //  Witt layout: v = a·e₀ + b·e₁ + x with e₀ = e_o, e₁ = −e_∞, Euclidean x at indices 2 … n+1.
    //  e_o coefficient = v[0], e_∞ coefficient = −v[1], metric ⟨u, v⟩ = u₀v₁ + u₁v₀ + Σᵢ≥₂ uᵢvᵢ.
    //  The Witt pseudoscalar e₀∧e₁∧e₂∧…∧e_{n+1} equals the canonical CGA pseudoscalar e₁∧…∧e_n∧e₊∧e₋, so every dual
    //  and orientation convention is identical to CGaGeometricSpace.
    // =================================================================================================================

    /// <summary>Index of e₀ = e_o (the e_o coefficient of a vector).</summary>
    private const int EoIndex = 0;

    /// <summary>Index of e₁ = −e_∞ (minus the e_∞ coefficient of a vector).</summary>
    private const int NegEiIndex = 1;

    /// <summary>Index of the first Euclidean coordinate.</summary>
    private const int EuclideanOffset = 2;

    /// <summary>
    /// The homogeneous conformal vector c + e_o + ½(|c|² − r²)·e_∞ = (1, −½(|c|² − r²), c): a point for r² = 0, an IPNS
    /// sphere for r² = ρ², and the OPNS round seed for r² = −ρ².
    /// </summary>
    private DenseVector ConformalVector(ReadOnlySpan<double> center, double squaredRadius)
    {
        var vec = new DenseVector(MinkowskiSpaceBase.Dimensions);
        WriteConformalToSpan(vec.Values, 0, center, squaredRadius);
        return vec;
    }

    /// <summary>The unit-weight conformal point vector of a Euclidean point (replaces the canonical ToCGaPointVector).</summary>
    private DenseVector PointVector(RealVector point)
    {
        ArgumentNullException.ThrowIfNull(point);

        if (point.Count != EuclideanSpaceBase.Dimensions)
            throw new ArgumentException($"Point dimension must be {EuclideanSpaceBase.Dimensions}.", nameof(point));

        return ConformalVector(AsReadOnlySpan(point), 0.0);
    }

    /// <summary>
    /// Writes (1, −½(|c|² − r²), c) at a column offset; an empty center is the origin.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static void WriteConformalToSpan(double[] span, int offset, ReadOnlySpan<double> center, double squaredRadius)
    {
        var cSq = 0.0;
        for (var i = 0; i < center.Length; i++)
        {
            var ci = center[i];
            span[offset + EuclideanOffset + i] = ci;
            cSq += ci * ci;
        }

        span[offset + EoIndex] = 1.0;
        span[offset + NegEiIndex] = -0.5 * (cSq - squaredRadius);
    }

    /// <summary>
    /// Writes the translated basis vectors T_c[aⱼ] = aⱼ + (c·aⱼ)e_∞ = (0, −c·aⱼ, aⱼ) of a Euclidean blade, one per column,
    /// starting at the column offset.
    /// </summary>
    private void WriteTranslatedBasisToSpan(double[] span, int offset, EuclideanSubspace attitude, ReadOnlySpan<double> center)
    {
        var dim = MinkowskiSpaceBase.Dimensions;
        var n = dim - 2;
        var k = attitude.SubspaceDimensions;
        var src = attitude.BasisValues;

        for (var col = 0; col < k; col++)
        {
            var srcOff = col * n;
            var dstOff = offset + col * dim;

            var dot = 0.0;
            for (var i = 0; i < n; i++)
            {
                var ai = src[srcOff + i];
                span[dstOff + EuclideanOffset + i] = ai;
                dot += center[i] * ai;
            }

            span[dstOff + EoIndex] = 0.0;
            span[dstOff + NegEiIndex] = -dot;
        }
    }

    /// <summary>
    /// Writes the reflections in e₀ + e₁ and e₀ − e₁ (product x ↦ −x about the origin) at a column offset.
    /// </summary>
    private static void WriteOriginReflectionPair(double[] span, int offset, int dim)
    {
        span[offset + EoIndex] = 1.0;
        span[offset + NegEiIndex] = 1.0;
        span[offset + dim + EoIndex] = 1.0;
        span[offset + dim + NegEiIndex] = -1.0;
    }

    /// <summary>The Euclidean norm of the Euclidean part (indices 2 … n+1) of a conformal vector.</summary>
    private double EuclideanNorm(RealVector v)
    {
        var n = EuclideanSpaceBase.Dimensions;
        var sumSq = 0.0;
        for (var i = 0; i < n; i++)
        {
            var vi = v[EuclideanOffset + i];
            sumSq += vi * vi;
        }

        return Math.Sqrt(sumSq);
    }

    /// <summary>The Euclidean part (indices 2 … n+1) of a conformal vector, as a new vector.</summary>
    private RealVector EuclideanCoordinates(RealVector v)
        => v.SubVector(EuclideanOffset, EuclideanSpaceBase.Dimensions);
}

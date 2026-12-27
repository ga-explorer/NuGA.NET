using System.Numerics;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;

namespace NuGA.NET.QuadraticSpaces.Outermorphisms;

/// <summary>
/// The methods of outermorphisms whose result is an object of a <see cref="CanonicalQuadraticSpace"/>. The classes for the other
/// spaces have the same methods.
/// </summary>
public static class CanonicalOutermorphismExtensions
{
    /// <summary>
    /// The image of a blade, with its weight and orientation. It is the zero blade if the map reduces the dimension of the subspace.
    /// </summary>
    public static CanonicalSubspace MapSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude>(
        this Outermorphism<TInSpace, CanonicalQuadraticSpace> map, QuadraticSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude> subspace)
        where TInSpace : QuadraticSpace<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInSubspace : QuadraticSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInBivector : QuadraticBivector<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInSimilitude : QuadraticSimilitude<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        => OutermorphismCore.MapSubspace(map, map.OutputSpace, subspace, subspace.BaseSpace);

    /// <summary>The bivector with the coefficient matrix A·C·Aᵀ.</summary>
    public static CanonicalBivector MapBivector<TInSpace, TInSubspace, TInBivector, TInSimilitude>(
        this Outermorphism<TInSpace, CanonicalQuadraticSpace> map, QuadraticBivector<TInSpace, TInSubspace, TInBivector, TInSimilitude> bivector)
        where TInSpace : QuadraticSpace<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInSubspace : QuadraticSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInBivector : QuadraticBivector<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInSimilitude : QuadraticSimilitude<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        => OutermorphismCore.MapBivector(map, map.OutputSpace, bivector, bivector.BaseSpace);

    /// <summary>
    /// The dual blade of the image of a subspace that is given by its dual blade (IPNS).
    /// See <see cref="Outermorphism{TInSpace,TOutSpace}.InverseAdjoint"/>.
    /// </summary>
    public static CanonicalSubspace MapDualSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude>(
        this Outermorphism<TInSpace, CanonicalQuadraticSpace> map, QuadraticSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude> dualBlade)
        where TInSpace : QuadraticSpace<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInSubspace : QuadraticSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInBivector : QuadraticBivector<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInSimilitude : QuadraticSimilitude<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        => map.InverseAdjoint().MapSubspace(dualBlade);

    /// <summary>The image of a vector and its rates.</summary>
    public static VectorTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude> MapVector<TInSpace, TInSubspace, TInBivector, TInSimilitude>(
        this Outermorphism<TInSpace, CanonicalQuadraticSpace> map, VectorTangent<TInSubspace, TInBivector, TInSimilitude> vector)
        where TInSpace : QuadraticSpaceBase where TInSubspace : class where TInBivector : class where TInSimilitude : class
        => OutermorphismCore.MapVector(map, map.OutputSpace.GetCalculus(), vector);

    /// <summary>The image of a blade and its rates. The image must not be the zero blade.</summary>
    public static SubspaceTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude> MapSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude>(
        this Outermorphism<TInSpace, CanonicalQuadraticSpace> map, SubspaceTangent<TInSubspace, TInBivector, TInSimilitude> subspace)
        where TInSpace : QuadraticSpaceBase where TInSubspace : class where TInBivector : class where TInSimilitude : class
        => OutermorphismCore.MapSubspace(map, map.OutputSpace, subspace);

    /// <summary>The image of a bivector and its rates.</summary>
    public static BivectorTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude> MapBivector<TInSpace, TInSubspace, TInBivector, TInSimilitude>(
        this Outermorphism<TInSpace, CanonicalQuadraticSpace> map, BivectorTangent<TInSubspace, TInBivector, TInSimilitude> bivector)
        where TInSpace : QuadraticSpaceBase where TInSubspace : class where TInBivector : class where TInSimilitude : class
        => OutermorphismCore.MapBivector(map, map.OutputSpace, bivector);

    /// <summary>The subspace of all images, with weight 1. It is the scalar 1 for the zero map.</summary>
    public static CanonicalSubspace Image<TInSpace>(this Outermorphism<TInSpace, CanonicalQuadraticSpace> map) where TInSpace : QuadraticSpaceBase
        => OutermorphismCore.Image(map, map.OutputSpace);

    /// <summary>The subspace of the input space that maps to 0, with weight 1. It is the scalar 1 if there is none.</summary>
    public static CanonicalSubspace Kernel<TOutSpace>(this Outermorphism<CanonicalQuadraticSpace, TOutSpace> map) where TOutSpace : QuadraticSpaceBase
        => OutermorphismCore.Kernel(map, map.InputSpace);

    /// <summary>
    /// The subspace of all x whose image lies in a given subspace of the output space. For a camera this is the line of sight of an
    /// image point, or the plane of an image line. It contains the kernel of the map.
    /// </summary>
    /// <remarks>
    /// As a blade the result is linear in the given one, and for a square matrix it is det(A)·f⁻¹(B). It is the zero blade if the
    /// image of the map and the subspace together do not span the output space. No metric is used.
    /// </remarks>
    public static CanonicalSubspace PullBack<TOutSpace, TOutSubspace, TOutBivector, TOutSimilitude>(
        this Outermorphism<CanonicalQuadraticSpace, TOutSpace> map, QuadraticSubspace<TOutSpace, TOutSubspace, TOutBivector, TOutSimilitude> subspace)
        where TOutSpace : QuadraticSpace<TOutSpace, TOutSubspace, TOutBivector, TOutSimilitude>
        where TOutSubspace : QuadraticSubspace<TOutSpace, TOutSubspace, TOutBivector, TOutSimilitude>
        where TOutBivector : QuadraticBivector<TOutSpace, TOutSubspace, TOutBivector, TOutSimilitude>
        where TOutSimilitude : QuadraticSimilitude<TOutSpace, TOutSubspace, TOutBivector, TOutSimilitude>
        => OutermorphismCore.PullBack(map, map.InputSpace, subspace.HodgeDual(), subspace.BaseSpace);

    /// <summary>The similitude of the input space with the same matrix, or null if there is none.</summary>
    /// <remarks>Both spaces need the same metric matrix, but not the same class.</remarks>
    public static CanonicalSimilitude? TryToSimilitude<TOutSpace>(this Outermorphism<CanonicalQuadraticSpace, TOutSpace> map) where TOutSpace : QuadraticSpaceBase
        => OutermorphismCore.TryToSimilitude(map, map.InputSpace);

    /// <summary>The similitude of the input space with the same matrix.</summary>
    /// <exception cref="InvalidOperationException">There is none.</exception>
    public static CanonicalSimilitude ToSimilitude<TOutSpace>(this Outermorphism<CanonicalQuadraticSpace, TOutSpace> map) where TOutSpace : QuadraticSpaceBase
        => OutermorphismCore.ToSimilitude(map, map.InputSpace);

    /// <summary>The similitude s·R with the smallest error Σ|f(eᵢ) − s·R·eᵢ|² over an orthonormal basis.</summary>
    /// <remarks>
    /// It is a reflection or rotoreflection if the determinant is negative. Both spaces need the same positive definite metric.
    /// </remarks>
    /// <exception cref="InvalidOperationException">The metric is not positive definite, or the map is zero.</exception>
    public static CanonicalSimilitude NearestSimilitude<TOutSpace>(this Outermorphism<CanonicalQuadraticSpace, TOutSpace> map) where TOutSpace : QuadraticSpaceBase
        => OutermorphismCore.NearestSimilitude(map, map.InputSpace);

    /// <summary>The bivector B with f(x) = S(x) + B·x for the self-adjoint part S.</summary>
    /// <exception cref="InvalidOperationException">The metric is degenerate.</exception>
    public static CanonicalBivector SkewBivector(this Outermorphism<CanonicalQuadraticSpace> map)
        => map.Space.BivectorFromIsometryGeneratorMatrix(map.SkewPart().Matrix);

    /// <summary>The bivector of the skew-adjoint part, which is the angular velocity of the flow.</summary>
    /// <exception cref="InvalidOperationException">The metric is degenerate.</exception>
    public static CanonicalBivector SkewBivector(this OuterDerivation<CanonicalQuadraticSpace> derivation) => derivation.ToOutermorphism().SkewBivector();

    /// <summary>The unit k-blade of the input space that grows most.</summary>
    /// <param name="svd">The decomposition.</param>
    /// <param name="grade">The grade k.</param>
    public static CanonicalSubspace InputSubspace<TOutSpace>(this OutermorphismSvd<CanonicalQuadraticSpace, TOutSpace> svd, int grade) where TOutSpace : QuadraticSpaceBase
    {
        svd.CheckCount(grade);

        return svd.Outermorphism.InputSpace.Subspace(svd.InputVectors.SubMatrix(0, svd.InputVectors.RowCount, 0, grade), 1.0);
    }

    /// <summary>The direction of the image of the unit k-blade that grows most, as a unit blade.</summary>
    /// <param name="svd">The decomposition.</param>
    /// <param name="grade">The grade k.</param>
    public static CanonicalSubspace OutputSubspace<TInSpace>(this OutermorphismSvd<TInSpace, CanonicalQuadraticSpace> svd, int grade) where TInSpace : QuadraticSpaceBase
    {
        svd.CheckCount(grade);

        return svd.Outermorphism.OutputSpace.Subspace(svd.OutputVectors.SubMatrix(0, svd.OutputVectors.RowCount, 0, grade), 1.0);
    }

    /// <summary>The subspaces that the map keeps, by eigenvalue. A complex pair has one real subspace.</summary>
    public static Dictionary<Complex, CanonicalSubspace> GetInvariantEigenspaces(this Outermorphism<CanonicalQuadraticSpace> map)
        => map.Space.GetInvariantEigenspaces(map.Matrix);
}

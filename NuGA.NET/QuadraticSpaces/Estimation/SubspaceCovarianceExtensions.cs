using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Calculus;
using NuGA.NET.QuadraticSpaces.Filtering;
using NuGA.NET.QuadraticSpaces.Geometry;
using NuGA.NET.QuadraticSpaces.Outermorphisms;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;
using NuGA.NET.QuadraticSpaces.Subspaces;

namespace NuGA.NET.QuadraticSpaces.Estimation;

using RealMatrix = MathNet.Numerics.LinearAlgebra.Matrix<double>;

/// <summary>The images of subspaces under fitted maps, with their covariance.</summary>
/// <remarks>
/// The covariance has the coordinates of <see cref="SubspaceStates"/> in the output space, whose metric must be positive definite. It holds
/// the uncertainty of the map and the one of the subspace, which are independent.
/// </remarks>
public static class SubspaceCovarianceExtensions
{
    /// <summary>The image of a subspace and its covariance, because of the uncertainty of the map and of the subspace.</summary>
    /// <param name="fit">The fitted map.</param>
    /// <param name="subspace">The subspace of the input space.</param>
    /// <param name="covariance">
    /// The covariance of the subspace in the coordinates of <see cref="SubspaceStates"/> in the input space, or null for an exact subspace.
    /// </param>
    /// <exception cref="InvalidOperationException">The covariance of the map is not known.</exception>
    public static Gaussian<CanonicalSubspace, SubspaceTangent<CanonicalSubspace, CanonicalBivector, CanonicalSimilitude>>
        GetSubspaceCovariance<TInSpace, TInSubspace, TInBivector, TInSimilitude>(
            this MapFitResult<Outermorphism<TInSpace, CanonicalQuadraticSpace>> fit,
            QuadraticSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude> subspace, Covariance? covariance = null)
        where TInSpace : QuadraticSpace<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInSubspace : QuadraticSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInBivector : QuadraticBivector<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInSimilitude : QuadraticSimilitude<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        => Map(SubspaceStates.Create(fit.Map.OutputSpace, subspace.SubspaceDimensions), fit.Map.MapSubspace(subspace), fit.Matrix, fit.Covariance,
            subspace, covariance);

    /// <summary>The image of a subspace and its covariance, because of the uncertainty of the map and of the subspace.</summary>
    /// <param name="fit">The fitted map.</param>
    /// <param name="subspace">The subspace of the input space.</param>
    /// <param name="covariance">
    /// The covariance of the subspace in the coordinates of <see cref="SubspaceStates"/> in the input space, or null for an exact subspace.
    /// </param>
    /// <exception cref="InvalidOperationException">The covariance of the map is not known.</exception>
    public static Gaussian<EuclideanSubspace, SubspaceTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>>
        GetSubspaceCovariance<TInSpace, TInSubspace, TInBivector, TInSimilitude>(
            this MapFitResult<Outermorphism<TInSpace, EuclideanQuadraticSpace>> fit,
            QuadraticSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude> subspace, Covariance? covariance = null)
        where TInSpace : QuadraticSpace<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInSubspace : QuadraticSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInBivector : QuadraticBivector<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInSimilitude : QuadraticSimilitude<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        => Map(SubspaceStates.Create(fit.Map.OutputSpace, subspace.SubspaceDimensions), fit.Map.MapSubspace(subspace), fit.Matrix, fit.Covariance,
            subspace, covariance);

    /// <summary>The image of a subspace and its covariance, because of the uncertainty of the map and of the subspace.</summary>
    /// <param name="fit">The fitted map.</param>
    /// <param name="subspace">The subspace of the input space.</param>
    /// <param name="covariance">
    /// The covariance of the subspace in the coordinates of <see cref="SubspaceStates"/> in the input space, or null for an exact subspace.
    /// </param>
    /// <exception cref="InvalidOperationException">The covariance of the map is not known.</exception>
    public static Gaussian<SylvesterSubspace, SubspaceTangent<SylvesterSubspace, SylvesterBivector, SylvesterSimilitude>>
        GetSubspaceCovariance<TInSpace, TInSubspace, TInBivector, TInSimilitude>(
            this MapFitResult<Outermorphism<TInSpace, SylvesterQuadraticSpace>> fit,
            QuadraticSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude> subspace, Covariance? covariance = null)
        where TInSpace : QuadraticSpace<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInSubspace : QuadraticSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInBivector : QuadraticBivector<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInSimilitude : QuadraticSimilitude<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        => Map(SubspaceStates.Create(fit.Map.OutputSpace, subspace.SubspaceDimensions), fit.Map.MapSubspace(subspace), fit.Matrix, fit.Covariance,
            subspace, covariance);

    /// <summary>The image of a subspace and its covariance, because of the uncertainty of the map and of the subspace.</summary>
    /// <param name="fit">The fitted map.</param>
    /// <param name="subspace">The subspace of the input space.</param>
    /// <param name="covariance">
    /// The covariance of the subspace in the coordinates of <see cref="SubspaceStates"/> in the input space, or null for an exact subspace.
    /// </param>
    /// <exception cref="InvalidOperationException">The covariance of the map is not known.</exception>
    public static Gaussian<WittSubspace, SubspaceTangent<WittSubspace, WittBivector, WittSimilitude>>
        GetSubspaceCovariance<TInSpace, TInSubspace, TInBivector, TInSimilitude>(
            this MapFitResult<Outermorphism<TInSpace, WittQuadraticSpace>> fit,
            QuadraticSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude> subspace, Covariance? covariance = null)
        where TInSpace : QuadraticSpace<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInSubspace : QuadraticSubspace<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInBivector : QuadraticBivector<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        where TInSimilitude : QuadraticSimilitude<TInSpace, TInSubspace, TInBivector, TInSimilitude>
        => Map(SubspaceStates.Create(fit.Map.OutputSpace, subspace.SubspaceDimensions), fit.Map.MapSubspace(subspace), fit.Matrix, fit.Covariance,
            subspace, covariance);

    /// <summary>The image of a subspace under a homography or a camera, and its covariance.</summary>
    /// <remarks>
    /// The subspaces belong to Euclidean spaces of homogeneous coordinates: a point x is the vector (x, 1), and a line is the span of two of
    /// them.
    /// </remarks>
    /// <param name="fit">The fitted map.</param>
    /// <param name="subspace">The subspace of the homogeneous coordinates of the input space.</param>
    /// <param name="covariance">The covariance of the subspace, or null for an exact subspace.</param>
    /// <exception cref="InvalidOperationException">The covariance of the map is not known.</exception>
    public static Gaussian<EuclideanSubspace, SubspaceTangent<EuclideanSubspace, EuclideanBivector, EuclideanSimilitude>> GetSubspaceCovariance(
        this MapFitResult<PGaProjectiveMap> fit, EuclideanSubspace subspace, Covariance? covariance = null)
    {
        var output = EuclideanQuadraticSpace.Euclidean(fit.Matrix.RowCount);
        var map = Outermorphism.FromMatrix(subspace.BaseSpace, output, fit.Matrix);

        return Map(SubspaceStates.Create(output, subspace.SubspaceDimensions), map.MapSubspace(subspace), fit.Matrix, fit.Covariance, subspace, covariance);
    }

    private static Gaussian<TOut, SubspaceTangent<TOut, TOutBivector, TOutSimilitude>> Map<TOut, TOutBivector, TOutSimilitude, TSpace, TSubspace, TBivector, TSimilitude>(
        SubspaceStates<TOut, TOutBivector, TOutSimilitude> states, TOut image, RealMatrix a, RealMatrix mapCovariance,
        QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude> subspace, Covariance? covariance)
        where TOut : class where TOutBivector : class where TOutSimilitude : class
        where TSpace : QuadraticSpace<TSpace, TSubspace, TBivector, TSimilitude>
        where TSubspace : QuadraticSubspace<TSpace, TSubspace, TBivector, TSimilitude>
        where TBivector : QuadraticBivector<TSpace, TSubspace, TBivector, TSimilitude>
        where TSimilitude : QuadraticSimilitude<TSpace, TSubspace, TBivector, TSimilitude>
    {
        if (!mapCovariance.Enumerate().All(double.IsFinite))
            throw new InvalidOperationException("The covariance of the map is not known. Give the standard deviation of the measurements.");

        RealMatrix q = subspace.BasisMatrix;
        var (m, n) = (a.RowCount, a.ColumnCount);
        RealMatrix GetRates(RealMatrix[] da) => states.ReadRates(SubspaceTangent<TOut, TOutBivector, TOutSimilitude>.FromFrame(
            states.Calculus.Space, image, subspace.Weight, a * q, da, new double[da.Length])).Rates;

        var byMap = GetRates(Enumerable.Range(0, m * n).Select(e => (RealMatrix)DenseMatrix.Create(m, q.ColumnCount, (i, j) => i == e / n ? q[e % n, j] : 0.0)).ToArray());
        var result = Covariance.FromMatrix(mapCovariance).Map(byMap);
        if (covariance is not null)
        {
            var source = SubspaceStates.Create(subspace.BaseSpace, subspace.SubspaceDimensions);
            var changes = source.WithRates((TSubspace)subspace, DenseMatrix.CreateIdentity(source.Dimension));
            result = result.Plus(covariance.For(source.Dimension).Map(GetRates(changes.N.Select(x => a * x).ToArray())));
        }

        return new Gaussian<TOut, SubspaceTangent<TOut, TOutBivector, TOutSimilitude>>(states, image, result);
    }
}

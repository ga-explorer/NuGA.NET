using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Scalars;

namespace NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;

/// <summary>
/// Extension and helper methods for unilinear map values.
/// </summary>
public static class LinFloat64UnilinearMapUtils
{
    
    /// <summary>
    /// Computes the log.
    /// </summary>
    /// <param name="scalar">The scalar.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap Log(this double scalar, LinFloat64UnilinearMap v1)
    {
        return v1.MapScalars(s => Math.Log(scalar, s));
    }
    
    /// <summary>
    /// Computes the power.
    /// </summary>
    /// <param name="scalar">The scalar.</param>
    /// <param name="v1">The first vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap Power(this double scalar, LinFloat64UnilinearMap v1)
    {
        return v1.MapScalars(s => Math.Pow(scalar, s));
    }

    
    /// <summary>
    /// Maps the vector using.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="map">The map.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector MapVectorUsing(this IReadOnlyList<double> vector, LinFloat64UnilinearMap map)
    {
        return map.MapVector(vector);
    }

    /// <summary>
    /// Maps the vector using.
    /// </summary>
    /// <param name="vector">The vector.</param>
    /// <param name="map">The map.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector MapVectorUsing(this IReadOnlyDictionary<int, double> vector, LinFloat64UnilinearMap map)
    {
        return map.MapVector(vector);
    }


    /// <summary>
    /// Creates the rotation that takes the unit vector <paramref name="sourceVector"/>
    /// to the unit vector <paramref name="targetVector"/>, as the composition of a
    /// rotation from the source to the basis vector e_k (k =
    /// <paramref name="basisVectorIndex"/>) followed by a rotation from e_k to the
    /// target. The result is a rotation (orthogonal, determinant +1) but in general it
    /// is not the minimal rotation in the plane of the two vectors.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap CreateVectorToVectorRotationMatrix(this IReadOnlyDictionary<int, double> sourceVector, IReadOnlyDictionary<int, double> targetVector, int basisVectorIndex, int vSpaceDimensions)
    {
        var map2 = sourceVector.CreateVectorToBasisRotationMap(basisVectorIndex, vSpaceDimensions);
        var map1 = basisVectorIndex.CreateBasisToVectorRotationMap(targetVector, vSpaceDimensions);

        return map1.Map(map2);
    }

    /// <summary>
    /// Creates the minimal rotation R (in the plane spanned by e_k and u) taking the
    /// basis vector e_k (k = <paramref name="basisVectorIndex"/>) to the unit vector
    /// u = <paramref name="unitVector"/>:
    /// R = I + (u e_k^T - e_k u^T) + (u e_k^T - e_k u^T)^2 / (1 + u_k).
    /// When u = -e_k the rotation by 180 degrees in the plane (e_k, e_j) is used,
    /// where j is the first index different from k.
    /// The map is sparse: only the rows and columns in the support of u and the
    /// column k differ from the identity.
    /// </summary>
    /// <param name="basisVectorIndex">The index k of the basis vector e_k.</param>
    /// <param name="unitVector">The target unit vector u (sparse).</param>
    /// <param name="vSpaceDimensions">The dimension n of the vector space (at least 2).</param>
    public static LinFloat64UnilinearMap CreateBasisToVectorRotationMap(this int basisVectorIndex, IReadOnlyDictionary<int, double> unitVector, int vSpaceDimensions)
    {
        if (vSpaceDimensions < 2)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        if (basisVectorIndex < 0 || basisVectorIndex >= vSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(basisVectorIndex));

        var k = basisVectorIndex;
        var uk = unitVector.GetVectorTermScalar(k);

        var map = new LinFloat64UnilinearMapComposer();

        // The identity part
        for (var i = 0; i < vSpaceDimensions; i++)
            map[i, i] = 1d;

        // Special case: u == -e_k (the formula below is singular): rotate by 180
        // degrees in the plane of e_k and some other basis vector e_j
        if (uk <= -1d + 1e-15 && unitVector.Count(p => p.Key != k && p.Value != 0d) == 0)
        {
            var j = k == 0 ? 1 : 0;

            map[k, k] = -1d;
            map[j, j] = -1d;

            return map.GetMap();
        }

        // For a unit vector, 1 + u_k = (Σ_{i≠k} u_i²) / (1 - u_k). The right hand side has no
        // cancellation if u is nearly opposite to e_k.
        var c = uk >= -0.5d
            ? 1d / (1d + uk)
            : (1d - uk) / unitVector.Where(p => p.Key != k).Sum(p => p.Value * p.Value);

        // Column k is u
        foreach (var (i, ui) in unitVector)
            map[i, k] = ui;

        foreach (var (j, uj) in unitVector)
        {
            if (j == k || uj == 0d)
                continue;

            // Row k: R_kj = -u_j
            map[k, j] = -uj;

            // The block (i, j), i, j != k: R_ij = d_ij - u_i u_j / (1 + u_k)
            foreach (var (i, ui) in unitVector)
            {
                if (i == k || ui == 0d)
                    continue;

                map[i, j] = (i == j ? 1d : 0d) - ui * uj * c;
            }
        }

        return map.GetMap();
    }

    /// <summary>
    /// Creates the minimal rotation taking the unit vector u =
    /// <paramref name="unitVector"/> to the basis vector e_k (k =
    /// <paramref name="basisVectorIndex"/>). This is the transpose (inverse) of
    /// <see cref="CreateBasisToVectorRotationMap"/>.
    /// </summary>
    public static LinFloat64UnilinearMap CreateVectorToBasisRotationMap(this IReadOnlyDictionary<int, double> unitVector, int basisVectorIndex, int vSpaceDimensions)
    {
        return basisVectorIndex
            .CreateBasisToVectorRotationMap(unitVector, vSpaceDimensions)
            .GetAdjoint();
    }
}
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.QuadraticSpaces.Bivectors;
using NuGA.NET.QuadraticSpaces.Similitudes;
using NuGA.NET.QuadraticSpaces.Spaces;

namespace NuGA.NET.QuadraticSpaces.Signals;

/// <summary>
/// Links <see cref="VectorSignals"/> to the Euclidean space objects. These members build the polar similitudes as
/// <see cref="EuclideanSimilitude"/> objects, and read the invariant planes of a <see cref="EuclideanBivector"/> in
/// the packed layout of the signal kernels.
/// </summary>
public static class VectorSignalsEuclideanExtensions
{
    /// <summary>
    /// Returns the polar similitudes of the samples of x (T·n values) as similitudes of this space, or null where a
    /// sample does not contribute. Each similitude is <c>Similitude([m_k, e], |x_k|)</c>, whose map is
    /// v ↦ |x_k| R_{x_k}(v).
    /// </summary>
    public static EuclideanSimilitude?[] PolarSimilitudes(this EuclideanQuadraticSpace space, double[] x, int reference = 0,
        AntipodalPolicy? antipodal = null, double antipodalTolerance = VectorSignals.DefaultAntipodalTolerance,
        double zeroTolerance = 0.0)
    {
        ArgumentNullException.ThrowIfNull(space);
        var n = space.Dimensions;
        var pd = VectorSignals.Decompose(x, n, reference, antipodalTolerance, zeroTolerance);
        var (normals, scaling, active) = VectorSignals.ReflectionNormals(pd, antipodal);
        var result = new EuclideanSimilitude?[pd.Count];
        for (var k = 0; k < pd.Count; k++)
        {
            if (!active[k]) continue;
            var offset = k * 2 * n;
            var m = DenseMatrix.Create(n, 2, (i, j) => normals[offset + j * n + i]);
            result[k] = space.Similitude(m, scaling[k]);
        }
        return result;
    }

    /// <summary>
    /// Returns the invariant planes (P·2·n values, as pairs (u, w)) and rates of a bivector, from its decomposition
    /// into commuting blades. A signal exp(tL)x₀ rotates in plane p at rate rates[p].
    /// </summary>
    public static (double[] Planes, double[] Rates) InvariantPlanes(this EuclideanBivector bivector)
    {
        ArgumentNullException.ThrowIfNull(bivector);
        var blades = bivector.DecomposeToBlades().ToArray();
        var planes = new List<double>();
        var rates = new double[blades.Length];
        for (var p = 0; p < blades.Length; p++)
        {
            var basis = blades[p].BasisMatrix;
            for (var j = 0; j < 2; j++)
            for (var i = 0; i < basis.RowCount; i++)
                planes.Add(basis[i, j]);
            rates[p] = blades[p].Weight;
        }
        return (planes.ToArray(), rates);
    }
}

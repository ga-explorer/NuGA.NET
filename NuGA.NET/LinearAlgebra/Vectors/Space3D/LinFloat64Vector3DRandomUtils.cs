using System.Runtime.CompilerServices;
using NuGA.NET.LinearAlgebra.Float64.Angles;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.Float64.Vectors.Space3D;

/// <summary>
/// Extension and helper methods for vector 3-D random values.
/// </summary>
public static class LinFloat64Vector3DRandomUtils
{

    /// <summary>
    /// Gets the linear vector 3-D.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="maxLength">The max length.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D GetLinVector3D(this Random random, double maxLength = 1)
    {
        return new LinFloat64SphericalVector3D(
            random.GetPolarAngleFromArcRatio(0.5),
            random.GetPolarAngle(),
            random.NextDouble() * maxLength.Abs()
        ).ToLinVector3D();
    }

    /// <summary>
    /// Gets the unit linear vector 3-D.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D GetUnitLinVector3D(this Random random)
    {
        return new LinFloat64SphericalUnitVector3D(
            random.GetPolarAngleFromArcRatio(0.5),
            random.GetPolarAngle()
        ).ToLinVector3D();
    }

    /// <summary>
    /// Gets the orthonormal linear vector 3-D pair.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Pair<LinFloat64Vector3D> GetOrthonormalLinVector3DPair(this Random random)
    {
        var v1 = random.GetUnitLinVector3D();
        var v2 = random.GetLinVector3D().RejectOnUnitVector(v1).ToUnitLinVector3D();

        return new Pair<LinFloat64Vector3D>(v1, v2);
    }

    /// <summary>
    /// Gets the linear bivector 3-D.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Bivector3D GetLinBivector3D(this Random random)
    {
        return LinFloat64Bivector3D.Create(
            random.NextDouble(),
            random.NextDouble(),
            random.NextDouble()
        );
    }

    /// <summary>
    /// Gets the linear trivector 3-D.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Trivector3D GetLinTrivector3D(this Random random)
    {
        return LinFloat64Trivector3D.Create(
            random.NextDouble()
        );
    }

    /// <summary>
    /// Gets the linear quaternion.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Quaternion GetLinQuaternion(this Random random)
    {
        return LinFloat64Quaternion.Create(random.NextDouble(), random.NextDouble(), random.NextDouble(), random.NextDouble());
    }

    /// <summary>
    /// Gets the linear combination.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="vector1">The vector 1.</param>
    /// <param name="vector2">The vector 2.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64Vector3D GetLinearCombination(this Random random, ITriplet<double> vector1, ITriplet<double> vector2)
    {
        return vector1.VectorTimes(random.NextDouble()) +
               vector2.VectorTimes(random.NextDouble());
    }

}
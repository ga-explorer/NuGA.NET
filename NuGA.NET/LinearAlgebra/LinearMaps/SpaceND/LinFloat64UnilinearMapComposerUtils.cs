using System.Runtime.CompilerServices;
using MathNet.Numerics.LinearAlgebra;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Reflection;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Rotation;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND.Scaling;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Dictionary;
using NuGA.NET.Structures.Random;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;

/// <summary>
/// Extension and helper methods for unilinear map composer values.
/// </summary>
public static class LinFloat64UnilinearMapComposerUtils
{

    /// <summary>
    /// Gets the vector directional scaling.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimension of the space.</param>
    /// <param name="minValue">The min value.</param>
    /// <param name="maxValue">The max value.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorDirectionalScaling GetVectorDirectionalScaling(this Random random, int dimensions, double minValue, double maxValue)
    {
        return LinFloat64VectorDirectionalScaling.Create(
            random.GetFloat64(minValue, maxValue),
            random.GetLinVector(dimensions).ToUnitLinVector()
        );
    }

    /// <summary>
    /// Gets the hyperplane normal reflection.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimension of the space.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64HyperPlaneNormalReflection GetHyperPlaneNormalReflection(this Random random, int dimensions)
    {
        return LinFloat64HyperPlaneNormalReflection.Create(
            random.GetLinVector(dimensions).ToUnitLinVector()
        );
    }

    /// <summary>
    /// Gets the vector to vector rotation.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimension of the space.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64VectorToVectorRotation GetVectorToVectorRotation(this Random random, int dimensions)
    {
        var u = random.GetLinVector(dimensions).ToUnitLinVector();
        var v = random.GetLinVector(dimensions).ToUnitLinVector();

        return LinFloat64VectorToVectorRotation.CreateFromRotatedVector(u, v);
    }

    /// <summary>
    /// Gets the hyperplane reflection.
    /// </summary>
    /// <param name="random">The random.</param>
    /// <param name="dimensions">The dimension of the space.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64HyperPlaneNormalReflection GetHyperPlaneReflection(this Random random, int dimensions)
    {
        var u = random.GetLinVector(dimensions).ToLinVector();

        return LinFloat64HyperPlaneNormalReflection.Create(u);
    }

    /// <summary>
    /// Creates a unilinear map composer utilities linear unilinear map composer.
    /// </summary>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMapComposer CreateLinUnilinearMapComposer()
    {
        return new LinFloat64UnilinearMapComposer();
    }


    /// <summary>
    /// Converts the given value to a diagonal linear unilinear map.
    /// </summary>
    /// <param name="diagonalVector">The diagonal vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap ToDiagonalLinUnilinearMap(this IEnumerable<double> diagonalVector)
    {
        var indexVectorDictionary = new Dictionary<int, LinFloat64Vector>();

        var index = 0;
        foreach (var scalar in diagonalVector)
        {
            if (!scalar.IsZero())
                indexVectorDictionary.Add(
                    index,
                    index.ToLinVector(scalar)
                );

            index++;
        }

        return indexVectorDictionary.ToLinUnilinearMap();
    }

    /// <summary>
    /// Converts the given value to a diagonal linear unilinear map.
    /// </summary>
    /// <param name="diagonalVector">The diagonal vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap ToDiagonalLinUnilinearMap(this IReadOnlyDictionary<int, double> diagonalVector)
    {
        var indexVectorDictionary =
            diagonalVector
                .Where(p => !p.Value.IsZero())
                .ToDictionary(
                    p => p.Key,
                    p => p.Key.ToLinVector(p.Value)
                );

        return indexVectorDictionary.ToLinUnilinearMap();
    }

    /// <summary>
    /// Converts the given value to a linear unilinear map.
    /// </summary>
    /// <param name="array">The array.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap ToLinUnilinearMap(this Matrix<double> array)
    {
        return array
            .Columns()
            .ToLinUnilinearMap();
    }


    /// <summary>
    /// Creates the diagonal linear unilinear map.
    /// </summary>
    /// <param name="diagonalVector">The diagonal vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap CreateDiagonalLinUnilinearMap(this IEnumerable<double> diagonalVector)
    {
        var indexVectorDictionary = new Dictionary<int, LinFloat64Vector>();

        var index = 0;
        foreach (var scalar in diagonalVector)
        {
            if (!scalar.IsZero())
                indexVectorDictionary.Add(
                    index,
                    index.ToLinVector(scalar)
                );

            index++;
        }

        return indexVectorDictionary.ToLinUnilinearMap();
    }

    /// <summary>
    /// Creates the diagonal linear unilinear map.
    /// </summary>
    /// <param name="diagonalVector">The diagonal vector.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap CreateDiagonalLinUnilinearMap(this IReadOnlyDictionary<int, double> diagonalVector)
    {
        var indexVectorDictionary =
            diagonalVector
                .Where(p => !p.Value.IsZero())
                .ToDictionary(
                    p => p.Key,
                    p => p.Key.ToLinVector(p.Value)
                );

        return indexVectorDictionary.ToLinUnilinearMap();
    }

    /// <summary>
    /// Creates the identity linear unilinear map.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap CreateIdentityLinUnilinearMap(this int vSpaceDimensions)
    {
        return new LinFloat64UnilinearMap(
            vSpaceDimensions
                .GetRange()
                .ToDictionary(
                    i => i,
                    i => i.ToLinVector()
                )
        );
    }
    
    /// <summary>
    /// Converts the given value to a linear unilinear map.
    /// </summary>
    /// <param name="vectorList">The vector list.</param>
    /// <returns>The result.</returns>
    public static LinFloat64UnilinearMap ToLinUnilinearMap(this IEnumerable<Vector<double>> vectorList)
    {
        var indexVectorDictionary = new Dictionary<int, LinFloat64Vector>();

        var i = 0;
        foreach (var vector in vectorList)
        {
            if (!vector.IsZero())
                indexVectorDictionary.Add(i, vector.ToVectorNd());

            i++;
        }

        if (indexVectorDictionary.Count == 0)
            return new LinFloat64UnilinearMap(
                new EmptyDictionary<int, LinFloat64Vector>()
            );

        if (indexVectorDictionary.Count == 1)
            return new LinFloat64UnilinearMap(
                new SingleItemDictionary<int, LinFloat64Vector>(indexVectorDictionary.First())
            );

        return new LinFloat64UnilinearMap(
            indexVectorDictionary
        );
    }

    /// <summary>
    /// Converts the given value to a linear unilinear map.
    /// </summary>
    /// <param name="vectorList">The vector list.</param>
    /// <returns>The result.</returns>
    public static LinFloat64UnilinearMap ToLinUnilinearMap(this IEnumerable<LinFloat64Vector> vectorList)
    {
        var indexVectorDictionary = new Dictionary<int, LinFloat64Vector>();

        var i = 0;
        foreach (var vector in vectorList)
        {
            if (!vector.IsZero)
                indexVectorDictionary.Add(i, vector);

            i++;
        }

        if (indexVectorDictionary.Count == 0)
            return new LinFloat64UnilinearMap(
                new EmptyDictionary<int, LinFloat64Vector>()
            );

        if (indexVectorDictionary.Count == 1)
            return new LinFloat64UnilinearMap(
                new SingleItemDictionary<int, LinFloat64Vector>(indexVectorDictionary.First())
            );

        return new LinFloat64UnilinearMap(
            indexVectorDictionary
        );
    }

    
    /// <summary>
    /// Converts the given value to a linear unilinear map.
    /// </summary>
    /// <param name="indexVectorDictionary">The index vector dictionary.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap ToLinUnilinearMap(this IReadOnlyDictionary<int, LinFloat64Vector> indexVectorDictionary)
    {
        if (indexVectorDictionary.Count == 0 && indexVectorDictionary is not EmptyDictionary<int, LinFloat64Vector>)
            return new LinFloat64UnilinearMap(
                new EmptyDictionary<int, LinFloat64Vector>()
            );

        if (indexVectorDictionary.Count == 1 && indexVectorDictionary is not SingleItemDictionary<int, LinFloat64Vector>)
            return new LinFloat64UnilinearMap(
                new SingleItemDictionary<int, LinFloat64Vector>(
                    indexVectorDictionary.First()
                )
            );

        return new LinFloat64UnilinearMap(
            indexVectorDictionary
        );
    }

    /// <summary>
    /// Creates the linear unilinear map.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <param name="indexVectorMapping">The index vector mapping.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap CreateLinUnilinearMap(this int vSpaceDimensions, Func<int, LinFloat64Vector> indexVectorMapping)
    {
        var indexVectorDictionary = vSpaceDimensions
            .GetRange()
            .ToDictionary(i => i, indexVectorMapping);

        return new LinFloat64UnilinearMap(
            indexVectorDictionary
        );
    }

    /// <summary>
    /// Creates the linear unilinear map.
    /// </summary>
    /// <param name="vSpaceDimensions">The v space dimensions.</param>
    /// <param name="indexVectorMapping">The index vector mapping.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static LinFloat64UnilinearMap CreateLinUnilinearMap(this int vSpaceDimensions, Func<LinFloat64Vector, LinFloat64Vector> indexVectorMapping)
    {
        var indexVectorDictionary = vSpaceDimensions
            .GetRange()
            .ToDictionary(
                i => i,
                i => indexVectorMapping(
                    i.ToLinVector()
                )
            );

        return new LinFloat64UnilinearMap(
            indexVectorDictionary
        );
    }


    /// <summary>
    /// Transposes the value.
    /// </summary>
    /// <param name="pair">The pair.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static KeyValuePair<IndexPair, double> Transpose(this KeyValuePair<IndexPair, double> pair)
    {
        return new KeyValuePair<IndexPair, double>(
            pair.Key.Transpose(),
            pair.Value
        );
    }


    /// <summary>
    /// Maps the vectors.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <param name="vectorList">The vector list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IReadOnlyList<LinFloat64Vector> MapVectors(this ILinFloat64UnilinearMap map, params LinFloat64Vector[] vectorList)
    {
        return [..vectorList.Select(map.MapVector)];
    }

    /// <summary>
    /// Maps the vectors.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <param name="vectorList">The vector list.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<LinFloat64Vector> MapVectors(this ILinFloat64UnilinearMap map, IEnumerable<LinFloat64Vector> vectorList)
    {
        return vectorList.Select(map.MapVector);
    }

    /// <summary>
    /// Creates the directional scaling.
    /// </summary>
    /// <param name="scalingFactorVectorTuple">The scaling factor vector tuple.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ILinFloat64DirectionalScalingLinearMap CreateDirectionalScaling(this Tuple<double, IReadOnlyList<double>> scalingFactorVectorTuple)
    {
        var (scalingFactor, scalingVector) =
            scalingFactorVectorTuple;

        return scalingVector.CreateDirectionalScaling(scalingFactor);
    }

    /// <summary>
    /// Creates the directional scaling.
    /// </summary>
    /// <param name="scalingVector">The scaling vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ILinFloat64DirectionalScalingLinearMap CreateDirectionalScaling(this IReadOnlyDictionary<int, double> scalingVector, double scalingFactor)
    {
        if (scalingFactor.IsZero())
            throw new ArgumentException(nameof(scalingFactor));

        var dimensions = scalingVector.Count == 0 ? 1 : scalingVector.Keys.Max() + 1;

        // An identity map
        if (scalingFactor == 1d)
            return LinFloat64IdentityLinearMap.Create(dimensions);

        // Find if the given scaling vector is parallel to a basis vector
        var (scalingVectorIsAxis, _, scalingAxis) =
            scalingVector.TryVectorToAxis();

        // A hyper plane reflection
        if (scalingFactor == -1d)
            return scalingVectorIsAxis
                ? LinFloat64HyperPlaneAxisReflection.Create(
                    dimensions,
                    scalingAxis.Index
                )
                : LinFloat64HyperPlaneNormalReflection.Create(
                    scalingVector.ToLinVector().ToUnitLinVector()
                );

        // A general directional scaling
        return scalingVectorIsAxis
            ? LinFloat64AxisDirectionalScaling.Create(
                dimensions,
                scalingFactor,
                scalingAxis.Index
            )
            : LinFloat64VectorDirectionalScaling.Create(
                scalingFactor,
                scalingVector.ToLinVector().ToUnitLinVector()
            );
    }

    /// <summary>
    /// Creates the directional scaling.
    /// </summary>
    /// <param name="scalingVector">The scaling vector.</param>
    /// <param name="scalingFactor">The scaling factor.</param>
    /// <returns>The result.</returns>
    public static ILinFloat64DirectionalScalingLinearMap CreateDirectionalScaling(this IReadOnlyList<double> scalingVector, double scalingFactor)
    {
        if (scalingFactor.IsZero())
            throw new ArgumentException(nameof(scalingFactor));

        var dimensions = scalingVector.Count;

        // An identity map
        if (scalingFactor == 1d)
            return LinFloat64IdentityLinearMap.Create(dimensions);

        // Find if the given scaling vector is parallel to a basis vector
        var (scalingVectorIsAxis, _, scalingAxis) =
            scalingVector.TryVectorToAxis();

        // A hyper plane reflection
        if (scalingFactor == -1d)
            return scalingVectorIsAxis
                ? LinFloat64HyperPlaneAxisReflection.Create(
                    dimensions,
                    scalingAxis.Index
                )
                : LinFloat64HyperPlaneNormalReflection.Create(
                    scalingVector.ToLinVector().ToUnitLinVector()
                );

        // A general directional scaling
        return scalingVectorIsAxis
            ? LinFloat64AxisDirectionalScaling.Create(
                dimensions,
                scalingFactor,
                scalingAxis.Index
            )
            : LinFloat64VectorDirectionalScaling.Create(
                scalingFactor,
                scalingVector.ToLinVector().ToUnitLinVector()
            );
    }


    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static ILinFloat64PlanarRotation CreateSimpleVectorToVectorRotation(this IReadOnlyDictionary<int, double> sourceVector, LinFloat64Vector targetVector)
    //{
    //    var dimensions = sourceVector.Count;

    //    // Find if the given source vector is parallel to a basis vector
    //    var (sourceVectorIsAxis, _, sourceAxis) =
    //        sourceVector.TryVectorToAxis();

    //    // Find if the given target vector is parallel to a basis vector
    //    var (targetVectorIsAxis, _, targetAxis) =
    //        targetVector.TryVectorToAxis();

    //    if (sourceVectorIsAxis)
    //    {
    //        if (targetVectorIsAxis)
    //        {
    //            if (sourceAxis.IsSame(targetAxis))
    //                return LinFloat64IdentityLinearMap.Create(dimensions);

    //            return new LinFloat64AxisToAxisRotation(
    //                sourceAxis.Index,
    //                sourceAxis.IsNegative,
    //                targetAxis.Index,
    //                targetAxis.IsNegative
    //            );
    //        }

    //        return new LinFloat64AxisToVectorRotation(
    //            sourceAxis.Index,
    //            sourceAxis.IsNegative,
    //            targetVector.CreateUnitLinVector()
    //        );
    //    }
    //    else
    //    {
    //        if (targetVectorIsAxis)
    //        {
    //            return LinFloat64VectorToAxisRotation.Create(
    //                sourceVector.CreateUnitLinVector(),
    //                targetAxis
    //            );
    //        }
    //    }

    //    if (sourceVector.IsVectorNearOrthogonalTo(targetVector))
    //        return new LinFloat64OrthogonalVectorToVectorRotation(
    //            sourceVector.CreateUnitLinVector(),
    //            targetVector.CreateUnitLinVector()
    //        );

    //    if (sourceVector.IsVectorNearParallelTo(targetVector))
    //        return LinFloat64IdentityLinearMap.Create(dimensions);

    //    return LinFloat64VectorToVectorRotation.CreateFromRotatedVector(
    //        sourceVector.CreateUnitLinVector(),
    //        targetVector.CreateUnitLinVector()
    //    );
    //}

    //public static ILinFloat64PlanarRotation CreateSimpleVectorToVectorRotation(this IReadOnlyList<double> sourceVector, IReadOnlyList<double> targetVector)
    //{
    //    var dimensions = sourceVector.Count;

    //    // Find if the given source vector is parallel to a basis vector
    //    var (sourceVectorIsAxis, _, sourceAxis) =
    //        sourceVector.TryVectorToAxis();

    //    // Find if the given target vector is parallel to a basis vector
    //    var (targetVectorIsAxis, _, targetAxis) =
    //        targetVector.TryVectorToAxis();

    //    if (sourceVectorIsAxis)
    //    {
    //        if (targetVectorIsAxis)
    //        {
    //            if (sourceAxis.IsSame(targetAxis))
    //                return LinFloat64IdentityLinearMap.Create(dimensions);

    //            return new LinFloat64AxisToAxisRotation(
    //                sourceAxis.Index,
    //                sourceAxis.IsNegative,
    //                targetAxis.Index,
    //                targetAxis.IsNegative
    //            );
    //        }

    //        return new LinFloat64AxisToVectorRotation(
    //            sourceAxis.Index,
    //            sourceAxis.IsNegative,
    //            targetVector.CreateUnitLinVector()
    //        );
    //    }
    //    else
    //    {
    //        if (targetVectorIsAxis)
    //        {
    //            return LinFloat64VectorToAxisRotation.Create(
    //                sourceVector.CreateUnitLinVector(),
    //                targetAxis
    //            );
    //        }
    //    }

    //    if (sourceVector.IsVectorNearOrthogonalTo(targetVector))
    //        return new LinFloat64OrthogonalVectorToVectorRotation(
    //            sourceVector.CreateUnitLinVector(),
    //            targetVector.CreateUnitLinVector()
    //        );

    //    if (sourceVector.IsVectorNearParallelTo(targetVector))
    //        return LinFloat64IdentityLinearMap.Create(dimensions);

    //    return LinFloat64VectorToVectorRotation.CreateFromRotatedVector(
    //        sourceVector.CreateUnitLinVector(),
    //        targetVector.CreateUnitLinVector()
    //    );
    //}
}
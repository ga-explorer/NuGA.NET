using NuGA.NET.GeometricAlgebra.LinearMaps.Outermorphisms;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.LinearAlgebra.LinearMaps.SpaceND;
using NuGA.NET.LinearAlgebra.Vectors.SpaceND;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Versors;

/// <summary>
/// Extension methods and helper functions for versor operations.
/// </summary>
public static class XGaFloat64VersorUtils
{
    //public static Tuple<XGaFloat64PureVersorsSequence, IXGaFloat64Outermorphism> GetHouseholderQRDecomposition(this IXGaFloat64Outermorphism linearMap, int count)
    //{
    //    var unitVectorsList = new List<XGaFloat64Vector>(count);
    //    var mappedBasisVectors =
    //        Enumerable
    //            .Range(0, count)
    //            .Select(linearMap.OmMapBasisVector)
    //            .ToArray();

    //    var metric = linearMap.Processor;
            
    //    //Vector composers to construct r vectors
    //    var vectorComposersArray = new LinVectorComposer[count];
            
    //    for (var i = 0; i < count; i++)
    //        vectorComposersArray[i] = new LinVectorComposer();

    //    var basisVectorIndicesList =
    //        Enumerable.Range(0, count).ToList();

    //    //unit vector norm for higher numerical stability
    //    for (var i = 0; i < count; i++)
    //    {
    //        //Find the basis vector with largest angle from its image for more numerical stability
    //        var bestBasisVectorIndex = 0;
    //        var bestDifferenceLengthSquared = -1d;
    //        foreach (var basisVectorIndex in basisVectorIndicesList)
    //        {
    //            var basisVectorImage = mappedBasisVectors[basisVectorIndex];
    //            var basisVectorImageNorm = basisVectorImage.ENorm().ScalarValue;

    //            var differenceLengthSquared =
    //                (
    //                    basisVectorImage -
    //                    metric.Vector(basisVectorIndex, basisVectorImageNorm)
    //                ).ESpSquared();

    //            if (differenceLengthSquared.ScalarValue < bestDifferenceLengthSquared)
    //                continue;

    //            bestBasisVectorIndex = basisVectorIndex;
    //            bestDifferenceLengthSquared = differenceLengthSquared.ScalarValue;
    //        }

    //        var bestBasisVectorImage = mappedBasisVectors[bestBasisVectorIndex];
    //        var bestBasisVectorImageNorm = bestBasisVectorImage.ENorm().ScalarValue;

    //        var unitVector =
    //            bestBasisVectorImage -
    //            metric.Vector(bestBasisVectorIndex, bestBasisVectorImageNorm);

    //        var reflectionVectorFound = !unitVector.IsZero;
    //        if (reflectionVectorFound)
    //        {
    //            unitVector /= unitVector.ENorm();
    //            unitVectorsList.Add(unitVector);
    //        }

    //        foreach (var basisVectorIndex in basisVectorIndicesList)
    //        {
    //            var reflectedVector = reflectionVectorFound
    //                ? -unitVector
    //                    .EGp(mappedBasisVectors[basisVectorIndex])
    //                    .EGp(unitVector)
    //                    .GetVectorPart()
    //                : mappedBasisVectors[basisVectorIndex];

    //            var bestBasisVectorId = bestBasisVectorIndex.IndexToIndexSet();
    //            if (reflectedVector.TryGetTermScalar(bestBasisVectorId, out var scalar))
    //                vectorComposersArray[basisVectorIndex].SetTerm(bestBasisVectorIndex, scalar);

    //            if (basisVectorIndex == bestBasisVectorIndex)
    //                continue;

    //            mappedBasisVectors[basisVectorIndex] =
    //                metric.Vector(
    //                    reflectedVector
    //                        .IdScalarPairs
    //                        .Where(pair => !pair.Key.Equals(bestBasisVectorId))
    //                        .ToDictionary(
    //                            p => p.Key, 
    //                            p => p.Value
    //                        )
    //                    );
    //        }

    //        basisVectorIndicesList.Remove(bestBasisVectorIndex);
    //    }

    //    var linearMapRVectorsDictionary = new Dictionary<int, LinVector>();
    //    for (var i = 0; i < vectorComposersArray.Length; i++)
    //    {
    //        var composer = vectorComposersArray[i];
                
    //        if (!composer.IsZero)
    //            linearMapRVectorsDictionary.Add(i, composer.GetVector());
    //    }

    //    var linearMapR =
    //        linearMapRVectorsDictionary
    //            .CreateLinUnilinearMap()
    //            .ToOutermorphism(metric);

    //    unitVectorsList.Reverse();
    //    var linearMapQ =
    //        XGaFloat64PureVersorsSequence.Create(unitVectorsList);

    //    return new Tuple<XGaFloat64PureVersorsSequence, IXGaFloat64Outermorphism>(
    //        linearMapQ,
    //        linearMapR
    //    );
    //}

    /// <summary>
    /// Gets the householder QR decomposition.
    /// </summary>
    /// <param name="linearMap">The linear map.</param>
    /// <param name="count">The number of items.</param>
    /// <returns>The householder QR decomposition.</returns>
    public static Tuple<XGaFloat64PureVersorsSequence, IXGaFloat64Outermorphism> GetHouseholderQRDecomposition(this IXGaFloat64Outermorphism linearMap, int count)
    {
        var metric = linearMap.Processor;

        var unitVectorsList = new List<XGaFloat64Vector>(count);
        var mappedBasisVectors =
            Enumerable
                .Range(0, count)
                .Select(linearMap.OmMapBasisVector)
                .ToArray();

        //Vector composers to construct r vectors
        var vectorComposersArray = new LinFloat64VectorComposer[count];
        for (var i = 0; i < count; i++)
            vectorComposersArray[i] = LinFloat64VectorComposer.Create();

        for (var i = 0; i < count; i++)
        {
            var basisVectorIndex = i;
            var x = mappedBasisVectors[i];
            var xNorm = x.EMagnitude();

            if (xNorm == 0d) continue;

            // The reflection takes x to |x| e_i, and its vector is u = x - |x| e_i. For a
            // positive x_i, the component x_i - |x| is computed without cancellation as
            // -(sum of the other squared components) / (x_i + |x|)
            var xi = x[i];
            var xRest = x.GetVectorPart((int index) => index != basisVectorIndex);
            var xRestNorm = xRest.EMagnitude();

            var ui = xi > 0
                ? -xRestNorm * (xRestNorm / (xi + xNorm))
                : xi - xNorm;

            var unitVector = xRest + metric.VectorTerm(i, ui);
            var reflectionVectorFound = !unitVector.IsZero;

            if (reflectionVectorFound)
            {
                unitVector = unitVector.DivideByEMagnitude();
                unitVectorsList.Add(unitVector);
            }

            // By construction, the i-th column of R has no terms below the diagonal
            vectorComposersArray[i].SetTerm(i, xNorm);

            for (var j = i + 1; j < count; j++)
            {
                var reflectedVector = reflectionVectorFound
                    ? mappedBasisVectors[j] - unitVector.Times(2d * unitVector.ESp(mappedBasisVectors[j]))
                    : mappedBasisVectors[j];

                vectorComposersArray[j].SetTerm(i, reflectedVector[i]);

                mappedBasisVectors[j] = reflectedVector.GetVectorPart(
                    (int index) => index > basisVectorIndex
                );
            }
        }

        var linearMapRVectorsDictionary = new Dictionary<int, LinFloat64Vector>();
        for (var i = 0; i < vectorComposersArray.Length; i++)
        {
            var composer = vectorComposersArray[i];
                
            if (!composer.IsZero)
                linearMapRVectorsDictionary.Add(i, composer.GetLinVector());
        }

        var linearMapR =
            linearMapRVectorsDictionary
                .ToLinUnilinearMap()
                .ToOutermorphism(metric);

        unitVectorsList.Reverse();
        var linearMapQ = unitVectorsList.Count == 0
            ? XGaFloat64PureVersorsSequence.CreateIdentity(metric)
            : XGaFloat64PureVersorsSequence.Create(
                unitVectorsList
            );

        return new Tuple<XGaFloat64PureVersorsSequence, IXGaFloat64Outermorphism>(
            linearMapQ,
            linearMapR
        );
    }
}
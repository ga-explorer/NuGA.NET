using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Double;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.Structures.BitManipulation;

namespace NuGA.NET.GeometricAlgebra.LinearMaps;

/// <summary>
/// Extension methods and helper functions for linear map operations.
/// </summary>
public static class XGaFloat64LinearMapUtils
{
    /// <summary>
    /// Gets the bivector to bivector map matrix.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The bivector to bivector map matrix.</returns>
    public static Matrix<double> GetBivectorToBivectorMapMatrix(this IXGaFloat64UnilinearMap map, int vSpaceDimensions)
    {
        var bvList =
            vSpaceDimensions
                .GetBasisBivectorIds()
                .Select(bv => map.MapBasisBlade(bv).GetBivectorPart())
                .ToArray();

        var colCount = vSpaceDimensions * (vSpaceDimensions - 1) / 2;
        var rowCount = 
            (int)bvList
                .SelectMany(id => id.Ids)
                .Select(id => (long)id.BasisBivectorIdToIndex() + 1)
                .Append(colCount)
                .Max();

        var mapArray = DenseMatrix.Create(rowCount, colCount, 0);
            
        for (var colIndex = 0; colIndex < colCount; colIndex++)
        {
            var bv = bvList[colIndex];
            
            if (bv.IsZero)
                continue;

            foreach (var (id, scalar) in bv)
            {
                var rowIndex = (int)id.BasisBivectorIdToIndex();

                mapArray[rowIndex, colIndex] = scalar;
            }
        }

        return mapArray;
    }

    /// <summary>
    /// Gets the multivector map matrix.
    /// </summary>
    /// <param name="map">The map.</param>
    /// <param name="rowCount">The row count.</param>
    /// <param name="colCount">The col count.</param>
    /// <returns>The multivector map matrix.</returns>
    public static Matrix<double> GetMultivectorMapMatrix(this IXGaFloat64UnilinearMap map, int rowCount, int colCount)
    {
        var idList =
            Math.Max(rowCount, colCount)
                .Power2UpperLimitExponent()
                .BasisBladeIds()
                .ToArray();

        var mapArray = DenseMatrix.Create(rowCount, colCount, 0);
            
        for (var colIndex = 0; colIndex < colCount; colIndex++)
        {
            var colId = idList[colIndex];
            var mv = map.MapBasisBlade(colId);

            if (mv.IsZero)
                continue;

            for (var rowIndex = 0; rowIndex < rowCount; rowIndex++)
            {
                var rowId = idList[rowIndex];
                var scalar = mv[rowId];

                mapArray[rowIndex, colIndex] = scalar;
            }
        }

        return mapArray;
    }
}
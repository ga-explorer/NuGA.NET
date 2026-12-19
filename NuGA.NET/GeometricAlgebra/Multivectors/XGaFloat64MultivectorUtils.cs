using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.GeometricAlgebra.Processors;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Dictionary;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

/// <summary>
/// Extension methods and helper functions for multivector operations.
/// </summary>
public static class XGaFloat64MultivectorUtils
{
    /// <summary>
    /// Converts this object to a valid vector dictionary.
    /// </summary>
    /// <param name="inputDictionary">The input dictionary.</param>
    /// <returns>The valid vector dictionary.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IReadOnlyDictionary<IndexSet, double> ToValidXGaVectorDictionary(this IReadOnlyDictionary<int, double> inputDictionary)
    {
        var basisScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        foreach (var (index, scalar) in inputDictionary)
        {
            if (!scalar.IsValid())
                throw new InvalidOperationException();
            
            if(!scalar.IsZero())
                basisScalarDictionary.Add(index.ToUnitIndexSet(), scalar);
        }
        
        return basisScalarDictionary.Count switch
        {
            0 => new EmptyDictionary<IndexSet, double>(),
            1 => new SingleItemDictionary<IndexSet, double>(basisScalarDictionary.First()),
            _ => basisScalarDictionary
        };
    }

    /// <summary>
    /// Converts this object to a valid vector dictionary.
    /// </summary>
    /// <param name="scalarList">The scalar list.</param>
    /// <returns>The valid vector dictionary.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IReadOnlyDictionary<IndexSet, double> ToValidXGaVectorDictionary(this IEnumerable<double> scalarList)
    {
        var basisScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        var index = 0;
        foreach (var scalar in scalarList)
        {
            if (!scalar.IsValid())
                throw new InvalidOperationException();

            if(!scalar.IsZero())
                basisScalarDictionary.Add(index.ToUnitIndexSet(), scalar);

            index++;
        }

        return basisScalarDictionary.Count switch
        {
            0 => new EmptyDictionary<IndexSet, double>(),
            1 => new SingleItemDictionary<IndexSet, double>(basisScalarDictionary.First()),
            _ => basisScalarDictionary
        };
    }
    
    /// <summary>
    /// Converts this object to a valid bivector dictionary.
    /// </summary>
    /// <param name="scalarList">The scalar list.</param>
    /// <returns>The valid bivector dictionary.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IReadOnlyDictionary<IndexSet, double> ToValidXGaBivectorDictionary(this IEnumerable<double> scalarList)
    {
        var basisScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        var i1 = 0;
        var i2 = 1;
        foreach (var scalar in scalarList)
        {
            if (!scalar.IsValid())
                throw new InvalidOperationException();

            if(!scalar.IsZero())
                basisScalarDictionary.Add(
                    IndexSet.Pair(i1, i2), 
                    scalar
                );

            i1++;
            if (i1 < i2) continue;
            i1 = 0;
            i2++;
        }

        return basisScalarDictionary.Count switch
        {
            0 => new EmptyDictionary<IndexSet, double>(),
            1 => new SingleItemDictionary<IndexSet, double>(basisScalarDictionary.First()),
            _ => basisScalarDictionary
        };
    }
    
    /// <summary>
    /// Converts this object to a valid k-vector dictionary.
    /// </summary>
    /// <param name="scalarList">The scalar list.</param>
    /// <param name="grade">The grade.</param>
    /// <returns>The valid k-vector dictionary.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IReadOnlyDictionary<IndexSet, double> ToValidXGaKVectorDictionary(this IEnumerable<double> scalarList, int grade)
    {
        if (grade < 1)
            throw new InvalidOperationException();

        if (grade == 1)
            return scalarList.ToValidXGaVectorDictionary();

        if (grade == 2)
            return scalarList.ToValidXGaBivectorDictionary();

        var basisScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        var id = IndexSet.CreateDense(grade);
        foreach (var scalar in scalarList)
        {
            if (!scalar.IsValid())
                throw new InvalidOperationException();

            if(!scalar.IsZero())
                basisScalarDictionary.Add(id, scalar);

            id = id.GetNextSameSize();
        }

        return basisScalarDictionary.Count switch
        {
            0 => new EmptyDictionary<IndexSet, double>(),
            1 => new SingleItemDictionary<IndexSet, double>(basisScalarDictionary.First()),
            _ => basisScalarDictionary
        };
    }
    
    /// <summary>
    /// Converts this object to a valid uniform multivector dictionary.
    /// </summary>
    /// <param name="scalarList">The scalar list.</param>
    /// <returns>The valid uniform multivector dictionary.</returns>
    public static IReadOnlyDictionary<IndexSet, double> ToValidXGaUniformMultivectorDictionary(this IReadOnlyList<double> scalarList)
    {
        var vSpaceDimensions = scalarList.Count.Power2UpperLimitExponent();
        var basisBladeIDs = vSpaceDimensions.BasisBladeIds().ToArray();
        var basisScalarDictionary = IndexSetUtils.CreateIndexSetDictionary<double>();

        var index = 0;
        foreach (var scalar in scalarList)
        {
            if (!scalar.IsValid())
                throw new InvalidOperationException();

            if(!scalar.IsZero())
                basisScalarDictionary.Add(
                    //IndexSet.CreateFromUInt64Pattern(index), 
                    basisBladeIDs[index],
                    scalar
                );

            index++;
        }

        return basisScalarDictionary.Count switch
        {
            0 => new EmptyDictionary<IndexSet, double>(),
            1 => new SingleItemDictionary<IndexSet, double>(basisScalarDictionary.First()),
            _ => basisScalarDictionary
        };
    }


    /// <summary>
    /// Adds the terms.
    /// </summary>
    /// <param name="dict1">The first dict.</param>
    /// <param name="dict2">The second dict.</param>
    /// <returns>The resulting i read only dictionary.</returns>
    public static IReadOnlyDictionary<IndexSet, double> AddTerms(this IReadOnlyDictionary<IndexSet, double> dict1, IReadOnlyDictionary<IndexSet, double> dict2)
    {
        var composer = XGaFloat64EuclideanProcessor.Instance.CreateUniformComposer();

        foreach (var (id, scalar) in dict1)
            composer.AddTerm(id, scalar);

        foreach (var (id, scalar) in dict2)
            composer.AddTerm(id, scalar);

        return composer.GetUniformMultivector().GetIdScalarDictionary();
    }

    /// <summary>
    /// Subtracts the terms.
    /// </summary>
    /// <param name="dict1">The first dict.</param>
    /// <param name="dict2">The second dict.</param>
    /// <returns>The resulting i read only dictionary.</returns>
    public static IReadOnlyDictionary<IndexSet, double> SubtractTerms(this IReadOnlyDictionary<IndexSet, double> dict1, IReadOnlyDictionary<IndexSet, double> dict2)
    {
        var composer = XGaFloat64EuclideanProcessor.Instance.CreateUniformComposer();

        foreach (var (id, scalar) in dict1)
            composer.AddTerm(id, scalar);

        foreach (var (id, scalar) in dict2)
            composer.AddTerm(id, -scalar);

        return composer.GetUniformMultivector().GetIdScalarDictionary();
    }


    /// <summary>
    /// Gets the v space dimensions.
    /// </summary>
    /// <param name="mvList">The multivector list.</param>
    /// <returns>The v space dimensions.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int GetVSpaceDimensions(this IEnumerable<XGaFloat64Multivector> mvList)
    {
        return mvList.Max(mv => mv.VSpaceDimensions);
    }
    
    /// <summary>
    /// Computes the outer (wedge) product of <paramref name="mvList"/> with itself.
    /// </summary>
    /// <param name="mvList">The multivector list.</param>
    /// <returns>The outer (wedge) product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Multivector Op(this IEnumerable<XGaFloat64Multivector> mvList)
    {
        return mvList.Skip(1).Aggregate(
            mvList.First(),
            (current, mv) => current.Op(mv)
        );
    }

    /// <summary>
    /// Computes the Euclidean geometric product of <paramref name="mvList"/> with itself.
    /// </summary>
    /// <param name="mvList">The multivector list.</param>
    /// <returns>The Euclidean geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Multivector EGp(this IEnumerable<XGaFloat64Multivector> mvList)
    {
        return mvList.Skip(1).Aggregate(
            mvList.First(),
            (current, mv) => current.EGp(mv)
        );
    }

    /// <summary>
    /// Computes the geometric product of <paramref name="mvList"/> with itself.
    /// </summary>
    /// <param name="mvList">The multivector list.</param>
    /// <returns>The geometric product.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Multivector Gp(this IEnumerable<XGaFloat64Multivector> mvList)
    {
        return mvList.Skip(1).Aggregate(
            mvList.First(),
            (current, mv) => current.Gp(mv)
        );
    }
    

    /// <summary>
    /// Gets the map table.
    /// </summary>
    /// <param name="multivectorList">The multivector list.</param>
    /// <param name="multivectorMap">The multivector map.</param>
    /// <returns>The map table.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Multivector[,] GetMapTable(this IReadOnlyList<XGaFloat64Multivector> multivectorList, Func<XGaFloat64Multivector, XGaFloat64Multivector, XGaFloat64Multivector> multivectorMap)
    {
        return multivectorList.GetMapTable(
            multivectorList,
            multivectorMap
        );
    }

    /// <summary>
    /// Gets the map table.
    /// </summary>
    /// <param name="multivectorList1">The first multivector list.</param>
    /// <param name="multivectorList2">The second multivector list.</param>
    /// <param name="multivectorMap">The multivector map.</param>
    /// <returns>The map table.</returns>
    public static XGaFloat64Multivector[,] GetMapTable(this IReadOnlyList<XGaFloat64Multivector> multivectorList1, IReadOnlyList<XGaFloat64Multivector> multivectorList2, Func<XGaFloat64Multivector, XGaFloat64Multivector, XGaFloat64Multivector> multivectorMap)
    {
        var rowCount = multivectorList1.Count;
        var colCount = multivectorList2.Count;

        var tableArray = new XGaFloat64Multivector[rowCount, colCount];

        for (var i = 0; i < rowCount; i++)
        {
            var b1 = multivectorList1[i];

            for (var j = 0; j < colCount; j++)
            {
                var b2 = multivectorList2[j];

                tableArray[i, j] = multivectorMap(b1, b2);
            }
        }

        return tableArray;
    }


}
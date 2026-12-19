using System.Numerics;
using System.Runtime.CompilerServices;
using NuGA.NET.Structures;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Combinations;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Basis;

/// <summary>
/// Represents a basis blade data lookup.
/// </summary>
public static class BasisBladeDataLookup
{
    private static BasisBladeData[] BasisBladeDataArray { get; }

    private static BasisBladeData[][] BasisBladeDataGradedArray { get; }


    /// <summary>
    /// Gets the max v space dimension.
    /// </summary>
    public static uint MaxVSpaceDimension { get; } 
        = 13;

    /// <summary>
    /// Gets the max GA space dimension.
    /// </summary>
    public static ulong MaxGaSpaceDimension { get; } 
        = 1U << (int) MaxVSpaceDimension;

    /// <summary>
    /// Gets the max basis blade id.
    /// </summary>
    public static ulong MaxBasisBladeId { get; } 
        = (1U << (int) MaxVSpaceDimension) - 1;
    
    /// <summary>
    /// An index lookup table used to compute the outer product of a vector with a k-vector
    /// </summary>
    internal static int[][][][] VectorKVectorOpIndexLookupTables;


    static BasisBladeDataLookup()
    {
        Console.WriteLine($"Initializing GA lookup tables (max. of {MaxVSpaceDimension} dimensions) ..");
        var t1 = DateTime.Now;
        
        var dataSize = 0L;

        BasisBladeDataArray = new BasisBladeData[MaxGaSpaceDimension];
        BasisBladeDataGradedArray = new BasisBladeData[MaxVSpaceDimension + 1][];

        dataSize = BasisBladeDataArray.SizeInBytes();

        GenerateBasisBladeData();
            
        GenerateVectorKVectorOpIndexLookupTables();

        dataSize += BasisBladeDataGradedArray.SizeInBytes();

        dataSize += VectorKVectorOpIndexLookupTables.SizeInBytes();

        var t2 = DateTime.Now;
        Console.WriteLine($"GA lookup tables finished in: {(t2 - t1).TotalSeconds:G} seconds");
        Console.WriteLine($"GA lookup tables size: {dataSize:N0} bytes");
        Console.WriteLine();
    }
        

    private static void GenerateBasisBladeData()
    {
        for (var grade = 0U; grade <= MaxVSpaceDimension; grade++)
        {
            var kvSpaceDimensions = 
                MaxVSpaceDimension.GetBinomialCoefficient(grade);

            BasisBladeDataGradedArray[grade] = new BasisBladeData[kvSpaceDimensions];
        }

        var indexCountArray = new int[MaxVSpaceDimension + 1];

        for (var id = 0UL; id < MaxGaSpaceDimension; id++)
        {
            var grade = (uint) BitOperations.PopCount((uint) id);
            var index = (ulong) indexCountArray[grade];
            indexCountArray[grade]++;

            var basisBlade = 
                new BasisBladeData(MaxGaSpaceDimension, id, grade, index);

            BasisBladeDataArray[id] = basisBlade;
            BasisBladeDataGradedArray[grade][index] = basisBlade;
        }
    }
        
    private static void GenerateVectorKVectorOpIndexLookupTables()
    {
        const uint maxDim = 15U;
        const uint minDim = 12U;

        var maxVSpaceDim =
            MaxVSpaceDimension < maxDim
                ? MaxVSpaceDimension
                : maxDim;
        
        var minVSpaceDim =
            MaxVSpaceDimension < minDim
                ? MaxVSpaceDimension
                : minDim;

        //var maxGeoSpaceDim = (1 << maxVSpaceDim);

        VectorKVectorOpIndexLookupTables = new int[maxVSpaceDim - minVSpaceDim + 1][][][];

        for (var vSpaceDimensions = minVSpaceDim; vSpaceDimensions <= maxVSpaceDim; vSpaceDimensions++)
        {
            var vectorKVectorOpIndexLookupTable = new int[vSpaceDimensions - 1][][];

            for (var grade = 1U; grade < vSpaceDimensions; grade++)
            {
                var lookupTable = new int[vSpaceDimensions.GetBinomialCoefficient(grade + 1)][];

                var g = grade + 1;
                var resultIdsList =
                    vSpaceDimensions
                        .GetBinomialCoefficient(g)
                        .GetRange()
                        .Select(index => BasisBladeId(g, index));
                //vSpaceDimensions.BasisBladeIDsOfGrade(grade + 1);

                var lookupTableIndex = 0;
                foreach (var id in resultIdsList)
                {
                    var indexList1 = id.GetSetBitPositions().ToArray();
                    var lookupTableItems = new List<int>(2 * indexList1.Length);

                    foreach (var index1 in indexList1)
                    {
                        var id1 = 1 << index1;
                        var id2 = (ulong)((int)id ^ id1);
                        var index2 = (int) BasisBladeIndex(id2);

                        lookupTableItems.Add(index1);
                        lookupTableItems.Add(index2);
                    }

                    lookupTable[lookupTableIndex] = lookupTableItems.ToArray();

                    lookupTableIndex++;
                }

                vectorKVectorOpIndexLookupTable[grade - 1] = lookupTable;
            }

            VectorKVectorOpIndexLookupTables[vSpaceDimensions - minVSpaceDim] = vectorKVectorOpIndexLookupTable;
        }
    }


    /// <summary>
    /// Determines whether this object contains basis blade data.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ContainsBasisBladeData(ulong id)
    {
        return id < MaxGaSpaceDimension;
    }
        
    /// <summary>
    /// Determines whether this object contains basis blade data.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ContainsBasisBladeData(uint grade, ulong index)
    {
        return grade <= MaxVSpaceDimension &&
               index < (ulong) BasisBladeDataGradedArray[grade].Length;
    }
        
    /// <summary>
    /// Determines whether this object contains basis blade data of grade.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ContainsBasisBladeDataOfGrade(uint grade)
    {
        return grade <= MaxVSpaceDimension;
    }
        
    /// <summary>
    /// Computes the grade involution is positive.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool GradeInvolutionIsPositive(ulong id)
    {
        return id < (ulong) BasisBladeDataArray.Length
            ? BasisBladeDataArray[id].GradeInvolutionIsPositive
            : ((uint) BitOperations.PopCount(id)).GradeInvolutionIsNegativeOfGrade();
    }

    /// <summary>
    /// Computes the grade involution is negative.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool GradeInvolutionIsNegative(ulong id)
    {
        return id < (ulong) BasisBladeDataArray.Length
            ? BasisBladeDataArray[id].GradeInvolutionIsNegative
            : ((uint) BitOperations.PopCount(id)).GradeInvolutionIsNegativeOfGrade();
    }
        
    /// <summary>
    /// Computes the grade involution sign.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign GradeInvolutionSign(ulong id)
    {
        return id < (ulong) BasisBladeDataArray.Length
            ? BasisBladeDataArray[id].GradeInvolutionSign
            : ((uint) BitOperations.PopCount(id)).GradeInvolutionSignOfGrade();
    }

    /// <summary>
    /// Computes the reverse of the is positive.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ReverseIsPositive(ulong id)
    {
        return id < (ulong) BasisBladeDataArray.Length
            ? BasisBladeDataArray[id].ReverseIsPositive
            : ((uint) BitOperations.PopCount(id)).ReverseIsNegativeOfGrade();
    }

    /// <summary>
    /// Computes the reverse of the is negative.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ReverseIsNegative(ulong id)
    {
        return id < (ulong) BasisBladeDataArray.Length
            ? BasisBladeDataArray[id].ReverseIsNegative
            : ((uint) BitOperations.PopCount(id)).ReverseIsNegativeOfGrade();
    }
        
    /// <summary>
    /// Computes the reverse of the sign.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign ReverseSign(ulong id)
    {
        return id < (ulong) BasisBladeDataArray.Length
            ? BasisBladeDataArray[id].ReverseSign
            : ((uint) BitOperations.PopCount(id)).ReverseSignOfGrade();
    }
        
    /// <summary>
    /// Computes the clifford conjugate is positive.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool CliffordConjugateIsPositive(ulong id)
    {
        return id < (ulong) BasisBladeDataArray.Length
            ? BasisBladeDataArray[id].CliffordConjugateIsPositive
            : ((uint) BitOperations.PopCount(id)).CliffordConjugateIsNegativeOfGrade();
    }

    /// <summary>
    /// Computes the clifford conjugate is negative.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool CliffordConjugateIsNegative(ulong id)
    {
        return id < (ulong) BasisBladeDataArray.Length
            ? BasisBladeDataArray[id].CliffordConjugateIsNegative
            : ((uint) BitOperations.PopCount(id)).CliffordConjugateIsNegativeOfGrade();
    }
        
    /// <summary>
    /// Computes the clifford conjugate sign.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign CliffordConjugateSign(ulong id)
    {
        return id < (ulong) BasisBladeDataArray.Length
            ? BasisBladeDataArray[id].CliffordConjugateSign
            : ((uint) BitOperations.PopCount(id)).CliffordConjugateSignOfGrade();
    }

    /// <summary>
    /// Computes the basis blade grade.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting uint.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static uint BasisBladeGrade(ulong id)
    {
        return id < (ulong) BasisBladeDataArray.Length
            ? BasisBladeDataArray[id].Grade
            : (uint) BitOperations.PopCount(id);
    }
        
    /// <summary>
    /// Computes the basis blade index.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong BasisBladeIndex(ulong id)
    {
        return id < (ulong) BasisBladeDataArray.Length
            ? BasisBladeDataArray[id].Index
            : id.CombinadicPatternToIndex();
    }
        
    /// <summary>
    /// Computes the basis blade grade index.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting tuple.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static Tuple<uint, ulong> BasisBladeGradeIndex(ulong id)
    {
        return id < (ulong) BasisBladeDataArray.Length
            ? BasisBladeDataArray[id].GradeIndex
            : new Tuple<uint, ulong>(
                (uint) BitOperations.PopCount(id), 
                id.CombinadicPatternToIndex()
            );
    }

    /// <summary>
    /// Computes the basis blade id.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong BasisBladeId(uint grade, ulong index)
    {
        if (grade > BasisBladeDataGradedArray.Length) 
            return index.IndexToCombinadicPattern((int) grade);
            
        var table = 
            BasisBladeDataGradedArray[(int) grade];

        return index < (ulong) table.Length 
            ? table[index].Id 
            : index.IndexToCombinadicPattern((int) grade);
    }

    /// <summary>
    /// Computes the Euclidean geometric product (is negative).
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool EGpIsNegative(ulong id1, ulong id2)
    {
        return ContainsBasisBladeData(id1) 
            ? BasisBladeDataArray[id1].EGpIsNegative(id2) 
            : BasisBladeDataComputer.EGpIsNegative(id1, id2);
    }

    /// <summary>
    /// Computes the Euclidean geometric product (is positive).
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool EGpIsPositive(ulong id1, ulong id2)
    {
        return ContainsBasisBladeData(id1) 
            ? BasisBladeDataArray[id1].EGpIsPositive(id2) 
            : !BasisBladeDataComputer.EGpIsNegative(id1, id2);
    }
        
    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean geometric product of two basis blades.
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign EGpSign(ulong id1, ulong id2)
    {
        return ContainsBasisBladeData(id1) 
            ? BasisBladeDataArray[id1].EGpSign(id2) 
            : BasisBladeDataComputer.EGpSign(id1, id2);
    }
        
    /// <summary>
    /// Computes the Euclidean geometric product (squared sign).
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign EGpSquaredSign(ulong id)
    {
        return ContainsBasisBladeData(id) 
            ? BasisBladeDataArray[id].EGpSquaredSign 
            : BasisBladeDataComputer.EGpSign(id, id);
    }
        
    /// <summary>
    /// Computes the Euclidean geometric product (reverse sign).
    /// </summary>
    /// <param name="id1">The first id.</param>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign EGpReverseSign(ulong id1, ulong id2)
    {
        return ContainsBasisBladeData(id1) 
            ? BasisBladeDataArray[id1].EGpReverseSign(id2) 
            : BasisBladeDataComputer.EGpReverseSign(id1, id2);
    }

}
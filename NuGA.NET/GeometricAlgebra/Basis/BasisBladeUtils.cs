using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Text;
using NuGA.NET.Structures.BitManipulation;
using NuGA.NET.Structures.Combinations;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Text;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Basis;

/// <summary>
/// Extension methods and helper functions for basis blade operations.
/// </summary>
public static class BasisBladeUtils
{
    


    //private static ulong LookupBasisBladeId(uint grade, ulong basisBladeIndex)
    //{
    //    if (grade >= BasisBladeDataLookup.GradeIndexToIdTable.Count) 
    //        return basisBladeIndex.IndexToCombinadicPattern((int) grade);
            
    //    var table = 
    //        BasisBladeDataLookup.GradeIndexToIdTable[(int) grade];

    //    return basisBladeIndex < (ulong) table.Length 
    //        ? table[basisBladeIndex] 
    //        : basisBladeIndex.IndexToCombinadicPattern((int) grade);
    //}
        
    /// <summary>
    /// Computes the GA space dimensions.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong GaSpaceDimensions(this int vSpaceDimensions)
    {
        Debug.Assert(
            vSpaceDimensions is >= 0 and < 64
        );

        return 1UL << vSpaceDimensions;
    }
       
    /// <summary>
    /// Computes the GA space dimensions.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong GaSpaceDimensions(this uint vSpaceDimensions)
    {
        Debug.Assert(
            vSpaceDimensions < 64
        );

        return 1UL << (int) vSpaceDimensions;
    }

    /// <summary>
    /// Computes the k-vector space dimensions.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="grade">The grade.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong KVectorSpaceDimensions(this int vSpaceDimensions, int grade)
    {
        Debug.Assert(
            vSpaceDimensions >= 0 && 
            grade >= 0 && grade <= vSpaceDimensions
        );

        return vSpaceDimensions.GetBinomialCoefficient(grade);
    }
    
    /// <summary>
    /// Computes the k-vector space dimensions.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="grade">The grade.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong KVectorSpaceDimensions(this uint vSpaceDimensions, uint grade)
    {
        Debug.Assert(
            vSpaceDimensions > 0 && 
            grade <= vSpaceDimensions
        );

        return vSpaceDimensions.GetBinomialCoefficient(grade);
    }

    /// <summary>
    /// Computes the grade.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting int.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int Grade(this int id)
    {
        Debug.Assert(id >= 0);

        return BitOperations.PopCount((uint) id);
    }

    /// <summary>
    /// Computes the grade.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting int.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int Grade(this ulong id)
    {
        return BitOperations.PopCount(id);
    }

    /// <summary>
    /// Computes the grade.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting int.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int Grade(this IndexSet id)
    {
        return id.Count;
    }

    /// <summary>
    /// Computes the k-vector space dimensions.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong KvSpaceDimensions(this ulong id)
    {
        return id == 0UL 
            ? 1UL 
            : (BitOperations.TrailingZeroCount(id) + 1).GetBinomialCoefficient(BitOperations.PopCount(id));
    }

    /// <summary>
    /// Computes the v space dimensions.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting int.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int VSpaceDimensions(this IndexSet id)
    {
        return id.IsEmptySet 
            ? 0 : id.LastIndex + 1;
    }
    
    /// <summary>
    /// Computes the k-vector space dimensions.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong KvSpaceDimensions(this IndexSet id)
    {
        return id.IsEmptySet
            ? 1UL 
            : (id.LastIndex + 1).GetBinomialCoefficient(id.Count);
    }

    /// <summary>
    /// Determines whether this object is basis scalar.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsBasisScalar(this ulong id)
    {
        return id == 0UL;
    }
        
    /// <summary>
    /// Determines whether this object is basis scalar.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsBasisScalar(this IndexSet id)
    {
        return id.IsEmptySet;
    }

    /// <summary>
    /// Determines whether this object is basis vector.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsBasisVector(this ulong id)
    {
        return BitOperations.IsPow2(id);
    }
        
    /// <summary>
    /// Determines whether this object is basis vector.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsBasisVector(this IndexSet id)
    {
        return id.Count == 1;
    }

    /// <summary>
    /// Determines whether this object is basis bivector.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsBasisBivector(this ulong id)
    {
        return BitOperations.PopCount(id) == 2;
    }
        
    /// <summary>
    /// Determines whether this object is basis bivector.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsBasisBivector(this IndexSet id)
    {
        return id.Count == 2;
    }

    /// <summary>
    /// Determines whether this object is basis k-vector.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsBasisKVector(this ulong id, int grade)
    {
        return BitOperations.PopCount(id) == grade;
    }
        
    /// <summary>
    /// Determines whether this object is basis k-vector.
    /// </summary>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsBasisKVector(this IndexSet id, int grade)
    {
        return id.Count == grade;
    }


    /// <summary>
    /// Gets the basis bivector id sign.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <returns>The basis bivector id sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static (IndexSet id, IntegerSign sign) GetBasisBivectorIdSign(this int index1, int index2)
    {
        if (index1 == index2)
            throw new InvalidOperationException();

        return index1 < index2 
            ? (IndexSet.Pair(index1, index2), IntegerSign.Positive) 
            : (IndexSet.Pair(index2, index1), IntegerSign.Negative);
    }
    
    /// <summary>
    /// Gets the basis blade id sign.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <returns>The basis blade id sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static (IndexSet id, IntegerSign sign) GetBasisBladeIdSign(this int[] indexList)
    {
        if (indexList.Length == 0)
            return (IndexSet.EmptySet, IntegerSign.Positive);

        var (id, swapCount) = 
            indexList.SortWithAdjacentSwapCount();

        if (swapCount < 0)
            throw new InvalidOperationException();

        var sign = swapCount.IsEven() 
            ? IntegerSign.Positive 
            : IntegerSign.Negative;

        return (id, sign);
    }


    /// <summary>
    /// Tries to the get basis bivector id sign.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool TryGetBasisBivectorIdSign(this int index1, int index2, out IndexSet id, out IntegerSign sign)
    {
        if (index1 == index2)
        {
            id = IndexSet.EmptySet;
            sign = IntegerSign.Zero;
            return false;
        }

        if (index1 < index2)
        {
            id = IndexSet.Pair(index1, index2);
            sign = IntegerSign.Positive;
        }
        else
        {
            id = IndexSet.Pair(index2, index1);
            sign = IntegerSign.Negative;
        }

        return true;
    }
    
    /// <summary>
    /// Tries to the get basis blade id sign.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="sign">The sign (+1, -1 or 0).</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool TryGetBasisBladeIdSign(this int[] indexList, out IndexSet id, out IntegerSign sign)
    {
        if (indexList.Length == 0)
        {
            id = IndexSet.EmptySet;
            sign = IntegerSign.Positive;
            return true;
        }

        var (indexSet, swapCount) = 
            indexList.SortWithAdjacentSwapCount();

        if (swapCount < 0)
        {
            id = IndexSet.EmptySet;
            sign = IntegerSign.Zero;
            return false;
        }

        id = indexSet;
        sign = swapCount.IsEven() 
            ? IntegerSign.Positive 
            : IntegerSign.Negative;

        return true;
    }


    /// <summary>
    /// Gets the basis blade IDs of grade.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="grade">The grade.</param>
    /// <returns>The basis blade IDs of grade.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> GetBasisBladeIDsOfGrade(this int vSpaceDimensions, uint grade)
    {
        return vSpaceDimensions.ToDenseIndexSet().GetSubsetsOfSize((int) grade);
    }
    
    /// <summary>
    /// Gets the basis blade IDs of grades.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="gradeList">The grade list.</param>
    /// <returns>The basis blade IDs of grades.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> GetBasisBladeIDsOfGrades(this int vSpaceDimensions, params int[] gradeList)
    {
        var indexSet = vSpaceDimensions.ToDenseIndexSet();

        return gradeList.SelectMany(
            grade => indexSet.GetSubsetsOfSize(grade)
        );
    }

    /// <summary>
    /// Gets the basis blade IDs of grades.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="gradeList">The grade list.</param>
    /// <returns>The basis blade IDs of grades.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> GetBasisBladeIDsOfGrades(this int vSpaceDimensions, params uint[] gradeList)
    {
        var indexSet = vSpaceDimensions.ToDenseIndexSet();

        return gradeList.SelectMany(
            grade => indexSet.GetSubsetsOfSize((int) grade)
        );
    }
    
    /// <summary>
    /// Gets the basis blade IDs of grades.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="gradeList">The grade list.</param>
    /// <returns>The basis blade IDs of grades.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> GetBasisBladeIDsOfGrades(this int vSpaceDimensions, IEnumerable<int> gradeList)
    {
        var indexSet = vSpaceDimensions.ToDenseIndexSet();

        return gradeList.SelectMany(
            grade => indexSet.GetSubsetsOfSize(grade)
        );
    }

    /// <summary>
    /// Gets the basis blade IDs of grades.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="gradeList">The grade list.</param>
    /// <returns>The basis blade IDs of grades.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> GetBasisBladeIDsOfGrades(this int vSpaceDimensions, IEnumerable<uint> gradeList)
    {
        var indexSet = vSpaceDimensions.ToDenseIndexSet();

        return gradeList.SelectMany(
            grade => indexSet.GetSubsetsOfSize((int) grade)
        );
    }

    /// <summary>
    /// Gets the basis blade indices.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="grade">The grade.</param>
    /// <returns>The basis blade indices.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<ulong> GetBasisBladeIndices(this int vSpaceDimensions, uint grade)
    {
        var maxBasisBladeId = 1UL << vSpaceDimensions;
        var index = 0UL;
        var id = index.BasisBladeIndexToId(grade).ToUInt64();

        while (id <= maxBasisBladeId)
        {
            yield return index;

            index++;
            id = index.BasisBladeIndexToId(grade).ToUInt64();
        }
    }

    /// <summary>
    /// Computes the basis blade id to min v space dimension.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting uint.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static uint BasisBladeIdToMinVSpaceDimension(this IndexSet basisBladeId)
    {
        return (uint) (1 + basisBladeId.LastIndex);
    }
        
    /// <summary>
    /// Computes the basis blade index to min v space dimension.
    /// </summary>
    /// <param name="basisBladeIndex">The basis blade index.</param>
    /// <param name="grade">The grade.</param>
    /// <returns>The resulting uint.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static uint BasisBladeIndexToMinVSpaceDimension(this ulong basisBladeIndex, uint grade)
    {
        return grade switch
        {
            0U => basisBladeIndex == 0UL ? 0U : throw new InvalidOperationException(),
            1U => 1U + (uint) basisBladeIndex,
            2U => 1U + (uint) (0.5d * (1d + Math.Sqrt(1UL + 8UL * basisBladeIndex))),
            _ => (uint) (1 + basisBladeIndex.BasisBladeIndexToId(grade).LastIndex)
        };
    }
        
    /// <summary>
    /// Find the ID of a basis blade given its grade and basisBladeIndex
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet BasisBladeGradeIndexToId(int grade, ulong index)
    {
        return grade switch
        {
            < 0 => throw new InvalidOperationException(),
            0 => index == 0 ? IndexSet.EmptySet : throw new ArgumentOutOfRangeException(nameof(index)),
            1 => index.BasisVectorIndexToId(),
            2 => index.BasisBivectorIndexToId(),
            _ => (IndexSet)BasisBladeDataLookup.BasisBladeId((uint) grade, index)
        };
    }

    /// <summary>
    /// Find the ID of a basis blade given its grade and basisBladeIndex
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet BasisBladeGradeIndexToId(uint grade, ulong index)
    {
        return grade switch
        {
            0U => index == 0 ? IndexSet.EmptySet : throw new ArgumentOutOfRangeException(nameof(index)),
            1U => index.BasisVectorIndexToId(),
            2U => index.BasisBivectorIndexToId(),
            _ => (IndexSet)BasisBladeDataLookup.BasisBladeId(grade, index)
        };
    }

    /// <summary>
    /// Find the ID of a basis blade given its grade and basisBladeIndex
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet BasisBladeIndexToId(this ulong index, uint grade)
    {
        return grade switch
        {
            0U => index == 0 ? IndexSet.EmptySet : throw new ArgumentOutOfRangeException(nameof(index)),
            1U => index.BasisVectorIndexToId(),
            2U => index.BasisBivectorIndexToId(),
            _ => (IndexSet)BasisBladeDataLookup.BasisBladeId(grade, index)
        };
    }
        
    /// <summary>
    /// Computes the index triplet to trivector id.
    /// </summary>
    /// <param name="indexTriplet">The index triplet.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet IndexTripletToTrivectorId(this ITriplet<int> indexTriplet)
    {
        var index1 = indexTriplet.Item1;
        var index2 = indexTriplet.Item2;
        var index3 = indexTriplet.Item3;

        Debug.Assert(
            index1 >= 0 && index2 > index1 && index3 > index2
        );

        return IndexSet.Triplet(index1, index2, index3);
    }

    /// <summary>
    /// Computes the index triplet to trivector id.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <param name="index3">The zero-based index of the third basis vector.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet IndexTripletToTrivectorId(int index1, int index2, int index3)
    {
        Debug.Assert(
            index1 >= 0 && index2 > index1 && index3 > index2
        );

        return IndexSet.Triplet(index1, index2, index3);
    }

    /// <summary>
    /// Computes the index triplet to trivector id.
    /// </summary>
    /// <param name="index1">The zero-based index of the first basis vector.</param>
    /// <param name="index2">The zero-based index of the second basis vector.</param>
    /// <param name="index3">The zero-based index of the third basis vector.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet IndexTripletToTrivectorId(ulong index1, ulong index2, ulong index3)
    {
        Debug.Assert(index2 > index1 && index3 > index2);

        return IndexSet.Triplet((int)index1, (int)index2, (int)index3);
    }

    /// <summary>
    /// Computes the basis vector indices to basis blade id.
    /// </summary>
    /// <param name="basisVectorIndices">The basis vector indices.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet BasisVectorIndicesToBasisBladeId(params int[] basisVectorIndices)
    {
        return IndexSet.Create(basisVectorIndices, false);
    }

    /// <summary>
    /// Computes the basis vector indices to basis blade id.
    /// </summary>
    /// <param name="basisVectorIndices">The basis vector indices.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet BasisVectorIndicesToBasisBladeId(this IEnumerable<int> basisVectorIndices)
    {
        return IndexSet.Create(basisVectorIndices, false);
    }

    /// <summary>
    /// Computes the basis vector indices to basis blade id.
    /// </summary>
    /// <param name="basisVectorIndices">The basis vector indices.</param>
    /// <returns>The resulting index set.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet BasisVectorIndicesToBasisBladeId(this IEnumerable<IndexSet> basisVectorIndices)
    {
        return IndexSet.Create(basisVectorIndices.Select(i => (int)i), false);
    }
        

    /// <summary>
    /// Get the largest basis vector basisBladeIndex of the given basis blade
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong BasisBladeMaxVectorIndex(uint grade, ulong index)
    {
        return (ulong) BasisBladeGradeIndexToId(grade, index).LastIndex;
    }
        
    /// <summary>
    /// Find the grade of a basis blade given its ID
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting uint.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static uint BasisBladeIdToGrade(this IndexSet basisBladeId)
    {
        return (uint) basisBladeId.Count;
    }
    
    /// <summary>
    /// Find the basisBladeIndex of a basis blade given its ID
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting ulong.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong BasisBladeIdToIndex(this IndexSet basisBladeId)
    {
        return basisBladeId.DecodeCombinadicToUInt64();
    }

    /// <summary>
    /// Find the grade and basisBladeIndex of a basis blade given its ID
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static void BasisBladeIdToGradeIndex(this IndexSet basisBladeId, out uint grade, out ulong index)
    {
        grade = (uint) basisBladeId.Count;
        index = basisBladeId.DecodeCombinadicToUInt64();
    }

    /// <summary>
    /// Computes the basis blade id to grade index.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting uint grade ulong index.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static (uint grade, ulong index) BasisBladeIdToGradeIndex(this IndexSet basisBladeId)
    {
        var grade = (uint) basisBladeId.Count;
        var index = basisBladeId.DecodeCombinadicToUInt64();

        return (grade, index);
    }
        
    /// <summary>
    /// Computes the basis blade id to name.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="basisVectorNames">The basis vector names.</param>
    /// <returns>The resulting string.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string BasisBladeIdToName(this IndexSet basisBladeId, params string[] basisVectorNames)
    {
        return basisBladeId.IsEmptySet
            ? "E0"
            : basisVectorNames
                .GetItems(basisBladeId)
                .ConcatenateText("^");
    }

    /// <summary>
    /// Computes the basis blade grade index to name.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="basisBladeIndex">The basis blade index.</param>
    /// <param name="basisVectorNames">The basis vector names.</param>
    /// <returns>The resulting string.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string BasisBladeGradeIndexToName(uint grade, ulong basisBladeIndex, params string[] basisVectorNames)
    {
        var basisBladeId = basisBladeIndex.BasisBladeIndexToId(grade);

        return basisBladeId.IsEmptySet
            ? "E0"
            : basisVectorNames
                .GetItems(basisBladeId)
                .ConcatenateText("^");
    }
    
    /// <summary>
    /// Computes the basis blade grade index to indexed name.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="basisBladeIndex">The basis blade index.</param>
    /// <returns>The resulting string.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string BasisBladeGradeIndexToIndexedName(uint grade, ulong basisBladeIndex)
    {
        return "E" + basisBladeIndex.BasisBladeIndexToId(grade);
    }

    /// <summary>
    /// Computes the basis blade id to grade index name.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting string.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string BasisBladeIdToGradeIndexName(this IndexSet basisBladeId)
    {
        return
            new StringBuilder(32)
                .Append('G')
                .Append(basisBladeId.BasisBladeIdToGrade())
                .Append('I')
                .Append(basisBladeId.BasisBladeIdToIndex())
                .ToString();
    }
        
    /// <summary>
    /// Computes the basis blade grade index to grade index name.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="basisBladeIndex">The basis blade index.</param>
    /// <returns>The resulting string.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static string BasisBladeGradeIndexToGradeIndexName(uint grade, ulong basisBladeIndex)
    {
        return
            new StringBuilder(32)
                .Append('G')
                .Append(grade)
                .Append('I')
                .Append(basisBladeIndex)
                .ToString();
    }

    
    /// <summary>
    /// Gets the basis vector ids.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis vector ids.</returns>
    public static IEnumerable<IndexSet> GetBasisVectorIds(this int vSpaceDimensions)
    {
        if (vSpaceDimensions < 1)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        for (var index = 0; index < vSpaceDimensions; index++)
            yield return index.ToUnitIndexSet();
    }
        
    //public static IEnumerable<IndexSet> GetBasisBivectorIds(this int vSpaceDimensions)
    //{
    //    if (vSpaceDimensions < 2)
    //        throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

    //    for (var index1 = 0; index1 < vSpaceDimensions - 1; index1++)
    //    for (var index2 = index1 + 1; index2 < vSpaceDimensions; index2++)
    //        yield return IndexSet.CreatePair(index1, index2);
    //}
        
    /// <summary>
    /// Gets the basis k-vector ids.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="grade">The grade.</param>
    /// <returns>The basis k-vector ids.</returns>
    public static IEnumerable<IndexSet> GetBasisKVectorIds(this int vSpaceDimensions, int grade)
    {
        if (grade < 0)
            throw new ArgumentOutOfRangeException(nameof(grade));
            
        if (grade > vSpaceDimensions)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        if (grade == vSpaceDimensions)
            return [GetBasisPseudoScalarId(vSpaceDimensions)];

        return grade switch
        {
            0 => [IndexSet.EmptySet],
            1 => vSpaceDimensions.GetBasisVectorIds(),
            2 => vSpaceDimensions.GetBasisBivectorIds(),
            _ => vSpaceDimensions.ToDenseIndexSet().GetSubsetsOfSize(grade)
        };
    }
        
    /// <summary>
    /// Gets the basis pseudo-scalar id.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The basis pseudo-scalar id.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet GetBasisPseudoScalarId(this int vSpaceDimensions)
    {
        return vSpaceDimensions.ToDenseIndexSet();
    }

    /// <summary>
    /// Computes the basis blade ids.
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> BasisBladeIds(this int vSpaceDimensions)
    {
        if (vSpaceDimensions is < 1 or > 31)
            throw new ArgumentOutOfRangeException(nameof(vSpaceDimensions));

        return vSpaceDimensions
            .ToDenseIndexSet()
            .GetSubsets()
            .OrderBy(id => id.Count)
            .ThenBy(id => id);
    }

    /// <summary>
    /// Computes the basis blade id to basis vector ids.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> BasisBladeIdToBasisVectorIds(this IndexSet basisBladeId)
    {
        return basisBladeId.GetUnitSubsets();
    }
    
    /// <summary>
    /// Computes the basis blade grade index to basis vector ids.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="basisBladeIndex">The basis blade index.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> BasisBladeGradeIndexToBasisVectorIds(uint grade, ulong basisBladeIndex)
    {
        return basisBladeIndex.BasisBladeIndexToId(grade).GetUnitSubsets();
    }

    /// <summary>
    /// Computes the basis blade id to basis vector indices.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<ulong> BasisBladeIdToBasisVectorIndices(this IndexSet basisBladeId)
    {
        return basisBladeId.GetIndices().Select(i => (ulong) i);
    }
        
    /// <summary>
    /// Computes the basis blade grade index to int 32 basis vector indices.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="basisBladeIndex">The basis blade index.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<int> BasisBladeGradeIndexToInt32BasisVectorIndices(uint grade, ulong basisBladeIndex)
    {
        return basisBladeIndex.BasisBladeIndexToId(grade).GetIndices();
    }

    /// <summary>
    /// Computes the basis blade grade index to basis vector indices.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="basisBladeIndex">The basis blade index.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<ulong> BasisBladeGradeIndexToBasisVectorIndices(uint grade, ulong basisBladeIndex)
    {
        return basisBladeIndex.BasisBladeIndexToId(grade).GetIndices(i => (ulong)i);
    }

    /// <summary>
    /// Computes the basis blade IDs inside.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> BasisBladeIDsInside(this IndexSet basisBladeId)
    {
        return basisBladeId.GetSubsets();
    }
    
    /// <summary>
    /// Computes the basis blade IDs inside.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="basisBladeIndex">The basis blade index.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> BasisBladeIDsInside(uint grade, ulong basisBladeIndex)
    {
        return basisBladeIndex.BasisBladeIndexToId(grade).GetSubsets();
    }

    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static IEnumerable<ulong> BasisBladeIDsContaining(IndexSet basisBladeId, uint vSpaceDimensions)
    //{
    //    return basisBladeId.GetSuperPatterns((int) vSpaceDimensions);
    //}
    
    //[MethodImpl(MethodImplOptions.AggressiveInlining)]
    //public static IEnumerable<ulong> BasisBladeIDsContaining(uint grade, ulong basisBladeIndex, uint vSpaceDimensions)
    //{
    //    return basisBladeIndex.BasisBladeIndexToId(grade).GetSuperPatterns((int) vSpaceDimensions);
    //}
        
    /// <summary>
    /// Sorts the basis blade IDs by grade.
    /// </summary>
    /// <param name="basisBladeIdsList">The basis blade ids list.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> SortBasisBladeIDsByGrade(this IEnumerable<IndexSet> basisBladeIdsList)
    {
        return basisBladeIdsList
            .OrderBy(id => id.Count)
            .ThenBy(id => id);
    }

    /// <summary>
    /// Computes the group basis blade IDs by grade.
    /// </summary>
    /// <param name="basisBladeIdsList">The basis blade ids list.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IGrouping<uint, IndexSet>> GroupBasisBladeIDsByGrade(this IEnumerable<IndexSet> basisBladeIdsList)
    {
        return basisBladeIdsList.GroupBy(BasisBladeIdToGrade);
    }


    /// <summary>
    /// Returns true if the given id contains subId as a binary pattern 
    /// (i.e. whenever subId has a 1 we find id has 1 at the same bit position)
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="subId">The sub id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool BasisBladeIdContains(this IndexSet basisBladeId, IndexSet subId)
    {
        return basisBladeId.SetIsSupersetOf(subId);
    }

    /// <summary>
    /// 
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static (IndexSet basisVectorId, IndexSet subBasisBladeId) SplitBySmallestBasisVectorId(this IndexSet basisBladeId)
    {
        return basisBladeId.SplitByFirstIndex();
    }

    /// <summary>
    /// 
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static (IndexSet basisVectorId, IndexSet subBasisBladeId) SplitByLargestBasisVectorId(this IndexSet basisBladeId)
    {
        return basisBladeId.SplitByLastIndex();
    }

    /// <summary>
    /// Find all basis blade IDs with the given grade and indexes
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="indexSeq">The index seq.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> BasisBladeIDsOfGradeIndex(uint grade, IEnumerable<ulong> indexSeq)
    {
        return indexSeq.Select(index => index.BasisBladeIndexToId(grade));
    }

    /// <summary>
    /// Find all basis blade IDs with the given grade and indexes
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="indexSeq">The index seq.</param>
    /// <returns>The resulting i enumerable.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IEnumerable<IndexSet> BasisBladeIDsOfGradeIndex(uint grade, params ulong[] indexSeq)
    {
        return indexSeq.Select(index => index.BasisBladeIndexToId(grade));
    }

        
    /// <summary>
    /// Determines whether this object is basis blade of grade.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsBasisBladeOfGrade(this IndexSet basisBladeId, uint grade)
    {
        return basisBladeId.Count == grade;
    }

    /// <summary>
    /// Determines whether this object is valid basis blade id.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisBladeId(this IndexSet basisBladeId, int vSpaceDimensions)
    {
        return basisBladeId.Count <= vSpaceDimensions;
    }

    /// <summary>
    /// Determines whether this object is valid basis blade id.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisBladeId(this IndexSet basisBladeId, uint vSpaceDimensions)
    {
        return basisBladeId.Count < (int) vSpaceDimensions;
    }
        
    /// <summary>
    /// Determines whether this object is valid basis blade index.
    /// </summary>
    /// <param name="basisBladeIndex">The basis blade index.</param>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisBladeIndex(this ulong basisBladeIndex, uint grade)
    {
        if (grade > BasisBladeDataLookup.MaxVSpaceDimension) 
            return false;

        var kvDim = BasisBladeDataLookup.MaxVSpaceDimension.GetBinomialCoefficient(grade);

        return basisBladeIndex < kvDim;
    }
        
    /// <summary>
    /// Determines whether this object is valid basis blade index.
    /// </summary>
    /// <param name="basisBladeIndex">The basis blade index.</param>
    /// <param name="grade">The grade.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisBladeIndex(this ulong basisBladeIndex, uint grade, uint vSpaceDimensions)
    {
        if (grade > vSpaceDimensions) 
            return false;

        var kvDim = vSpaceDimensions.GetBinomialCoefficient(grade);

        return basisBladeIndex < kvDim;
    }

    /// <summary>
    /// Determines whether this object is valid basis blade grade index.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="basisBladeIndex">The basis blade index.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisBladeGradeIndex(uint grade, ulong basisBladeIndex)
    {
        if (grade > BasisBladeDataLookup.MaxVSpaceDimension) 
            return false;

        var kvDim = BasisBladeDataLookup.MaxVSpaceDimension.GetBinomialCoefficient(grade);

        return basisBladeIndex < kvDim;
    }

    /// <summary>
    /// Determines whether this object is valid basis blade grade index.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="basisBladeIndex">The basis blade index.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidBasisBladeGradeIndex(uint grade, ulong basisBladeIndex, uint vSpaceDimensions)
    {
        if (grade > vSpaceDimensions) 
            return false;

        var kvDim = vSpaceDimensions.GetBinomialCoefficient(grade);

        return basisBladeIndex < kvDim;
    }
        
    /// <summary>
    /// Determines whether this object is valid grade.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidGrade(this uint grade)
    {
        return grade <= BasisBladeDataLookup.MaxVSpaceDimension;
    }
        
    /// <summary>
    /// Determines whether this object is valid grade.
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidGrade(this uint grade, uint vSpaceDimensions)
    {
        return grade <= vSpaceDimensions;
    }

        
    /// <summary>
    /// Get all possible grades of the meet of two blades grades
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="grade1">The first grade.</param>
    /// <param name="grade2">The second grade.</param>
    /// <returns>The resulting i enumerable.</returns>
    public static IEnumerable<int> GradesOfMeet(this int vSpaceDimensions, int grade1, int grade2)
    {
        if (grade1 > vSpaceDimensions || grade2 > vSpaceDimensions || grade1 < 0 || grade2 < 0)
            yield break;

        var maxGrade = Math.Min(grade1, grade2);

        //TODO: Should this be grade++ instead of grade += 2 ?
        for (var grade = 0; grade <= maxGrade; grade += 2)
            yield return grade;
    }

    /// <summary>
    /// Get all possible grades of the meet of two blades grades
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="grade1">The first grade.</param>
    /// <param name="grade2">The second grade.</param>
    /// <returns>The resulting i enumerable.</returns>
    public static IEnumerable<int> GradesOfJoin(this int vSpaceDimensions, int grade1, int grade2)
    {
        if (grade1 > vSpaceDimensions || grade2 > vSpaceDimensions || grade1 < 0 || grade2 < 0)
            yield break;

        var minGrade = Math.Max(grade1, grade2);
        var maxGrade = Math.Min(vSpaceDimensions, grade1 + grade2);

        //TODO: Should this be grade++ instead of grade += 2 ?
        for (var grade = minGrade; grade <= maxGrade; grade += 2)
            yield return grade;
    }

    /// <summary>
    /// Return a list of all possible grades in the geometric product of two k-vectors with
    /// the given grades
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <param name="grade1">The first grade.</param>
    /// <param name="grade2">The second grade.</param>
    /// <returns>The resulting i enumerable.</returns>
    public static IEnumerable<int> GradesOfEGp(this int vSpaceDimensions, int grade1, int grade2)
    {
        if (grade1 > vSpaceDimensions || grade2 > vSpaceDimensions)
            yield break;

        var minGrade = Math.Abs(grade1 - grade2);
        var maxGrade = Math.Min(vSpaceDimensions, grade1 + grade2);

        for (var grade = minGrade; grade <= maxGrade; grade += 2)
            yield return grade;
    }


    /// <summary>
    /// Test if the grade inverse of a basis blade with a given grade is 1
    /// the original basis blade Sign Pattern: +-+-
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool GradeInvolutionIsPositiveOfGrade(this int grade)
    {
        return (grade & 1) == 0;
    }

    /// <summary>
    /// Test if the grade inverse of a basis blade with a given grade is 1
    /// the original basis blade Sign Pattern: +-+-
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool GradeInvolutionIsPositiveOfGrade(this uint grade)
    {
        return (grade & 1) == 0;
    }
        
    /// <summary>
    /// Test if the grade inverse of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: +-+-
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool GradeInvolutionIsNegativeOfGrade(this int grade)
    {
        return (grade & 1) != 0;
    }

    /// <summary>
    /// Test if the grade inverse of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: +-+-
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool GradeInvolutionIsNegativeOfGrade(this uint grade)
    {
        return (grade & 1) != 0;
    }
        
    /// <summary>
    /// Test if the grade inverse of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: +-+-
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign GradeInvolutionSignOfGrade(this int grade)
    {
        return (grade & 1) != 0 
            ? IntegerSign.Negative 
            : IntegerSign.Positive;
    }

    /// <summary>
    /// Test if the grade inverse of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: +-+-
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign GradeInvolutionSignOfGrade(this uint grade)
    {
        return (grade & 1) != 0 
            ? IntegerSign.Negative 
            : IntegerSign.Positive;
    }
        
    /// <summary>
    /// Test if the reverse of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: ++--
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ReverseIsPositiveOfGrade(this int grade)
    {
        return grade % 4 < 2;

        //return ((grade * (grade - 1)) & 2) != 0;
    }

    /// <summary>
    /// Test if the reverse of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: ++--
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ReverseIsPositiveOfGrade(this uint grade)
    {
        return grade % 4 < 2;

        //return ((grade * (grade - 1)) & 2) != 0;
    }
        
    /// <summary>
    /// Test if the reverse of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: ++--
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ReverseIsNegativeOfGrade(this int grade)
    {
        return grade % 4 > 1;

        //return ((grade * (grade - 1)) & 2) != 0;
    }

    /// <summary>
    /// Test if the reverse of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: ++--
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ReverseIsNegativeOfGrade(this uint grade)
    {
        return grade % 4 > 1;

        //return ((grade * (grade - 1)) & 2) != 0;
    }
        
    /// <summary>
    /// Test if the reverse of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: ++--
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign ReverseSignOfGrade(this int grade)
    {
        return grade % 4 > 1 
            ? IntegerSign.Negative 
            : IntegerSign.Positive;
    }

    /// <summary>
    /// Test if the reverse of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: ++--
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign ReverseSignOfGrade(this uint grade)
    {
        return grade % 4 > 1 
            ? IntegerSign.Negative 
            : IntegerSign.Positive;
    }
        
    /// <summary>
    /// Test if the clifford conjugate of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: +--+
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool CliffordConjugateIsPositiveOfGrade(this int grade)
    {
        return grade % 4 is 0 or 3;

        //return ((grade * (grade + 1)) & 2) != 0;
    }

    /// <summary>
    /// Test if the clifford conjugate of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: +--+
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool CliffordConjugateIsPositiveOfGrade(this uint grade)
    {
        return grade % 4 is 0 or 3;

        //return ((grade * (grade + 1)) & 2) != 0;
    }
        
    /// <summary>
    /// Test if the clifford conjugate of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: +--+
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool CliffordConjugateIsNegativeOfGrade(this int grade)
    {
        return grade % 4 is 1 or 2;

        //return ((grade * (grade + 1)) & 2) != 0;
    }

    /// <summary>
    /// Test if the clifford conjugate of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: +--+
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool CliffordConjugateIsNegativeOfGrade(this uint grade)
    {
        return grade % 4 is 1 or 2;

        //return ((grade * (grade + 1)) & 2) != 0;
    }
        
    /// <summary>
    /// Test if the clifford conjugate of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: +--+
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign CliffordConjugateSignOfGrade(this int grade)
    {
        return grade % 4 is 1 or 2 
            ? IntegerSign.Negative 
            : IntegerSign.Positive;
    }

    /// <summary>
    /// Test if the clifford conjugate of a basis blade with a given grade is -1 the original basis blade
    /// Sign Pattern: +--+
    /// </summary>
    /// <param name="grade">The grade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign CliffordConjugateSignOfGrade(this uint grade)
    {
        return grade % 4 is 1 or 2 
            ? IntegerSign.Negative 
            : IntegerSign.Positive;
    }

    /// <summary>
    /// Computes the basis blade has even grade.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool BasisBladeHasEvenGrade(this IndexSet basisBladeId)
    {
        return (basisBladeId.BasisBladeIdToGrade() & 1) == 0;
    }

    /// <summary>
    /// Computes the basis blade has odd grade.
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool BasisBladeHasOddGrade(this IndexSet basisBladeId)
    {
        return (basisBladeId.BasisBladeIdToGrade() & 1) != 0;
    }
        
    /// <summary>
    /// Test if the grade inverse of a given basis blade is -1 the original basis blade
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool GradeInvolutionIsPositiveOfBasisBladeId(this IndexSet basisBladeId)
    {
        return basisBladeId.Count.GradeInvolutionIsPositiveOfGrade();
    }

    /// <summary>
    /// Test if the grade inverse of a given basis blade is -1 the original basis blade
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool GradeInvolutionIsNegativeOfBasisBladeId(this IndexSet basisBladeId)
    {
        return basisBladeId.Count.GradeInvolutionIsNegativeOfGrade();
    }
    
    /// <summary>
    /// Test if the grade inverse of a given basis blade is -1 the original basis blade
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign GradeInvolutionSignOfBasisBladeId(this IndexSet basisBladeId)
    {
        return basisBladeId.Count.GradeInvolutionSignOfGrade();
    }

    /// <summary>
    /// Test if the reverse of a given basis blade is -1 the original basis blade
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ReverseIsPositiveOfBasisBladeId(this IndexSet basisBladeId)
    {
        return basisBladeId.Count.ReverseIsPositiveOfGrade();
    }

    /// <summary>
    /// Test if the reverse of a given basis blade is -1 the original basis blade
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool ReverseIsNegativeOfBasisBladeId(this IndexSet basisBladeId)
    {
        return basisBladeId.Count.ReverseIsNegativeOfGrade();
    }
    
    /// <summary>
    /// Test if the reverse of a given basis blade is -1 the original basis blade
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign ReverseSignOfBasisBladeId(this IndexSet basisBladeId)
    {
        return basisBladeId.Count.ReverseSignOfGrade();
    }

    /// <summary>
    /// Test if the clifford conjugate of a given basis blade is -1 the original basis blade 
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool CliffordConjugateIsPositiveOfBasisBladeId(this IndexSet basisBladeId)
    {
        return basisBladeId.Count.CliffordConjugateIsPositiveOfGrade();
    }

    /// <summary>
    /// Test if the clifford conjugate of a given basis blade is -1 the original basis blade 
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool CliffordConjugateIsNegativeOfBasisBladeId(this IndexSet basisBladeId)
    {
        return basisBladeId.Count.CliffordConjugateIsNegativeOfGrade();
    }
        
    /// <summary>
    /// Test if the clifford conjugate of a given basis blade is -1 the original basis blade 
    /// </summary>
    /// <param name="basisBladeId">The id (index set of basis vectors) of the basis blade.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IntegerSign CliffordConjugateSignOfBasisBladeId(this IndexSet basisBladeId)
    {
        return basisBladeId.Count.CliffordConjugateSignOfGrade();
    }


    /// <summary>
    /// Gets the max basis blade id.
    /// </summary>
    /// <param name="basisBladeIdList">The basis blade id list.</param>
    /// <returns>The max basis blade id.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet GetMaxBasisBladeId(this IEnumerable<IndexSet> basisBladeIdList)
    {
        return basisBladeIdList.Max();
    }

    /// <summary>
    /// Gets the max basis blade id.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <param name="grade">The grade.</param>
    /// <returns>The max basis blade id.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet GetMaxBasisBladeId(this IEnumerable<ulong> indexList, uint grade)
    {
        return indexList.Max().BasisBladeIndexToId(grade);
    }
    
    /// <summary>
    /// The max basis blade ID in a GA space with a given dimension
    /// </summary>
    /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
    /// <returns>The max basis blade id.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static IndexSet GetMaxBasisBladeId(this uint vSpaceDimensions)
    {
        return ((int)vSpaceDimensions).ToDenseIndexSet();
    }


    /// <summary>
    /// Gets the min v space dimension.
    /// </summary>
    /// <param name="basisBladeIdList">The basis blade id list.</param>
    /// <returns>The min v space dimension.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static uint GetMinVSpaceDimension(this IEnumerable<IndexSet> basisBladeIdList)
    {
        return basisBladeIdList
            .Max()
            .BasisBladeIdToMinVSpaceDimension();
    }
        
    /// <summary>
    /// Gets the min v space dimension.
    /// </summary>
    /// <param name="indexList">The index list.</param>
    /// <param name="grade">The grade.</param>
    /// <returns>The min v space dimension.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static uint GetMinVSpaceDimension(this IEnumerable<ulong> indexList, uint grade)
    {
        return indexList.GetMaxBasisBladeId(grade).BasisBladeIdToMinVSpaceDimension();
    }
}
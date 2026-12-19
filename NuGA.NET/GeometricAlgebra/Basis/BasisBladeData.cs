using System.Collections;
using System.Collections.Specialized;
using System.Runtime.CompilerServices;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Basis;

/// <summary>
/// Represents a basis blade data.
/// </summary>
internal sealed record BasisBladeData
{
    private readonly BitArray _egpIsNegativeBitArray;
    private readonly BitVector32 _unaryOperationsIsNegativeBitVector;


    /// <summary>
    /// Gets the id (index set of basis vectors) of the basis blade.
    /// </summary>
    public ulong Id { get; }

    /// <summary>
    /// Gets the grade of this element.
    /// </summary>
    public uint Grade { get; }

    /// <summary>
    /// Gets the index.
    /// </summary>
    public ulong Index { get; }

    /// <summary>
    /// Gets the grade index.
    /// </summary>
    public Tuple<uint, ulong> GradeIndex 
        => new Tuple<uint, ulong>(Grade, Index);

    /// <summary>
    /// Gets a value indicating whether grade involution is negative holds.
    /// </summary>
    public bool GradeInvolutionIsNegative 
        => _unaryOperationsIsNegativeBitVector[1];

    /// <summary>
    /// Gets a value indicating whether grade involution is positive holds.
    /// </summary>
    public bool GradeInvolutionIsPositive 
        => !_unaryOperationsIsNegativeBitVector[1];
        
    /// <summary>
    /// Gets the grade involution sign.
    /// </summary>
    public IntegerSign GradeInvolutionSign 
        => GradeInvolutionIsNegative 
            ? IntegerSign.Negative 
            : IntegerSign.Positive;

    /// <summary>
    /// Gets a value indicating whether reverse is negative holds.
    /// </summary>
    public bool ReverseIsNegative 
        => _unaryOperationsIsNegativeBitVector[2];

    /// <summary>
    /// Gets a value indicating whether reverse is positive holds.
    /// </summary>
    public bool ReverseIsPositive 
        => !_unaryOperationsIsNegativeBitVector[2];
        
    /// <summary>
    /// Gets the reverse sign.
    /// </summary>
    public IntegerSign ReverseSign 
        => ReverseIsNegative 
            ? IntegerSign.Negative 
            : IntegerSign.Positive;

    /// <summary>
    /// Gets a value indicating whether clifford conjugate is negative holds.
    /// </summary>
    public bool CliffordConjugateIsNegative 
        => _unaryOperationsIsNegativeBitVector[4];

    /// <summary>
    /// Gets a value indicating whether clifford conjugate is positive holds.
    /// </summary>
    public bool CliffordConjugateIsPositive
        => !_unaryOperationsIsNegativeBitVector[4];
        
    /// <summary>
    /// Gets the clifford conjugate sign.
    /// </summary>
    public IntegerSign CliffordConjugateSign 
        => CliffordConjugateIsNegative 
            ? IntegerSign.Negative 
            : IntegerSign.Positive;

    /// <summary>
    /// Gets a value indicating whether Euclidean geometric product squared is negative holds.
    /// </summary>
    public bool EGpSquaredIsNegative 
        => _unaryOperationsIsNegativeBitVector[8];

    /// <summary>
    /// Gets a value indicating whether Euclidean geometric product squared is positive holds.
    /// </summary>
    public bool EGpSquaredIsPositive
        => !_unaryOperationsIsNegativeBitVector[8];

    /// <summary>
    /// Gets the Euclidean geometric product squared sign.
    /// </summary>
    public IntegerSign EGpSquaredSign
        => EGpSquaredIsNegative 
            ? IntegerSign.Negative 
            : IntegerSign.Positive;


    /// <summary>
    /// Initializes a new instance of the <c>BasisBladeData</c> type.
    /// </summary>
    /// <param name="gaSpaceDimensions">The GA space dimensions.</param>
    /// <param name="id">The id (index set of basis vectors) of the basis blade.</param>
    /// <param name="grade">The grade.</param>
    /// <param name="index">The zero-based index of the basis vector.</param>
    internal BasisBladeData(ulong gaSpaceDimensions, ulong id, uint grade, ulong index)
    {
        if (gaSpaceDimensions > int.MaxValue)
            throw new ArgumentOutOfRangeException(nameof(gaSpaceDimensions));

        Id = id;
        Grade = grade;
        Index = index;

        var egpIsNegativeBitArray = new BitArray((int) gaSpaceDimensions);

        for (var id2 = 0UL; id2 < gaSpaceDimensions; id2++)
            egpIsNegativeBitArray[(int) id2] = BasisBladeDataComputer.EGpIsNegative(id, id2);

        // This will not work because it has to be done gradually be increasing grade not by id
        //Parallel.For(
        //    0, 
        //    (int) gaSpaceDimensions,
        //    id2 =>
        //    {
        //        egpIsNegativeBitArray[id2] = BasisBladeDataComputer.EGpIsNegative(id, (ulong) id2);
        //    }
        //);

        _egpIsNegativeBitArray = egpIsNegativeBitArray;

        _unaryOperationsIsNegativeBitVector = new BitVector32
        {
            [1] = grade.GradeInvolutionIsNegativeOfGrade(),
            [2] = grade.ReverseIsNegativeOfGrade(),
            [4] = grade.CliffordConjugateIsNegativeOfGrade(),
            [8] = _egpIsNegativeBitArray[(int) id]
        };
    }


    /// <summary>
    /// Computes the Euclidean geometric product (is negative).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool EGpIsNegative(ulong id2)
    {
        return id2 < (ulong) _egpIsNegativeBitArray.Length
            ? _egpIsNegativeBitArray[(int) id2]
            : BasisBladeDataComputer.EGpIsNegative(Id, id2);
    }
        
    /// <summary>
    /// Computes the Euclidean geometric product (is positive).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool EGpIsPositive(ulong id2)
    {
        return id2 < (ulong) _egpIsNegativeBitArray.Length
            ? !_egpIsNegativeBitArray[(int) id2]
            : !BasisBladeDataComputer.EGpIsNegative(Id, id2);
    }

    /// <summary>
    /// Computes the sign (+1, -1 or 0) of the Euclidean geometric product of two basis blades.
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EGpSign(ulong id2)
    {
        return id2 < (ulong) _egpIsNegativeBitArray.Length
            ? _egpIsNegativeBitArray[(int) id2] 
                ? IntegerSign.Negative 
                : IntegerSign.Positive
            : BasisBladeDataComputer.EGpSign(Id, id2);
    }
        
    /// <summary>
    /// Computes the Euclidean geometric product (reverse sign).
    /// </summary>
    /// <param name="id2">The second id.</param>
    /// <returns>The resulting integer sign.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public IntegerSign EGpReverseSign(ulong id2)
    {
        return EGpSign(id2) * BasisBladeDataLookup.ReverseSign(id2);
    }
}
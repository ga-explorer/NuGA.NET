using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Multivectors;
using NuGA.NET.Structures.BitManipulation;

namespace NuGA.NET.GeometricAlgebra.LinearMaps.Versors;

/// <summary>
/// Represents a versor.
/// </summary>
public class XGaFloat64Versor : 
    XGaFloat64VersorBase
{
    /// <summary>
    /// Creates a new object from the given arguments.
    /// </summary>
    /// <param name="multivector">The multivector.</param>
    /// <returns>The resulting versor.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    internal static XGaFloat64Versor Create(XGaFloat64Multivector multivector)
    {
        return new XGaFloat64Versor(multivector);
    }

    /// <summary>
    /// Creates a versor whose square VṼ is known. In an indefinite metric, computing VṼ from the coefficients of V
    /// can cancel, while the product of the squares of its factors is accurate.
    /// </summary>
    /// <param name="multivector">The versor V.</param>
    /// <param name="square">The scalar VṼ.</param>
    /// <returns>The versor.</returns>
    internal static XGaFloat64Versor Create(XGaFloat64Multivector multivector, double square)
    {
        return new XGaFloat64Versor(
            multivector.GetMaxGrade(),
            multivector,
            multivector.Reverse().Divide(square)
        );
    }


    /// <summary>
    /// Gets the grade of this element.
    /// </summary>
    public int Grade { get; }

    /// <summary>
    /// Gets a value indicating whether this object is even.
    /// </summary>
    public bool IsEven 
        => Grade.IsEven();

    /// <summary>
    /// Gets a value indicating whether this object is odd.
    /// </summary>
    public bool IsOdd 
        => Grade.IsOdd();

    /// <summary>
    /// Gets the multivector representing this linear map.
    /// </summary>
    public XGaFloat64Multivector Multivector { get; }

    /// <summary>
    /// Gets the multivector inverse.
    /// </summary>
    public XGaFloat64Multivector MultivectorInverse { get; }

        
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private XGaFloat64Versor(XGaFloat64Multivector multivector) 
        : base(multivector.Processor)
    {
        Grade = multivector.GetMaxGrade();
        Multivector = multivector;
        MultivectorInverse = Multivector.VersorInverse();
    }
        
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private XGaFloat64Versor(int grade, XGaFloat64Multivector multivector, XGaFloat64Multivector multivectorInverse) 
        : base(multivector.Processor)
    {
        Grade = grade;
        Multivector = multivector;
        MultivectorInverse = multivectorInverse;
    }


    /// <inheritdoc />
    public override bool IsValid()
    {
        // Make sure the storage and its inverse are correct
        if (!(Multivector.VersorInverse() - MultivectorInverse).IsNearZero())
            return false;

        // Make sure storage contains terms of only even or only odd grade
        var grades = Multivector.KVectorGrades.ToArray();
        if (!grades.All(g => g.IsEven()) && !grades.All(g => g.IsOdd()))
            return false;

        // Make sure storage gp versorInverse(storage) == 1
        var gp = 
            Multivector.Gp(MultivectorInverse);

        // R R~ must equal 1 up to rounding, which can leave tiny
        // non-scalar terms, so compare the whole product instead of
        // requiring an exact scalar
        return (gp - 1).IsNearZero();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Vector OmMap(XGaFloat64Vector mv)
    {
        return IsEven 
            ? Multivector.Gp(mv).GpVectorPart(MultivectorInverse) 
            : Multivector.Gp(-mv).GpVectorPart(MultivectorInverse);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Bivector OmMap(XGaFloat64Bivector mv)
    {
        return Multivector.Gp(mv).GpBivectorPart(MultivectorInverse);
    }

    /// <inheritdoc />
    public override XGaFloat64HigherKVector OmMap(XGaFloat64HigherKVector kVector)
    {
        var mv = IsEven ? kVector : kVector.GradeInvolution();

        return Multivector.Gp(mv).GpHigherKVectorPart(MultivectorInverse, kVector.Grade);
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector OmMap(XGaFloat64Multivector mv)
    {
        var v = 
            Multivector.Gp(mv).Gp(MultivectorInverse);

        if (IsEven)
            return v;

        var (evenMv, oddMv) = 
            v.GetEvenOddParts();

        return evenMv - oddMv;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override IXGaFloat64Versor GetVersorInverse()
    {
        return new XGaFloat64Versor(
            Grade,
            MultivectorInverse, 
            Multivector
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivector()
    {
        return Multivector;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivectorReverse()
    {
        return Multivector.Reverse();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GetMultivectorInverse()
    {
        return MultivectorInverse;
    }
}
using System.Diagnostics;
using System.Runtime.CompilerServices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

public sealed partial class XGaFloat64GradedMultivector
{
    /// <summary>
    /// Returns the operand unchanged.
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64GradedMultivector operator +(XGaFloat64GradedMultivector v1)
    {
        return v1;
    }

    /// <summary>
    /// Negates the operand.
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64GradedMultivector operator -(XGaFloat64GradedMultivector v1)
    {
        return v1.IsZero ? v1 : v1.MapKVectors(kv => kv.Negative());
    }


    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64GradedMultivector operator +(XGaFloat64GradedMultivector v1, XGaFloat64GradedMultivector v2)
    {
        if (v1.IsZero)
            return v2;

        if (v2.IsZero)
            return v1;

        return v1.Processor
            .CreateMultivectorComposer()
            .SetMultivector(v1)
            .AddMultivector(v2)
            .GetGradedMultivector();
    }

    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64GradedMultivector operator -(XGaFloat64GradedMultivector v1, XGaFloat64GradedMultivector v2)
    {
        if (v1.IsZero)
            return -v2;

        if (v2.IsZero)
            return v1;

        return v1.Processor
            .CreateMultivectorComposer()
            .SetMultivector(v1)
            .SubtractMultivector(v2)
            .GetGradedMultivector();
    }

        
    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64GradedMultivector operator *(XGaFloat64GradedMultivector v1, double v2)
    {
        var metric = v1.Processor;
            
        if (v1.IsZero || v2.IsZero())
            return metric.GradedMultivectorZero;

        return v2.IsOne() ? v1 : v1.MapKVectors(kv => kv.Times(v2));
    }
        
    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64GradedMultivector operator *(double v1, XGaFloat64GradedMultivector v2)
    {
        var metric = v2.Processor;

        if (v2.IsZero || v1.IsZero())
            return metric.GradedMultivectorZero;

        return v1.IsOne() ? v2 : v2.MapKVectors(kv => kv.Times(v1));
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64GradedMultivector operator *(XGaFloat64GradedMultivector v1, XGaFloat64Scalar v2)
    {
        Debug.Assert(
            v1.HasSameMetric(v2)
        );

        if (v2.IsOne) return v1;

        return v1.IsZero || v2.IsZero 
            ? v1.Processor.GradedMultivectorZero 
            : v1.MapKVectors(kv => kv.Times(v2.ScalarValue));
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64GradedMultivector operator *(XGaFloat64Scalar v1, XGaFloat64GradedMultivector v2)
    {
        Debug.Assert(
            v1.HasSameMetric(v2)
        );

        if (v1.IsOne) return v2;

        return v1.IsZero || v2.IsZero 
            ? v1.Processor.GradedMultivectorZero 
            : v2.MapKVectors(kv => kv.Times(v1.ScalarValue));
    }
        
    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64GradedMultivector operator /(XGaFloat64GradedMultivector v1, double v2)
    {
        return v2.IsOne() ? v1 : v1.MapKVectors(kv => kv.Divide(v2));
    }


    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector Add(XGaFloat64Multivector mv2)
    {
        if (IsZero)
            return mv2;

        if (mv2.IsZero)
            return Simplify();

        return Processor
            .CreateMultivectorComposer()
            .SetMultivector(this)
            .AddMultivector(mv2)
            .GetMultivector();
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector Subtract(XGaFloat64Multivector mv2)
    {
        if (IsZero)
            return mv2.Negative();

        if (mv2.IsZero)
            return Simplify();

        return Processor
            .CreateMultivectorComposer()
            .SetMultivector(this)
            .SubtractMultivector(mv2)
            .GetMultivector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector Times(double scalar)
    {
        if (IsZero || scalar.IsOne())
            return this;

        return _gradeKVectorDictionary.Count == 1 
            ? _gradeKVectorDictionary.Values.First().Times(scalar) 
            : MapKVectorsSimplify(kv => kv.Times(scalar));
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector Divide(double scalar)
    {
        if (IsZero || scalar.IsOne())
            return this;

        return _gradeKVectorDictionary.Count == 1 
            ? _gradeKVectorDictionary.Values.First().Divide(scalar) 
            : MapKVectorsSimplify(kv => kv.Divide(scalar));
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector DivideByEMagnitude()
    {
        return Divide(EMagnitude());
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector DivideByEMagnitudeSquared()
    {
        return Divide(EMagnitudeSquared());
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector DivideByMagnitude()
    {
        return Divide(Magnitude());
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector DivideByMagnitudeSquared()
    {
        return Divide(MagnitudeSquared());
    }
    

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector Negative()
    {
        if (_gradeKVectorDictionary.Count == 1)
            return _gradeKVectorDictionary.Values.First().Negative();

        return IsZero 
            ? Processor.ScalarZero 
            : MapKVectorsSimplify(kv => kv.Negative());
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector Reverse()
    {
        if (_gradeKVectorDictionary.Count == 1)
            return _gradeKVectorDictionary.Values.First().Reverse();

        return IsZero
            ? Processor.ScalarZero
            : MapKVectorsSimplify(kVector => kVector.Reverse());
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GradeInvolution()
    {
        if (_gradeKVectorDictionary.Count == 1)
            return _gradeKVectorDictionary.Values.First().GradeInvolution();

        return IsZero
            ? Processor.ScalarZero
            : MapKVectorsSimplify(kVector => kVector.GradeInvolution());
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector GradeInvolution(IndexSet gradeSet)
    {
        if (_gradeKVectorDictionary.Count == 1)
            return _gradeKVectorDictionary.Values.First().GradeInvolution(gradeSet);

        if (!gradeSet.SetOverlaps(GetStoredKVectorGrades()))
            return this;

        return IsZero
            ? Processor.ScalarZero
            : MapKVectorsSimplify(kVector => kVector.GradeInvolution(gradeSet));
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector CliffordConjugate()
    {
        if (_gradeKVectorDictionary.Count == 1)
            return _gradeKVectorDictionary.Values.First().CliffordConjugate();

        return IsZero
            ? Processor.ScalarZero
            : MapKVectorsSimplify(kVector => kVector.CliffordConjugate());
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector HermitianConjugate()
    {
        if (_gradeKVectorDictionary.Count == 1)
            return _gradeKVectorDictionary.Values.First().HermitianConjugate();

        return IsZero
            ? Processor.ScalarZero
            : MapKVectorsSimplify(kVector => kVector.HermitianConjugate());
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector EVersorInverse()
    {
        return Reverse().Divide(
            EMagnitudeSquared()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector VersorInverse()
    {
        return Reverse().Divide(
            MagnitudeSquared()
        );
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector VersorHermitianInverse()
    {
        var kVectorConjugate = HermitianConjugate();

        return kVectorConjugate.Divide(
            kVectorConjugate.Sp(this)
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector EDual(int vSpaceDimensions)
    {
        var blade =
            Processor.PseudoScalarEInverse(vSpaceDimensions);

        return ELcp(blade);
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector EDual(XGaFloat64KVector blade)
    {
        return ELcp(blade.EVersorInverse());
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector Dual(int vSpaceDimensions)
    {
        var blade =
            Processor.PseudoScalarInverse(vSpaceDimensions);

        return Lcp(blade);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector Dual(XGaFloat64KVector blade)
    {
        return Lcp(blade.VersorInverse());
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector EUnDual(int vSpaceDimensions)
    {
        var blade =
            Processor.PseudoScalar(vSpaceDimensions);

        return ELcp(blade);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector EUnDual(XGaFloat64KVector blade)
    {
        return ELcp(blade);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector UnDual(int vSpaceDimensions)
    {
        var blade =
            Processor.PseudoScalar(vSpaceDimensions);

        return Lcp(blade);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector UnDual(XGaFloat64KVector blade)
    {
        return Lcp(blade);
    }


}
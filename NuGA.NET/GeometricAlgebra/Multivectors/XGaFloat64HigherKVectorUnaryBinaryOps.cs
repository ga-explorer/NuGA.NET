using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

public sealed partial class XGaFloat64HigherKVector
{
    /// <summary>
    /// Negates the operand.
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator -(XGaFloat64HigherKVector mv1)
    {
        return mv1.Negative();
    }


    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(XGaFloat64HigherKVector mv1, IntegerSign mv2)
    {
        if (mv2.IsZero)
            return mv1.Processor.HigherKVectorZero(mv1.Grade);

        return mv2.IsPositive ? mv1 : mv1.Negative();
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(IntegerSign mv1, XGaFloat64HigherKVector mv2)
    {
        if (mv1.IsZero)
            return mv2.Processor.HigherKVectorZero(mv2.Grade);

        return mv1.IsPositive ? mv2 : mv2.Negative();
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(XGaFloat64HigherKVector mv1, int mv2)
    {
        return mv1.Times(
            mv2
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(int mv1, XGaFloat64HigherKVector mv2)
    {
        return mv2.Times(
            mv1
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(XGaFloat64HigherKVector mv1, uint mv2)
    {
        return mv1.Times(
            mv2
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(uint mv1, XGaFloat64HigherKVector mv2)
    {
        return mv2.Times(
            mv1
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(XGaFloat64HigherKVector mv1, long mv2)
    {
        return mv1.Times(
            mv2
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(long mv1, XGaFloat64HigherKVector mv2)
    {
        return mv2.Times(
            mv1
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(XGaFloat64HigherKVector mv1, ulong mv2)
    {
        return mv1.Times(
            mv2
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(ulong mv1, XGaFloat64HigherKVector mv2)
    {
        return mv2.Times(
            mv1
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(XGaFloat64HigherKVector mv1, float mv2)
    {
        return mv1.Times(
            mv2
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(float mv1, XGaFloat64HigherKVector mv2)
    {
        return mv2.Times(
            mv1
        );
    }
        
    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(XGaFloat64HigherKVector mv1, double mv2)
    {
        return mv1.Times(mv2);
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(double mv1, XGaFloat64HigherKVector mv2)
    {
        return mv2.Times(mv1);
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(XGaFloat64HigherKVector mv1, XGaFloat64Scalar mv2)
    {
        return mv1.Times(mv2.ScalarValue);
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator *(XGaFloat64Scalar mv1, XGaFloat64HigherKVector mv2)
    {
        return mv2.Times(mv1.ScalarValue);
    }


    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator /(XGaFloat64HigherKVector mv1, IntegerSign mv2)
    {
        if (mv2.IsZero)
            throw new DivideByZeroException();

        return mv2.IsPositive ? mv1 : mv1.Negative();
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator /(XGaFloat64HigherKVector mv1, int mv2)
    {
        return mv1.Divide(
            mv2
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator /(XGaFloat64HigherKVector mv1, uint mv2)
    {
        return mv1.Divide(
            mv2
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator /(XGaFloat64HigherKVector mv1, long mv2)
    {
        return mv1.Divide(
            mv2
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator /(XGaFloat64HigherKVector mv1, ulong mv2)
    {
        return mv1.Divide(
            mv2
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator /(XGaFloat64HigherKVector mv1, float mv2)
    {
        return mv1.Divide(
            mv2
        );
    }
        
    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator /(XGaFloat64HigherKVector mv1, double mv2)
    {
        return mv1.Divide(mv2);
    }
        
    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="mv1">The first (left) operand.</param>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64HigherKVector operator /(XGaFloat64HigherKVector mv1, XGaFloat64Scalar mv2)
    {
        return mv1.Divide(mv2.ScalarValue);
    }

    
    /// <summary>
    /// Adds the same grade.
    /// </summary>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The resulting higher k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64HigherKVector AddSameGrade(XGaFloat64HigherKVector mv2)
    {
        if (IsZero)
            return mv2;

        if (mv2.IsZero)
            return this;

        return Processor
            .CreateKVectorComposer(Grade)
            .SetKVector(this)
            .AddKVector(mv2)
            .GetHigherKVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector Add(XGaFloat64Multivector mv2)
    {
        if (mv2 is XGaFloat64HigherKVector mv && mv.Grade == Grade)
            return AddSameGrade(mv);

        if (IsZero)
            return mv2;

        if (mv2.IsZero)
            return this;

        return Processor
            .CreateMultivectorComposer()
            .SetKVector(this)
            .AddMultivector(mv2)
            .GetMultivector();
    }
    
    /// <summary>
    /// Subtracts the same grade.
    /// </summary>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The resulting higher k-vector.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64HigherKVector SubtractSameGrade(XGaFloat64HigherKVector mv2)
    {
        if (IsZero)
            return mv2.Negative();

        if (mv2.IsZero)
            return this;

        return Processor
            .CreateKVectorComposer(Grade)
            .SetKVector(this)
            .SubtractKVector(mv2)
            .GetHigherKVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector Subtract(XGaFloat64Multivector mv2)
    {
        if (mv2 is XGaFloat64HigherKVector mv && mv.Grade == Grade)
            return SubtractSameGrade(mv);

        if (IsZero)
            return mv2.Negative();

        if (mv2.IsZero)
            return this;

        return Processor
            .CreateMultivectorComposer()
            .SetKVector(this)
            .SubtractMultivector(mv2)
            .GetMultivector();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector Times(double scalarValue)
    {
        if (IsZero || scalarValue.IsOne()) return this;

        if (scalarValue.IsZero())
            return Processor.HigherKVectorZero(Grade);

        var termList =
            IdScalarPairs.Select(
                term => new KeyValuePair<IndexSet, double>(
                    term.Key,
                    term.Value * scalarValue
                )
            );

        return Processor
            .CreateKVectorComposer(Grade)
            .SetTerms(termList)
            .GetHigherKVector();
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector Divide(double scalarValue)
    {
        if (IsZero || scalarValue.IsOne()) return this;

        if (scalarValue.IsZero())
            throw new DivideByZeroException();

        var termList =
            IdScalarPairs.Select(
                term => new KeyValuePair<IndexSet, double>(
                    term.Key,
                    term.Value / scalarValue
                )
            );

        return Processor
            .CreateKVectorComposer(Grade)
            .SetTerms(termList)
            .GetHigherKVector();
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector DivideByEMagnitude()
    {
        return Divide(EMagnitude());
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector DivideByEMagnitudeSquared()
    {
        return Divide(EMagnitudeSquared());
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector DivideByMagnitude()
    {
        return Divide(Magnitude());
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector DivideByMagnitudeSquared()
    {
        return Divide(MagnitudeSquared());
    }
    

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector Negative()
    {
        if (IsZero) return this;
            
        var termList =
            IdScalarPairs.Select(
                term => new KeyValuePair<IndexSet, double>(
                    term.Key,
                    -term.Value
                )
            );

        return Processor
            .CreateKVectorComposer(Grade)
            .SetTerms(termList)
            .GetHigherKVector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector Reverse()
    {
        return IsZero || Grade.ReverseIsPositiveOfGrade()
            ? this
            : Negative();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector GradeInvolution()
    {
        return IsZero || Grade.GradeInvolutionIsPositiveOfGrade()
            ? this
            : Negative();
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector GradeInvolution(IndexSet gradeSet)
    {
        return gradeSet.SetContains(Grade) ? Negative() : this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector CliffordConjugate()
    {
        return IsZero || Grade.CliffordConjugateIsPositiveOfGrade()
            ? this
            : Negative();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector HermitianConjugate()
    {
        return IsZero
            ? this
            : MapScalars((basisKVector, scalar) =>
                Metric.HermitianConjugateSign(basisKVector) * scalar
            );
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector EVersorInverse()
    {
        return Divide(
            ESpSquared()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector VersorInverse()
    {
        return Divide(
            SpSquared()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64HigherKVector VersorHermitianInverse()
    {
        var kVectorConjugate = HermitianConjugate();

        return kVectorConjugate.Divide(
            kVectorConjugate.Sp(this)
        );
    }
}
using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Multivectors;

public sealed partial class XGaFloat64UniformMultivector
{
    /// <summary>
    /// Returns the operand unchanged.
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64UniformMultivector operator +(XGaFloat64UniformMultivector v1)
    {
        return v1;
    }

    /// <summary>
    /// Negates the operand.
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64UniformMultivector operator -(XGaFloat64UniformMultivector v1)
    {
        return v1.Negative();
    }


    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64UniformMultivector operator +(XGaFloat64UniformMultivector v1, XGaFloat64Multivector v2)
    {
        return (XGaFloat64UniformMultivector)v1.Add(v2);
    }

    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64UniformMultivector operator -(XGaFloat64UniformMultivector v1, XGaFloat64Multivector v2)
    {
        return (XGaFloat64UniformMultivector)v1.Subtract(v2);
    }


    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64UniformMultivector operator *(XGaFloat64UniformMultivector v1, double v2)
    {
        return v1.Times(v2);
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64UniformMultivector operator *(double v1, XGaFloat64UniformMultivector v2)
    {
        return v2.Times(v1);
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64UniformMultivector operator *(XGaFloat64UniformMultivector v1, XGaFloat64Scalar v2)
    {
        return v1.Times(v2.ScalarValue);
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64UniformMultivector operator *(XGaFloat64Scalar v1, XGaFloat64UniformMultivector v2)
    {
        return v2.Times(v1.ScalarValue);
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="v1">The first (left) operand.</param>
    /// <param name="v2">The second (right) operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64UniformMultivector operator /(XGaFloat64UniformMultivector v1, double v2)
    {
        return v1.Times(1d / v2);
    }



    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector Add(XGaFloat64Multivector mv2)
    {
        return Processor
            .CreateUniformComposer()
            .SetMultivector(this)
            .AddMultivector(mv2)
            .GetUniformMultivector();
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector Subtract(XGaFloat64Multivector mv2)
    {
        return Processor
            .CreateUniformComposer()
            .SetMultivector(this)
            .SubtractMultivector(mv2)
            .GetUniformMultivector();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector Times(double scalar)
    {
        return MapScalars(s => s * scalar);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector Divide(double scalar)
    {
        return MapScalars(s => s / scalar);
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector DivideByEMagnitude()
    {
        return Divide(EMagnitude());
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector DivideByEMagnitudeSquared()
    {
        return Divide(EMagnitudeSquared());
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector DivideByMagnitude()
    {
        return Divide(Magnitude());
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector DivideByMagnitudeSquared()
    {
        return Divide(MagnitudeSquared());
    }

    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector Negative()
    {
        return MapScalars(s => -s);
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector Reverse()
    {
        return MapScalars((basis, scalar) =>
            basis.Count.ReverseIsNegativeOfGrade()
                ? -scalar
                : scalar
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector GradeInvolution()
    {
        return MapScalars((basis, scalar) =>
            basis.Count.GradeInvolutionIsNegativeOfGrade()
                ? -scalar
                : scalar
        );
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector GradeInvolution(IndexSet gradeSet)
    {
        return MapScalars((basis, scalar) =>
            gradeSet.SetContains(basis.Count)
                ? -scalar
                : scalar
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector CliffordConjugate()
    {
        return MapScalars((basis, scalar) =>
            basis.CliffordConjugateSignOfBasisBladeId().IsNegative
                ? -scalar
                : scalar
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector HermitianConjugate()
    {
        return MapScalars((basis, scalar) =>
            Metric.HermitianConjugateSign(basis) * scalar
        );
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector EVersorInverse()
    {
        return Reverse().Divide(
            EMagnitudeSquared()
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector VersorInverse()
    {
        return Reverse().Divide(
            MagnitudeSquared()
        );
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64UniformMultivector VersorHermitianInverse()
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
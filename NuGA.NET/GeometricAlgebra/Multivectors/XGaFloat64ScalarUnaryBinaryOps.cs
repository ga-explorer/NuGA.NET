using System.Runtime.CompilerServices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;

// ReSharper disable CompareOfFloatsByEqualityOperator

namespace NuGA.NET.GeometricAlgebra.Multivectors;

public sealed partial class XGaFloat64Scalar
{
    /// <summary>
    /// Converts the operand to <c>double</c> (implicit conversion).
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static implicit operator double(XGaFloat64Scalar mv)
    {
        return mv.ScalarValue;
    }

    /// <summary>
    /// Returns the operand unchanged.
    /// </summary>
    /// <param name="mv">The multivector operand.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator +(XGaFloat64Scalar mv)
    {
        return mv;
    }

    /// <summary>
    /// Negates the operand.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator -(XGaFloat64Scalar s1)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            -s1.ScalarValue
        );
    }


    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator +(XGaFloat64Scalar s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue + s2.ScalarValue
        );
    }
        
    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator +(XGaFloat64Scalar s1, int s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue + s2
        );
    }

    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator +(int s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 + s2.ScalarValue
        );
    }

    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator +(XGaFloat64Scalar s1, uint s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue + s2
        );
    }

    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator +(uint s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 + s2.ScalarValue
        );
    }

    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator +(XGaFloat64Scalar s1, long s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue + s2
        );
    }

    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator +(long s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 + s2.ScalarValue
        );
    }

    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator +(XGaFloat64Scalar s1, ulong s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue + s2
        );
    }

    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator +(ulong s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 + s2.ScalarValue
        );
    }

    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator +(XGaFloat64Scalar s1, float s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue + s2
        );
    }

    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator +(float s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 + s2.ScalarValue
        );
    }

    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator +(XGaFloat64Scalar s1, double s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue + s2
        );
    }
        
    /// <summary>
    /// Adds the two operands.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator +(double s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 + s2.ScalarValue
        );
    }


    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator -(XGaFloat64Scalar s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue - s2.ScalarValue
        );
    }
        
    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator -(XGaFloat64Scalar s1, int s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue - s2
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator -(int s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 - s2.ScalarValue
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator -(XGaFloat64Scalar s1, uint s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue - s2
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator -(uint s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 - s2.ScalarValue
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator -(XGaFloat64Scalar s1, long s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue - s2
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator -(long s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 - s2.ScalarValue
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator -(XGaFloat64Scalar s1, ulong s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue - s2
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator -(ulong s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 - s2.ScalarValue
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator -(XGaFloat64Scalar s1, float s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue - s2
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator -(float s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 - s2.ScalarValue
        );
    }
        
    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator -(XGaFloat64Scalar s1, double s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue - s2
        );
    }

    /// <summary>
    /// Subtracts the second operand from the first.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator -(double s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 - s2.ScalarValue
        );
    }


    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator *(XGaFloat64Scalar s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue * s2.ScalarValue
        );
    }
        
    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator *(XGaFloat64Scalar s1, int s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue * s2
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator *(int s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 * s2.ScalarValue
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator *(XGaFloat64Scalar s1, uint s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue * s2
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator *(uint s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 * s2.ScalarValue
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator *(XGaFloat64Scalar s1, long s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue * s2
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator *(long s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 * s2.ScalarValue
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator *(XGaFloat64Scalar s1, ulong s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue * s2
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator *(ulong s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 * s2.ScalarValue
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator *(XGaFloat64Scalar s1, float s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue * s2
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator *(float s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 * s2.ScalarValue
        );
    }
        
    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator *(XGaFloat64Scalar s1, double s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue * s2
        );
    }

    /// <summary>
    /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator *(double s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 * s2.ScalarValue
        );
    }


    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(XGaFloat64Scalar s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue / s2.ScalarValue
        );
    }
        
    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(XGaFloat64Scalar s1, int s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue / s2
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(int s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 / s2.ScalarValue
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(XGaFloat64Scalar s1, uint s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue / s2
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(uint s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 / s2.ScalarValue
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(XGaFloat64Scalar s1, long s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue / s2
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(long s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 / s2.ScalarValue
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(XGaFloat64Scalar s1, ulong s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue / s2
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(ulong s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 / s2.ScalarValue
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(XGaFloat64Scalar s1, float s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue / s2
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(float s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 / s2.ScalarValue
        );
    }
              
    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(XGaFloat64Scalar s1, Float64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue / s2.ScalarValue
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(XGaFloat64Scalar s1, IFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue / s2.ScalarValue
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(XGaFloat64Scalar s1, double s2)
    {
        return new XGaFloat64Scalar(
            s1.Processor,
            s1.ScalarValue / s2
        );
    }

    /// <summary>
    /// Divides the first operand by the second (scalar division or multiplication by the inverse).
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns>The result of the operation.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static XGaFloat64Scalar operator /(double s1, XGaFloat64Scalar s2)
    {
        return new XGaFloat64Scalar(
            s2.Processor,
            s1 / s2.ScalarValue
        );
    }


    /// <summary>
    /// Determines whether the two operands are equal.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator ==(XGaFloat64Scalar s1, int s2)
    {
        return s1.ScalarValue == s2;
    }

    /// <summary>
    /// Determines whether the two operands are not equal.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator !=(XGaFloat64Scalar s1, int s2)
    {
        return s1.ScalarValue != s2;
    }

    /// <summary>
    /// Determines whether the two operands are equal.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator ==(int s1, XGaFloat64Scalar s2)
    {
        return s1 == s2.ScalarValue;
    }

    /// <summary>
    /// Determines whether the two operands are not equal.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator !=(int s1, XGaFloat64Scalar s2)
    {
        return s1 != s2.ScalarValue;
    }

    /// <summary>
    /// Determines whether the two operands are equal.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator ==(XGaFloat64Scalar s1, double s2)
    {
        return s1.ScalarValue == s2;
    }

    /// <summary>
    /// Determines whether the two operands are not equal.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator !=(XGaFloat64Scalar s1, double s2)
    {
        return s1.ScalarValue != s2;
    }

    /// <summary>
    /// Determines whether the two operands are equal.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator ==(double s1, XGaFloat64Scalar s2)
    {
        return s1 == s2.ScalarValue;
    }

    /// <summary>
    /// Determines whether the two operands are not equal.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator !=(double s1, XGaFloat64Scalar s2)
    {
        return s1 != s2.ScalarValue;
    }
        
    /// <summary>
    /// Determines whether the first operand is less than the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator <(XGaFloat64Scalar s1, XGaFloat64Scalar s2)
    {
        return s1.ScalarValue < s2.ScalarValue;
    }

    /// <summary>
    /// Determines whether the first operand is greater than the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator >(XGaFloat64Scalar s1, XGaFloat64Scalar s2)
    {
        return s1.ScalarValue > s2.ScalarValue;
    }

    /// <summary>
    /// Determines whether the first operand is less than the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator <(XGaFloat64Scalar s1, int s2)
    {
        return s1.ScalarValue < s2;
    }

    /// <summary>
    /// Determines whether the first operand is greater than the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator >(XGaFloat64Scalar s1, int s2)
    {
        return s1.ScalarValue > s2;
    }

    /// <summary>
    /// Determines whether the first operand is less than the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator <(int s1, XGaFloat64Scalar s2)
    {
        return s1 < s2.ScalarValue;
    }

    /// <summary>
    /// Determines whether the first operand is greater than the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator >(int s1, XGaFloat64Scalar s2)
    {
        return s1 > s2.ScalarValue;
    }

    /// <summary>
    /// Determines whether the first operand is less than the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator <(XGaFloat64Scalar s1, double s2)
    {
        return s1.ScalarValue < s2;
    }

    /// <summary>
    /// Determines whether the first operand is greater than the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator >(XGaFloat64Scalar s1, double s2)
    {
        return s1.ScalarValue > s2;
    }

    /// <summary>
    /// Determines whether the first operand is less than the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator <(double s1, XGaFloat64Scalar s2)
    {
        return s1 < s2.ScalarValue;
    }

    /// <summary>
    /// Determines whether the first operand is greater than the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator >(double s1, XGaFloat64Scalar s2)
    {
        return s1 > s2.ScalarValue;
    }

    /// <summary>
    /// Determines whether the first operand is less than or equal to the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator <=(XGaFloat64Scalar s1, XGaFloat64Scalar s2)
    {
        return s1.ScalarValue <= s2.ScalarValue;
    }

    /// <summary>
    /// Determines whether the first operand is greater than or equal to the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator >=(XGaFloat64Scalar s1, XGaFloat64Scalar s2)
    {
        return s1.ScalarValue >= s2.ScalarValue;
    }

    /// <summary>
    /// Determines whether the first operand is less than or equal to the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator <=(XGaFloat64Scalar s1, int s2)
    {
        return s1.ScalarValue <= s2;
    }

    /// <summary>
    /// Determines whether the first operand is greater than or equal to the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator >=(XGaFloat64Scalar s1, int s2)
    {
        return s1.ScalarValue >= s2;
    }

    /// <summary>
    /// Determines whether the first operand is less than or equal to the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator <=(int s1, XGaFloat64Scalar s2)
    {
        return s1 <= s2.ScalarValue;
    }

    /// <summary>
    /// Determines whether the first operand is greater than or equal to the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator >=(int s1, XGaFloat64Scalar s2)
    {
        return s1 >= s2.ScalarValue;
    }

    /// <summary>
    /// Determines whether the first operand is less than or equal to the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator <=(XGaFloat64Scalar s1, double s2)
    {
        return s1.ScalarValue <= s2;
    }

    /// <summary>
    /// Determines whether the first operand is greater than or equal to the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator >=(XGaFloat64Scalar s1, double s2)
    {
        return s1.ScalarValue >= s2;
    }

    /// <summary>
    /// Determines whether the first operand is less than or equal to the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator <=(double s1, XGaFloat64Scalar s2)
    {
        return s1 <= s2.ScalarValue;
    }

    /// <summary>
    /// Determines whether the first operand is greater than or equal to the second.
    /// </summary>
    /// <param name="s1">The first value.</param>
    /// <param name="s2">The second value.</param>
    /// <returns><c>true</c> if the condition holds; otherwise, <c>false</c>.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool operator >=(double s1, XGaFloat64Scalar s2)
    {
        return s1 >= s2.ScalarValue;
    }

   
    
    /// <summary>
    /// Adds the given operand to this element.
    /// </summary>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The resulting scalar.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Scalar Add(XGaFloat64Scalar mv2)
    {
        if (IsZero)
            return mv2;

        if (mv2.IsZero)
            return this;

        return new XGaFloat64Scalar(
            Processor,
            ScalarValue + mv2.ScalarValue
        );
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector Add(XGaFloat64Multivector mv2)
    {
        if (mv2 is XGaFloat64Scalar mv)
            return Add(mv);

        if (IsZero)
            return mv2;

        if (mv2.IsZero)
            return this;

        return Processor
            .CreateMultivectorComposer()
            .SetScalarTerm(ScalarValue)
            .AddMultivector(mv2)
            .GetMultivector();
    }

        
    /// <summary>
    /// Subtracts the given operand from this element.
    /// </summary>
    /// <param name="mv2">The second (right) operand.</param>
    /// <returns>The resulting scalar.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public XGaFloat64Scalar Subtract(XGaFloat64Scalar mv2)
    {
        if (IsZero)
            return mv2.Negative();

        if (mv2.IsZero)
            return this;

        return new XGaFloat64Scalar(
            Processor,
            ScalarValue - mv2.ScalarValue
        );
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Multivector Subtract(XGaFloat64Multivector mv2)
    {
        if (mv2 is XGaFloat64Scalar mv)
            return Subtract(mv);

        if (IsZero)
            return mv2.Negative();

        if (mv2.IsZero)
            return this;

        return Processor
            .CreateMultivectorComposer()
            .SetScalarTerm(ScalarValue)
            .SubtractMultivector(mv2)
            .GetMultivector();
    }


    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar Times(double scalarValue)
    {
        if (IsZero || scalarValue.IsOne()) return this;
        
        if (scalarValue.IsZero())
            return Processor.ScalarZero;

        return new XGaFloat64Scalar(
            Processor,
            ScalarValue * scalarValue
        );
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar Divide(double scalarValue)
    {
        if (IsZero || scalarValue.IsOne()) return this;

        if (scalarValue.IsZero())
            throw new DivideByZeroException();

        return new XGaFloat64Scalar(
            Processor,
            ScalarValue / scalarValue
        );
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar DivideByEMagnitude()
    {
        return Divide(EMagnitude());
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar DivideByEMagnitudeSquared()
    {
        return Divide(EMagnitudeSquared());
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar DivideByMagnitude()
    {
        return Divide(Magnitude());
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar DivideByMagnitudeSquared()
    {
        return Divide(MagnitudeSquared());
    }

    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar Negative()
    {
        return IsZero
            ? this
            : new XGaFloat64Scalar(
                Processor,
                -ScalarValue
            );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar Reverse()
    {
        return this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar GradeInvolution()
    {
        return this;
    }
    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar GradeInvolution(IndexSet gradeSet)
    {
        return gradeSet.SetContains(0) ? Negative() : this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar CliffordConjugate()
    {
        return this;
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar HermitianConjugate()
    {
        return this;
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar EVersorInverse()
    {
        return new XGaFloat64Scalar(
            Processor,
            1d / ScalarValue
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar VersorInverse()
    {
        return new XGaFloat64Scalar(
            Processor,
            1d / ScalarValue
        );
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override XGaFloat64Scalar VersorHermitianInverse()
    {
        return new XGaFloat64Scalar(
            Processor,
            1d / ScalarValue
        );
    }

    
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double EMagnitudeSquared()
    {
        return IsZero
            ? Float64Scalar.Zero
            : ScalarValue.Square();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double MagnitudeSquared()
    {
        return IsZero
            ? Float64Scalar.Zero
            : ScalarValue.Square();
    }
        
    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double EMagnitude()
    {
        return IsZero
            ? Float64Scalar.Zero
            : ScalarValue.Abs();
    }

    /// <inheritdoc />
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public override double Magnitude()
    {
        return IsZero
            ? Float64Scalar.Zero
            : ScalarValue.Abs();
    }

    
}
using System.Runtime.CompilerServices;
using MathNet.Numerics.Optimization;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;
using NuGA.NET.Structures.Tuples;

namespace NuGA.NET.GeometricAlgebra.Multivectors
{
    public abstract partial class XGaFloat64Multivector
    {
        /// <summary>
        /// Negates the operand.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator -(XGaFloat64Multivector mv1)
        {
            return mv1.Negative();
        }


        /// <summary>
        /// Adds the two operands.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator +(XGaFloat64Multivector mv1, int mv2)
        {
            return mv1.Add(
                mv1.Processor.Scalar(mv2)
            );
        }

        /// <summary>
        /// Adds the two operands.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator +(int mv1, XGaFloat64Multivector mv2)
        {
            return mv2.Add(
                mv2.Processor.Scalar(mv1)
            );
        }

        /// <summary>
        /// Adds the two operands.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator +(XGaFloat64Multivector mv1, uint mv2)
        {
            return mv1.Add(
                mv1.Processor.Scalar(mv2)
            );
        }

        /// <summary>
        /// Adds the two operands.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator +(uint mv1, XGaFloat64Multivector mv2)
        {
            return mv2.Add(
                mv2.Processor.Scalar(mv1)
            );
        }

        /// <summary>
        /// Adds the two operands.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator +(XGaFloat64Multivector mv1, long mv2)
        {
            return mv1.Add(
                mv1.Processor.Scalar(mv2)
            );
        }

        /// <summary>
        /// Adds the two operands.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator +(long mv1, XGaFloat64Multivector mv2)
        {
            return mv2.Add(
                mv2.Processor.Scalar(mv1)
            );
        }

        /// <summary>
        /// Adds the two operands.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator +(XGaFloat64Multivector mv1, ulong mv2)
        {
            return mv1.Add(
                mv1.Processor.Scalar(mv2)
            );
        }

        /// <summary>
        /// Adds the two operands.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator +(ulong mv1, XGaFloat64Multivector mv2)
        {
            return mv2.Add(
                mv2.Processor.Scalar(mv1)
            );
        }

        /// <summary>
        /// Adds the two operands.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator +(XGaFloat64Multivector mv1, float mv2)
        {
            return mv1.Add(
                mv1.Processor.Scalar(mv2)
            );
        }

        /// <summary>
        /// Adds the two operands.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator +(float mv1, XGaFloat64Multivector mv2)
        {
            return mv2.Add(
                mv2.Processor.Scalar(mv1)
            );
        }

        /// <summary>
        /// Adds the two operands.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator +(XGaFloat64Multivector mv1, double mv2)
        {
            return mv1.Add(
                mv1.Processor.Scalar(mv2)
            );
        }

        /// <summary>
        /// Adds the two operands.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator +(double mv1, XGaFloat64Multivector mv2)
        {
            return mv2.Add(
                mv2.Processor.Scalar(mv1)
            );
        }

        /// <summary>
        /// Adds the two operands.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator +(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2)
        {
            return mv1.Add(mv2);
        }


        /// <summary>
        /// Subtracts the second operand from the first.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator -(XGaFloat64Multivector mv1, int mv2)
        {
            return mv1.Subtract(
                mv1.Processor.Scalar(mv2)
            );
        }

        /// <summary>
        /// Subtracts the second operand from the first.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator -(int mv1, XGaFloat64Multivector mv2)
        {
            return mv2.Processor.Scalar(mv1).Subtract(mv2);
        }

        /// <summary>
        /// Subtracts the second operand from the first.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator -(XGaFloat64Multivector mv1, uint mv2)
        {
            return mv1.Subtract(
                mv1.Processor.Scalar(mv2)
            );
        }

        /// <summary>
        /// Subtracts the second operand from the first.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator -(uint mv1, XGaFloat64Multivector mv2)
        {
            return mv2.Processor.Scalar(mv1).Subtract(mv2);
        }

        /// <summary>
        /// Subtracts the second operand from the first.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator -(XGaFloat64Multivector mv1, long mv2)
        {
            return mv1.Subtract(
                mv1.Processor.Scalar(mv2)
            );
        }

        /// <summary>
        /// Subtracts the second operand from the first.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator -(long mv1, XGaFloat64Multivector mv2)
        {
            return mv2.Processor.Scalar(mv1).Subtract(mv2);
        }

        /// <summary>
        /// Subtracts the second operand from the first.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator -(XGaFloat64Multivector mv1, ulong mv2)
        {
            return mv1.Subtract(
                mv1.Processor.Scalar(mv2)
            );
        }

        /// <summary>
        /// Subtracts the second operand from the first.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator -(ulong mv1, XGaFloat64Multivector mv2)
        {
            return mv2.Processor.Scalar(mv1).Subtract(mv2);
        }

        /// <summary>
        /// Subtracts the second operand from the first.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator -(XGaFloat64Multivector mv1, float mv2)
        {
            return mv1.Subtract(
                mv1.Processor.Scalar(mv2)
            );
        }

        /// <summary>
        /// Subtracts the second operand from the first.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator -(float mv1, XGaFloat64Multivector mv2)
        {
            return mv2.Processor.Scalar(mv1).Subtract(mv2);
        }

        /// <summary>
        /// Subtracts the second operand from the first.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator -(XGaFloat64Multivector mv1, double mv2)
        {
            return mv1.Subtract(
                mv1.Processor.Scalar(mv2)
            );
        }

        /// <summary>
        /// Subtracts the second operand from the first.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator -(double mv1, XGaFloat64Multivector mv2)
        {
            return mv2.Processor.Scalar(mv1).Subtract(mv2);
        }

        /// <summary>
        /// Subtracts the second operand from the first.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator -(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2)
        {
            return mv1.Subtract(mv2);
        }


        /// <summary>
        /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator *(XGaFloat64Multivector mv1, IntegerSign mv2)
        {
            if (mv2.IsZero)
                return mv1.Processor.ScalarZero;

            return mv2.IsPositive ? mv1 : mv1.Negative();
        }

        /// <summary>
        /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator *(IntegerSign mv1, XGaFloat64Multivector mv2)
        {
            if (mv1.IsZero)
                return mv2.Processor.ScalarZero;

            return mv1.IsPositive ? mv2 : mv2.Negative();
        }

        /// <summary>
        /// Multiplies the two operands (scalar scaling or the geometric product, depending on the operand types).
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The result of the operation.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static XGaFloat64Multivector operator *(XGaFloat64Multivector mv1, int mv2)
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
        public static XGaFloat64Multivector operator *(int mv1, XGaFloat64Multivector mv2)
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
        public static XGaFloat64Multivector operator *(XGaFloat64Multivector mv1, uint mv2)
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
        public static XGaFloat64Multivector operator *(uint mv1, XGaFloat64Multivector mv2)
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
        public static XGaFloat64Multivector operator *(XGaFloat64Multivector mv1, long mv2)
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
        public static XGaFloat64Multivector operator *(long mv1, XGaFloat64Multivector mv2)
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
        public static XGaFloat64Multivector operator *(XGaFloat64Multivector mv1, ulong mv2)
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
        public static XGaFloat64Multivector operator *(ulong mv1, XGaFloat64Multivector mv2)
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
        public static XGaFloat64Multivector operator *(XGaFloat64Multivector mv1, float mv2)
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
        public static XGaFloat64Multivector operator *(float mv1, XGaFloat64Multivector mv2)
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
        public static XGaFloat64Multivector operator *(XGaFloat64Multivector mv1, double mv2)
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
        public static XGaFloat64Multivector operator *(double mv1, XGaFloat64Multivector mv2)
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
        public static XGaFloat64Multivector operator *(XGaFloat64Multivector mv1, XGaFloat64Scalar mv2)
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
        public static XGaFloat64Multivector operator *(XGaFloat64Scalar mv1, XGaFloat64Multivector mv2)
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
        public static XGaFloat64Multivector operator /(XGaFloat64Multivector mv1, IntegerSign mv2)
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
        public static XGaFloat64Multivector operator /(XGaFloat64Multivector mv1, int mv2)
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
        public static XGaFloat64Multivector operator /(XGaFloat64Multivector mv1, uint mv2)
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
        public static XGaFloat64Multivector operator /(XGaFloat64Multivector mv1, long mv2)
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
        public static XGaFloat64Multivector operator /(XGaFloat64Multivector mv1, ulong mv2)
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
        public static XGaFloat64Multivector operator /(XGaFloat64Multivector mv1, float mv2)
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
        public static XGaFloat64Multivector operator /(XGaFloat64Multivector mv1, double mv2)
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
        public static XGaFloat64Multivector operator /(XGaFloat64Multivector mv1, XGaFloat64Scalar mv2)
        {
            return mv1.Divide(mv2.ScalarValue);
        }


        /// <summary>
        /// Adds the given operand to this element.
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The resulting multivector.</returns>
        public abstract XGaFloat64Multivector Add(XGaFloat64Multivector mv2);

        /// <summary>
        /// Subtracts the given operand from this element.
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The resulting multivector.</returns>
        public abstract XGaFloat64Multivector Subtract(XGaFloat64Multivector mv2);


        /// <summary>
        /// Multiplies this element by a scalar.
        /// </summary>
        /// <param name="scalarValue">The scalar value.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector Times(double scalarValue);

        /// <summary>
        /// Divides this element by a scalar.
        /// </summary>
        /// <param name="scalarValue">The scalar value.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector Divide(double scalarValue);
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.Divide(scalarValue),
        //        XGaFloat64Vector mv1 => mv1.Divide(scalarValue),
        //        XGaFloat64Bivector mv1 => mv1.Divide(scalarValue),
        //        XGaFloat64HigherKVector mv1 => mv1.Divide(scalarValue),
        //        XGaFloat64GradedMultivector mv1 => mv1.Divide(scalarValue),
        //        XGaFloat64UniformMultivector mv1 => mv1.Divide(scalarValue),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Computes the negative of this element.
        /// </summary>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector Negative();
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.Negative(),
        //        XGaFloat64Vector mv1 => mv1.Negative(),
        //        XGaFloat64Bivector mv1 => mv1.Negative(),
        //        XGaFloat64HigherKVector mv1 => mv1.Negative(),
        //        XGaFloat64GradedMultivector mv1 => mv1.Negative(),
        //        XGaFloat64UniformMultivector mv1 => mv1.Negative(),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Computes the reverse of this element (the order of the basis vectors in every basis blade is reversed: grade k is multiplied by (-1)^(k(k-1)/2)).
        /// </summary>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector Reverse();
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar => this,
        //        XGaFloat64Vector => this,
        //        XGaFloat64Bivector mv1 => mv1.Negative(),
        //        XGaFloat64HigherKVector mv1 => mv1.Grade.ReverseIsNegativeOfGrade() ? mv1.Negative() : mv1,
        //        XGaFloat64GradedMultivector mv1 => mv1.Reverse(),
        //        XGaFloat64UniformMultivector mv1 => mv1.Reverse(),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Computes the grade involution of this element (grade k is multiplied by (-1)^k).
        /// </summary>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector GradeInvolution();
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar => this,
        //        XGaFloat64Vector mv1 => mv1.Negative(),
        //        XGaFloat64Bivector mv1 => mv1,
        //        XGaFloat64HigherKVector mv1 => mv1.Grade.GradeInvolutionIsNegativeOfGrade() ? mv1.Negative() : mv1,
        //        XGaFloat64GradedMultivector mv1 => mv1.GradeInvolution(),
        //        XGaFloat64UniformMultivector mv1 => mv1.GradeInvolution(),
        //        _ => throw new InvalidOperationException()
        //    };
        //}
        
        /// <summary>
        /// The Hitzer–Sangwine grade involution only negates the selected grades of the multivector
        /// See: Multivector and multivector matrix inverses in real Clifford algebras
        /// </summary>
        /// <param name="gradeSet">The set of grades.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector GradeInvolution(IndexSet gradeSet);

        /// <summary>
        /// Computes the Clifford conjugate of this element, the composition of the reverse and the grade involution.
        /// </summary>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector CliffordConjugate();
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar => this,
        //        XGaFloat64Vector mv1 => mv1.Negative(),
        //        XGaFloat64Bivector mv1 => mv1.Negative(),
        //        XGaFloat64HigherKVector mv1 => mv1.Grade.CliffordConjugateIsNegativeOfGrade() ? mv1.Negative() : mv1,
        //        XGaFloat64GradedMultivector mv1 => mv1.CliffordConjugate(),
        //        XGaFloat64UniformMultivector mv1 => mv1.CliffordConjugate(),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Computes the hermitian conjugate.
        /// </summary>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector HermitianConjugate();
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar => this,
        //        XGaFloat64Vector mv1 => mv1.Conjugate(),
        //        XGaFloat64Bivector mv1 => mv1.Conjugate(),
        //        XGaFloat64HigherKVector mv1 => mv1.Conjugate(),
        //        XGaFloat64GradedMultivector mv1 => mv1.Conjugate(),
        //        XGaFloat64UniformMultivector mv1 => mv1.Conjugate(),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Divides this element by its Euclidean magnitude.
        /// </summary>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector DivideByEMagnitude();
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.DivideByENorm(),
        //        XGaFloat64Vector mv1 => mv1.DivideByENorm(),
        //        XGaFloat64Bivector mv1 => mv1.DivideByENorm(),
        //        XGaFloat64HigherKVector mv1 => mv1.DivideByENorm(),
        //        XGaFloat64GradedMultivector mv1 => mv1.DivideByENorm(),
        //        XGaFloat64UniformMultivector mv1 => mv1.DivideByENorm(),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Divides by e magnitude squared.
        /// </summary>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector DivideByEMagnitudeSquared();
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.DivideByENormSquared(),
        //        XGaFloat64Vector mv1 => mv1.DivideByENormSquared(),
        //        XGaFloat64Bivector mv1 => mv1.DivideByENormSquared(),
        //        XGaFloat64HigherKVector mv1 => mv1.DivideByENormSquared(),
        //        XGaFloat64GradedMultivector mv1 => mv1.DivideByENormSquared(),
        //        XGaFloat64UniformMultivector mv1 => mv1.DivideByENormSquared(),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Divides this element by its metric magnitude.
        /// </summary>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector DivideByMagnitude();
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.DivideByNorm(),
        //        XGaFloat64Vector mv1 => mv1.DivideByNorm(),
        //        XGaFloat64Bivector mv1 => mv1.DivideByNorm(),
        //        XGaFloat64HigherKVector mv1 => mv1.DivideByNorm(),
        //        XGaFloat64GradedMultivector mv1 => mv1.DivideByNorm(),
        //        XGaFloat64UniformMultivector mv1 => mv1.DivideByNorm(),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Divides by magnitude squared.
        /// </summary>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector DivideByMagnitudeSquared();
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.DivideByNormSquared(),
        //        XGaFloat64Vector mv1 => mv1.DivideByNormSquared(),
        //        XGaFloat64Bivector mv1 => mv1.DivideByNormSquared(),
        //        XGaFloat64HigherKVector mv1 => mv1.DivideByNormSquared(),
        //        XGaFloat64GradedMultivector mv1 => mv1.DivideByNormSquared(),
        //        XGaFloat64UniformMultivector mv1 => mv1.DivideByNormSquared(),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Inverse of this multivector assuming it's a Euclidean versor
        /// </summary>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector EVersorInverse();
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.EInverse(),
        //        XGaFloat64Vector mv1 => mv1.EInverse(),
        //        XGaFloat64Bivector mv1 => mv1.EInverse(),
        //        XGaFloat64HigherKVector mv1 => mv1.EInverse(),
        //        XGaFloat64GradedMultivector mv1 => mv1.EInverse(),
        //        XGaFloat64UniformMultivector mv1 => mv1.EInverse(),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Inverse of this multivector assuming it's a versor
        /// </summary>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector VersorInverse();
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.Inverse(),
        //        XGaFloat64Vector mv1 => mv1.Inverse(),
        //        XGaFloat64Bivector mv1 => mv1.Inverse(),
        //        XGaFloat64HigherKVector mv1 => mv1.Inverse(),
        //        XGaFloat64GradedMultivector mv1 => mv1.Inverse(),
        //        XGaFloat64UniformMultivector mv1 => mv1.Inverse(),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Pseudo-inverse of this multivector assuming it's a versor
        /// </summary>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector VersorHermitianInverse();
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.PseudoInverse(),
        //        XGaFloat64Vector mv1 => mv1.PseudoInverse(),
        //        XGaFloat64Bivector mv1 => mv1.PseudoInverse(),
        //        XGaFloat64HigherKVector mv1 => mv1.PseudoInverse(),
        //        XGaFloat64GradedMultivector mv1 => mv1.PseudoInverse(),
        //        XGaFloat64UniformMultivector mv1 => mv1.PseudoInverse(),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Computes the Euclidean dual A ⌋ I⁻¹ of this element, ignoring the metric (all basis vectors square to +1).
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector EDual(int vSpaceDimensions);
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.EDual(vSpaceDimensions),
        //        XGaFloat64Vector mv1 => mv1.EDual(vSpaceDimensions),
        //        XGaFloat64Bivector mv1 => mv1.EDual(vSpaceDimensions),
        //        XGaFloat64HigherKVector mv1 => mv1.EDual(vSpaceDimensions),
        //        XGaFloat64GradedMultivector mv1 => mv1.EDual(vSpaceDimensions),
        //        XGaFloat64UniformMultivector mv1 => mv1.EDual(vSpaceDimensions),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Computes the Euclidean dual A ⌋ I⁻¹ of this element, ignoring the metric (all basis vectors square to +1).
        /// </summary>
        /// <param name="blade">The blade.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector EDual(XGaFloat64KVector blade);
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.EDual(blade),
        //        XGaFloat64Vector mv1 => mv1.EDual(blade),
        //        XGaFloat64Bivector mv1 => mv1.EDual(blade),
        //        XGaFloat64HigherKVector mv1 => mv1.EDual(blade),
        //        XGaFloat64GradedMultivector mv1 => mv1.EDual(blade),
        //        XGaFloat64UniformMultivector mv1 => mv1.EDual(blade),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Computes the dual A ⌋ I⁻¹ of this element with respect to the pseudo-scalar I of the given dimension, using the metric of the algebra.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector Dual(int vSpaceDimensions);
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.Dual(vSpaceDimensions),
        //        XGaFloat64Vector mv1 => mv1.Dual(vSpaceDimensions),
        //        XGaFloat64Bivector mv1 => mv1.Dual(vSpaceDimensions),
        //        XGaFloat64HigherKVector mv1 => mv1.Dual(vSpaceDimensions),
        //        XGaFloat64GradedMultivector mv1 => mv1.Dual(vSpaceDimensions),
        //        XGaFloat64UniformMultivector mv1 => mv1.Dual(vSpaceDimensions),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Computes the dual A ⌋ I⁻¹ of this element with respect to the pseudo-scalar I of the given dimension, using the metric of the algebra.
        /// </summary>
        /// <param name="blade">The blade.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector Dual(XGaFloat64KVector blade);
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.Dual(blade),
        //        XGaFloat64Vector mv1 => mv1.Dual(blade),
        //        XGaFloat64Bivector mv1 => mv1.Dual(blade),
        //        XGaFloat64HigherKVector mv1 => mv1.Dual(blade),
        //        XGaFloat64GradedMultivector mv1 => mv1.Dual(blade),
        //        XGaFloat64UniformMultivector mv1 => mv1.Dual(blade),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Computes the Euclidean un-dual A ⌋ I of this element, ignoring the metric.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector EUnDual(int vSpaceDimensions);
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.EUnDual(vSpaceDimensions),
        //        XGaFloat64Vector mv1 => mv1.EUnDual(vSpaceDimensions),
        //        XGaFloat64Bivector mv1 => mv1.EUnDual(vSpaceDimensions),
        //        XGaFloat64HigherKVector mv1 => mv1.EUnDual(vSpaceDimensions),
        //        XGaFloat64GradedMultivector mv1 => mv1.EUnDual(vSpaceDimensions),
        //        XGaFloat64UniformMultivector mv1 => mv1.EUnDual(vSpaceDimensions),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Computes the Euclidean un-dual A ⌋ I of this element, ignoring the metric.
        /// </summary>
        /// <param name="blade">The blade.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector EUnDual(XGaFloat64KVector blade);
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.EUnDual(blade),
        //        XGaFloat64Vector mv1 => mv1.EUnDual(blade),
        //        XGaFloat64Bivector mv1 => mv1.EUnDual(blade),
        //        XGaFloat64HigherKVector mv1 => mv1.EUnDual(blade),
        //        XGaFloat64GradedMultivector mv1 => mv1.EUnDual(blade),
        //        XGaFloat64UniformMultivector mv1 => mv1.EUnDual(blade),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Computes the un-dual A ⌋ I of this element (the inverse of <c>Dual</c>), using the metric of the algebra.
        /// </summary>
        /// <param name="vSpaceDimensions">The dimension of the base vector space.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector UnDual(int vSpaceDimensions);
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.UnDual(vSpaceDimensions),
        //        XGaFloat64Vector mv1 => mv1.UnDual(vSpaceDimensions),
        //        XGaFloat64Bivector mv1 => mv1.UnDual(vSpaceDimensions),
        //        XGaFloat64HigherKVector mv1 => mv1.UnDual(vSpaceDimensions),
        //        XGaFloat64GradedMultivector mv1 => mv1.UnDual(vSpaceDimensions),
        //        XGaFloat64UniformMultivector mv1 => mv1.UnDual(vSpaceDimensions),
        //        _ => throw new InvalidOperationException()
        //    };
        //}

        /// <summary>
        /// Computes the un-dual A ⌋ I of this element (the inverse of <c>Dual</c>), using the metric of the algebra.
        /// </summary>
        /// <param name="blade">The blade.</param>
        /// <returns>The resulting multivector.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public abstract XGaFloat64Multivector UnDual(XGaFloat64KVector blade);
        //{
        //    return this switch
        //    {
        //        XGaFloat64Scalar mv1 => mv1.UnDual(blade),
        //        XGaFloat64Vector mv1 => mv1.UnDual(blade),
        //        XGaFloat64Bivector mv1 => mv1.UnDual(blade),
        //        XGaFloat64HigherKVector mv1 => mv1.UnDual(blade),
        //        XGaFloat64GradedMultivector mv1 => mv1.UnDual(blade),
        //        XGaFloat64UniformMultivector mv1 => mv1.UnDual(blade),
        //        _ => throw new InvalidOperationException()
        //    };
        //}


        /// <summary>
        /// Computes the int power.
        /// </summary>
        /// <param name="n">The n.</param>
        /// <returns>The resulting multivector.</returns>
        public XGaFloat64Multivector IntPower(int n)
        {
            if (n < 0) 
                throw new ArgumentOutOfRangeException(nameof(n));

            if (n == 0) 
                return Processor.ScalarOne;

            // Binary powering: O(log n) geometric products, and less accumulated rounding
            XGaFloat64Multivector result = null;
            var power = this;

            while (true)
            {
                if ((n & 1) != 0)
                    result = result is null ? power : result.Gp(power);

                n >>= 1;

                if (n == 0)
                    return result;

                power = power.Gp(power);
            }
        }

        /// <summary>
        /// Sums a power series c0 + c1 x + c2 x^2 + ... of this multivector x, where
        /// only every <paramref name="powerStep"/>-th power starting at
        /// <paramref name="firstPower"/> appears and <paramref name="nextCoefficient"/>
        /// gives the ratio between consecutive coefficients.
        /// </summary>
        /// <remarks>
        /// The sum stops when a term is negligible relative to the partial sum. This
        /// also handles nilpotent arguments (for example null bivectors in degenerate
        /// metrics), whose powers become exactly zero.
        /// </remarks>
        private XGaFloat64Multivector SumPowerSeries(int firstPower, int powerStep, Func<int, double> nextCoefficient, double tolerance)
        {
            var step = powerStep == 1 ? this : IntPower(powerStep);

            XGaFloat64Multivector termPower = firstPower == 0 ? Processor.ScalarOne : this;
            var termScalar = 1d;
            var termSum = termPower;

            for (var n = 1; n <= 200; n++)
            {
                termScalar *= nextCoefficient(n);
                termPower = step.Gp(termPower);

                var term = termPower.Times(termScalar);
                termSum += term;

                if (term.EMagnitude() <= tolerance * Math.Max(1d, termSum.EMagnitude()))
                    return termSum;
            }

            throw new MaximumIterationsException("Value did not converge");
        }

        /// <summary>
        /// The exponential of this multivector by its Taylor series, using scaling and
        /// squaring: exp(x) = exp(x / 2^s)^(2^s), with s chosen so that the scaled
        /// argument has a Euclidean magnitude of at most 1/2.
        /// </summary>
        /// <param name="tolerance">Relative tolerance for truncating the series.</param>
        public XGaFloat64Multivector ExpByTaylor(double tolerance = Float64Utils.MachineEpsilon)
        {
            if (IsZero)
                return Processor.ScalarOne;

            var magnitude = EMagnitude();
            var squaringCount = magnitude > 0.5
                ? (int)Math.Ceiling(Math.Log2(magnitude / 0.5))
                : 0;

            var scaled = squaringCount == 0
                ? this
                : Times(Math.ScaleB(1d, -squaringCount));

            var result = scaled.SumPowerSeries(0, 1, n => 1d / n, tolerance * 1e-3);

            for (var i = 0; i < squaringCount; i++)
                result = result.Gp(result);

            return result;
        }
        
        /// <summary>
        /// The sine of this multivector by its Taylor series
        /// x - x^3/3! + x^5/5! - ...
        /// </summary>
        /// <param name="tolerance">Relative tolerance for truncating the series.</param>
        public XGaFloat64Multivector SinByTaylor(double tolerance = Float64Utils.MachineEpsilon)
        {
            if (IsNearZero(tolerance))
                return this;

            return SumPowerSeries(1, 2, n => -1d / ((2 * n) * (2 * n + 1)), tolerance);
        }
        
        /// <summary>
        /// The cosine of this multivector by its Taylor series
        /// 1 - x^2/2! + x^4/4! - ...
        /// </summary>
        /// <param name="tolerance">Relative tolerance for truncating the series.</param>
        public XGaFloat64Multivector CosByTaylor(double tolerance = Float64Utils.MachineEpsilon)
        {
            if (IsNearZero(tolerance))
                return Processor.ScalarOne;

            return SumPowerSeries(0, 2, n => -1d / ((2 * n - 1) * (2 * n)), tolerance);
        }
        
        /// <summary>
        /// The hyperbolic sine of this multivector by its Taylor series
        /// x + x^3/3! + x^5/5! + ...
        /// </summary>
        /// <param name="tolerance">Relative tolerance for truncating the series.</param>
        public XGaFloat64Multivector SinhByTaylor(double tolerance = Float64Utils.MachineEpsilon)
        {
            if (IsNearZero(tolerance))
                return this;

            return SumPowerSeries(1, 2, n => 1d / ((2 * n) * (2 * n + 1)), tolerance);
        }

        /// <summary>
        /// The hyperbolic cosine of this multivector by its Taylor series
        /// 1 + x^2/2! + x^4/4! + ...
        /// </summary>
        /// <param name="tolerance">Relative tolerance for truncating the series.</param>
        public XGaFloat64Multivector CoshByTaylor(double tolerance = Float64Utils.MachineEpsilon)
        {
            if (IsNearZero(tolerance))
                return Processor.ScalarOne;

            return SumPowerSeries(0, 2, n => 1d / ((2 * n - 1) * (2 * n)), tolerance);
        }

        /// <summary>
        /// Computes the inverse by matrix.
        /// </summary>
        /// <param name="tolerance">Terms below this fraction of the magnitude of the inverse are removed as rounding noise.</param>
        /// <returns>The resulting multivector.</returns>
        public XGaFloat64Multivector InverseByMatrix(double tolerance = Float64Utils.MachineEpsilon)
        {
            if (IsZero)
                throw new DivideByZeroException("The zero multivector has no inverse");

            if (VSpaceDimensions == 0)
                return Processor.Scalar(1d / Scalar());

            // TODO: For sparse multivectors try to compactify the basis vectors by ignoring the ones not used in this multivector to reduce dimensions of matrix
            var inverse = Processor.Multivector(
                LeftGpMapMatrix(VSpaceDimensions).FirstColumnOfInverse().ToArray()
            );

            return inverse.RemoveSmallTerms(tolerance * inverse.EMagnitude());
        }

        /// <summary>
        /// Computes the inverse by neumann.
        /// </summary>
        /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
        /// <returns>The resulting multivector.</returns>
        public XGaFloat64Multivector InverseByNeumann(double tolerance = Float64Utils.DefaultTolerance)
        {
            var a = Scalar();

            if (a.IsNearZero(tolerance))
                throw new InvalidOperationException();

            var mvB = 1 - Divide(a);

            // The Euclidean magnitude is used because the magnitude under an indefinite
            // or degenerate metric can be small, or zero, for large multivectors
            if (mvB.EMagnitude() >= 1)
                throw new InvalidOperationException();

            XGaFloat64Multivector termPower = Processor.ScalarOne;
            XGaFloat64Multivector termSum = Processor.ScalarOne;

            var n = 1;
            while (n <= 100)
            {
                termPower = mvB.Gp(termPower);

                termSum += termPower;

                if (termPower.EMagnitude() < tolerance)
                    return termSum.Divide(a);

                n++;
            }

            throw new MaximumIterationsException("Value did not converge");
        }


        /// <summary>
        /// Computes the Euclidean squared magnitude of this element.
        /// </summary>
        /// <returns>The resulting double.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual double EMagnitudeSquared()
        {
            if (IsZero)
                return Float64Scalar.Zero;

            var scalarList =
                Scalars.Select(s => s * s);

            return scalarList.Sum();
        }

        /// <summary>
        /// Computes the metric squared magnitude A ∗ Ã of this element.
        /// </summary>
        /// <returns>The resulting double.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual double MagnitudeSquared()
        {
            if (IsZero)
                return Float64Scalar.Zero;

            var scalarList =
                IdScalarPairs.Select(p => 
                    Metric.Signature(p.Key) * p.Value * p.Value
                );

            return scalarList.Sum();
        }
        
        /// <summary>
        /// Computes the square root of the sum of squared scalars without overflow or
        /// underflow of the intermediate squares.
        /// </summary>
        /// <returns>The Euclidean magnitude.</returns>
        private double RobustEMagnitude()
        {
            var sum = 0d;
            var maxScalar = 0d;

            foreach (var scalar in Scalars)
            {
                sum += scalar * scalar;
                maxScalar = Math.Max(maxScalar, Math.Abs(scalar));
            }

            if (sum is > 1e-280 and < 1e300)
                return Math.Sqrt(sum);

            if (maxScalar == 0d || !double.IsFinite(maxScalar))
                return maxScalar;

            sum = 0d;
            foreach (var scalar in Scalars)
            {
                var s = scalar / maxScalar;

                sum += s * s;
            }

            return maxScalar * Math.Sqrt(sum);
        }

        /// <summary>
        /// Computes the Euclidean magnitude of this element (square root of the sum of squared coefficients).
        /// </summary>
        /// <returns>The resulting double.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual double EMagnitude()
        {
            return RobustEMagnitude();
        }

        /// <summary>
        /// Computes the metric magnitude sqrt(|A ∗ Ã|) of this element.
        /// </summary>
        /// <returns>The resulting double.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual double Magnitude()
        {
            if (Metric.IsEuclidean)
                return EMagnitude();

            var magnitudeSquared = MagnitudeSquared();
            var magnitude = Math.Sqrt(Math.Abs(magnitudeSquared));

            if (magnitude is > 1e-140 and < 1e140)
                return magnitude;

            // The squares may have overflowed or underflowed: repeat with scaled scalars
            var maxScalar = Scalars.Aggregate(0d, (m, s) => Math.Max(m, Math.Abs(s)));

            if (maxScalar == 0d || !double.IsFinite(maxScalar))
                return maxScalar;

            var sum = 0d;
            foreach (var (id, scalar) in IdScalarPairs)
            {
                var s = scalar / maxScalar;

                sum += Metric.Signature(id) * s * s;
            }

            return maxScalar * Math.Sqrt(Math.Abs(sum));
        }

    }
}

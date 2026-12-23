using System.Runtime.CompilerServices;
using NuGA.NET.GeometricAlgebra.Basis;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Multivectors
{
    public abstract partial class XGaFloat64Multivector
    {
        /// <summary>
        /// Computes the Euclidean right contraction of this element with <paramref name="kv2"/> (this is the left operand).
        /// </summary>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>The Euclidean right contraction.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector ERcp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }

        /// <summary>
        /// Computes the Euclidean right contraction of this element with <paramref name="kv2"/> (this is the left operand).
        /// </summary>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>The Euclidean right contraction.</returns>
        public abstract XGaFloat64Multivector ERcp(XGaFloat64Vector kv2);

        /// <summary>
        /// Computes the Euclidean right contraction of this element with <paramref name="kv2"/> (this is the left operand).
        /// </summary>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>The Euclidean right contraction.</returns>
        public abstract XGaFloat64Multivector ERcp(XGaFloat64Bivector kv2);

        /// <summary>
        /// Computes the Euclidean right contraction of this element with <paramref name="kv2"/> (this is the left operand).
        /// </summary>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>The Euclidean right contraction.</returns>
        public abstract XGaFloat64Multivector ERcp(XGaFloat64HigherKVector kv2);
        
        /// <summary>
        /// Computes the Euclidean right contraction of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The Euclidean right contraction.</returns>
        public abstract XGaFloat64Multivector ERcp(XGaFloat64GradedMultivector mv2);
        
        /// <summary>
        /// Computes the Euclidean right contraction of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The Euclidean right contraction.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector ERcp(XGaFloat64UniformMultivector mv2)
        {
            if (this is XGaFloat64Scalar s1)
                return mv2.TryGetScalarValue(out var s2)
                    ? Processor.Scalar(s1.ScalarValue * s2)
                    : Processor.ScalarZero;

            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddERcpTerms(this, mv2)
                    .GetMultivector();
        }

        /// <summary>
        /// Computes the Euclidean right contraction of this element with <paramref name="kv2"/> (this is the left operand).
        /// </summary>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>The Euclidean right contraction.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector ERcp(XGaFloat64KVector kv2)
        {
            return kv2 switch
            {
                XGaFloat64Scalar s2 => ERcp(s2),
                XGaFloat64Vector v2 => ERcp(v2),
                XGaFloat64Bivector bv2 => ERcp(bv2),
                XGaFloat64HigherKVector hkv2 => ERcp(hkv2),
                _ => throw new InvalidOperationException()
            };
        }

        /// <summary>
        /// Computes the Euclidean right contraction of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The Euclidean right contraction.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector ERcp(XGaFloat64Multivector mv2)
        {
            return mv2 switch
            {
                XGaFloat64Scalar s2 => ERcp(s2),
                XGaFloat64Vector v2 => ERcp(v2),
                XGaFloat64Bivector bv2 => ERcp(bv2),
                XGaFloat64HigherKVector kv2 => ERcp(kv2),
                XGaFloat64GradedMultivector gmv2 => ERcp(gmv2),
                XGaFloat64UniformMultivector umv2 => ERcp(umv2),
                _ => throw new InvalidOperationException()
            };
        }


        /// <summary>
        /// Computes the right contraction of this element with <paramref name="kv2"/> (this is the left operand).
        /// </summary>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>The right contraction.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector Rcp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }

        /// <summary>
        /// Computes the right contraction of this element with <paramref name="kv2"/> (this is the left operand).
        /// </summary>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>The right contraction.</returns>
        public abstract XGaFloat64Multivector Rcp(XGaFloat64Vector kv2);

        /// <summary>
        /// Computes the right contraction of this element with <paramref name="kv2"/> (this is the left operand).
        /// </summary>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>The right contraction.</returns>
        public abstract XGaFloat64Multivector Rcp(XGaFloat64Bivector kv2);

        /// <summary>
        /// Computes the right contraction of this element with <paramref name="kv2"/> (this is the left operand).
        /// </summary>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>The right contraction.</returns>
        public abstract XGaFloat64Multivector Rcp(XGaFloat64HigherKVector kv2);
        
        /// <summary>
        /// Computes the right contraction of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The right contraction.</returns>
        public abstract XGaFloat64Multivector Rcp(XGaFloat64GradedMultivector mv2);
        
        /// <summary>
        /// Computes the right contraction of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The right contraction.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector Rcp(XGaFloat64UniformMultivector mv2)
        {
            if (this is XGaFloat64Scalar s1)
                return mv2.TryGetScalarValue(out var s2)
                    ? Processor.Scalar(s1.ScalarValue * s2)
                    : Processor.ScalarZero;

            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddRcpTerms(this, mv2)
                    .GetMultivector();
        }

        /// <summary>
        /// Computes the right contraction of this element with <paramref name="kv2"/> (this is the left operand).
        /// </summary>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>The right contraction.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector Rcp(XGaFloat64KVector kv2)
        {
            return kv2 switch
            {
                XGaFloat64Scalar s2 => Rcp(s2),
                XGaFloat64Vector v2 => Rcp(v2),
                XGaFloat64Bivector bv2 => Rcp(bv2),
                XGaFloat64HigherKVector hkv2 => Rcp(hkv2),
                _ => throw new InvalidOperationException()
            };
        }

        /// <summary>
        /// Computes the right contraction of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The right contraction.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector Rcp(XGaFloat64Multivector mv2)
        {
            return mv2 switch
            {
                XGaFloat64Scalar s2 => Rcp(s2),
                XGaFloat64Vector v2 => Rcp(v2),
                XGaFloat64Bivector bv2 => Rcp(bv2),
                XGaFloat64HigherKVector kv2 => Rcp(kv2),
                XGaFloat64GradedMultivector gmv2 => Rcp(gmv2),
                XGaFloat64UniformMultivector umv2 => Rcp(umv2),
                _ => throw new InvalidOperationException()
            };
        }

    }

    public abstract partial class XGaFloat64KVector
    {

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector ERcp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector ERcp(XGaFloat64Vector kv2)
        {
            if (IsZero || kv2.IsZero || Grade < 1)
                return Processor.ScalarZero;

            if (this is XGaFloat64Vector v1)
                return Float64ScalarComposer
                    .Create()
                    .AddESpTerms(v1, kv2)
                    .GetXGaFloat64Scalar(Processor);

            return Processor
                .CreateKVectorComposer(Grade - 1)
                .AddERcpTerms(this, kv2)
                .GetKVector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector ERcp(XGaFloat64Bivector kv2)
        {
            if (IsZero || kv2.IsZero || Grade < 2)
                return Processor.ScalarZero;

            if (this is XGaFloat64Bivector bv1)
                return Float64ScalarComposer
                    .Create()
                    .AddESpTerms(bv1, kv2)
                    .GetXGaFloat64Scalar(Processor);

            return Processor
                .CreateKVectorComposer(Grade - 2)
                .AddERcpTerms(this, kv2)
                .GetKVector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector ERcp(XGaFloat64HigherKVector kv2)
        {
            if (IsZero || kv2.IsZero)
                return Processor.ScalarZero;

            return (Grade - kv2.Grade) switch
            {
                < 0 => Processor.ScalarZero,

                0 => Float64ScalarComposer
                    .Create()
                    .AddESpTerms(this, kv2)
                    .GetXGaFloat64Scalar(Processor),

                _ => Processor
                    .CreateKVectorComposer(Grade - kv2.Grade)
                    .AddERcpTerms(this, kv2)
                    .GetKVector()
            };
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector ERcp(XGaFloat64KVector kv2)
        {
            if (IsZero || kv2.IsZero || Grade < kv2.Grade)
                return Processor.ScalarZero;

            if (this is XGaFloat64Scalar s1)
                return kv2 is XGaFloat64Scalar s2
                    ? Processor.Scalar(s1.ScalarValue * s2.ScalarValue)
                    : Processor.ScalarZero;

            if (kv2 is XGaFloat64Scalar s3)
                return Times(s3.ScalarValue);

            if (Grade == kv2.Grade)
                return Float64ScalarComposer
                    .Create()
                    .AddESpTerms(this, kv2)
                    .GetXGaFloat64Scalar(Processor);

            return Processor
                .CreateKVectorComposer(Grade - kv2.Grade)
                .AddERcpTerms(this, kv2)
                .GetKVector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector ERcp(XGaFloat64GradedMultivector mv2)
        {
            if (IsZero || mv2.IsZero)
                return Processor.ScalarZero;

            if (this is XGaFloat64Scalar s1)
                return Processor.Scalar(s1.ScalarValue * mv2.Scalar());

            return Processor
                .CreateMultivectorComposer()
                .AddERcpTerms(this, mv2)
                .GetMultivector();
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector Rcp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector Rcp(XGaFloat64Vector kv2)
        {
            if (IsZero || kv2.IsZero || Grade < 1)
                return Processor.ScalarZero;

            if (this is XGaFloat64Vector v1)
                return Float64ScalarComposer
                    .Create()
                    .AddSpTerms(v1, kv2)
                    .GetXGaFloat64Scalar(Processor);

            return Processor
                .CreateKVectorComposer(Grade - 1)
                .AddRcpTerms(this, kv2)
                .GetKVector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector Rcp(XGaFloat64Bivector kv2)
        {
            if (IsZero || kv2.IsZero || Grade < 2)
                return Processor.ScalarZero;

            if (this is XGaFloat64Bivector bv1)
                return Float64ScalarComposer
                    .Create()
                    .AddSpTerms(bv1, kv2)
                    .GetXGaFloat64Scalar(Processor);

            return Processor
                .CreateKVectorComposer(Grade - 2)
                .AddRcpTerms(this, kv2)
                .GetKVector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector Rcp(XGaFloat64HigherKVector kv2)
        {
            if (IsZero || kv2.IsZero)
                return Processor.ScalarZero;

            return (Grade - kv2.Grade) switch
            {
                < 0 => Processor.ScalarZero,

                0 => Float64ScalarComposer
                    .Create()
                    .AddSpTerms(this, kv2)
                    .GetXGaFloat64Scalar(Processor),

                _ => Processor
                    .CreateKVectorComposer(Grade - kv2.Grade)
                    .AddRcpTerms(this, kv2)
                    .GetKVector()
            };
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector Rcp(XGaFloat64KVector kv2)
        {
            if (IsZero || kv2.IsZero || Grade < kv2.Grade)
                return Processor.ScalarZero;

            if (this is XGaFloat64Scalar s1)
                return kv2 is XGaFloat64Scalar s2
                    ? Processor.Scalar(s1.ScalarValue * s2.ScalarValue)
                    : Processor.ScalarZero;

            if (kv2 is XGaFloat64Scalar s3)
                return Times(s3.ScalarValue);

            if (Grade == kv2.Grade)
                return Float64ScalarComposer
                    .Create()
                    .AddSpTerms(this, kv2)
                    .GetXGaFloat64Scalar(Processor);

            return Processor
                .CreateKVectorComposer(Grade - kv2.Grade)
                .AddRcpTerms(this, kv2)
                .GetKVector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Rcp(XGaFloat64GradedMultivector mv2)
        {
            if (IsZero || mv2.IsZero)
                return Processor.ScalarZero;

            if (this is XGaFloat64Scalar s1)
                return Processor.Scalar(s1.ScalarValue * mv2.Scalar());

            return Processor
                .CreateMultivectorComposer()
                .AddRcpTerms(this, mv2)
                .GetMultivector();
        }

    }

    public sealed partial class XGaFloat64Scalar
    {

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ERcp(XGaFloat64Scalar kv2)
        {
            return kv2.Times(ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ERcp(XGaFloat64Vector _)
        {
            return Processor.ScalarZero;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ERcp(XGaFloat64Bivector _)
        {
            return Processor.ScalarZero;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ERcp(XGaFloat64HigherKVector _)
        {
            return Processor.ScalarZero;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ERcp(XGaFloat64KVector kv2)
        {
            return kv2.TryGetScalarValue(out var s2)
                ? Times(s2)
                : Processor.ScalarZero;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ERcp(XGaFloat64GradedMultivector mv2)
        {
            return mv2.TryGetScalarValue(out var s2)
                ? Times(s2)
                : Processor.ScalarZero;
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar Rcp(XGaFloat64Scalar kv2)
        {
            return kv2.Times(ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar Rcp(XGaFloat64Vector _)
        {
            return Processor.ScalarZero;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar Rcp(XGaFloat64Bivector _)
        {
            return Processor.ScalarZero;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar Rcp(XGaFloat64HigherKVector _)
        {
            return Processor.ScalarZero;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar Rcp(XGaFloat64KVector kv2)
        {
            return kv2 is XGaFloat64Scalar kv
                ? kv.Times(ScalarValue)
                : Processor.ScalarZero;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar Rcp(XGaFloat64GradedMultivector mv2)
        {
            return mv2.TryGetKVector(0, out var mv)
                ? Times(((XGaFloat64Scalar)mv).ScalarValue)
                : Processor.ScalarZero;
        }

    }

    public sealed partial class XGaFloat64Vector
    {
        /// <summary>
        /// Computes the Euclidean right contraction of this element with <paramref name="b"/> (this is the left operand).
        /// The right contraction lowers the grade of its left operand by the grade of its right operand,
        /// so contracting a vector by a 2-blade from the right always gives zero. Use
        /// <c>ELcp</c> to contract the vector into the 2-blade.
        /// </summary>
        /// <param name="_">The simple bivector.</param>
        /// <returns>The zero scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Scalar ERcp(XGaFloat64SimpleBivector _)
        {
            return Processor.ScalarZero;
        }
        
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector ERcp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ERcp(XGaFloat64Vector kv2)
        {
            if (IsZero || kv2.IsZero)
                return Processor.ScalarZero;

            return Float64ScalarComposer
                .Create()
                .AddESpTerms(this, kv2)
                .GetXGaFloat64Scalar(Processor);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ERcp(XGaFloat64Bivector _)
        {
            return Processor.ScalarZero;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ERcp(XGaFloat64HigherKVector _)
        {
            return Processor.ScalarZero;
        }

        
        /// <summary>
        /// Computes the right contraction of this element with <paramref name="b"/> (this is the left operand).
        /// The right contraction lowers the grade of its left operand by the grade of its right operand,
        /// so contracting a vector by a 2-blade from the right always gives zero. Use
        /// <c>Lcp</c> to contract the vector into the 2-blade.
        /// </summary>
        /// <param name="_">The simple bivector.</param>
        /// <returns>The zero scalar.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Scalar Rcp(XGaFloat64SimpleBivector _)
        {
            return Processor.ScalarZero;
        }
        
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector Rcp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar Rcp(XGaFloat64Vector kv2)
        {
            if (IsZero || kv2.IsZero)
                return Processor.ScalarZero;

            return Float64ScalarComposer
                .Create()
                .AddSpTerms(this, kv2)
                .GetXGaFloat64Scalar(Processor);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar Rcp(XGaFloat64Bivector _)
        {
            return Processor.ScalarZero;
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar Rcp(XGaFloat64HigherKVector _)
        {
            return Processor.ScalarZero;
        }

    }

    public sealed partial class XGaFloat64Bivector
    {

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector ERcp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector ERcp(XGaFloat64Vector kv2)
        {
            if (IsZero || kv2.IsZero)
                return Processor.VectorZero;

            return Processor
                .CreateKVectorComposer(1)
                .AddERcpTerms(this, kv2)
                .GetVector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar ERcp(XGaFloat64Bivector kv2)
        {
            if (IsZero || kv2.IsZero)
                return Processor.ScalarZero;

            return Float64ScalarComposer
                .Create()
                .AddESpTerms(this, kv2)
                .GetXGaFloat64Scalar(Processor);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector ERcp(XGaFloat64HigherKVector _)
        {
            return Processor.ScalarZero;
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector Rcp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector Rcp(XGaFloat64Vector kv2)
        {
            if (IsZero || kv2.IsZero)
                return Processor.VectorZero;

            return Processor
                .CreateKVectorComposer(1)
                .AddRcpTerms(this, kv2)
                .GetVector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar Rcp(XGaFloat64Bivector kv2)
        {
            if (IsZero || kv2.IsZero)
                return Processor.ScalarZero;

            return Float64ScalarComposer
                .Create()
                .AddSpTerms(this, kv2)
                .GetXGaFloat64Scalar(Processor);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector Rcp(XGaFloat64HigherKVector _)
        {
            return Processor.ScalarZero;
        }

    }

    public sealed partial class XGaFloat64HigherKVector
    {

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector ERcp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector Rcp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }

    }

    public partial class XGaFloat64GradedMultivector
    {
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector ERcp(XGaFloat64Vector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddERcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector ERcp(XGaFloat64Bivector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddERcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector ERcp(XGaFloat64HigherKVector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddERcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector ERcp(XGaFloat64KVector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddERcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector ERcp(XGaFloat64GradedMultivector mv2)
        {
            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddERcpTerms(this, mv2)
                    .GetMultivector();
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Rcp(XGaFloat64Vector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddRcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Rcp(XGaFloat64Bivector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddRcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Rcp(XGaFloat64HigherKVector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddRcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Rcp(XGaFloat64KVector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddRcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Rcp(XGaFloat64GradedMultivector mv2)
        {
            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddRcpTerms(this, mv2)
                    .GetMultivector();
        }

    }

    public partial class XGaFloat64UniformMultivector
    {
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector ERcp(XGaFloat64Vector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddERcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector ERcp(XGaFloat64Bivector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddERcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector ERcp(XGaFloat64HigherKVector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddERcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector ERcp(XGaFloat64KVector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddERcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector ERcp(XGaFloat64GradedMultivector mv2)
        {
            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddERcpTerms(this, mv2)
                    .GetMultivector();
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Rcp(XGaFloat64Vector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddRcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Rcp(XGaFloat64Bivector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddRcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Rcp(XGaFloat64HigherKVector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddRcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Rcp(XGaFloat64KVector kv2)
        {
            return IsZero || kv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddRcpTerms(this, kv2)
                    .GetMultivector();
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Multivector Rcp(XGaFloat64GradedMultivector mv2)
        {
            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddRcpTerms(this, mv2)
                    .GetMultivector();
        }

    }

    public sealed partial class XGaFloat64UniformMultivectorComposer
    {

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="kv1">The first (left) k-vector operand.</param>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64UniformMultivectorComposer AddERcpTerms(XGaFloat64KVector kv1, XGaFloat64KVector kv2)
        {
            if (kv1.Grade < kv2.Grade)
                return this;

            if (kv1.Grade == kv2.Grade)
                return AddESpTerms(kv1, kv2);

            return AddEuclideanProductTerms(
                kv1,
                kv2,
                BasisBladeProductUtils.ERcpIsNonZero
            );
        }

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64UniformMultivectorComposer AddERcpTerms(XGaFloat64GradedMultivector mv1, XGaFloat64KVector kv2)
        {
            if (mv1.IsZero || kv2.IsZero)
                return this;

            foreach (var kv1 in mv1.KVectors)
            {
                if (kv1.Grade >= kv2.Grade)
                    AddERcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="kv1">The first (left) k-vector operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64UniformMultivectorComposer AddERcpTerms(XGaFloat64KVector kv1, XGaFloat64GradedMultivector mv2)
        {
            if (kv1.IsZero || mv2.IsZero)
                return this;

            foreach (var kv2 in mv2.KVectors)
            {
                if (kv1.Grade >= kv2.Grade)
                    AddERcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64UniformMultivectorComposer AddERcpTerms(XGaFloat64GradedMultivector mv1, XGaFloat64GradedMultivector mv2)
        {
            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var kv1 in mv1.KVectors)
            {
                var grade1 = kv1.Grade;
                var kVectorList2 =
                    mv2.KVectors.Where(kv => grade1 >= kv.Grade);

                foreach (var kv2 in kVectorList2)
                    AddERcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64UniformMultivectorComposer AddERcpTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2)
        {
            return AddEuclideanProductTerms(
                mv1,
                mv2,
                BasisBladeProductUtils.ERcpIsNonZero
            );
        }


        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="kv1">The first (left) k-vector operand.</param>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64UniformMultivectorComposer AddRcpTerms(XGaFloat64KVector kv1, XGaFloat64KVector kv2)
        {
            if (kv1.Grade < kv2.Grade)
                return this;

            if (kv1.Grade == kv2.Grade)
                return AddSpTerms(kv1, kv2);

            return AddMetricProductTerms(
                kv1,
                kv2,
                BasisBladeProductUtils.ERcpIsNonZero
            );
        }

        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64UniformMultivectorComposer AddRcpTerms(XGaFloat64GradedMultivector mv1, XGaFloat64KVector kv2)
        {
            if (mv1.IsZero || kv2.IsZero)
                return this;

            foreach (var kv1 in mv1.KVectors)
            {
                if (kv1.Grade >= kv2.Grade)
                    AddRcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="kv1">The first (left) k-vector operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64UniformMultivectorComposer AddRcpTerms(XGaFloat64KVector kv1, XGaFloat64GradedMultivector mv2)
        {
            if (kv1.IsZero || mv2.IsZero)
                return this;

            foreach (var kv2 in mv2.KVectors)
            {
                if (kv1.Grade >= kv2.Grade)
                    AddRcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64UniformMultivectorComposer AddRcpTerms(XGaFloat64GradedMultivector mv1, XGaFloat64GradedMultivector mv2)
        {
            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var kv1 in mv1.KVectors)
            {
                var grade1 = kv1.Grade;
                var kVectorList2 =
                    mv2.KVectors.Where(kv => grade1 >= kv.Grade);

                foreach (var kv2 in kVectorList2)
                    AddRcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64UniformMultivectorComposer AddRcpTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2)
        {
            return AddMetricProductTerms(
                mv1,
                mv2,
                BasisBladeProductUtils.ERcpIsNonZero
            );
        }

    }
    
    public sealed partial class XGaFloat64KVectorComposer
    {
        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="kv1">The first (left) k-vector operand.</param>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64KVectorComposer AddERcpTerms(IndexSet kv1, XGaFloat64KVector kv2)
        {
            if (kv1.Count < kv2.Grade)
                return this;

            if (kv1.Count == kv2.Grade)
                return AddESpTerms(kv1, kv2);

            return AddEuclideanProductTerms(
                kv1,
                kv2,
                BasisBladeProductUtils.ERcpIsNonZero
            );
        }
        
        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="kv1">The first (left) k-vector operand.</param>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64KVectorComposer AddERcpTerms(XGaFloat64KVector kv1, IndexSet kv2)
        {
            if (kv1.Grade < kv2.Count)
                return this;

            if (kv1.Grade == kv2.Count)
                return AddESpTerms(kv1, kv2);

            return AddEuclideanProductTerms(
                kv1,
                kv2,
                BasisBladeProductUtils.ERcpIsNonZero
            );
        }

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="kv1">The first (left) k-vector operand.</param>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64KVectorComposer AddERcpTerms(XGaFloat64KVector kv1, XGaFloat64KVector kv2)
        {
            if (kv1.Grade < kv2.Grade)
                return this;

            if (kv1.Grade == kv2.Grade)
                return AddESpTerms(kv1, kv2);

            return AddEuclideanProductTerms(
                kv1,
                kv2,
                BasisBladeProductUtils.ERcpIsNonZero
            );
        }

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64KVectorComposer AddERcpTerms(XGaFloat64GradedMultivector mv1, XGaFloat64KVector kv2)
        {
            if (mv1.IsZero || kv2.IsZero)
                return this;

            foreach (var kv1 in mv1.KVectors)
            {
                if (kv1.Grade >= kv2.Grade)
                    AddERcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="kv1">The first (left) k-vector operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64KVectorComposer AddERcpTerms(XGaFloat64KVector kv1, XGaFloat64GradedMultivector mv2)
        {
            if (kv1.IsZero || mv2.IsZero)
                return this;

            foreach (var kv2 in mv2.KVectors)
            {
                if (kv1.Grade >= kv2.Grade)
                    AddERcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64KVectorComposer AddERcpTerms(XGaFloat64GradedMultivector mv1, XGaFloat64GradedMultivector mv2)
        {
            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var kv1 in mv1.KVectors)
            {
                var grade1 = kv1.Grade;
                var kVectorList2 =
                    mv2.KVectors.Where(kv => grade1 >= kv.Grade);

                foreach (var kv2 in kVectorList2)
                    AddERcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVectorComposer AddERcpTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2)
        {
            return AddEuclideanProductTerms(
                mv1,
                mv2,
                BasisBladeProductUtils.ERcpIsNonZero
            );
        }


        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="kv1">The first (left) k-vector operand.</param>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64KVectorComposer AddRcpTerms(XGaFloat64KVector kv1, XGaFloat64KVector kv2)
        {
            if (kv1.Grade < kv2.Grade)
                return this;

            if (kv1.Grade == kv2.Grade)
                return AddSpTerms(kv1, kv2);

            return AddMetricProductTerms(
                kv1,
                kv2,
                BasisBladeProductUtils.ERcpIsNonZero
            );
        }

        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64KVectorComposer AddRcpTerms(XGaFloat64GradedMultivector mv1, XGaFloat64KVector kv2)
        {
            if (mv1.IsZero || kv2.IsZero)
                return this;

            foreach (var kv1 in mv1.KVectors)
            {
                if (kv1.Grade >= kv2.Grade)
                    AddRcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="kv1">The first (left) k-vector operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64KVectorComposer AddRcpTerms(XGaFloat64KVector kv1, XGaFloat64GradedMultivector mv2)
        {
            if (kv1.IsZero || mv2.IsZero)
                return this;

            foreach (var kv2 in mv2.KVectors)
            {
                if (kv1.Grade >= kv2.Grade)
                    AddRcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64KVectorComposer AddRcpTerms(XGaFloat64GradedMultivector mv1, XGaFloat64GradedMultivector mv2)
        {
            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var kv1 in mv1.KVectors)
            {
                var grade1 = kv1.Grade;
                var kVectorList2 =
                    mv2.KVectors.Where(kv => grade1 >= kv.Grade);

                foreach (var kv2 in kVectorList2)
                    AddRcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVectorComposer AddRcpTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2)
        {
            return AddMetricProductTerms(
                mv1,
                mv2,
                BasisBladeProductUtils.ERcpIsNonZero
            );
        }

    }
    
    public sealed partial class XGaFloat64GradedMultivectorComposer
    {

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="kv1">The first (left) k-vector operand.</param>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64GradedMultivectorComposer AddERcpTerms(XGaFloat64KVector kv1, XGaFloat64KVector kv2)
        {
            if (kv1.Grade < kv2.Grade)
                return this;

            if (kv1.Grade == kv2.Grade)
                return AddESpTerms(kv1, kv2);
            
            var composer = 
                Processor
                    .CreateKVectorComposer(kv1.Grade - kv2.Grade)
                    .AddERcpTerms(kv1, kv2);

            if (!composer.IsZero)
                AddKVectorTerms(
                    kv1.Grade - kv2.Grade, 
                    composer.IdScalarPairs
                );

            return this;
        }

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64GradedMultivectorComposer AddERcpTerms(XGaFloat64GradedMultivector mv1, XGaFloat64KVector kv2)
        {
            if (mv1.IsZero || kv2.IsZero)
                return this;

            foreach (var kv1 in mv1.KVectors)
            {
                if (kv1.Grade >= kv2.Grade)
                    AddERcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="kv1">The first (left) k-vector operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64GradedMultivectorComposer AddERcpTerms(XGaFloat64KVector kv1, XGaFloat64GradedMultivector mv2)
        {
            if (kv1.IsZero || mv2.IsZero)
                return this;

            foreach (var kv2 in mv2.KVectors)
            {
                if (kv1.Grade >= kv2.Grade)
                    AddERcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64GradedMultivectorComposer AddERcpTerms(XGaFloat64GradedMultivector mv1, XGaFloat64GradedMultivector mv2)
        {
            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var kv1 in mv1.KVectors)
            {
                var grade1 = kv1.Grade;
                var kVectorList2 =
                    mv2.KVectors.Where(kv => grade1 >= kv.Grade);

                foreach (var kv2 in kVectorList2)
                    AddERcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the Euclidean right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64GradedMultivectorComposer AddERcpTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2)
        {
            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var kv1 in mv1.GetKVectorParts())
            {
                var grade1 = kv1.Grade;
                var kVectorList2 =
                    mv2.GetKVectorParts().Where(kv => grade1 >= kv.Grade);

                foreach (var kv2 in kVectorList2)
                    AddERcpTerms(kv1, kv2);
            }

            return this;
        }


        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="kv1">The first (left) k-vector operand.</param>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64GradedMultivectorComposer AddRcpTerms(XGaFloat64KVector kv1, XGaFloat64KVector kv2)
        {
            if (kv1.Grade < kv2.Grade)
                return this;

            if (kv1.Grade == kv2.Grade)
                return AddSpTerms(kv1, kv2);
            
            var composer = 
                Processor
                    .CreateKVectorComposer(kv1.Grade - kv2.Grade)
                    .AddRcpTerms(kv1, kv2);

            if (!composer.IsZero)
                AddKVectorTerms(
                    kv1.Grade - kv2.Grade, 
                    composer.IdScalarPairs
                );

            return this;
        }

        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64GradedMultivectorComposer AddRcpTerms(XGaFloat64GradedMultivector mv1, XGaFloat64KVector kv2)
        {
            if (mv1.IsZero || kv2.IsZero)
                return this;

            foreach (var kv1 in mv1.KVectors)
            {
                if (kv1.Grade >= kv2.Grade)
                    AddRcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="kv1">The first (left) k-vector operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64GradedMultivectorComposer AddRcpTerms(XGaFloat64KVector kv1, XGaFloat64GradedMultivector mv2)
        {
            if (kv1.IsZero || mv2.IsZero)
                return this;

            foreach (var kv2 in mv2.KVectors)
            {
                if (kv1.Grade >= kv2.Grade)
                    AddRcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64GradedMultivectorComposer AddRcpTerms(XGaFloat64GradedMultivector mv1, XGaFloat64GradedMultivector mv2)
        {
            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var kv1 in mv1.KVectors)
            {
                var grade1 = kv1.Grade;
                var kVectorList2 =
                    mv2.KVectors.Where(kv => grade1 >= kv.Grade);

                foreach (var kv2 in kVectorList2)
                    AddRcpTerms(kv1, kv2);
            }

            return this;
        }

        /// <summary>
        /// Adds the terms of the right contraction of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivectorComposer AddRcpTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2)
        {
            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var kv1 in mv1.GetKVectorParts())
            {
                var grade1 = kv1.Grade;
                var kVectorList2 =
                    mv2.GetKVectorParts().Where(kv => grade1 >= kv.Grade);

                foreach (var kv2 in kVectorList2)
                    AddRcpTerms(kv1, kv2);
            }

            return this;
        }

    }
}

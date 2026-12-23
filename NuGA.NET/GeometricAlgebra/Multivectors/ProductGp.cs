using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using NuGA.NET.Scalars;
using NuGA.NET.Structures.IndexSets;

namespace NuGA.NET.GeometricAlgebra.Multivectors
{
    public abstract partial class XGaFloat64Multivector
    {
        /// <summary>
        /// Computes the Euclidean geometric product of this element with <paramref name="kv2"/> (this is the left operand).
        /// </summary>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>The Euclidean geometric product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector EGp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }
        
        /// <summary>
        /// Computes the Euclidean geometric product of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The Euclidean geometric product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector EGp(XGaFloat64Vector mv2)
        {
            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddEGpTerms(this, mv2)
                    .GetMultivector();
        }
        
        /// <summary>
        /// Computes the Euclidean geometric product of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The Euclidean geometric product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector EGp(XGaFloat64Bivector mv2)
        {
            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddEGpTerms(this, mv2)
                    .GetMultivector();
        }

        /// <summary>
        /// Computes the Euclidean geometric product of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The Euclidean geometric product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector EGp(XGaFloat64HigherKVector mv2)
        {
            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddEGpTerms(this, mv2)
                    .GetMultivector();
        }

        /// <summary>
        /// Computes the Euclidean geometric product of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The Euclidean geometric product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector EGp(IndexSet mv2)
        {
            return EGp(Processor.KVectorTerm(mv2));
        }
        
        /// <summary>
        /// Computes the Euclidean geometric product of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The Euclidean geometric product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector EGp(XGaFloat64KVector mv2)
        {
            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddEGpTerms(this, mv2)
                    .GetMultivector();
        }

        /// <summary>
        /// Computes the Euclidean geometric product of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The Euclidean geometric product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector EGp(XGaFloat64Multivector mv2)
        {
            if (mv2 is XGaFloat64Scalar scalar)
                return Times(scalar.ScalarValue);

            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddEGpTerms(this, mv2)
                    .GetMultivector();
        }

        
        /// <summary>
        /// Computes the geometric product of this element with <paramref name="kv2"/> (this is the left operand).
        /// </summary>
        /// <param name="kv2">The second (right) k-vector operand.</param>
        /// <returns>The geometric product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector Gp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }
        
        /// <summary>
        /// Computes the geometric product of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The geometric product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector Gp(XGaFloat64Vector mv2)
        {
            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddGpTerms(this, mv2)
                    .GetMultivector();
        }
        
        /// <summary>
        /// Computes the geometric product of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The geometric product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector Gp(XGaFloat64Bivector mv2)
        {
            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddGpTerms(this, mv2)
                    .GetMultivector();
        }

        /// <summary>
        /// Computes the geometric product of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The geometric product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector Gp(XGaFloat64HigherKVector mv2)
        {
            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddGpTerms(this, mv2)
                    .GetMultivector();
        }

        /// <summary>
        /// Computes the geometric product of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The geometric product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector Gp(IndexSet mv2)
        {
            return Gp(Processor.KVectorTerm(mv2));
        }
        
        /// <summary>
        /// Computes the geometric product of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The geometric product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public virtual XGaFloat64Multivector Gp(XGaFloat64KVector mv2)
        {
            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddGpTerms(this, mv2)
                    .GetMultivector();
        }

        /// <summary>
        /// Computes the geometric product of this element with <paramref name="mv2"/> (this is the left operand).
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>The geometric product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64Multivector Gp(XGaFloat64Multivector mv2)
        {
            if (mv2 is XGaFloat64Scalar scalar)
                return Times(scalar.ScalarValue);

            return IsZero || mv2.IsZero
                ? Processor.ScalarZero
                : Processor
                    .CreateMultivectorComposer()
                    .AddGpTerms(this, mv2)
                    .GetMultivector();
        }

        
        /// <summary>
        /// Adds to a composer the terms of one grade of the geometric product of this multivector with another.
        /// Pairs of terms that contribute to other grades are skipped, which is faster than selecting a grade of
        /// the complete product.
        /// </summary>
        private XGaFloat64KVectorComposer GpKVectorPartComposer(XGaFloat64Multivector mv2, int grade)
        {
            var composer = Processor.CreateKVectorComposer(grade);

            if (IsZero || mv2.IsZero)
                return composer;

            if (XGaFloat64DenseGeometricProduct.TryAddTerms(composer, this, mv2, false, grade))
                return composer;

            foreach (var term1 in IdScalarPairs)
            foreach (var term2 in mv2.IdScalarPairs)
                if (HasGpGrade(term1.Key, term2.Key, grade))
                    composer.AddGpTerm(term1, term2);

            return composer;
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static bool HasGpGrade(IndexSet id1, IndexSet id2, int grade)
        {
            return id1.IsUInt64Set && id2.IsUInt64Set
                ? BitOperations.PopCount(id1.Index.BitPattern ^ id2.Index.BitPattern) == grade
                : id1.SetMergeCountSwaps(id2).mergedIndexSet.Count == grade;
        }

        /// <summary>
        /// Computes the vector part of the geometric product of this multivector with another.
        /// </summary>
        /// <param name="mv2">The second multivector.</param>
        /// <returns>The grade-1 part of the product.</returns>
        public XGaFloat64Vector GpVectorPart(XGaFloat64Multivector mv2)
        {
            return GpKVectorPartComposer(mv2, 1).GetVector();
        }

        /// <summary>
        /// Computes the bivector part of the geometric product of this multivector with another.
        /// </summary>
        /// <param name="mv2">The second multivector.</param>
        /// <returns>The grade-2 part of the product.</returns>
        public XGaFloat64Bivector GpBivectorPart(XGaFloat64Multivector mv2)
        {
            return GpKVectorPartComposer(mv2, 2).GetBivector();
        }

        /// <summary>
        /// Computes the part of one grade (3 or more) of the geometric product of this multivector with another.
        /// </summary>
        /// <param name="mv2">The second multivector.</param>
        /// <param name="grade">The grade.</param>
        /// <returns>The part of the given grade of the product.</returns>
        public XGaFloat64HigherKVector GpHigherKVectorPart(XGaFloat64Multivector mv2, int grade)
        {
            return GpKVectorPartComposer(mv2, grade).GetHigherKVector();
        }

        /// <summary>
        /// The Delta Product (See chapter 21 in Geometric Algebra for Computer Science)
        /// </summary>
        /// <param name="mv2">The second (right) operand.</param>
        /// <param name="tolerance">The tolerance used for near-zero comparisons.</param>
        /// <returns>The delta product.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVector Dp(XGaFloat64Multivector mv2, double tolerance = Float64Utils.DefaultTolerance)
        {
            var gp = Gp(mv2);

            return gp.IsNearZero(tolerance) 
                ? Processor.ScalarZero 
                : gp.GetKVectorParts()
                    .OrderByDescending(kv => kv.Grade)
                    .First(kv => !kv.IsNearZero(tolerance));
        }

    }

    public abstract partial class XGaFloat64KVector
    {
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector EGp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }
        

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector Gp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }
    }

    public sealed partial class XGaFloat64Scalar
    {
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar EGp(XGaFloat64Scalar kv2)
        {
            return kv2.Times(ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector EGp(XGaFloat64Vector kv2)
        {
            return kv2.Times(ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector EGp(XGaFloat64Bivector kv2)
        {
            return kv2.Times(ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector EGp(XGaFloat64HigherKVector kv2)
        {
            return kv2.Times(ScalarValue);
        }
        
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector EGp(IndexSet mv2)
        {
            return Processor.KVectorTerm(mv2, ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector EGp(XGaFloat64KVector kv2)
        {
            return kv2.Times(ScalarValue);
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Scalar Gp(XGaFloat64Scalar kv2)
        {
            return kv2.Times(ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector Gp(XGaFloat64Vector kv2)
        {
            return kv2.Times(ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector Gp(XGaFloat64Bivector kv2)
        {
            return kv2.Times(ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector Gp(XGaFloat64HigherKVector kv2)
        {
            return kv2.Times(ScalarValue);
        }
        
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector Gp(IndexSet mv2)
        {
            return Processor.KVectorTerm(mv2, ScalarValue);
        }

        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64KVector Gp(XGaFloat64KVector kv2)
        {
            return kv2.Times(ScalarValue);
        }
    }

    public sealed partial class XGaFloat64Vector
    {
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector EGp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Vector Gp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }
    }

    public sealed partial class XGaFloat64Bivector
    {
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector EGp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64Bivector Gp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }
    }

    public sealed partial class XGaFloat64HigherKVector
    {
        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector EGp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }


        /// <inheritdoc />
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public override XGaFloat64HigherKVector Gp(XGaFloat64Scalar kv2)
        {
            return Times(kv2.ScalarValue);
        }
    }
    
    public sealed partial class XGaFloat64KVectorComposer
    {
        private XGaFloat64KVectorComposer AddEuclideanProductTerms(XGaFloat64Multivector mv1, IndexSet mv2, Func<IndexSet, IndexSet, bool> filterFunc)
        {
            if (mv1.IsZero)
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
                if (filterFunc(term1.Key, mv2))
                    AddEGpTerm(term1, mv2);

            return this;
        }
        
        private XGaFloat64KVectorComposer AddEuclideanProductTerms(IndexSet mv1, XGaFloat64Multivector mv2, Func<IndexSet, IndexSet, bool> filterFunc)
        {
            if (mv2.IsZero)
                return this;

            foreach (var term2 in mv2.IdScalarPairs)
                if (filterFunc(mv1, term2.Key))
                    AddEGpTerm(mv1, term2);

            return this;
        }

        private XGaFloat64KVectorComposer AddEuclideanProductTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2, Func<IndexSet, IndexSet, bool> filterFunc)
        {
            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
                foreach (var term2 in mv2.IdScalarPairs)
                    if (filterFunc(term1.Key, term2.Key))
                        AddEGpTerm(term1, term2);

            return this;
        }
        
        private XGaFloat64KVectorComposer AddMetricProductTerms(XGaFloat64Multivector mv1, IndexSet mv2, Func<IndexSet, IndexSet, bool> filterFunc)
        {
            Debug.Assert(
                Metric.HasSameSignature(mv1.Metric)
            );

            if (mv1.IsZero)
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
                if (filterFunc(term1.Key, mv2))
                    AddGpTerm(term1, mv2);

            return this;
        }

        private XGaFloat64KVectorComposer AddMetricProductTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2, Func<IndexSet, IndexSet, bool> filterFunc)
        {
            Debug.Assert(
                Metric.HasSameSignature(mv1.Metric) &&
                Metric.HasSameSignature(mv2.Metric)
            );

            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
                foreach (var term2 in mv2.IdScalarPairs)
                    if (filterFunc(term1.Key, term2.Key))
                        AddGpTerm(term1, term2);

            return this;
        }

        
        /// <summary>
        /// Adds the term of the Euclidean geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="term1">The first (left) term.</param>
        /// <param name="term2">The second (right) term.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVectorComposer AddEGpTerm(KeyValuePair<IndexSet, double> term1, IndexSet term2)
        {
            var termSign = Metric.EGpSignAndId(term1.Key, term2, out var termId);
            var scalar = termSign > 0 ? term1.Value : -term1.Value;

            return AddTerm(termId, scalar);
        }
        
        /// <summary>
        /// Adds the term of the Euclidean geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="term1Key">The term 1 key.</param>
        /// <param name="term2">The second (right) term.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVectorComposer AddEGpTerm(IndexSet term1Key, KeyValuePair<IndexSet, double> term2)
        {
            var termSign = Metric.EGpSignAndId(term1Key, term2.Key, out var termId);
            var scalar = termSign > 0
                ? term2.Value
                : -term2.Value;

            return AddTerm(termId, scalar);
        }

        /// <summary>
        /// Adds the term of the Euclidean geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="term1">The first (left) term.</param>
        /// <param name="term2">The second (right) term.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVectorComposer AddEGpTerm(KeyValuePair<IndexSet, double> term1, KeyValuePair<IndexSet, double> term2)
        {
            var termSign = Metric.EGpSignAndId(term1.Key, term2.Key, out var termId);
            var scalar = termSign > 0
                ? term1.Value * term2.Value
                : -(term1.Value * term2.Value);

            return AddTerm(termId, scalar);
        }
        
        /// <summary>
        /// Adds the terms of the Euclidean geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64KVectorComposer AddEGpTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2)
        {
            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
            foreach (var term2 in mv2.IdScalarPairs)
                AddEGpTerm(term1, term2);

            return this;
        }

        
        /// <summary>
        /// Adds the term of the geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="term1">The first (left) term.</param>
        /// <param name="term2">The second (right) term.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVectorComposer AddGpTerm(KeyValuePair<IndexSet, double> term1, IndexSet term2)
        {
            var termSign = Metric.GpSignAndId(term1.Key, term2, out var termId);

            if (termSign == 0) return this;

            var scalar = termSign > 0 ? term1.Value : -term1.Value;

            return AddTerm(termId, scalar);
        }

        /// <summary>
        /// Adds the term of the geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="term1">The first (left) term.</param>
        /// <param name="term2">The second (right) term.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64KVectorComposer AddGpTerm(KeyValuePair<IndexSet, double> term1, KeyValuePair<IndexSet, double> term2)
        {
            var termSign = Metric.GpSignAndId(term1.Key, term2.Key, out var termId);

            if (termSign == 0) return this;

            var scalar = termSign > 0
                ? term1.Value * term2.Value
                : -(term1.Value * term2.Value);

            return AddTerm(termId, scalar);
        }
        
        /// <summary>
        /// Adds the terms of the geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64KVectorComposer AddGpTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2)
        {
            Debug.Assert(
                Metric.HasSameSignature(mv1.Metric) &&
                Metric.HasSameSignature(mv2.Metric)
            );

            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
            foreach (var term2 in mv2.IdScalarPairs)
                AddGpTerm(term1, term2);

            return this;
        }

    }
    
    public sealed partial class XGaFloat64UniformMultivectorComposer
    {
        private XGaFloat64UniformMultivectorComposer AddEuclideanProductTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2, Func<IndexSet, IndexSet, bool> filterFunc)
        {
            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
                foreach (var term2 in mv2.IdScalarPairs)
                    if (filterFunc(term1.Key, term2.Key))
                        AddEGpTerm(term1, term2);

            return this;
        }

        private XGaFloat64UniformMultivectorComposer AddMetricProductTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2, Func<IndexSet, IndexSet, bool> filterFunc)
        {
            Debug.Assert(
                Metric.HasSameSignature(mv1.Metric) &&
                Metric.HasSameSignature(mv2.Metric)
            );

            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
                foreach (var term2 in mv2.IdScalarPairs)
                    if (filterFunc(term1.Key, term2.Key))
                        AddGpTerm(term1, term2);

            return this;
        }

        
        /// <summary>
        /// Adds the term of the Euclidean geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="term1">The first (left) term.</param>
        /// <param name="term2">The second (right) term.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64UniformMultivectorComposer AddEGpTerm(KeyValuePair<IndexSet, double> term1, KeyValuePair<IndexSet, double> term2)
        {
            var termSign = Metric.EGpSignAndId(term1.Key, term2.Key, out var termId);
            var scalar = termSign > 0
                ? term1.Value * term2.Value
                : -(term1.Value * term2.Value);

            return AddTerm(termId, scalar);
        }
        
        /// <summary>
        /// Adds the terms of the Euclidean geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64UniformMultivectorComposer AddEGpTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2)
        {
            if (mv1.IsZero || mv2.IsZero)
                return this;

            if (XGaFloat64DenseGeometricProduct.TryAddTerms(this, mv1, mv2, true))
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
            foreach (var term2 in mv2.IdScalarPairs)
                AddEGpTerm(term1, term2);

            return this;
        }


        /// <summary>
        /// Adds the term of the geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="term1">The first (left) term.</param>
        /// <param name="term2">The second (right) term.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64UniformMultivectorComposer AddGpTerm(KeyValuePair<IndexSet, double> term1, KeyValuePair<IndexSet, double> term2)
        {
            var termSign = Metric.GpSignAndId(term1.Key, term2.Key, out var termId);

            if (termSign == 0) return this;

            var scalar = termSign > 0
                ? term1.Value * term2.Value
                : -(term1.Value * term2.Value);

            return AddTerm(termId, scalar);
        }
        
        /// <summary>
        /// Adds the terms of the geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64UniformMultivectorComposer AddGpTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2)
        {
            Debug.Assert(
                Metric.HasSameSignature(mv1.Metric) &&
                Metric.HasSameSignature(mv2.Metric)
            );

            if (mv1.IsZero || mv2.IsZero)
                return this;

            if (XGaFloat64DenseGeometricProduct.TryAddTerms(this, mv1, mv2, false))
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
            foreach (var term2 in mv2.IdScalarPairs)
                AddGpTerm(term1, term2);

            return this;
        }

    }
    
    public sealed partial class XGaFloat64GradedMultivectorComposer
    {
        private XGaFloat64GradedMultivectorComposer AddEuclideanProductTerms(XGaFloat64Multivector mv1, IndexSet mv2, Func<IndexSet, IndexSet, bool> filterFunc)
        {
            if (mv1.IsZero)
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
                if (filterFunc(term1.Key, mv2))
                    AddEGpTerm(term1, mv2);

            return this;
        }
        
        private XGaFloat64GradedMultivectorComposer AddEuclideanProductTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2, Func<IndexSet, IndexSet, bool> filterFunc)
        {
            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
                foreach (var term2 in mv2.IdScalarPairs)
                    if (filterFunc(term1.Key, term2.Key))
                        AddEGpTerm(term1, term2);

            return this;
        }
        
        private XGaFloat64GradedMultivectorComposer AddMetricProductTerms(XGaFloat64Multivector mv1, IndexSet mv2, Func<IndexSet, IndexSet, bool> filterFunc)
        {
            Debug.Assert(
                Metric.HasSameSignature(mv1.Metric)
            );

            if (mv1.IsZero)
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
                if (filterFunc(term1.Key, mv2))
                    AddGpTerm(term1, mv2);

            return this;
        }

        private XGaFloat64GradedMultivectorComposer AddMetricProductTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2, Func<IndexSet, IndexSet, bool> filterFunc)
        {
            Debug.Assert(
                Metric.HasSameSignature(mv1.Metric) &&
                Metric.HasSameSignature(mv2.Metric)
            );

            if (mv1.IsZero || mv2.IsZero)
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
                foreach (var term2 in mv2.IdScalarPairs)
                    if (filterFunc(term1.Key, term2.Key))
                        AddGpTerm(term1, term2);

            return this;
        }

        
        /// <summary>
        /// Adds the term of the Euclidean geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="term1">The first (left) term.</param>
        /// <param name="term2Key">The term 2 key.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivectorComposer AddEGpTerm(KeyValuePair<IndexSet, double> term1, IndexSet term2Key)
        {
            var termSign = Metric.EGpSignAndId(term1.Key, term2Key, out var termId);
            var scalar = termSign > 0 ? term1.Value : -term1.Value;

            return AddTerm(termId, scalar);
        }

        /// <summary>
        /// Adds the term of the Euclidean geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="term1">The first (left) term.</param>
        /// <param name="term2">The second (right) term.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivectorComposer AddEGpTerm(KeyValuePair<IndexSet, double> term1, KeyValuePair<IndexSet, double> term2)
        {
            var termSign = Metric.EGpSignAndId(term1.Key, term2.Key, out var termId);
            var scalar = termSign > 0
                ? term1.Value * term2.Value
                : -(term1.Value * term2.Value);

            return AddTerm(termId, scalar);
        }
        
        /// <summary>
        /// Adds the terms of the Euclidean geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64GradedMultivectorComposer AddEGpTerms(XGaFloat64Multivector mv1, IndexSet mv2)
        {
            if (mv1.IsZero)
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
                AddEGpTerm(term1, mv2);

            return this;
        }

        /// <summary>
        /// Adds the terms of the Euclidean geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64GradedMultivectorComposer AddEGpTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2)
        {
            if (mv1.IsZero || mv2.IsZero)
                return this;

            if (XGaFloat64DenseGeometricProduct.TryAddTerms(this, mv1, mv2, true))
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
            foreach (var term2 in mv2.IdScalarPairs)
                AddEGpTerm(term1, term2);

            return this;
        }

        
        /// <summary>
        /// Adds the term of the geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="term1">The first (left) term.</param>
        /// <param name="term2Key">The term 2 key.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivectorComposer AddGpTerm(KeyValuePair<IndexSet, double> term1, IndexSet term2Key)
        {
            var termSign = Metric.GpSignAndId(term1.Key, term2Key, out var termId);

            if (termSign == 0) return this;

            var scalar = termSign > 0 ? term1.Value : -term1.Value;

            return AddTerm(termId, scalar);
        }

        /// <summary>
        /// Adds the term of the geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="term1">The first (left) term.</param>
        /// <param name="term2">The second (right) term.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public XGaFloat64GradedMultivectorComposer AddGpTerm(KeyValuePair<IndexSet, double> term1, KeyValuePair<IndexSet, double> term2)
        {
            var termSign = Metric.GpSignAndId(term1.Key, term2.Key, out var termId);

            if (termSign == 0) return this;

            var scalar = termSign > 0
                ? term1.Value * term2.Value
                : -(term1.Value * term2.Value);

            return AddTerm(termId, scalar);
        }
        
        /// <summary>
        /// Adds the terms of the geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64GradedMultivectorComposer AddGpTerms(XGaFloat64Multivector mv1, IndexSet mv2)
        {
            Debug.Assert(
                Metric.HasSameSignature(mv1.Metric)
            );

            if (mv1.IsZero)
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
                AddGpTerm(term1, mv2);

            return this;
        }

        /// <summary>
        /// Adds the terms of the geometric product of the given operands to the terms of this composer.
        /// </summary>
        /// <param name="mv1">The first (left) operand.</param>
        /// <param name="mv2">The second (right) operand.</param>
        /// <returns>This composer, to allow call chaining.</returns>
        public XGaFloat64GradedMultivectorComposer AddGpTerms(XGaFloat64Multivector mv1, XGaFloat64Multivector mv2)
        {
            Debug.Assert(
                Metric.HasSameSignature(mv1.Metric) &&
                Metric.HasSameSignature(mv2.Metric)
            );

            if (mv1.IsZero || mv2.IsZero)
                return this;

            if (XGaFloat64DenseGeometricProduct.TryAddTerms(this, mv1, mv2, false))
                return this;

            foreach (var term1 in mv1.IdScalarPairs)
            foreach (var term2 in mv2.IdScalarPairs)
                AddGpTerm(term1, term2);

            return this;
        }


    }
}
